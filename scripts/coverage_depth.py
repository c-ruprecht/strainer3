import pandas as pd
import os
import argparse
import numpy as np
import ahocorasick
from Bio import SeqIO
from Bio.Seq import Seq
import gzip
#plotting
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pycirclize import Circos
from scipy.stats import poisson
import re
import json
from matplotlib.colors import LogNorm, Normalize
from matplotlib.cm import ScalarMappable
from scipy.optimize import brentq



def pick_rare_kmers(df_counts, kmers_used, rare_min_kmers=1000):
    """
    Rare k-mers = the k-mers at the lowest scrub count (pangenome + metagenome) that occurs among the strain's k-mers.
      m = lowest count with any k-mers (0 for most strains; e.g. 29 for a lineage with many near-identical genomes)
      if at least rare_min_kmers k-mers have count <= m: rare = count <= m
      else:                                                rare = count <= m + 1   (one step up, no further)
    Returns (df with '#kmer', 'count', 'rare_count'; label '==m' / '<=m+1'; threshold used; fraction of the strain's k-mers).
    """
    dc = df_counts.loc[df_counts['#kmer'].isin(kmers_used)]
    n_total = len(kmers_used)
    if n_total == 0 or len(dc) == 0:
        out = dc.iloc[0:0].copy(); out['rare_count'] = '==0'
        return out, '==0', 0, 0.0
    m = int(dc['count'].min())
    if (dc['count'] <= m).sum() >= rare_min_kmers:
        t, label = m, f'=={m}'
    else:
        t, label = m + 1, f'<={m + 1}'
    out = dc.loc[dc['count'] <= t].copy()
    out['rare_count'] = label
    return out, label, t, len(out) / n_total


def rare_min_for_strain(strain, default_min, table_path=None):
    """
    rare_min_kmers for this strain: first row of an optional TSV (columns pattern, rare_min_kmers) whose regular
    expression matches the strain name (e.g. '^Escherichia', 'Enterococcus_faecalis'), else the default.
    Allows genus- or species-specific settings later without changing the code.
    """
    if not table_path:
        return default_min, 'default'
    tab = pd.read_csv(table_path, sep='\t', comment='#')
    for row in tab.itertuples():
        if re.search(str(row.pattern), str(strain)):
            return int(row.rare_min_kmers), str(row.pattern)
    return default_min, 'default'


def get_sample_coverage(df_hits, df_counts, rare_min_kmers=1000):

    df_counts = df_counts.drop(columns=['reference_count', 'drug_count']).set_index('#kmer').sum(axis=1)
    df_counts = df_counts.reset_index(name= 'count')
    df = df_hits.set_index('#kmer')

    # get full kmer coverages based on columns
    df_cov_depth = pd.DataFrame({'all_kmers_hit': (df > 0).sum(axis=0),
                                'all_kmers_total': len(df),
                                'coverage_all_kmers': round((df > 0).sum(axis=0)/len(df),4),
                                'depth_all_kmers': round(df.mean(axis=0),2),
                            })

    # rare k-mers: the lowest scrub count that occurs (m); m + 1 as well if fewer than rare_min_kmers are at m
    df_counts_uni, rare_count, rare_t_used, rare_frac = pick_rare_kmers(df_counts, df.index, rare_min_kmers)

    df_unique = df_hits.loc[df_hits['#kmer'].isin(df_counts_uni['#kmer'])].set_index('#kmer')
    n_uni = len(df_unique)

    df_cov_depth_uni = pd.DataFrame({'rare_kmers_hit': (df_unique > 0).sum(axis=0),
                                'rare_kmers_total': n_uni,
                                'coverage_rare_kmers': round((df_unique > 0).sum(axis=0)/n_uni, 4) if n_uni else np.nan,
                                'depth_rare_kmers': round(df_unique.mean(axis=0),2) if n_uni else np.nan,
                                'rare_count': rare_count,
                                'rare_count_threshold': rare_t_used,      # 0 / 1 = strain-level rare set; higher = lineage-level
                                'rare_min_kmers': rare_min_kmers,
                                'rare_frac_actual': round(rare_frac, 4),
                            }, index=df.columns)

    df_nonunique = df_hits.loc[df_hits['#kmer'].isin(df_counts_uni['#kmer'])==False].set_index('#kmer')
    n_non = len(df_nonunique)

    df_cov_depth_nonuni = pd.DataFrame({'nonrare_kmers_hit': (df_nonunique > 0).sum(axis=0),
                                'nonrare_kmers_total': n_non,
                                'coverage_nonrare_kmers': round((df_nonunique > 0).sum(axis=0)/n_non, 4) if n_non else np.nan,
                                'depth_nonrare_kmers': round(df_nonunique.mean(axis=0),2) if n_non else np.nan,
                            }, index=df.columns)
    df_cov_depth = pd.concat([df_cov_depth, df_cov_depth_uni, df_cov_depth_nonuni], axis = 1)

    return df_cov_depth, df_counts_uni, df_unique, df_nonunique


### zero inflation: robust zero- and right-truncated Poisson (one-sided)
# settings, exposed on the command line (--zi_q, --zi_min_pos) and written to zi_params.json
# tuned on strain_challenge_2 (5M reads): q 0.90-0.95 best, min_pos 5-25 makes no difference
ZI_PARAMS = dict(q=0.95,       # Poisson quantile for the upper trim: kmers above it are high-depth (present, not used for λ)
                 min_pos=10)   # min positive kmers to fit at all

def zero_inflate_stats(obs_0, total, lam, exp0):
    """shared output columns of the zero-inflation fit"""
    excess_0 = obs_0 - exp0
    return {'lambda': lam,
            'zi_frac': np.clip(excess_0 / total, 0, 1) if np.isfinite(exp0) else np.nan,     # zero inflation fraction
            'zi_index': excess_0 / obs_0 if obs_0 > 0 else 0.0,                              # zero inflation index
            'exp_0_cnts': exp0}

def trunc_poisson_lambda(f, thr):
    """MLE of lam for a Poisson truncated to 1..thr, from the count histogram f"""
    k = np.arange(len(f))
    keep = (k >= 1) & (k <= thr)
    n_kept = f[keep].sum()
    if n_kept == 0:
        return np.nan, 0
    m = (k[keep] * f[keep]).sum() / n_kept
    if m <= 1 + 1e-6:                              # (almost) all positives are 1s -> lam not identifiable
        return 0.0, n_kept
    # E[X | 1 <= X <= thr] = lam * P(X <= thr-1) / (P(X <= thr) - P(0))
    g = lambda l: l * poisson.cdf(thr - 1, l) / (poisson.cdf(thr, l) - np.exp(-l)) - m
    lo, hi = 1e-9, max(2 * m, 10.0)
    while g(hi) < 0 and hi < 1e7:
        hi *= 2
    if not (g(lo) < 0 <= g(hi)):
        return np.nan, n_kept
    return brentq(g, lo, hi), n_kept

def robust_0_inflation(x, q=0.95, min_pos=10, n_iter=30):
    """
    Robust ZTP: zero- and right-truncated Poisson fitted on the Poisson body of the positives.
    start lam = 2 f2/f1, thr = Poisson q-quantile, kmers > thr are high-depth (present, but not used for lam),
    refit lam on 1..thr, iterate until thr is stable. If that body holds < 50% of the positives (low-count noise on
    a deep strain), restart from the median of the positives. Zeros are never used to estimate lam.
    lam not identifiable (all positives are 1s) -> NaN, never 'present at depth ~0'
    zi_frac  : excess zeros / all kmers       -> zero inflation fraction, share of the strain not in the sample
    zi_index : excess zeros / observed zeros  -> zero inflation index, share of the zeros that are structural
    """
    f = np.bincount(np.asarray(x, dtype=np.int64), minlength=3)
    total, obs_0 = f.sum(), f[0]
    pos = total - obs_0
    nan = {**zero_inflate_stats(obs_0, total, np.nan, np.nan), 'zi_index': np.nan, 'frac_trimmed': np.nan, 'thr': np.nan}
    if pos < min_pos:
        return nan

    k = np.arange(len(f))

    def fit_from(lam):
        lam = max(lam, 1e-3)
        thr_prev = None
        for _ in range(n_iter):
            thr = int(max(poisson.ppf(q, lam), 2))
            if thr == thr_prev:
                break
            lam_new, _ = trunc_poisson_lambda(f, thr)
            if not np.isfinite(lam_new):
                break
            lam, thr_prev = lam_new, thr
        thr = int(max(poisson.ppf(q, lam), 2)) if lam > 0 else 2
        return lam, f[1:thr + 1].sum() / pos            # lam, share of positives in the Poisson body

    # start from the low end (robust to the high-depth tail); if that 'body' explains less than half of the
    # positives, the 1s and 2s are noise on top of a deep strain -> restart from the median of the positives
    pos_med = np.median(np.repeat(k[1:], f[1:]))
    lam, share = fit_from(2.0 * f[2] / f[1]) if f[1] > 0 and f[2] > 0 else fit_from(pos_med)
    if share < 0.5:
        lam_m, share_m = fit_from(pos_med)
        if share_m > share:
            lam = lam_m

    thr = int(max(poisson.ppf(q, lam), 2)) if lam > 0 else 2
    lam_fit, n_kept = trunc_poisson_lambda(f, thr)
    lam = lam_fit if np.isfinite(lam_fit) else lam
    frac_trimmed = f[thr + 1:].sum() / pos
    if not np.isfinite(lam) or lam <= 0:
        return {**nan, 'frac_trimmed': frac_trimmed, 'thr': thr}

    # present kmers in the body = kept / P(1 <= X <= thr); zeros expected among them
    exp0 = n_kept / (poisson.cdf(thr, lam) - np.exp(-lam)) * np.exp(-lam)
    return {**zero_inflate_stats(obs_0, total, lam, exp0), 'frac_trimmed': frac_trimmed, 'thr': thr}

def robust_0_inflation_safe(x, label='', **kw):
    """robust_0_inflation that never stops the run: a failed fit gives NaN and logs the histogram to reproduce it"""
    try:
        return robust_0_inflation(x, **kw)
    except Exception as e:
        f = np.bincount(np.asarray(x, dtype=np.int64))
        k = np.nonzero(f)[0]
        print(f'WARNING: zero-inflation fit failed for {label}: {type(e).__name__}: {e}')
        print(f'  histogram count:n_kmers {dict(zip(k.tolist(), f[k].tolist()))}')
        print(f'  settings {kw}')
        return robust_0_inflation(np.zeros(0, np.int64), **kw)      # all-NaN result

def zero_inflate_robust(df_hits, label='', **kw):
    df = df_hits.set_index('#kmer')
    out = pd.DataFrame.from_dict({s: robust_0_inflation_safe(df[s].to_numpy(), label=f'{label} {s}', **kw)
                                  for s in df.columns}, orient='index')
    out = out.drop(columns=['exp_0_cnts'])
    out = out.reset_index(names=['sample'])
    return out


def hit_histograms(subsets, strain):
    """
    kmer hit count histogram per sample and kmer subset: everything the zero-inflation fit uses.
    long format: strain, sample, subset, subset_kmers, count, n_kmers (only counts that occur)
    """
    rows = []
    for sub, df in subsets.items():
        df = df.set_index('#kmer') if '#kmer' in df.columns else df
        for smp in df.columns:
            f = np.bincount(df[smp].to_numpy(dtype=np.int64))
            k = np.nonzero(f)[0]
            rows.append(pd.DataFrame({'strain': strain, 'sample': smp, 'subset': sub, 'subset_kmers': len(df),
                                      'count': k, 'n_kmers': f[k]}))
    return pd.concat(rows, ignore_index=True)

def refit_from_histograms(df_hist, **params):
    """
    rerun the zero-inflation fit on exported histograms (e.g. to optimise ZI_PARAMS against a truth table)
    returns one row per strain x sample x subset
    """
    p = {**ZI_PARAMS, **params}
    rows = []
    for (strain, smp, sub), d in df_hist.groupby(['strain', 'sample', 'subset'], sort=False):
        x = np.repeat(d['count'].to_numpy(), d['n_kmers'].to_numpy())
        r = robust_0_inflation_safe(x, label=f'{strain} {sub} {smp}', **p)
        rows.append({'strain': strain, 'sample': smp, 'subset': sub, **r})
    return pd.DataFrame(rows)


def window_evenness(df_loc, df_hits, window=200):
    """
    Spatial patchiness along the genome. Mapped kmers are cut into windows of `window` consecutive kmers per contig.
    A present strain is covered evenly, a relative leaves whole regions uncovered (zeros cluster in windows).
    zero_window_frac     : fraction of windows with zero coverage
    window_cov_dispersion: variance of window coverage / variance expected if kmers were hit independently (1 = even)
    window_depth_cv      : coefficient of variation of window depth
    """
    samples = [c for c in df_hits.columns if c != '#kmer']
    loc = df_loc[['#kmer', 'contig_id', 'kmer_position']].sort_values(['contig_id', 'kmer_position']).copy()
    loc['window'] = loc.groupby('contig_id').cumcount() // window
    loc['window'] = loc['contig_id'].astype(str) + '_' + loc['window'].astype(str)
    df = loc.merge(df_hits, on='#kmer', how='left').fillna({s: 0 for s in samples})
    n_win = df.groupby('window').size()
    df = df.loc[df['window'].map(n_win) >= window // 2]          # drop short contig-end windows
    g = df.groupby('window')
    n = g.size().to_numpy(float)
    cov = (df[samples] > 0).groupby(df['window']).mean()
    dep = df[samples].groupby(df['window']).mean()
    rows = {}
    for smp in samples:
        c, d = cov[smp].to_numpy(float), dep[smp].to_numpy(float)
        p = np.average(c, weights=n)
        var_exp = np.average(p * (1 - p) / n, weights=n)
        var_obs = np.average((c - p) ** 2, weights=n)
        if var_exp > 0:
            disp = var_obs / var_exp
        else:                                                    # coverage 0 or 1 everywhere: perfectly even
            disp = 1.0 if var_obs < 1e-12 else np.nan
        rows[smp] = {'zero_window_frac': (c == 0).mean() if len(c) else np.nan,
                     'window_cov_dispersion': disp,
                     'window_depth_cv': d.std() / d.mean() if d.mean() > 0 else np.nan}
    out = pd.DataFrame.from_dict(rows, orient='index').reset_index(names=['sample'])
    return out


### GC bias: fragment-scale GC per kmer, GC-binned hits, and applying a fitted GC curve
# The GC curve itself is fitted per sample across all strains by fit_gc_curve.py:
#   hits(strain, gc_bin) ~ Poisson(n_kmers * exp(a_strain + f_sample(gc)))
# This script only exports the binned table (enough to recompute any correction later)
# and applies a curve if one is passed with --gc_curve.
GC_BINS = 101                                    # 1% bins, 0..100

def kmer_fragment_gc(records, df_loc, window=400):
    """GC of a `window`-bp stretch of the reference centred on each kmer (fragment-scale GC).
    df_loc: '#kmer', 'contig_id', 'kmer_position'. Returns a Series '#kmer' -> GC fraction (N bases ignored)."""
    df_loc = df_loc.reset_index(drop=True)
    k = int(df_loc['#kmer'].str.len().iloc[0]) if len(df_loc) else 0
    out = np.full(len(df_loc), np.nan)
    acgt, gc_b = np.frombuffer(b'ACGT', np.uint8), np.frombuffer(b'GC', np.uint8)
    for cid, idx in df_loc.groupby('contig_id').indices.items():
        a = np.frombuffer(str(records[cid]).upper().encode(), dtype=np.uint8)
        cg = np.concatenate([[0], np.cumsum(np.isin(a, gc_b))])
        cn = np.concatenate([[0], np.cumsum(np.isin(a, acgt))])
        centre = df_loc['kmer_position'].to_numpy()[idx] + k // 2
        st = np.clip(centre - window // 2, 0, len(a))
        en = np.clip(centre + window // 2, 0, len(a))
        n = cn[en] - cn[st]
        out[idx] = np.where(n > 0, (cg[en] - cg[st]) / np.maximum(n, 1), np.nan)
    return pd.Series(out, index=df_loc['#kmer'].to_numpy())

def kmer_own_gc(kmers):
    """fallback without a reference: GC of the kmer itself (coarse, k+1 levels)"""
    kmers = pd.Series(list(kmers))
    return pd.Series(kmers.str.upper().str.count('[GC]').to_numpy() / kmers.str.len().to_numpy(), index=kmers.to_numpy())

def gc_bin_table(df_hits, kmer_gc, strain, gc_window=None, genome_list=None):
    """
    per sample and 1% GC bin: n_kmers (kmers in the bin) and hits (summed hit counts).
    Everything a GC correction needs: corrected depth = sum(hits) / sum(n_kmers * 2**log2_factor(gc_bin)).
    gc_window / genome_list are written as columns (several windows can be stacked in one file).
    """
    samples = [c for c in df_hits.columns if c != '#kmer']
    gc = df_hits['#kmer'].map(kmer_gc).to_numpy(float)
    ok = np.isfinite(gc)
    b = np.clip(np.floor(gc[ok] * 100), 0, GC_BINS - 1).astype(int)
    n = np.bincount(b, minlength=GC_BINS)
    keep = np.nonzero(n)[0]
    rows = []
    for smp in samples:
        h = np.bincount(b, weights=df_hits[smp].to_numpy(float)[ok], minlength=GC_BINS)
        rows.append(pd.DataFrame({'genome_list': genome_list or '', 'strain': strain, 'sample': smp,
                                  'gc_window': gc_window if gc_window is not None else 0, 'gc_bin': keep,
                                  'n_kmers': n[keep], 'hits': h[keep].round().astype(np.int64)}))
    return pd.concat(rows, ignore_index=True)

def read_gc_curve(path):
    """TSV with gc_bin, log2_factor (observed / true depth) and optionally sample ('*' or missing = all samples)"""
    c = pd.read_csv(path, sep='\t')
    if 'sample' not in c.columns:
        c['sample'] = '*'
    c['sample'] = c['sample'].astype(str)
    return c

def curve_vector(curve, sample):
    """log2 factor for all 101 bins: the sample's curve, else the '*' curve; interpolated inside, flat outside"""
    c = curve.loc[curve['sample'] == str(sample)]
    if c.empty:
        c = curve.loc[curve['sample'] == '*']
    if c.empty:
        return None
    f = c.groupby('gc_bin')['log2_factor'].mean().reindex(range(GC_BINS))
    return f.interpolate(limit_area='inside').ffill().bfill().to_numpy()

def gc_corrected_depth(bins, curve):
    """sample -> GC-corrected depth over all kmers, from the gc_bin table (one gc_window).
    A curve with a gc_window column is matched to the bins' window."""
    if 'gc_window' in curve.columns and 'gc_window' in bins.columns:
        curve = curve.loc[curve['gc_window'].isin(bins['gc_window'].unique())]
    out = {}
    for smp, d in bins.groupby('sample', sort=False):
        f = curve_vector(curve, smp)
        if f is None:
            out[smp] = np.nan
            continue
        expected = (d['n_kmers'].to_numpy(float) * 2.0 ** f[d['gc_bin'].to_numpy()]).sum()
        out[smp] = d['hits'].sum() / expected if expected > 0 else np.nan
    return pd.Series(out, name='depth_all_kmers_gc')



### per-kmer export (input for sliding-window / Poisson-HMM analyses)
SCRUB_COLS = ['reference_count', 'pangenome_count', 'metagenome_count', 'drug_count']

def export_kmer_table(df_loc_counts, df_hits, total_evaluated, outpath, basename, kmer_gc=None):
    """
    Three files, all keyed by kmer_idx = rank of the kmer along the genome (contigs by id, then position):
      {basename}.kmers.tsv.gz        one row per mapped (internal) kmer: kmer_idx, kmer, contig_id, contig_length,
                                     kmer_position, block_id, block_size, rare (1/0), rare_count, scrub counts,
                                     gc_kmer and gc_<w>bp (fragment GC at each exported window, if kmer_gc is given)
      {basename}.kmer_hits_long.tsv.gz  sparse hits: kmer_idx, sample, count  (count > 0 only; every kmer of
                                     kmers.tsv.gz that is missing for a sample has count 0)
      {basename}.kmer_samples.tsv    sample, total_evaluated, kmers_hit (also lists samples with no hits at all)
    kmer_gc: dict column name -> Series '#kmer' -> GC fraction
    """
    loc = df_loc_counts.reset_index() if '#kmer' not in df_loc_counts.columns else df_loc_counts
    loc = loc.sort_values(['contig_id', 'kmer_position']).reset_index(drop=True)
    loc['kmer_idx'] = np.arange(len(loc), dtype=np.int64)
    loc['rare'] = loc['rare_count'].notna().astype(int) if 'rare_count' in loc else 0
    gc_cols = []
    for name, s in (kmer_gc or {}).items():
        loc[name] = loc['#kmer'].map(s).round(4)
        gc_cols.append(name)
    cols = (['kmer_idx', '#kmer', 'contig_id', 'contig_length', 'kmer_position', 'block_id', 'block_size', 'rare', 'rare_count']
            + [c for c in SCRUB_COLS if c in loc.columns] + gc_cols)
    cols = [c for c in cols if c in loc.columns]
    kmers_path = os.path.join(outpath, f'{basename}.kmers.tsv.gz')
    loc[cols].rename(columns={'#kmer': 'kmer'}).to_csv(kmers_path, sep='\t', index=False)

    samples = [c for c in df_hits.columns if c != '#kmer']
    h = df_hits.merge(loc[['#kmer', 'kmer_idx']], on='#kmer', how='inner')
    idx = h['kmer_idx'].to_numpy()
    parts, n_hit = [], {}
    for smp in samples:                                     # per sample: never materialise kmers x samples long
        v = h[smp].to_numpy()
        nz = v > 0
        n_hit[smp] = int(nz.sum())
        if nz.any():
            parts.append(pd.DataFrame({'kmer_idx': idx[nz], 'sample': smp, 'count': v[nz].astype(np.int64)}))
    long = (pd.concat(parts, ignore_index=True) if parts
            else pd.DataFrame(columns=['kmer_idx', 'sample', 'count']))
    hits_path = os.path.join(outpath, f'{basename}.kmer_hits_long.tsv.gz')
    long.sort_values(['sample', 'kmer_idx']).to_csv(hits_path, sep='\t', index=False)

    smp_tab = pd.DataFrame({'sample': samples, 'kmers_hit': [n_hit[s] for s in samples]})
    smp_tab = smp_tab.merge(total_evaluated[['sample', 'total_evaluated']], on='sample', how='left')
    smp_tab['kmers_total'] = len(loc)
    smp_path = os.path.join(outpath, f'{basename}.kmer_samples.tsv')
    smp_tab.to_csv(smp_path, sep='\t', index=False)
    print(f'Saved per-kmer export ({len(loc)} kmers, {len(long)} non-zero hits, {len(samples)} samples) to\n {kmers_path}')
    return kmers_path, hits_path, smp_path


def load_kmer_export(prefix):
    """
    read an export_kmer_table output back: returns (kmers, samples, counts) with
    counts[sample] = dense int array of hit counts in kmer_idx (genome) order, zeros filled in.
    prefix = '<output_dir>/<basename>'
    """
    kmers = pd.read_csv(f'{prefix}.kmers.tsv.gz', sep='\t')
    samples = pd.read_csv(f'{prefix}.kmer_samples.tsv', sep='\t')
    long = pd.read_csv(f'{prefix}.kmer_hits_long.tsv.gz', sep='\t')
    n = len(kmers)
    counts = {}
    for smp in samples['sample']:
        v = np.zeros(n, dtype=np.int64)
        d = long[long['sample'] == smp]
        v[d['kmer_idx'].to_numpy()] = d['count'].to_numpy()
        counts[smp] = v
    return kmers, samples, counts


def load_genome(genome_path):
    opener = gzip.open if genome_path.endswith('.gz') else open
    records = {}
    with opener(genome_path, 'rt') as fh:
        for record in SeqIO.parse(fh, 'fasta'):
            records[record.id] = record.seq
    return records

def build_mapped_kmers_ahocorasick(records, kmers, terminal_dist):
    # Build Aho-Corasick automaton with forward and reverse complement kmers
    # Important: only pass single-count kmers; only the first hit per kmer is kept
    kmers = list(kmers)
    A = ahocorasick.Automaton()
    for kmer in kmers:
        A.add_word(kmer, (kmer, False))
        A.add_word(str(Seq(kmer).reverse_complement()), (kmer, True))
    A.make_automaton()

    found = set()
    rows = []
    for record_id, seq in records.items():
        for pos, (kmer, is_rc) in A.iter(str(seq)):
            if kmer not in found:
                rows.append((record_id, kmer, pos - len(kmer) + 1, is_rc))
                found.add(kmer)

    df = pd.DataFrame(rows, columns=['contig_id', '#kmer', 'kmer_position', 'reverse_complement'])

    if len(df) < len(kmers):
        print(f'WARNING: not all kmers found in genome ({len(df)} / {len(kmers)})')
    elif len(df) > len(kmers):
        print('WARNING: kmers found more than once')
    else:
        print(f'  {len(df)} kmers mapped (all unique)')

    dict_len = {cid: len(seq) for cid, seq in records.items()}
    df['contig_length'] = df['contig_id'].map(dict_len)
    df['terminal_kmer'] = (
        (df['kmer_position'] < terminal_dist) |
        ((df['contig_length'] - df['kmer_position']) < terminal_dist)
    )
    df['label'] = df['terminal_kmer'].map({True: 'terminal', False: 'internal'})

    n_terminal = int(df['terminal_kmer'].sum())
    print(f'  Terminal kmers: {n_terminal} / {len(df)}')

    return df, dict_len

# get kmer blocks: a new block starts at a new contig, a position gap, or (if count_cols is given) a change in count
def add_block_ids(df, count_cols=['pangenome_count', 'metagenome_count', 'drug_count']):
    df = df.sort_values(['contig_id', 'kmer_position']).copy()

    new_contig = df['contig_id'].ne(df['contig_id'].shift())
    pos_break = df.groupby('contig_id')['kmer_position'].diff().ne(1)
    brk = new_contig | pos_break

    if count_cols:
        # Treat negative sentinel values (such as -1 for uncounted) as 0 when summing
        df['count'] = df[count_cols].clip(lower=0).sum(axis=1)
        brk = brk | df['count'].ne(df['count'].shift())

    df['block_id'] = brk.cumsum()
    df['block_size'] = df.groupby('block_id')['block_id'].transform('size')
    return df

#  get per-block coverage/depth; carries the (single) count value of each block
def call_blocks(df_blocks, df_hits, counts='count'):
    samples = [c for c in df_hits.columns if c != '#kmer']
    cols = ['#kmer', 'block_id'] + ([counts] if counts else [])
    df_blocks = df_blocks[cols].copy()
    block_total = df_blocks.groupby('block_id').size()

    block_count = None
    if counts:
        n_counts = df_blocks.groupby('block_id')[counts].nunique()
        assert (n_counts == 1).all(), 'blocks must have exactly one count value'
        block_count = df_blocks.groupby('block_id')[counts].first()

    # inner merge: kmers without a hits row are zeros, accounted for via block_total
    df = pd.merge(df_hits, df_blocks[['#kmer', 'block_id']], on='#kmer', how='inner')
    block_hit = ((df[samples] > 0).groupby(df['block_id']).sum()
                 .reindex(block_total.index, fill_value=0))
    block_sum = (df[samples].groupby(df['block_id']).sum()
                 .reindex(block_total.index, fill_value=0))
    del df

    block_coverage = block_hit.div(block_total, axis=0).round(4)
    block_depth = block_sum.div(block_total, axis=0).round(2)

    df_gpd = pd.concat({'block_hit': block_hit,
                        'block_coverage': block_coverage,
                        'block_depth': block_depth}, axis=1)
    df_gpd = df_gpd.stack(level=-1, future_stack=True).rename_axis(['block_id', 'sample']).reset_index()
    df_gpd['sample'] = df_gpd['sample'].astype('category')
    df_gpd['block_total'] = df_gpd['block_id'].map(block_total)

    out_cols = ['block_id', 'sample', 'block_hit', 'block_total', 'block_coverage', 'block_depth']
    if block_count is not None:
        df_gpd['block_count'] = df_gpd['block_id'].map(block_count)
        out_cols.insert(2, 'block_count')
    return df_gpd[out_cols]



### plots
def plot_map(df_loc, outdir, prefix, df_hits=None, samples=None, ymax_min=20, s=3,
             quality='both', hit_cmap='viridis', hit_log=True, hit_q=0.995):
    """
    df_loc : kmer locations with counts (output of add_block_ids + rare_count merge)
    df_hits: optional '#kmer' x samples hit table -> one extra map per sample with a hits track
    samples: optional subset of sample columns to plot (default: all)
    """
    df_loc = df_loc.copy()
    df_loc['count'] = (df_loc[['pangenome_count', 'metagenome_count', 'drug_count']]
                        .fillna(0)
                        .clip(lower=0)
                        .sum(axis=1)
                        .astype(int)
                    )
    
    df_loc['rare_count'] = df_loc['rare_count'].fillna('not_rare')

    # ---------- shared layout: one sector, contigs concatenated ----------
    contigs = (df_loc.drop_duplicates('contig_id')[['contig_id', 'contig_length']]
                     .sort_values('contig_length', ascending=False))
    contigs['offset'] = contigs['contig_length'].cumsum() - contigs['contig_length']
    genome_len = int(contigs['contig_length'].sum())

    df = df_loc.merge(contigs[['contig_id', 'offset']], on='contig_id')
    df['gpos'] = df['kmer_position'] + df['offset']
    df = df.sort_values('gpos').reset_index(drop=True)

    # positional blocks (no count break), as extents on the concatenated genome axis
    blk = add_block_ids(df[['contig_id', 'kmer_position', 'gpos']], count_cols=None)
    blocks = blk.groupby('block_id')['gpos'].agg(start='min', end='max').sort_index()
    blocks['end'] = blocks['end'] + 1                         # a block of n kmers spans n positions

    ymax = max(ymax_min, int(df['count'].max()))

    def base_circos(with_hits=False):
        r_ctg, r_cnt, r_blk, r_hit = (((90, 94), (68, 86), (62, 66), (36, 58)) if with_hits
                                      else ((78, 82), (55, 75), None, None))
        circos = Circos({'genome': genome_len}, start=0, end=360)
        sector = circos.sectors[0]
        track_ctg = sector.add_track(r_ctg)
        for i, (st, ln) in enumerate(zip(contigs['offset'], contigs['contig_length'])):
            track_ctg.rect(st, st + ln, fc='grey' if i % 2 else 'lightgrey', ec='none')
        track_cnt = sector.add_track(r_cnt, r_pad_ratio=0.1)
        track_cnt.axis()
        track_hit = None
        if with_hits:
            track_blk = sector.add_track(r_blk)
            for i, (st, en) in enumerate(zip(blocks['start'], blocks['end'])):
                track_blk.rect(st, en, fc='grey' if i % 2 else 'lightgrey', ec='none')
            track_hit = sector.add_track(r_hit, r_pad_ratio=0.1)
            track_hit.axis()
        return circos, track_cnt, track_hit

    def draw_groups(track, groups, colors):
        for key in groups:                       # later groups are drawn on top
            d = df[df['_group'] == key]
            if len(d):
                track.scatter(d['gpos'].to_numpy(), d['count'].to_numpy(),
                              vmin=0, vmax=ymax, s=s, color=colors[key])

    def save(circos, handles, title, name, cbar=None):
        fig = circos.plotfig()
        circos.ax.set_title(prefix if cbar is None else f'{prefix} | {name.split(".", 1)[-1]}',
                            fontsize=11, pad=12)
        circos.ax.legend(handles=handles, title=title,
                         loc='upper left' if cbar else 'center left',
                         bbox_to_anchor=(1.02, 0.95) if cbar else (1.02, 0.5),
                         frameon=False, fontsize=8)
        if cbar is not None:
            norm, cmap, label = cbar
            cax = circos.ax.inset_axes([1.05, 0.05, 0.025, 0.35])
            cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
            cb.set_label(label, fontsize=8)
            cb.ax.tick_params(labelsize=7)
        base = os.path.join(outdir, f"{prefix}.{name}")
        fmts = ['svg', 'png'] if quality == 'both' else [quality]
        for fmt in fmts:
            kw = dict(format='svg') if fmt == 'svg' else dict(dpi=300)
            fig.savefig(f'{base}.{fmt}', bbox_inches='tight', **kw)
            print(f"saved {base}.{fmt}")
        plt.close(fig)

    # ---------- 1) one distinct colour per count ----------
    palette = px.colors.qualitative.Dark24
    count_colors = {c: palette[c % len(palette)] for c in range(ymax + 1)}
    present = sorted(int(c) for c in df['count'].unique())

    df['_group'] = df['count'].astype(int)
    circos, track, _ = base_circos()
    draw_groups(track, present, count_colors)
    save(circos, [Patch(facecolor=count_colors[c], label=str(c)) for c in present],
         'k-mer count', 'by_count')

    # ---------- 2) rare vs not_rare ----------
    colors2 = {'rare': 'blue', 'not_rare': 'red'}
    df['_group'] = np.where(df['rare_count'] == 'not_rare', 'not_rare', 'rare')
    circos, track, _ = base_circos()
    draw_groups(track, ['rare', 'not_rare'], colors2)
    save(circos, [Patch(facecolor=colors2[k], label=k.replace('_', ' '))
                  for k in ['not_rare', 'rare']],
         'k-mer class', 'rare')

    # ---------- 3) rare vs not_rare vs not_rare terminal ----------
    colors3 = {'rare': 'blue', 'not_rare': 'red', 'not_rare_terminal': 'orange'}
    groups3 = ['rare', 'not_rare', 'not_rare_terminal']
    df['_group'] = np.select(
        [(df['rare_count'] == 'not_rare') & (df['terminal_kmer'] == True),
         df['rare_count'] == 'not_rare'],
        ['not_rare_terminal', 'not_rare'],
        default='rare',
    )
    handles3 = [Patch(facecolor=colors3[k], label=k.replace('_', ' ')) for k in groups3[::-1]]
    circos, track, _ = base_circos()
    draw_groups(track, groups3, colors3)
    save(circos, handles3, 'k-mer class', 'rare_terminal')

    # ---------- 4) per sample: count track (by_count) + block track + hits track (colour = hit count) ----------
    if df_hits is not None:
        hit_cols = [c for c in df_hits.columns if c != '#kmer']
        samples = hit_cols if samples is None else [c for c in samples if c in hit_cols]
        # kmers without a hits row are zero hits
        dh = (df[['#kmer', 'gpos']]
              .merge(df_hits[['#kmer'] + samples], on='#kmer', how='left')
              .fillna({c: 0 for c in samples}))
        pos_all = dh['gpos'].to_numpy()
        cmap = plt.get_cmap(hit_cmap)

        df['_group'] = df['count'].astype(int)               # by_count colouring for the count track
        handles_cnt = [Patch(facecolor=count_colors[c], label=str(c)) for c in present]

        for smp in samples:
            h = dh[smp].to_numpy(dtype=np.float64)
            nz = h > 0
            hmax = max(2.0, float(np.quantile(h[nz], hit_q))) if nz.any() else 2.0
            if hit_log:
                norm = LogNorm(vmin=1, vmax=hmax)
                yfun = lambda v: np.log10(1 + np.minimum(v, hmax))
            else:
                norm = Normalize(vmin=0, vmax=hmax)
                yfun = lambda v: np.minimum(v, hmax)
            y_max = float(yfun(np.array(hmax)))

            circos, track_cnt, track_hit = base_circos(with_hits=True)
            draw_groups(track_cnt, present, count_colors)

            if (~nz).any():                                  # zero-hit kmers: grey baseline
                track_hit.scatter(pos_all[~nz], np.zeros((~nz).sum()),
                                  vmin=0, vmax=y_max, s=s, color='lightgrey')
            if nz.any():
                order = np.argsort(h[nz], kind='stable')     # high hits drawn on top
                hv = h[nz][order]
                track_hit.scatter(pos_all[nz][order], yfun(hv),
                                  vmin=0, vmax=y_max, s=s,
                                  c=np.minimum(hv, hmax), cmap=cmap, norm=norm)

            safe = re.sub(r'[^\w.-]', '_', str(smp))
            save(circos, handles_cnt + [Patch(facecolor='lightgrey', label='0 hits')],
                 'k-mer count', f'hits.{safe}',
                 cbar=(norm, cmap, 'hit count' + (' (log)' if hit_log else '')))

    return df.drop(columns='_group')

# colours of the zero-inflation histogram
C_BODY, C_TRUNC, C_EXP0, C_EXC0, C_FIT = '#2a78d6', '#b4b2a9', '#86b6ef', '#e34948', '#0b0b0b'

def zi_traces(x, r, showlegend=True):
    """
    one zero-inflation histogram
    blue  : Poisson body 1..thr (used for λ), grey: high-depth kmers above thr (present, not used for λ)
    zeros : expected from the fitted Poisson (light blue) / excess = zero inflation (red)
    line  : fitted Poisson over the present body kmers
    """
    x = np.asarray(x, dtype=np.int64)
    lam, thr = r['lambda'], int(r['thr'])
    kmax = int(max(thr + 3 * np.sqrt(max(lam, 1)) + 2, thr + 3))
    n_over = int((x > kmax).sum())
    f = np.bincount(np.minimum(x, kmax), minlength=kmax + 1)  # counts above kmax lumped in the last bar
    k = np.arange(kmax + 1)
    body = (k >= 1) & (k <= thr)
    obs_0 = f[0]
    exp_0 = min(r['exp_0_cnts'], obs_0)
    n_body = f[body].sum()
    body_present = n_body / (poisson.cdf(thr, lam) - np.exp(-lam))          # body kmers incl. their zeros
    leg = dict(showlegend=showlegend)
    return [go.Bar(x=k, y=np.where(body, f, 0), marker_color=C_BODY, name='Poisson body 1..thr (used for λ)',
                   legendgroup='body', **leg),
            go.Bar(x=k, y=np.where(k > thr, f, 0), marker_color=C_TRUNC, name='high-depth > thr (present, trimmed)',
                   legendgroup='trunc',
                   customdata=[f'+{n_over} kmers > {kmax}' if (i == kmax and n_over) else '' for i in k],
                   hovertemplate='%{x}: %{y} %{customdata}<extra>trimmed</extra>', **leg),
            go.Bar(x=[0], y=[exp_0], marker_color=C_EXP0, name='0: expected (Poisson)', legendgroup='exp0', **leg),
            go.Bar(x=[0], y=[obs_0 - exp_0], marker_color=C_EXC0, name='0: excess (zero inflation)',
                   legendgroup='exc0', **leg),
            go.Scatter(x=k, y=body_present * poisson.pmf(k, lam), mode='lines+markers',
                       line=dict(color=C_FIT, width=2), marker=dict(size=4), name='fitted Poisson', legendgroup='fit', **leg)]

def zi_label(r):
    if not np.isfinite(r['lambda']):
        return 'λ not identifiable (too few kmers or all positives are 1s)'
    return (f"<b>depth λ = {r['lambda']:.2f}</b>  (body 1..{int(r['thr'])}, {r['frac_trimmed']:.1%} of positives trimmed)<br>"
            f"zi_frac = {r['zi_frac']:.3f}   zi_index = {r['zi_index']:.2f}")

def plot_zi_distribution(subsets, outdir, prefix, samples=None, quality='both', zi_params=None):
    """
    One figure per sample: zero-inflation histogram with the robust Poisson fit for each kmer subset.
    subsets: dict name -> '#kmer' x samples hit table, e.g. {'all': df_hits, 'rare': ..., 'share': ...}
    """
    subsets = {k: (v.set_index('#kmer') if '#kmer' in v.columns else v) for k, v in subsets.items() if len(v)}
    cols = list(next(iter(subsets.values())).columns)
    samples = cols if samples is None else [s for s in samples if s in cols]

    paths = []
    for smp in samples:
        fits = {name: robust_0_inflation_safe(df[smp].to_numpy(), label=f'{prefix} {name} {smp}', **(zi_params or ZI_PARAMS))
                for name, df in subsets.items()}
        fig = make_subplots(rows=1, cols=len(fits), horizontal_spacing=0.06,
                            subplot_titles=[f'{name} ({len(subsets[name])} kmers)<br><sup>{zi_label(r)}</sup>'
                                            for name, r in fits.items()])
        first = True
        for i, (name, r) in enumerate(fits.items()):
            if not np.isfinite(r['lambda']):
                continue
            for t in zi_traces(subsets[name][smp].to_numpy(), r, showlegend=first):
                fig.add_trace(t, row=1, col=i + 1)
            first = False
        n = len(fits)
        fig.update_layout(barmode='stack', bargap=0.1, template='simple_white', width=max(520 * n, 760),
                          height=520 if n > 1 else 620, title=f'{prefix} | {smp}', margin=dict(t=150, b=40),
                          legend=dict(orientation='h', yanchor='top', y=-0.2 if n > 1 else -0.16, x=0))
        fig.update_xaxes(title_text='kmer hit count')
        fig.update_yaxes(title_text='kmers', col=1)
        fig.update_annotations(font_size=11)
        safe = re.sub(r'[^\w.-]', '_', str(smp))
        base = os.path.join(outdir, f'{prefix}.zi_distribution.{safe}')
        for fmt in (['svg', 'png'] if quality == 'both' else [quality]):
            path = f'{base}.{fmt}'
            fig.write_image(path, scale=2 if fmt == 'png' else None)
            print(f'saved {path}')
            paths.append(path)
    return paths





def main():
    # to do, basename + strain name addition
    parser = argparse.ArgumentParser(description='Calcualting coverage and depth with kmer locations')
    parser.add_argument('--counts', help='a global_counts.tsv.zst file', required=True)
    parser.add_argument('--hits', help='a target_strain .kmer_hits.tsv.gz', required = True)
    parser.add_argument('--output_dir', help='directory where output is saved')
    parser.add_argument('--strain', help = 'add a name for the target strain you are tracking')
    parser.add_argument('--reference', '-r', help = 'Path to reference file of a strain. Can be used to map kmers to locations')
    parser.add_argument('--terminal_dist', type = int, default = 0, help = 'distance from end of contig. Kmers within that range will be dropped')
    parser.add_argument('--rare_min_kmers', type = int, default = 1000, help = 'Rare k-mers = those at the lowest scrub count that occurs '
                        'among the strain k-mers (m, usually 0). If fewer than this many are at m, count m + 1 is included too (one step). '
                        'The level used is written as rare_count / rare_count_threshold (0-1 = strain level, higher = lineage level)')
    parser.add_argument('--rare_min_table', default = None, help = 'Optional TSV with columns pattern, rare_min_kmers: the first regular '
                        'expression matching the strain name sets its rare_min_kmers (genus/species-specific settings)')
    parser.add_argument('--figures', choices=['png','svg', 'both','none'], default='none', help = 'Change to svg, png or both if you want figures to be saved.')
    parser.add_argument('--export_hist', action='store_true', help = 'export kmer hit count histograms per sample and kmer subset (input for parameter optimisation)')
    parser.add_argument('--export_kmers', action='store_true', help = 'export per-kmer positions, blocks, rare flag, scrub counts and sparse '
                        'per-sample hit counts (input for sliding-window / Poisson-HMM analyses; needs --reference)')
    parser.add_argument('--zi_q', type = float, default = ZI_PARAMS['q'], help = 'Poisson quantile for the upper trim: kmers above it are high-depth, present but not used for the depth fit')
    parser.add_argument('--zi_min_pos', type = int, default = ZI_PARAMS['min_pos'], help = 'min positive kmers to fit')
    parser.add_argument('--kmer_sampling_rate', type = float, default = None, help = 'fraction of the genome kmers kept in the strain kmer set. '
                        'Default: taken from --reference (total_strain_kmers / genome length); without a reference 0.01')
    parser.add_argument('--gc_window', type = int, default = 400, help = 'bp of reference around each kmer used for its GC (about the library insert size); '
                        'the window used for strain_gc_frag and --gc_curve')
    parser.add_argument('--gc_export_windows', default = '150,400,1000', help = 'comma-separated windows (bp) exported in {strain}.gc_bins.tsv.gz '
                        '(and as gc_<w>bp columns of the --export_kmers table), so window size can be compared without rerunning')
    parser.add_argument('--genome_list', default = '', help = 'name of the genome list the strain belongs to; written to coverage_depth.tsv '
                        'and the GC bins (needed for the within-genome-list relative abundance)')
    parser.add_argument('--gc_curve', help = 'optional GC curve (TSV: [sample,] gc_bin, log2_factor) from fit_gc_curve.py; '
                        'adds depth_all_kmers_gc and rel_abund_sample_all_gc')

    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    hits_path = args.hits
    counts_path = args.counts
    outpath = args.output_dir
    basename = args.strain if args.strain else 'contig_map'
    zi_params = dict(q=args.zi_q, min_pos=args.zi_min_pos)
    with open(os.path.join(outpath, 'zi_params.json'), 'w') as fh:
        json.dump(zi_params, fh, indent=2)


    df_hits = pd.read_csv(hits_path, sep = '\t')
    df_counts = pd.read_csv(counts_path, sep = '\t')
    #subset counts for filtered kmers
    df_counts = df_counts.loc[df_counts['#kmer'].isin(df_hits['#kmer'])].copy()
    
    if not 'drug_count' in df_counts.columns:
        df_counts['drug_count'] = np.int64(-1)

    # get total evaluated kmers for relative abundance evaluation
    total_evaluated = df_hits.loc[df_hits['#kmer']=='total_evaluated'].drop(columns='#kmer').T.reset_index()#.to_dict()
    total_evaluated.columns = ['sample', 'total_evaluated']
    total_evaluated['total_strain_kmers'] = len(df_counts)
    print(total_evaluated)
    df_hits = df_hits.loc[df_hits['#kmer'] !='total_evaluated'].copy()



    # get hit locations and strip terminal kmers
    if args.reference:
        records = load_genome(args.reference)
        df_locs, _ = build_mapped_kmers_ahocorasick(records= records,
                                                    terminal_dist= args.terminal_dist,
                                                    kmers = df_hits['#kmer'].to_list())

        print(f"Removing {len(df_locs.loc[df_locs['label']=='terminal'])} terminal kmers")

        df_internal = df_locs.loc[df_locs['label']=='internal']
        df_hits = df_hits.loc[df_hits['#kmer'].isin(df_internal['#kmer'])].copy()
        df_loc_counts = pd.merge(df_internal, df_counts, on='#kmer', how='inner')

        # add block ids don't drop anything, blocks are only split by position
        df_loc_counts = add_block_ids(df_loc_counts, count_cols= None)


    # GC per kmer: fragment GC from the reference at every exported window (+ the kmer's own GC);
    # without a reference only the kmer's own GC
    gc_windows = sorted({int(w) for w in str(args.gc_export_windows).split(',') if w.strip()} | {args.gc_window})
    kmer_gc_own = kmer_own_gc(df_hits['#kmer'])
    if args.reference:
        _loc = df_internal[['#kmer', 'contig_id', 'kmer_position']]
        kmer_gc_w = {w: kmer_fragment_gc(records, _loc, window=w) for w in gc_windows}
        gc_source = 'reference'
    else:
        kmer_gc_w = {0: kmer_gc_own}             # window 0 = the kmer itself
        gc_source = 'kmer'
    main_window = args.gc_window if args.reference else 0

    # get sample coverage for all kemrs and unique/rare kmers
    rare_min_kmers, rare_min_source = rare_min_for_strain(basename, args.rare_min_kmers, args.rare_min_table)
    df_cov_depth, df_cnt_uni, df_hits_unique, df_hits_shared = get_sample_coverage(df_hits=df_hits, df_counts= df_counts,
                                                                                   rare_min_kmers = rare_min_kmers)
    df_cov_depth['rare_min_source'] = rare_min_source
    print(f"rare k-mers: {df_cov_depth['rare_kmers_total'].iloc[0]} ({df_cov_depth['rare_frac_actual'].iloc[0]:.1%} of "
          f"{df_cov_depth['all_kmers_total'].iloc[0]}), scrub count {df_cov_depth['rare_count'].iloc[0]} "
          f"(minimum {rare_min_kmers} k-mers, {rare_min_source})")
    df_cov_depth = df_cov_depth.reset_index(names='sample')

    if args.reference:
        df_loc_counts = pd.merge(df_loc_counts, df_cnt_uni[['#kmer', 'rare_count']], on='#kmer', how='left')
        df_loc_counts.set_index('#kmer').to_csv(os.path.join(outpath, "kmer_locations.tsv"), sep='\t')
        df_blocks = call_blocks(df_hits= df_hits, df_blocks=df_loc_counts, counts = None)
        df_blocks.to_csv(os.path.join(outpath, "blocks.tsv"), sep='\t')
        if args.export_kmers:
            gc_export = {'gc_kmer': kmer_gc_own, **{f'gc_{w}bp': s for w, s in kmer_gc_w.items()}}
            export_kmer_table(df_loc_counts, df_hits, total_evaluated, outpath, basename, kmer_gc=gc_export)
    elif args.export_kmers:
        print('WARNING: --export_kmers needs --reference (kmer positions); nothing exported')

    # robust zero inflation: zero- and right-truncated poisson, high depth kmers trimmed
    # a subset is only fitted if it has kmers and is not identical to all kmers (e.g. every kmer rare -> no share subset)
    zi_subsets = {'all': df_hits, 'rare': df_hits_unique.reset_index(), 'share': df_hits_shared.reset_index()}
    zi_subsets = {k: v for k, v in zi_subsets.items() if len(v) and (k == 'all' or len(v) < len(df_hits))}
    for sub, df_sub in zi_subsets.items():
        df_zi = zero_inflate_robust(df_sub, label=f'{basename} {sub}', **zi_params).set_index('sample').add_prefix(f'{sub}_').reset_index()
        df_cov_depth = df_cov_depth.merge(df_zi, on='sample', how='left')

    # blocks and spatial evenness along the genome (needs --reference for kmer positions)
    if args.reference:
        df_blocks_gpd = df_blocks.groupby('sample', observed=True).agg(**{'block_count': ('block_id', 'count'),
                                                                          '0_cov_blocks': ('block_coverage', lambda x: sum(x==0))}).reset_index()
        df_cov_depth = df_cov_depth.merge(df_blocks_gpd, on='sample', how='left')
        df_cov_depth = df_cov_depth.merge(window_evenness(df_loc_counts, df_hits), on='sample', how='left')

    # strain GC content: a genus-level fingerprint (taxon proxy) -> for stratifying / checking, not as a model feature
    df_cov_depth['strain_gc'] = round(np.mean([(k.upper().count('G') + k.upper().count('C')) / len(k) for k in df_hits['#kmer']]), 4)

    # GC bins per window (input of fit_gc_curve.py, and enough to recompute any GC correction)
    df_gc_bins_all = pd.concat([gc_bin_table(df_hits, s, basename, gc_window=w, genome_list=args.genome_list)
                                for w, s in kmer_gc_w.items()], ignore_index=True)
    df_gc_bins_all.to_csv(os.path.join(outpath, f'{basename}.gc_bins.tsv.gz'), sep='\t', index=False)
    df_gc_bins = df_gc_bins_all.loc[df_gc_bins_all['gc_window'] == main_window]
    kmer_gc = kmer_gc_w[main_window]
    df_cov_depth['strain_gc_frag'] = round(float(np.nanmean(df_hits['#kmer'].map(kmer_gc))), 4)
    df_cov_depth['strain_gc_frag_sd'] = round(float(np.nanstd(df_hits['#kmer'].map(kmer_gc))), 4)
    df_cov_depth['gc_source'] = gc_source
    df_cov_depth['genome_list'] = args.genome_list

    # get relative abundance
    df_cov_depth = df_cov_depth.merge(total_evaluated, on='sample', how='left')

    # relative signature: rare kmers missing while shared kmers are present
    df_cov_depth['percentage_rare'] = df_cov_depth['rare_kmers_total'] / df_cov_depth['all_kmers_total']
    if 'rare' in zi_subsets and 'share' in zi_subsets:
        df_cov_depth['zi_frac_rare_minus_share'] = df_cov_depth['rare_zi_frac'] - df_cov_depth['share_zi_frac']
        # depth of strain-specific vs shared kmers among present kmers: a relative inflates shared depth (ratio < 1)
        df_cov_depth['depth_rare_over_share'] = df_cov_depth['rare_lambda'] / df_cov_depth['share_lambda']

    # relative abundance within the sample (% of the sample's sequenced DNA), from the mean depth over all kmers
    # (zeros and high-depth kmers kept). Unrounded depth: rounding to 2 decimals zeroes strains below 0.005x.
    # Within the genome list (% of genome copies) needs all strains of a sample -> fit_gc_curve.py
    hits_sum = df_hits.set_index('#kmer').sum(axis=0)
    df_cov_depth['all_hits_sum'] = df_cov_depth['sample'].map(hits_sum)
    df_cov_depth['depth_all_kmers_exact'] = df_cov_depth['all_hits_sum'] / df_cov_depth['all_kmers_total']
    # genome size in kmers: from the reference (ACGT bases) unless a sampling rate is given
    if args.kmer_sampling_rate:
        rate = args.kmer_sampling_rate
    elif args.reference:
        genome_len = sum(sum(str(s).upper().count(b) for b in 'ACGT') for s in records.values())
        rate = df_cov_depth['total_strain_kmers'].iloc[0] / genome_len
        print(f'kmer sampling rate from the reference: {rate:.4f} ({genome_len} bp)')
    else:
        rate = 0.01
        print('WARNING: no --reference and no --kmer_sampling_rate; assuming 0.01')
    df_cov_depth['kmer_sampling_rate'] = rate
    df_cov_depth['genome_kmers_est'] = df_cov_depth['total_strain_kmers'] / rate
    df_cov_depth['rel_abund_sample_all'] = (df_cov_depth['depth_all_kmers_exact'] * df_cov_depth['genome_kmers_est']
                                            / df_cov_depth['total_evaluated'] * 100)

    # GC-corrected version, if a curve is given; recomputable later from {basename}.gc_bins.tsv.gz
    df_cov_depth['gc_window'] = main_window
    if args.gc_curve and not os.path.exists(args.gc_curve):
        print(f'WARNING: --gc_curve {args.gc_curve} not found (run fit_gc_curve.py over all strains first); '
              'GC-corrected columns left empty')
        args.gc_curve = None
    df_cov_depth['gc_curve'] = os.path.basename(args.gc_curve) if args.gc_curve else ''
    if args.gc_curve:
        df_cov_depth['depth_all_kmers_gc'] = df_cov_depth['sample'].map(gc_corrected_depth(df_gc_bins, read_gc_curve(args.gc_curve)))
    else:
        df_cov_depth['depth_all_kmers_gc'] = np.nan
    df_cov_depth['rel_abund_sample_all_gc'] = (df_cov_depth['depth_all_kmers_gc'] * df_cov_depth['genome_kmers_est']
                                               / df_cov_depth['total_evaluated'] * 100)


    # Exports and figures
    df_cov_depth['strain'] = args.strain if args.strain else basename
    df_cov_depth.set_index(['strain', 'sample']).round(4).to_csv(os.path.join(outpath,"coverage_depth.tsv"), sep = '\t')
    print(f'Saved coverage dataframe to \n {outpath}')
    print(df_cov_depth.head(5))

    # histograms for parameter optimisation on real data (refit_from_histograms)
    if args.export_hist:
        hist_path = os.path.join(outpath, f'{basename}.zi_hist.tsv.gz')
        hit_histograms(zi_subsets, basename).to_csv(hist_path, sep='\t', index=False)
        print(f'Saved hit histograms to \n {hist_path}')

    if args.figures != 'none':
        plot_zi_distribution(zi_subsets, args.output_dir, basename, quality=args.figures, zi_params=zi_params)
        if args.reference:
            plot_map(df_loc_counts, args.output_dir, basename,
                     df_hits=df_hits, quality=args.figures)





if __name__ == '__main__':
    main()