"""
Fit a GC-bias curve per sample across all strains, and compute relative abundances with and without it.

Model (per sample), on the GC-binned tables written by strain_coverage_depth.py ({strain}.gc_bins.tsv.gz):
    hits(strain, gc_bin) ~ Poisson( n_kmers(strain, gc_bin) * exp(a_strain + f(gc)) )
a_strain is the strain's depth (abundance), f(gc) the sample's GC bias. Each strain contributes kmers over a range
of fragment GC, so f is learned from depth differences within genomes and between strains, without a truth table.
Fitted by alternating Poisson MLE (strain effects, then bin effects), f smoothed by a weighted polynomial in GC,
held flat outside the GC range that the fitted strains cover.

The curve's overall level cannot be learned from GC (it is the overall sensitivity), so it is set so that GC
correction keeps the summed hits of the fitted strains unchanged: corrected sample shares are not inflated or
deflated as a whole.

Only strains that look present are used to fit f (coverage and depth thresholds); the curve is then applied to
every strain in the sample.

Outputs
  gc_curves.tsv            sample, gc_bin, log2_factor (observed/true depth), fitted (bin inside the fitted range),
                           n_strains_fit, gc_min_fit, gc_max_fit   -> usable as --gc_curve for strain_coverage_depth.py
  relative_abundance.tsv   strain x sample: depth (raw, GC-corrected), log2 GC factor,
                           rel_abund_sample_all(_gc)  % of the sample's DNA
                           rel_abund_glist_all(_gc)   % of genome copies within the genome list
"""
import argparse
import glob
import os
import numpy as np
import pandas as pd

GC_BINS = 101


def fit_sample(bins, degree=3, min_bin_kmers=50, n_iter=300, tol=1e-5):
    """bins: strain, gc_bin, n_kmers, hits for one sample (fitted strains only). Returns (log f per bin [101], info)"""
    strains = bins['strain'].unique()
    S = {s: i for i, s in enumerate(strains)}
    si = bins['strain'].map(S).to_numpy()
    b = bins['gc_bin'].to_numpy()
    n = bins['n_kmers'].to_numpy(float)
    h = bins['hits'].to_numpy(float)

    n_bin = np.bincount(b, weights=n, minlength=GC_BINS)
    fit_bins = np.nonzero(n_bin >= min_bin_kmers)[0]
    if len(fit_bins) < degree + 2 or h.sum() == 0:
        return None, dict(n_strains_fit=len(strains), gc_min_fit=np.nan, gc_max_fit=np.nan, converged=False)
    lo, hi = fit_bins.min(), fit_bins.max()
    x_all = np.arange(GC_BINS)
    deg = min(degree, len(fit_bins) - 2)

    f = np.zeros(GC_BINS)
    a = np.zeros(len(strains))
    converged = False
    for _ in range(n_iter):
        # strain effects given f
        exp_s = np.bincount(si, weights=n * np.exp(f[b]), minlength=len(strains))
        hit_s = np.bincount(si, weights=h, minlength=len(strains))
        a = np.log(np.maximum(hit_s, 1e-9) / exp_s)
        # raw bin effects given a, then smooth
        exp_b = np.bincount(b, weights=n * np.exp(a[si]), minlength=GC_BINS)
        hit_b = np.bincount(b, weights=h, minlength=GC_BINS)
        ok = np.isin(x_all, fit_bins) & (exp_b > 0) & (hit_b > 0)
        if ok.sum() < deg + 2:
            break
        f_raw = np.log(hit_b[ok] / exp_b[ok])
        coef = np.polyfit(x_all[ok] / 100, f_raw, deg, w=np.sqrt(exp_b[ok]))       # var(log rate) ~ 1/expected hits
        f_new = np.polyval(coef, np.clip(x_all, lo, hi) / 100)                       # flat outside the fitted range
        f_new -= f_new[fit_bins].mean()                     # level is not identified (shared with a); pinned at the end
        if np.max(np.abs(f_new - f)) < tol:
            f = f_new
            converged = True
            break
        f = f_new

    # level: keep the summed hits of the fitted strains unchanged after correction
    exp_s = np.bincount(si, weights=n * np.exp(f[b]), minlength=len(strains))
    n_s = np.bincount(si, weights=n, minlength=len(strains))
    hit_s = np.bincount(si, weights=h, minlength=len(strains))
    corr_total = (hit_s / exp_s * n_s).sum()
    f = f - np.log(hit_s.sum() / corr_total)
    return f, dict(n_strains_fit=len(strains), gc_min_fit=lo, gc_max_fit=hi, converged=converged)


def main():
    p = argparse.ArgumentParser(description='Per-sample GC-bias curve across strains, and GC-corrected relative abundance')
    p.add_argument('--gc_bins', nargs='+', required=True, help='{strain}.gc_bins.tsv.gz files (globs allowed)')
    p.add_argument('--coverage', nargs='+', required=True, help='coverage_depth.tsv files of the same strains (globs allowed)')
    p.add_argument('--gc_window', type=int, default=400, help='window (bp) of the GC bins to use (gc_window column of the bins)')
    p.add_argument('--glists', help='optional TSV: strain, genome_list, for tables without a genome_list column '
                                    '(default: the genome_list column of the coverage tables, else one list "all")')
    p.add_argument('--min_coverage', type=float, default=0.5, help='min coverage_all_kmers for a strain to be used in the fit')
    p.add_argument('--min_depth', type=float, default=1.0, help='min depth_all_kmers_exact for a strain to be used in the fit')
    p.add_argument('--degree', type=int, default=3, help='polynomial degree of f(gc)')
    p.add_argument('--min_bin_kmers', type=int, default=50, help='min kmers (summed over fitted strains) for a GC bin to be fitted')
    p.add_argument('--output_dir', required=True)
    args = p.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    expand = lambda pats: sorted({f for pat in pats for f in (glob.glob(pat) or [pat])})
    bins = pd.concat([pd.read_csv(f, sep='\t') for f in expand(args.gc_bins)], ignore_index=True)
    cov = pd.concat([pd.read_csv(f, sep='\t') for f in expand(args.coverage)], ignore_index=True)
    bins['sample'] = bins['sample'].astype(str)
    cov['sample'] = cov['sample'].astype(str)

    # one GC window
    if 'gc_window' in bins.columns:
        have = sorted(bins['gc_window'].unique())
        if args.gc_window not in have:
            raise ValueError(f'--gc_window {args.gc_window} not in the GC bins (windows: {have})')
        bins = bins.loc[bins['gc_window'] == args.gc_window].copy()

    # genome list per strain: from the tables, else --glists, else one list
    if args.glists:
        gl = pd.read_csv(args.glists, sep='\t')[['strain', 'genome_list']].drop_duplicates()
        for df in (bins, cov):
            if 'genome_list' in df.columns:
                df.drop(columns='genome_list', inplace=True)
        bins = bins.merge(gl, on='strain', how='left')
        cov = cov.merge(gl, on='strain', how='left')
    for df in (bins, cov):
        if 'genome_list' not in df.columns:
            df['genome_list'] = 'all'
        df['genome_list'] = df['genome_list'].fillna('').replace('', 'all').astype(str)

    present = cov.loc[(cov['coverage_all_kmers'] >= args.min_coverage) &
                      (cov['depth_all_kmers_exact'] >= args.min_depth), ['genome_list', 'strain', 'sample']]

    curves, results = [], []
    for smp, bs in bins.groupby('sample', sort=False):
        # fit: present strains, each strain once (a strain in several genome lists: its first list)
        pr = present.loc[present['sample'] == smp]
        fit_keys = set(map(tuple, pr.drop_duplicates('strain')[['genome_list', 'strain']].to_numpy()))
        key = list(zip(bs['genome_list'], bs['strain']))
        fit_bins = bs.loc[[k in fit_keys for k in key]]
        f, info = fit_sample(fit_bins, degree=args.degree, min_bin_kmers=args.min_bin_kmers)
        f_log2 = np.full(GC_BINS, np.nan) if f is None else f / np.log(2)
        x = np.arange(GC_BINS)
        curves.append(pd.DataFrame({'sample': smp, 'gc_window': args.gc_window, 'gc_bin': x, 'log2_factor': f_log2,
                                    'fitted': (x >= info['gc_min_fit']) & (x <= info['gc_max_fit']), **info}))
        # apply to every strain x genome list of the sample
        for (glist, strain), d in bs.groupby(['genome_list', 'strain'], sort=False):
            n = d['n_kmers'].to_numpy(float)
            hits = d['hits'].sum()
            depth = hits / n.sum()
            if f is None:
                depth_gc, fac = np.nan, np.nan
            else:
                expected = (n * np.exp(f[d['gc_bin'].to_numpy()])).sum()
                depth_gc = hits / expected
                fac = np.log2(expected / n.sum())                 # mean log2 factor of this strain
            results.append(dict(genome_list=glist, strain=strain, sample=smp, depth_all_kmers_exact=depth,
                                depth_all_kmers_gc=depth_gc, gc_log2_factor=fac,
                                used_in_gc_fit=(glist, strain) in fit_keys, gc_window=args.gc_window, **info))

    curves = pd.concat(curves, ignore_index=True)
    keep = [c for c in ['genome_list', 'strain', 'sample', 'genome_kmers_est', 'total_evaluated', 'strain_gc',
                        'strain_gc_frag'] if c in cov.columns]
    res = pd.DataFrame(results).merge(cov[keep].drop_duplicates(['genome_list', 'strain', 'sample']),
                                      on=['genome_list', 'strain', 'sample'], how='left')

    for sfx in ('', '_gc'):
        dep = res[f'depth_all_kmers_{"exact" if sfx == "" else "gc"}']
        res[f'rel_abund_sample_all{sfx}'] = dep * res['genome_kmers_est'] / res['total_evaluated'] * 100
        res[f'rel_abund_glist_all{sfx}'] = dep / dep.groupby([res['sample'], res['genome_list']]).transform('sum') * 100

    curves.to_csv(os.path.join(args.output_dir, 'gc_curves.tsv'), sep='\t', index=False)
    res.to_csv(os.path.join(args.output_dir, 'relative_abundance.tsv'), sep='\t', index=False)
    print(f'{res["sample"].nunique()} samples, {res["strain"].nunique()} strains, window {args.gc_window} bp -> {args.output_dir}')
    print(curves.drop_duplicates('sample')[['sample', 'n_strains_fit', 'gc_min_fit', 'gc_max_fit', 'converged']].to_string(index=False))


if __name__ == '__main__':
    main()
