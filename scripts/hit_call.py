import pandas as pd
import os
import argparse
import glob
import json
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, '..', 'data')
DEFAULT_BOXES = os.path.join(DATA_DIR, 'box_thresholds.csv')

# corner path of the box score (fitted on strain_challenge_3; the boxes in box_thresholds.csv were fitted with these)
DEFAULT_C0, DEFAULT_C1 = -1.2, 0.40

# sylph profile columns, carried over as sylph_<column> when --sylph_file is given (not used for calling)
SYLPH_COLS = ['Taxonomic_abundance', 'Sequence_abundance', 'Adjusted_ANI', 'Eff_cov', 'ANI_5-95_percentile',
              'Eff_lambda', 'Lambda_5-95_percentile', 'Median_cov', 'Mean_cov_geq1', 'Containment_ind',
              'Naive_ANI', 'kmers_reassigned', 'Contig_name']


def concat_files(paths, label):
    """read and concat tsv files that carry a 'strain' column"""
    li_dfs = []
    for df_path in paths:
        df = pd.read_csv(df_path, sep='\t')
        if 'strain' in df.columns:
            li_dfs.append(df)
        else:
            print(f"Add 'strain' to {df_path} before concatenating")
    if not li_dfs:
        raise ValueError(f"Found {label} files, but none have a 'strain' column")
    return pd.concat(li_dfs, ignore_index=True)


def strip_seq_ext(path):
    """GCF_000123.4_genomic.fna.gz -> GCF_000123.4_genomic (same rule as the Snakefile / C derive_basename)"""
    name = os.path.basename(str(path))
    for exts in ((".gz", ".zst", ".bz2", ".xz"), (".fa", ".fna", ".fasta", ".ffn", ".fas", ".fsa")):
        for e in exts:
            if name.lower().endswith(e):
                name = name[: -len(e)]
                break
    return name


def reads_to_target(path):
    """sylph Sample_file -> target name. The workflow sketches the seqtk output {target}_R1.fastq.gz (PE)
    or {target}.fastq.gz (SE); a .kmdb suffix is stripped too, as in the coverage table"""
    name = os.path.basename(str(path))
    for suf in ('.gz', '.fastq', '.fq', '.kmdb'):
        if name.endswith(suf):
            name = name[: -len(suf)]
    for suf in ('_R1', '_R2'):
        if name.endswith(suf):
            name = name[: -len(suf)]
    return name


def read_sylph(paths):
    """sylph profile tsv(s) -> one row per strain x sample with sylph_<col> columns."""
    dfs = []
    for p in paths:
        try:
            df = pd.read_csv(p, sep='\t')
        except pd.errors.EmptyDataError:   # sylph profile writes nothing when no genome passes its cutoffs
            df = pd.DataFrame()
        if df.empty:
            print(f'WARNING: {p} is empty (sylph found none of the genomes in any sample)')
            continue
        if 'strain' not in df.columns:
            df['strain'] = df['Genome_file'].map(strip_seq_ext)
        if 'sample' not in df.columns:
            df['sample'] = df['Sample_file'].map(reads_to_target)
        dfs.append(df)
    cols = ['strain', 'sample'] + SYLPH_COLS
    if not dfs:
        return pd.DataFrame(columns=cols).rename(columns={c: f'sylph_{c}' for c in SYLPH_COLS})
    df = pd.concat(dfs, ignore_index=True)
    df = df[['strain', 'sample'] + [c for c in SYLPH_COLS if c in df.columns]]
    dup = df.duplicated(['strain', 'sample'])
    if dup.any():
        print(f'WARNING: {dup.sum()} duplicate strain x sample rows in sylph output, keeping the first')
        df = df[~dup]
    return df.rename(columns={c: f'sylph_{c}' for c in SYLPH_COLS})


def add_sylph(df_cov, df_sylph):
    """left-join sylph onto the coverage table (genomes sylph did not report stay NaN)."""
    df_sylph = df_sylph.copy()
    for c in df_sylph.columns:
        if c.startswith('sylph_') and c not in ('sylph_Contig_name', 'sylph_Containment_ind',
                                                 'sylph_ANI_5-95_percentile', 'sylph_Lambda_5-95_percentile'):
            df_sylph[c] = pd.to_numeric(df_sylph[c], errors='coerce')   # Eff_lambda can be 'HIGH' -> NaN
    df_cov = df_cov.drop(columns=[c for c in df_cov.columns if c.startswith('sylph_')])
    key_sample = df_cov['sample'].map(reads_to_target)                  # tolerate '<target>.kmdb' sample names
    out = df_cov.assign(_sample=key_sample).merge(df_sylph.rename(columns={'sample': '_sample'}),
                                                  on=['strain', '_sample'], how='left', validate='many_to_one')
    out = out.drop(columns='_sample')
    if df_sylph.empty:
        print('WARNING: no sylph rows; all sylph columns NaN')
        return out
    cov_samples, sy_samples = set(key_sample), set(df_sylph['sample'])
    cov_strains, sy_strains = set(df_cov['strain']), set(df_sylph['strain'])
    print(f"sylph: {len(df_sylph)} rows | samples matched {len(cov_samples & sy_samples)}/{len(cov_samples)} | "
          f"strains matched {len(cov_strains & sy_strains)}/{len(cov_strains)}")
    if not cov_samples & sy_samples or not cov_strains & sy_strains:
        raise ValueError('no sylph strain/sample names match the coverage table; add matching '
                         "'strain' and 'sample' columns to the sylph tsv")
    return out


# ---------------------------------------------------------------- box hit calling on effective coverage

def zi_cap(zi, c0=DEFAULT_C0, c1=DEFAULT_C1):
    """highest coverage this amount of zero inflation is allowed to support:
    10^c0 * ((1 - zi) / zi)^(c1 * ln 10)"""
    z = np.clip(np.asarray(zi, float), 1e-4, 1 - 1e-4)
    return 10 ** c0 * ((1 - z) / z) ** (c1 * np.log(10))


def effective_coverage(cov, zi, c0=DEFAULT_C0, c1=DEFAULT_C1):
    """coverage of rare k-mers, capped by zero inflation: min(cov, zi_cap(zi)); zi NaN -> coverage only"""
    cov = np.nan_to_num(np.asarray(cov, float), nan=0.0)
    zi = np.asarray(zi, float)
    return np.where(np.isnan(zi), cov, np.minimum(cov, zi_cap(zi, c0, c1)))


def zi_limit(cov, c0=DEFAULT_C0, c1=DEFAULT_C1):
    """corner path: largest zi allowed at effective coverage = cov (the zi edge of a box)"""
    return 1 / (1 + np.exp((np.log10(cov) - c0) / c1))


def load_boxes(path, c0, c1):
    """box_thresholds.csv -> DataFrame (box, min_effective_coverage, max_all_zi_frac, precision, recall),
    sorted from the strictest box down. Accepts the effective-coverage layout (min_effective_coverage)
    and the earlier one (min_coverage_rare_kmers)."""
    df = pd.read_csv(path)
    cov_col = next((c for c in ('min_effective_coverage', 'min_coverage_rare_kmers') if c in df.columns), None)
    if cov_col is None or 'box' not in df.columns:
        raise KeyError(f"{path} needs a 'box' column and 'min_effective_coverage' (or 'min_coverage_rare_kmers')")
    boxes = pd.DataFrame({
        'box': df['box'].astype(str),
        'min_effective_coverage': df[cov_col].astype(float),
        'max_all_zi_frac': df['max_all_zi_frac'].astype(float) if 'max_all_zi_frac' in df else zi_limit(df[cov_col], c0, c1),
        'precision': df.get('precision_heldout', df.get('target_precision', np.nan)),
        'recall': df.get('recall_heldout', np.nan),
    }).sort_values('min_effective_coverage', ascending=False).reset_index(drop=True)

    # the boxes only sit on the corner path they were fitted with: warn if --c0/--c1 differ
    expected = zi_limit(boxes['min_effective_coverage'].to_numpy(), c0, c1)
    if 'max_all_zi_frac' in df and np.nanmax(np.abs(expected - boxes['max_all_zi_frac'].to_numpy())) > 0.01:
        print(f'WARNING: the zi limits in {path} do not lie on the corner path c0={c0}, c1={c1}; '
              'were the boxes fitted with other parameters?')
    return boxes


def pick_call_box(boxes, call_box):
    """--call_box as a box name ('P≥0.95'), a target precision ('0.95') or 'P>=0.95'"""
    names = list(boxes['box'])
    want = call_box.replace('>=', '≥').strip()
    if want in names:
        return want
    try:
        t = float(want.replace('P≥', '').replace('P', ''))
        for n in names:
            if abs(float(n.replace('P≥', '')) - t) < 1e-9:
                return n
    except ValueError:
        pass
    raise KeyError(f"--call_box '{call_box}' is not a box in the box file, choose from {names}")


def box_hit_call(df, boxes, call_box, c0, c1):
    """add effective_coverage, precision_call (strictest box reached, 'none' if below all),
    precision_heldout / recall_heldout (held-out values of that box) and hit_call
    (1 if the call box or a stricter one is reached)"""
    df = df.copy()
    eff = effective_coverage(df['coverage_rare_kmers'], df['all_zi_frac'], c0, c1)
    df['effective_coverage'] = eff

    box = np.full(len(df), 'none', dtype=object)
    prec = np.full(len(df), np.nan)
    rec = np.full(len(df), np.nan)
    for _, b in boxes.iloc[::-1].iterrows():           # loosest first, stricter boxes overwrite
        inside = eff >= b['min_effective_coverage']
        box[inside] = b['box']; prec[inside] = b['precision']; rec[inside] = b['recall']
    df['precision_call'] = box
    df['precision_heldout'] = prec
    df['recall_heldout'] = rec

    t_call = boxes.loc[boxes['box'] == call_box, 'min_effective_coverage'].iloc[0]
    df['hit_call'] = (eff >= t_call).astype(int)

    print(f'box hit call: c0={c0}, c1={c1}, call box {call_box} (effective coverage >= {t_call:.4g}) '
          f'-> {df["hit_call"].sum()} of {len(df)} strain x sample calls')
    counts = df['precision_call'].value_counts()
    for _, b in boxes.iterrows():
        print(f"  {b['box']:>7}: effective coverage >= {b['min_effective_coverage']:.4g} "
              f"(cov >= {b['min_effective_coverage']:.4g} and zi <= {b['max_all_zi_frac']:.3f}), "
              f"precision {b['precision']:.3f}, recall {b['recall']:.3f} -> {counts.get(b['box'], 0)} rows")
    return df


def add_called_abundance(df):
    """
    Relative abundances of called strains only (the values to report): strains with hit_call == 0 are set to 0.
    *_sample_*_called : share of the sample's DNA, uncalled strains 0 (no renormalisation needed)
    *_glist_*_called  : share of genome copies among the CALLED strains of the same sample x genome list
    The uncensored columns (all strains) stay for diagnostics. Also used by the Snakefile after fit_gc's columns
    are joined in.
    """
    called = df['hit_call'].fillna(0).astype(int) == 1
    for col in ('rel_abund_sample_all', 'rel_abund_sample_all_gc'):
        if col in df.columns:
            df[f'{col}_called'] = df[col].where(called, 0.0)
    if 'genome_list' in df.columns:
        for src, dst in (('depth_all_kmers_exact', 'rel_abund_glist_all_called'),
                         ('depth_all_kmers_gc', 'rel_abund_glist_all_gc_called')):
            if src in df.columns:
                dep = df[src].where(called, 0.0)
                tot = dep.groupby([df['sample'], df['genome_list']]).transform('sum')
                df[dst] = (dep / tot.where(tot > 0) * 100).fillna(0.0)
    return df


def main():
    parser = argparse.ArgumentParser(description='Hit calls from coverage and zero inflation (box rule on effective coverage)')
    parser.add_argument('--coverage_file', help='a coverage_depth.tsv file')
    parser.add_argument('--hist_file', help='a zi_hist.tsv.gz file (coverage_depth_locations.py --export_hist)')
    parser.add_argument('--sylph_file', nargs='+',
                        help='optional sylph profile tsv(s) of the same samples; joined as sylph_* columns, not used for calling')
    parser.add_argument('--coverage_dir', help="Directory in which coverage files are contained, will discover "
                        "'coverage_depth.tsv' and 'zi_hist.tsv.gz' files in subdirectories and concat them")
    parser.add_argument('--box_file', default=DEFAULT_BOXES,
                        help=f'box_thresholds.csv with the precision boxes (default: {DEFAULT_BOXES})')
    parser.add_argument('--call_box', default='P≥0.95',
                        help="box that defines a hit: its name ('P≥0.95') or its target precision ('0.95'). "
                        "Every row still gets the strictest box it reaches in the 'precision_call' column")
    parser.add_argument('--c0', type=float, default=DEFAULT_C0, help=f'corner path c0 (default {DEFAULT_C0})')
    parser.add_argument('--c1', type=float, default=DEFAULT_C1, help=f'corner path c1 (default {DEFAULT_C1})')
    parser.add_argument('--output_dir', help='directory where output is saved')
    parser.add_argument('--verbose', action='store_true', help='includes all metrics from coverage_depth in the hit call table')
    args = parser.parse_args()

    if not (args.coverage_file or args.coverage_dir):
        parser.error('give --coverage_file or --coverage_dir')
    if not args.output_dir:
        parser.error('give --output_dir')
    os.makedirs(args.output_dir, exist_ok=True)

    # load the boxes first so a missing file fails before the slow file discovery
    boxes = load_boxes(args.box_file, args.c0, args.c1)
    call_box = pick_call_box(boxes, args.call_box)

    df_cov = None
    df_hist = None
    sylph_paths = list(args.sylph_file or [])

    if args.coverage_file:
        df_cov = pd.read_csv(args.coverage_file, sep='\t')

    if args.hist_file:
        df_hist = pd.read_csv(args.hist_file, sep='\t')

    if args.coverage_dir:
        coverage_dir = args.coverage_dir
        print(f"searching {coverage_dir} (exists: {os.path.isdir(coverage_dir)})")

        glob_cov = glob.glob(os.path.join(coverage_dir, '**', '*coverage_depth.tsv'), recursive=True)
        print(glob_cov)
        if not glob_cov:
            raise FileNotFoundError(f"No *coverage_depth.tsv found under {coverage_dir}")
        df_cov = concat_files(glob_cov, 'coverage')

        # zero-inflation histograms, only present if coverage_depth_locations.py ran with --export_hist
        glob_hist = glob.glob(os.path.join(coverage_dir, '**', '*zi_hist.tsv.gz'), recursive=True)
        print(glob_hist)
        if glob_hist:
            df_hist = concat_files(glob_hist, 'histogram')

            # fitting settings per run: the exported metrics in coverage_depth.tsv are only comparable
            # if all runs used the same zero-inflation settings
            glob_params = glob.glob(os.path.join(coverage_dir, '**', 'zi_params.json'), recursive=True)
            params = {}
            for p in glob_params:
                with open(p) as fh:
                    params[p] = json.dumps(json.load(fh), sort_keys=True)
            if len(set(params.values())) > 1:
                print('WARNING: runs used different zero-inflation settings:')
                for p, v in params.items():
                    print(f'  {p}: {v}')

    if df_hist is not None:
        hist_path = os.path.join(args.output_dir, 'zi_hist.tsv.gz')
        df_hist.to_csv(hist_path, sep='\t', index=None)
        print(f"Saved {df_hist[['strain', 'sample']].drop_duplicates().shape[0]} strain x sample histograms to \n {hist_path}")

    missing = [c for c in ('strain', 'sample', 'coverage_rare_kmers', 'all_zi_frac') if c not in df_cov.columns]
    if missing:
        raise KeyError(f'coverage table lacks {missing}')

    if {'depth_rare_kmers', 'depth_nonrare_kmers'} <= set(df_cov.columns):
        df_cov['depth_ratio'] = df_cov['depth_rare_kmers'] / df_cov['depth_nonrare_kmers']

    if sylph_paths:
        df_cov = add_sylph(df_cov, read_sylph(sylph_paths))

    df_cov = box_hit_call(df_cov, boxes, call_box, args.c0, args.c1)

    # relative abundance within the genome list (% of genome copies): needs all strains of a sample, so it is
    # computed here; only where the coverage table says which genome list a strain belongs to
    if 'genome_list' in df_cov.columns:
        for src, dst in (('depth_all_kmers_exact', 'rel_abund_glist_all'), ('depth_all_kmers_gc', 'rel_abund_glist_all_gc')):
            if src in df_cov.columns:
                dep = df_cov[src]
                df_cov[dst] = dep / dep.groupby([df_cov['sample'], df_cov['genome_list']]).transform('sum') * 100
    elif 'depth_all_kmers_exact' in df_cov.columns:
        print("NOTE: no 'genome_list' column in the coverage table; rel_abund_glist_all not computed")
    df_cov = add_called_abundance(df_cov)

    out_cols = ['strain', 'sample', 'coverage_rare_kmers', 'all_zi_frac',
                'effective_coverage', 'precision_call', 'hit_call']
    # relative abundances (from coverage_depth.tsv, or computed above) also in the short table
    rel_cols = ['genome_list', 'depth_all_kmers_exact', 'depth_all_kmers_gc',
                'rel_abund_sample_all', 'rel_abund_sample_all_gc', 'rel_abund_glist_all', 'rel_abund_glist_all_gc',
                'rel_abund_sample_all_called', 'rel_abund_sample_all_gc_called',
                'rel_abund_glist_all_called', 'rel_abund_glist_all_gc_called']
    out_cols += [c for c in rel_cols if c in df_cov.columns and c not in out_cols]
    df_hits = df_cov.copy() if args.verbose else df_cov[out_cols].copy()
    df_hits = df_hits.rename(columns={'all_zi_frac': 'zi_all_kmers'})
    print(df_hits)
    out_path = os.path.join(args.output_dir, 'hit_calls.tsv')
    df_hits.sort_values('effective_coverage', ascending=False).to_csv(out_path, sep='\t', index=None)
    print(f'Saved hit calls to {out_path}')


if __name__ == "__main__":
    main()