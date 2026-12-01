"""Expected metagenome_count of kmer_scrub_count -M presence, computed directly.

usage: oracle.py <global_counts.tsv.zst> <k> <sample> [<sample> ...]
  <sample> is one list line: comma-separated FASTQ(.gz) files of one sample.

For every k-mer row of the global counts file, the expected count is the
number of samples with at least one read window equal to the k-mer or its
reverse complement (windows containing non-ACGT bases are skipped, as in the
C scanner). Prints "ok <n_rows> <histogram>" or the first mismatches and exits 1.
"""
import gzip, subprocess, sys
from collections import Counter

gc, k, samples = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]

rows = subprocess.run(["zstdcat", gc], capture_output=True, text=True, check=True).stdout.splitlines()
hdr = rows[0].split("\t")
mi = hdr.index("metagenome_count")
got = {}
for line in rows[1:]:
    f = line.split("\t")
    got[f[0]] = int(f[mi])

# every orientation of every reference k-mer -> its row key
look = {}
for key in got:
    look[key] = key
    look[rc(key)] = key

expected = Counter()
acgt = set("ACGT")
for s in samples:
    hit = set()
    for path in s.split(","):
        with gzip.open(path, "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 != 1:
                    continue
                seq = line.strip().upper()
                for j in range(len(seq) - k + 1):
                    w = seq[j:j + k]
                    key = look.get(w)
                    if key is not None and key not in hit and set(w) <= acgt:
                        hit.add(key)
    for key in hit:
        expected[key] += 1

bad = [(key, got[key], expected.get(key, 0)) for key in got if got[key] != expected.get(key, 0)]
if bad:
    print(f"MISMATCH {len(bad)} of {len(got)} rows, e.g. " +
          "; ".join(f"{a} got {b} want {c}" for a, b, c in bad[:5]))
    sys.exit(1)
print(f"ok {len(got)} rows, metagenome_count histogram {dict(sorted(Counter(got.values()).items()))}")
