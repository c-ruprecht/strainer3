#!/bin/bash
# kmer_scrub_count -M presence and comma-separated (R1,R2) sample lines.
#   1) without -M (and with -M count) every output is byte-identical to the
#      binary built from git $REF (default f0e48ee, main before this change);
#   2) -M presence: metagenome_count = number of -B samples containing the
#      k-mer, checked against a Python oracle (oracle.py);
#   3) raw FASTQ with -M presence == the kmer_metagenome_db -m scrub -c 1
#      route (.kmdb and kmdb2fasta unitigs, default mode) == sample .kmdb
#      with -M presence;
#   4) R1,R2 on one line: one sample (one summary row, mate suffix dropped);
#      in count mode the same global counts as R1 and R2 on separate lines;
#   5) thread invariance, mixed .kmdb + FASTQ line, single "R1,R2" argument,
#      bad -M value.
# Needs: gcc, zlib, libzstd, zstdcat, python3; run `make` in src first
# (kmer_scrub_count, kmer_metagenome_db, kmdb2fasta).
set -u
REF=${REF:-f0e48ee}
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
src=$repo/src; TD=$repo/test; W=${WORK:-$here/work}; mkdir -p "$W"; fail=0
NREADS=${NREADS:-40000}
canon=$TD/speedup/canon_ksc.py
for b in kmer_scrub_count kmer_metagenome_db kmdb2fasta; do
	[ -x "$src/$b" ] || { echo "src/$b not built: run make in src"; exit 1; }
done
NEW=$src/kmer_scrub_count; MDB=$src/kmer_metagenome_db; K2F=$src/kmdb2fasta

echo "== build reference kmer_scrub_count from git $REF"
libs="$src/BIO_sequence.c $src/BIO_hash.c $src/genome_compare.c $src/up2bit.c $src/kmdb.c"
mkdir -p "$W/refsrc"
for f in kmer_scrub_count.c kmer_scrub_streaming.c kmer_scrub_streaming.h; do
	git -C "$repo" show "$REF:src/$f" > "$W/refsrc/$f" || { echo "git show $REF:src/$f failed"; exit 1; }
done
gcc -std=gnu17 -O2 -I"$W/refsrc" -I"$src" -DHAVE_ZSTD -o "$W/ksc_ref" \
	"$W/refsrc/kmer_scrub_count.c" "$W/refsrc/kmer_scrub_streaming.c" $libs \
	-lz -lzstd -lm -lpthread 2>/dev/null || { echo "reference build failed"; exit 1; }
OLD=$W/ksc_ref

ok()  { echo "  ok      $1"; }
bad() { echo "  FAILED  $1"; fail=1; }
gsort() { zstdcat "$1" | sort; }       # global counts, order-free
files() { ls $1.global_counts.tsv.zst $1.summary.tsv $1.presence.tsv.zst 2>/dev/null; }
same_bytes() { local a=$1 b=$2 f; [ "$(files $a | wc -l)" = "$(files $b | wc -l)" ] || return 1
	for f in $(files $a); do cmp -s "$f" "$b${f#$a}" || return 1; done; }

echo "== test data (first $NREADS reads of the test metagenomes)"
D=$W/data; mkdir -p $D
for s in ATCC-10-even_S21_L001 D6331-231101-C4; do
	for m in R1 R2; do
		in=$(ls $TD/target_metagenomes/${s}_${m}_001.fastq*gz)
		[ -s $D/${s}_${m}_001.fastq.gz ] || zcat "$in" | head -n $((NREADS * 4)) | gzip -1 > $D/${s}_${m}_001.fastq.gz
	done
done
A1=$D/ATCC-10-even_S21_L001_R1_001.fastq.gz; A2=$D/ATCC-10-even_S21_L001_R2_001.fastq.gz
C1=$D/D6331-231101-C4_R1_001.fastq.gz;       C2=$D/D6331-231101-C4_R2_001.fastq.gz
R=$TD/D6331_genomes/D6331_Escherichia_coli_B766.fasta.gz
ls $TD/scrub_pangenome/*.fna.gz | head -3 > $W/A.txt
printf "%s\n" $A1 $A2 $C1 $C2 $TD/scrub_metagenomes/ATCC-20-staggerd.kmdb > $W/B_legacy.txt
printf "%s,%s\n%s,%s\n" $A1 $A2 $C1 $C2 > $W/B_pairs.txt

echo "== 1) legacy: no -M / -M count identical to $REF"
for t in 1 4; do
	rm -f $W/o.* $W/n.*
	$OLD -r $R -A $W/A.txt -B $W/B_legacy.txt -P 0 -t 1 -o $W/o 2>/dev/null
	$NEW -r $R -A $W/A.txt -B $W/B_legacy.txt -P 0 -t $t -o $W/n 2>/dev/null
	if [ $t = 1 ]; then same_bytes $W/o $W/n && ok "no -M, -t 1: all files byte-identical" || bad "no -M, -t 1"
	else cmp -s $W/o.global_counts.tsv.zst $W/n.global_counts.tsv.zst &&
	     cmp -s <(python3 $canon $W/o) <(python3 $canon $W/n) &&
	     ok "no -M, -t 4: global counts bytes + summary/presence (ids mapped)" || bad "no -M, -t 4"; fi
done
rm -f $W/n.*; $NEW -r $R -A $W/A.txt -B $W/B_legacy.txt -P 0 -t 1 -M count -o $W/n 2>/dev/null
same_bytes $W/o $W/n && ok "-M count == $REF (bytes)" || bad "-M count"
rm -f $W/o.* $W/n.*
$OLD -r $R -B $W/B_legacy.txt -t 1 -o $W/o 2>/dev/null; $NEW -r $R -B $W/B_legacy.txt -t 1 -o $W/n 2>/dev/null
same_bytes $W/o $W/n && ok "no -A, no -P: byte-identical" || bad "no -A, no -P"

echo "== 2) -M presence vs oracle (R1,R2 lines)"
rm -f $W/p.*; $NEW -r $R -B $W/B_pairs.txt -M presence -P 0 -t 4 -o $W/p 2>$W/p.log
python3 $here/oracle.py $W/p.global_counts.tsv.zst 31 "$A1,$A2" "$C1,$C2" > $W/oracle.out &&
	ok "oracle: $(cat $W/oracle.out)" || bad "oracle: $(cat $W/oracle.out)"
grep -q "metagenome count mode (-M): presence" $W/p.log && ok "stderr reports the mode" || bad "mode not reported"
ids=$(awk -F'\t' 'NR>1{print $2":"$3}' $W/p.summary.tsv | sort | tr '\n' ' ')
[ "$ids" = "me:ATCC-10-even_S21_L001 me:D6331-231101-C4 " ] &&
	ok "one summary row per R1,R2 line, ids $ids" || bad "summary ids: $ids"

echo "== 3) FASTQ -M presence == kmdb / unitig route"
for s in ATCC-10-even_S21_L001 D6331-231101-C4; do
	r1=$D/${s}_R1_001.fastq.gz; r2=$D/${s}_R2_001.fastq.gz
	[ -s $D/scrub_$s.kmdb ]  || $MDB -m scrub -c 1 -t 4 -O $D -n scrub_$s -i $r1,$r2 >/dev/null 2>&1
	[ -s $D/sample_$s.kmdb ] || $MDB -m sample -t 4 -O $D -n sample_$s -i $r1,$r2 >/dev/null 2>&1
	[ -s $D/scrub_$s.kmdb.fasta.gz ] || $K2F -z -o $D/scrub_$s.kmdb.fasta.gz $D/scrub_$s.kmdb >/dev/null 2>&1
done
ls $D/scrub_*.kmdb          > $W/B_scrubdb.txt
ls $D/scrub_*.kmdb.fasta.gz > $W/B_unitig.txt
ls $D/sample_*.kmdb         > $W/B_sampledb.txt
P=$(gsort $W/p.global_counts.tsv.zst | md5sum)
for c in "B_scrubdb.txt:" "B_unitig.txt:" "B_sampledb.txt:-M presence"; do
	l=${c%%:*}; m=${c#*:}; rm -f $W/q.*
	$NEW -r $R -B $W/$l $m -t 4 -o $W/q 2>/dev/null
	[ "$(gsort $W/q.global_counts.tsv.zst | md5sum)" = "$P" ] &&
		ok "${l%.txt} ${m:-(default mode)} == FASTQ -M presence" || bad "${l%.txt} ${m:-default}"
done
rm -f $W/q.*; $NEW -r $R -B $W/B_sampledb.txt -t 4 -o $W/q 2>/dev/null
[ "$(gsort $W/q.global_counts.tsv.zst | md5sum)" != "$P" ] &&
	ok "sample .kmdb without -M still adds stored counts (differs, as before)" || bad "sample .kmdb default mode"

echo "== 4) R1,R2 in count mode == R1 and R2 on separate lines"
printf "%s\n" $A1 $A2 $C1 $C2 > $W/B_split.txt
rm -f $W/s.* $W/g.*
$NEW -r $R -B $W/B_split.txt -t 4 -o $W/s 2>/dev/null; $NEW -r $R -B $W/B_pairs.txt -t 4 -o $W/g 2>/dev/null
cmp -s $W/s.global_counts.tsv.zst $W/g.global_counts.tsv.zst &&
	ok "global counts byte-identical" || bad "pair line count mode"
[ "$(($(wc -l < $W/s.summary.tsv) - 1)):$(($(wc -l < $W/g.summary.tsv) - 1))" = "4:2" ] &&
	ok "summary rows 4 (split) vs 2 (pairs)" || bad "summary row counts"
rm -f $W/s.*; $OLD -r $R -B $W/B_split.txt -t 4 -o $W/s 2>/dev/null
cmp -s $W/s.global_counts.tsv.zst $W/g.global_counts.tsv.zst &&
	ok "pair lines (count mode) == $REF on split lines" || bad "pairs vs $REF split"

echo "== 5) threads, mixed line, single argument, bad -M"
rm -f $W/t1.* $W/t8.*
$NEW -r $R -B $W/B_pairs.txt -M presence -P 0 -t 1 -o $W/t1 2>/dev/null
$NEW -r $R -B $W/B_pairs.txt -M presence -P 0 -t 8 -o $W/t8 2>/dev/null
cmp -s $W/t1.global_counts.tsv.zst $W/t8.global_counts.tsv.zst &&
	cmp -s <(python3 $canon $W/t1) <(python3 $canon $W/t8) &&
	ok "-M presence -t 1 == -t 8 (global bytes, summary/presence mapped)" || bad "thread invariance"
# a .kmdb (sweep path) and FASTQs (private counts) in one sample
echo "$D/sample_ATCC-10-even_S21_L001.kmdb,$C1,$C2" > $W/B_mixed.txt
rm -f $W/m.*; $NEW -r $R -B $W/B_mixed.txt -M presence -t 4 -o $W/m 2>/dev/null
python3 - $W/m.global_counts.tsv.zst $W/p.global_counts.tsv.zst <<'EOF' && ok "mixed .kmdb+FASTQ line: count = 1 where either sample has the k-mer" || bad "mixed line"
import subprocess, sys
rd = lambda f: {l.split("\t")[0]: int(l.split("\t")[3]) for l in
                subprocess.run(["zstdcat", f], capture_output=True, text=True).stdout.splitlines()[1:]}
m, p = rd(sys.argv[1]), rd(sys.argv[2])
sys.exit(0 if m.keys() == p.keys() and all(m[k] == min(p[k], 1) for k in p) else 1)
EOF
rm -f $W/one.* $W/onel.*; echo "$C1,$C2" > $W/B_one.txt
$NEW -r $R -B "$C1,$C2" -M presence -t 4 -o $W/one 2>/dev/null
$NEW -r $R -B $W/B_one.txt -M presence -t 4 -o $W/onel 2>/dev/null
cmp -s $W/one.global_counts.tsv.zst $W/onel.global_counts.tsv.zst && [ "$(($(wc -l < $W/one.summary.tsv) - 1))" = 1 ] &&
	ok "-B \"R1,R2\" given directly == one-line list" || bad "direct R1,R2 argument"
$NEW -r $R -B $W/B_one.txt -M abundance -o $W/x >/dev/null 2>&1 && bad "bad -M value accepted" || ok "bad -M value rejected"

[ $fail -eq 0 ] && echo "ALL TESTS PASSED" || echo "TESTS FAILED"
exit $fail
