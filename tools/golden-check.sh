#!/bin/sh
# Golden-output regression check.
#
# Runs TotalRepeats over deterministic generated genomes in every mode that
# writes files, and reduces the results to one checksum list. Use it to prove
# that a refactor changed no output:
#
#   tools/golden-check.sh save     # before the change: record the baseline
#   ...edit the code...
#   tools/golden-check.sh check    # after: compare against it
#
# The baseline lives in build/golden/BASELINE.txt and is not tracked by git.
# Checksums ignore the lines that legitimately differ between runs — elapsed
# time and absolute paths — so a matching list means the analysis itself is
# unchanged, not merely that the run completed.
set -e

mode="${1:-check}"
here=$(cd "$(dirname "$0")/.." && pwd)
work="$here/build/golden"
bin="$work/classes"
fix="$work/fixtures"
runs="$work/runs"
baseline="$work/BASELINE.txt"

# ── build ───────────────────────────────────────────────────────────────────
rm -rf "$bin" "$runs"
mkdir -p "$bin" "$fix" "$runs"
javac -d "$bin" "$here"/src/*.java

# ── fixtures: two genomes with planted repeat families, generated once ───────
# A fixed linear congruential generator keeps them identical on every machine.
if [ ! -f "$fix/g1.fasta" ]; then
  awk -v FIXDIR="$fix" 'BEGIN{
    split("a c g t", B, " ")
    for (g = 1; g <= 2; g++) {
      seed = (g == 1 ? 11 : 29)
      fams = 6; elen = 400; copies = 12; spacer = 250
      for (f = 1; f <= fams; f++) { s = ""
        for (i = 0; i < elen; i++) { seed = (seed*1103515245+12345)%2147483648; s = s B[int(seed/2147483648*4)+1] }
        FAM[f] = s }
      n = 0
      for (f = 1; f <= fams; f++) for (c = 1; c <= copies; c++) { n++; ORD[n] = f }
      for (i = n; i > 1; i--) { seed = (seed*1103515245+12345)%2147483648
        j = int(seed/2147483648*i)+1; t = ORD[i]; ORD[i] = ORD[j]; ORD[j] = t }
      out = ""
      for (i = 1; i <= n; i++) {
        for (k = 0; k < spacer; k++) { seed = (seed*1103515245+12345)%2147483648
          out = out B[int(seed/2147483648*4)+1] }
        s = FAM[ORD[i]]; e = ""
        for (k = 1; k <= length(s); k++) { seed = (seed*1103515245+12345)%2147483648
          if (seed/2147483648 < 0.05) { seed = (seed*1103515245+12345)%2147483648
            e = e B[int(seed/2147483648*4)+1] } else e = e substr(s, k, 1) }
        out = out e }
      # Tandem tracts, so the short-tandem-repeat cluster is populated too.
      # Without them cluster row 0 is empty and changes to it go unnoticed.
      ssr = ""
      for (k = 0; k < 120; k++) ssr = ssr "ca"
      for (k = 0; k < 80;  k++) ssr = ssr "aat"
      for (k = 0; k < 60;  k++) ssr = ssr "gtcc"
      out = out ssr
      file = FIXDIR "/g" g ".fasta"
      print ">g" g > file
      for (i = 1; i <= length(out); i += 70) print substr(out, i, 70) > file
      close(file)
    }
  }' </dev/null
fi

# ── every mode that writes files ────────────────────────────────────────────
run() { name=$1; shift; d="$runs/$name"; mkdir -p "$d/in"; cp "$fix"/*.fasta "$d/in/"
        ( cd "$d" && java -cp "$bin" TotalRepeats "$@" >stdout.txt 2>&1 ) || true; }

run single     in/g1.fasta -out=.
run contain    in/g1.fasta -contain -out=.
run seqshow    in/g1.fasta -seqshow -flanks=25 -out=.
run maskonly   in/g1.fasta -maskonly -out=.
run directory  in -out=.
run collate    in -collate -out=.
run joint      in -joint -out=.
run homology   in -homology -out=.
run image      in/g1.fasta -image=3000x800 -out=.
run imgx       in/g1.fasta -imgx=3 -out=.

# modes that consume a previous run's artefacts
prep() { d="$runs/$1"; mkdir -p "$d/in"; cp "$fix"/g1.fasta "$d/in/"
         ( cd "$d/in" && java -cp "$bin" TotalRepeats g1.fasta -out=. >/dev/null 2>&1 ) || true; }
# -combinemask consumes the masks of a previous run as its input
mkdir -p "$runs/combinemask/in"
cp "$fix"/*.fasta "$runs/combinemask/in/"
( cd "$runs/combinemask/in" && java -cp "$bin" TotalRepeats . -out=. >/dev/null 2>&1 ) || true
mkdir -p "$runs/combinemask/masks"
cp "$runs/combinemask/in"/*.msk "$runs/combinemask/masks/" 2>/dev/null || true
( cd "$runs/combinemask" && java -cp "$bin" TotalRepeats masks -combinemask -out=. >stdout.txt 2>&1 ) || true

prep readgff;   ( cd "$runs/readgff"   && java -cp "$bin" TotalRepeats in/g1.fasta_1.gff -readgff -out=. >stdout.txt 2>&1 ) || true
prep readmask;  ( cd "$runs/readmask"  && java -cp "$bin" TotalRepeats in/g1.fasta.msk -readmask  -out=. >stdout.txt 2>&1 ) || true
prep extunique; ( cd "$runs/extunique" && java -cp "$bin" TotalRepeats in/g1.fasta.msk -extunique -out=. >stdout.txt 2>&1 ) || true
mkdir -p "$runs/extract"
printf '>a\nacgtacgtacgtacgtacgt\n>b\nttttccccggggaaaatttt\n' > "$runs/extract/multi.fasta"
( cd "$runs/extract" && java -cp "$bin" TotalRepeats multi.fasta -extract -out=. >stdout.txt 2>&1 ) || true

# ── reduce to checksums ─────────────────────────────────────────────────────
current="$work/CURRENT.txt"
find "$runs" -type f \( -name '*.gff' -o -name '*.msk' -o -name '*.svg' -o -name '*.png' \
     -o -name '*.report' -o -name '*.fasta' -o -name '*.txt' -o -name '*.tsv' -o -name '*.nwk' \) | sort | while read -r f; do
  rel=${f#"$runs"/}
  case "$f" in
    *.png) sum=$(md5sum "$f" | cut -d' ' -f1) ;;
    *) sum=$(sed -E '/duration/d; /time taken/d; /Saving/d; s#[A-Za-z]:[\\/][^ ")]*##g' "$f" | md5sum | cut -d' ' -f1) ;;
  esac
  echo "$sum  $rel"
done > "$current"

n=$(grep -c . "$current" || true)

if [ "$mode" = "save" ]; then
  cp "$current" "$baseline"
  echo "baseline saved: $n artefacts -> $baseline"
  exit 0
fi

if [ ! -f "$baseline" ]; then
  echo "no baseline yet; run: $0 save" >&2
  exit 2
fi

if diff -q "$baseline" "$current" >/dev/null; then
  echo "OK  $n artefacts identical to the baseline"
else
  echo "CHANGED — output differs from the baseline:"
  diff "$baseline" "$current" || true
  exit 1
fi
