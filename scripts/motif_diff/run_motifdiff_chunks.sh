#!/usr/bin/env bash
# Run MotifDiff over a large variant list in chunks, resumable.
# Usage: run_motifdiff_chunks.sh VARIANTS.tsv GENOME.fasta MOTIFS.meme [CHUNK_LINES] [OUTDIR]
# Environment: MOTIFDIFF=path to MotifDiff.py (default ~/MotifDiff/MotifDiff.py)
#              KEEP_EXTRA=1 keeps .alt/.ref/.refMaxPos/.altMaxPos (default); 0 deletes them after a chunk is verified
# Chunk i is done when chunks/<name>.done exists; a chunk is marked done only if its .diff has
# (variants in the chunk + 1 header line) lines. Re-running skips finished chunks.
set -euo pipefail
VARIANTS=${1:?variants file}; GENOME=${2:?genome fasta}; MOTIFS=${3:?motif meme file}
CHUNK=${4:-250000}; OUT=${5:-chunks}
MOTIFDIFF=${MOTIFDIFF:-$HOME/MotifDiff/MotifDiff.py}; KEEP_EXTRA=${KEEP_EXTRA:-1}
mkdir -p "$OUT"
if ! compgen -G "$OUT/v_*.tsv" > /dev/null; then
  split -l "$CHUNK" -d -a 3 --additional-suffix=.tsv "$VARIANTS" "$OUT/v_"
fi
n_chunks=$(ls "$OUT"/v_*.tsv | wc -l); i=0
for f in "$OUT"/v_*.tsv; do
  b=$(basename "$f" .tsv); i=$((i+1))
  if [ -f "$OUT/$b.done" ]; then echo "[skip] $b already done ($i/$n_chunks)"; continue; fi
  echo "[run ] $b ($i/$n_chunks) $(date '+%F %T')"
  python3 "$MOTIFDIFF" --genome "$GENOME" --motif "$MOTIFS" --vcf "$f" \
      --nuc mono --method probNorm --mode average --out "$OUT/$b" > "$OUT/$b.log" 2>&1 \
      || { echo "[FAIL] MotifDiff failed on $b, see $OUT/$b.log"; exit 1; }
  diff_file=$(ls "$OUT/$b"_*average.diff 2>/dev/null | head -1 || true)
  [ -n "$diff_file" ] || { echo "[FAIL] no .diff found for $b"; exit 1; }
  want=$(( $(wc -l < "$f") + 1 )); got=$(wc -l < "$diff_file")
  if [ "$got" -ne "$want" ]; then echo "[FAIL] $b: .diff has $got lines, expected $want"; exit 1; fi
  if [ "$KEEP_EXTRA" = "0" ]; then
    rm -f "$OUT/$b"_*average.alt "$OUT/$b"_*average.ref "$OUT/$b"_*.refMaxPos "$OUT/$b"_*.altMaxPos
  fi
  touch "$OUT/$b.done"; echo "[done] $b ($got lines)"
done
echo "[all done] $n_chunks chunks"
