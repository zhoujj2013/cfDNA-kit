#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input.bam> <output.bam>" >&2
  echo "Optional environment variables:" >&2
  echo "  TARGET_PAIRS  Target number of paired fragments (default: 30000000)" >&2
  echo "  THREADS       Number of samtools threads (default: 8)" >&2
  echo "  SEED          Random seed, small non-negative integer recommended (default: 42; set SEED=\"\" for random)" >&2
  echo "  USE_IDXSTATS  Set to 1 to estimate total pairs via samtools idxstats when indexed (default: 0)" >&2
  echo "  SKIP_VERIFY   Set to 1 to skip counting the output BAM after indexing (default: 0)" >&2
  exit 1
fi

in_bam="$1"
out_bam="$2"

target_pairs="${TARGET_PAIRS-30000000}"
threads="${THREADS-8}"
seed="${SEED-42}"
use_idxstats="${USE_IDXSTATS-0}"
skip_verify="${SKIP_VERIFY-0}"

if [ ! -f "$in_bam" ]; then
  echo "Error: input file not found: $in_bam" >&2
  exit 1
fi

for cmd in samtools awk; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: required command not found: $cmd" >&2
    exit 1
  fi
done

if ! [[ "$target_pairs" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: TARGET_PAIRS must be a positive integer: $target_pairs" >&2
  exit 1
fi

if ! [[ "$threads" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: THREADS must be a positive integer: $threads" >&2
  exit 1
fi

if [ "$use_idxstats" != "0" ] && [ "$use_idxstats" != "1" ]; then
  echo "Error: USE_IDXSTATS must be 0 or 1: $use_idxstats" >&2
  exit 1
fi

if [ "$skip_verify" != "0" ] && [ "$skip_verify" != "1" ]; then
  echo "Error: SKIP_VERIFY must be 0 or 1: $skip_verify" >&2
  exit 1
fi

if [ -n "$seed" ]; then
  if ! [[ "$seed" =~ ^[0-9]+$ ]]; then
    echo "Error: SEED must be a non-negative integer or an empty string: $seed" >&2
    exit 1
  fi
  effective_seed="$seed"
else
  # Keep seed within a small integer range to avoid precision loss when some samtools versions parse -s
  effective_seed=$(( RANDOM + 1 ))
fi

mkdir -p "$(dirname "$out_bam")"

has_index=0
if [ -f "${in_bam}.bai" ] || [ -f "${in_bam%.bam}.bai" ] || [ -f "${in_bam}.csi" ] || [ -f "${in_bam%.bam}.csi" ]; then
  has_index=1
fi

if [ "$use_idxstats" = "1" ] && [ "$has_index" = "1" ]; then
  echo "[1/3] Estimating total paired fragments via samtools idxstats..."
  total_pairs="$(samtools idxstats "$in_bam" | LC_ALL=C awk '{ m += $3 } END { printf "%.0f\n", int(m / 2) }')"
  echo "      Estimated paired fragments (mapped/2): $total_pairs"
else
  if [ "$use_idxstats" = "1" ]; then
    echo "Note: no index (.bai/.csi) found for $in_bam; falling back to samtools view -c." >&2
  fi
  echo "[1/3] Counting valid paired R1 reads..."
  total_pairs="$(samtools view -@ "$threads" -c -f 65 -F 2316 "$in_bam")"
  echo "      Total valid paired fragments: $total_pairs"
fi

if [ "$total_pairs" -eq 0 ]; then
  echo "Error: no valid paired fragments found matching the filters." >&2
  exit 1
fi

frac="$(LC_ALL=C awk -v n="$total_pairs" -v t="$target_pairs" -v s="$effective_seed" '
  BEGIN {
    if (n <= t) { print "ALL"; exit }
    p = t / n
    if (p >= 0.999999) { print "ALL"; exit }
    printf "%d.%s\n", s, substr(sprintf("%.8f", p), 3)
  }
')"

echo "[2/3] Subsampling paired reads by QNAME and writing BAM..."
if [ "$frac" = "ALL" ]; then
  echo "      Total fragments at or below target; filtering only..."
  samtools view -@ "$threads" -b -f 1 -F 2316 -o "$out_bam" "$in_bam"
else
  echo "      Subsampling parameter: -s $frac"
  samtools view -@ "$threads" -b -f 1 -F 2316 -s "$frac" -o "$out_bam" "$in_bam"
fi

if [ "$skip_verify" = "1" ]; then
  echo "[3/3] Indexing output BAM (skipping verification count)..."
  samtools index -@ "$threads" "$out_bam"
  echo "Done: $out_bam"
else
  echo "[3/3] Indexing output BAM and verifying counts (single pass via flagstat)..."
  samtools index -@ "$threads" "$out_bam"
  counts="$(
    samtools flagstat -@ "$threads" "$out_bam" | LC_ALL=C awk '
      $4 == "in" && $5 == "total" { total = $1 + $3 }
      NF == 4 && $4 == "primary"  { primary = $1 + $3; has_primary = 1 }
      NF == 4 && $4 == "read1"    { r1 = $1 + $3; has_r1 = 1 }
      END {
        reads = has_primary ? primary : total
        if (has_r1) {
          printf "%.0f %.0f\n", r1, reads
        }
      }
    '
  )"
  read -r out_pairs out_reads <<< "$counts"
  echo "Done: $out_bam"
  echo "  Output paired fragments: $out_pairs"
  echo "  Output total reads:      $out_reads"
fi

