#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then
  echo "Usage: $0 <bam.lst> [output.tsv]" >&2
  echo "  bam.lst:     col 1: sample name, col 2: BAM path (tab- or space-delimited; blank lines and # comments ignored)" >&2
  echo "  output.tsv:  output file path (writes to stdout if omitted)" >&2
  echo "Optional environment variables:" >&2
  echo "  THREADS       Number of samtools threads (default: 8)" >&2
  echo "  MIN_MAPQ      Minimum mapping quality MAPQ (default: 0; 20 or 30 is commonly used for cfDNA)" >&2
  echo "  REQ_FLAGS     samtools -f (default: 67, i.e., paired + proper pair + R1)" >&2
  echo "  EXCL_FLAGS    samtools -F (default: 3852, excluding unmapped/mate unmapped/secondary/QC-fail/duplicate/supplementary)" >&2
  echo "  EXCLUDE_CHRS  Comma-separated chromosomes to exclude (default: empty; e.g., chrM,MT)" >&2
  echo "  DENOM         CPM denominator: all (default, all valid fragments) or range (50-300 bp only)" >&2
  exit 1
fi

bam_list="$1"
out_tsv="${2-}"

threads="${THREADS-8}"
min_mapq="${MIN_MAPQ-0}"
req_flags="${REQ_FLAGS-67}"
excl_flags="${EXCL_FLAGS-3852}"
exclude_chrs="${EXCLUDE_CHRS-}"
denom_mode="${DENOM-all}"

# Dependency and argument validation
for cmd in samtools cut awk; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: required command not found: $cmd" >&2
    exit 1
  fi
done

if [ ! -f "$bam_list" ]; then
  echo "Error: input list file not found: $bam_list" >&2
  exit 1
fi

if ! [[ "$threads" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: THREADS must be a positive integer: $threads" >&2
  exit 1
fi

if ! [[ "$min_mapq" =~ ^[0-9]+$ ]]; then
  echo "Error: MIN_MAPQ must be a non-negative integer: $min_mapq" >&2
  exit 1
fi

if [ "$denom_mode" != "all" ] && [ "$denom_mode" != "range" ]; then
  echo "Error: DENOM only supports 'all' or 'range': $denom_mode" >&2
  exit 1
fi

header="sample\ttotal_fragments\tCPM_50_100\tCPM_101_150\tCPM_151_200\tCPM_201_250\tCPM_251_300"

if [ -n "$out_tsv" ]; then
  mkdir -p "$(dirname "$out_tsv")"
  printf "%b\n" "$header" > "$out_tsv"
  exec 3>>"$out_tsv"
else
  printf "%b\n" "$header"
  exec 3>&1
fi

processed=0
failed=0

while IFS= read -r line || [ -n "$line" ]; do
  # Strip Windows CRLF (\r)
  line="${line%$'\r'}"
  # Skip blank lines and # comment lines
  trimmed="${line#"${line%%[![:space:]]*}"}"
  [[ -z "$trimmed" || "$trimmed" == \#* ]] && continue

  if [[ "$trimmed" == *$'\t'* ]]; then
    IFS=$'\t' read -r sample bam _ <<< "$trimmed"
    sample="${sample#"${sample%%[![:space:]]*}"}"
    sample="${sample%"${sample##*[![:space:]]}"}"
    bam="${bam#"${bam%%[![:space:]]*}"}"
    bam="${bam%"${bam##*[![:space:]]}"}"
  else
    read -r sample bam _ <<< "$trimmed"
  fi

  if [ -z "${sample:-}" ] || [ -z "${bam:-}" ]; then
    echo "Warning: skipping malformed line: $line" >&2
    failed=$((failed + 1))
    continue
  fi

  if [ ! -f "$bam" ]; then
    echo "Warning: BAM file not found ($sample): $bam" >&2
    failed=$((failed + 1))
    continue
  fi

  echo "[Processing] $sample -> $bam" >&2

  if row="$(samtools view -@ "$threads" -f "$req_flags" -F "$excl_flags" -q "$min_mapq" "$bam" \
    | cut -f3,7,9 \
    | LC_ALL=C awk \
        -v sample="$sample" \
        -v excl="$exclude_chrs" \
        -v denom_mode="$denom_mode" '
        BEGIN {
          if (excl != "") {
            n = split(excl, arr, ",")
            for (i = 1; i <= n; i++) {
              gsub(/^[[:space:]]+|[[:space:]]+$/, "", arr[i])
              if (arr[i] != "") skip[arr[i]] = 1
            }
          }
          total = 0
          b1 = 0; b2 = 0; b3 = 0; b4 = 0; b5 = 0
        }
        {
          rname = $1
          rnext = $2
          tlen  = $3 + 0
          if (rname in skip) next
          if (rnext != "=") next
          if (tlen < 0) tlen = -tlen
          if (tlen == 0) next

          total++
          if      (tlen >= 50  && tlen <= 100) b1++
          else if (tlen >= 101 && tlen <= 150) b2++
          else if (tlen >= 151 && tlen <= 200) b3++
          else if (tlen >= 201 && tlen <= 250) b4++
          else if (tlen >= 251 && tlen <= 300) b5++
        }
        END {
          in_range = b1 + b2 + b3 + b4 + b5
          denom = (denom_mode == "range") ? in_range : total
          if (denom == 0) {
            printf "%s\t%d\tNA\tNA\tNA\tNA\tNA\n", sample, total
          } else {
            scale = 1000000.0 / denom
            printf "%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n",
              sample, total, b1 * scale, b2 * scale, b3 * scale, b4 * scale, b5 * scale
          }
        }
      ')"; then
    printf "%s\n" "$row" >&3
    processed=$((processed + 1))
  else
    echo "Warning: processing failed ($sample): $bam" >&2
    failed=$((failed + 1))
  fi
done < "$bam_list"

exec 3>&-

echo "Finished: ${processed} succeeded, ${failed} failed." >&2
if [ -n "$out_tsv" ]; then
  echo "Output written to: $out_tsv" >&2
fi

if [ "$failed" -gt 0 ]; then
  exit 1
fi