#!/usr/bin/env python3
"""Calculate cfDNA paired-fragment CPMs, length-bin ratios, and two-group statistics across BED regions."""

from __future__ import annotations

import argparse
from array import array
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
import math
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import tempfile

try:
    import pysam
except ImportError:
    print(
        "Error: pysam is not installed. Please install it via: "
        "conda install -c bioconda pysam or pip install pysam",
        file=sys.stderr,
    )
    sys.exit(1)

INT_RE = re.compile(r"^[0-9]+$")
BATCH_MERGE_SIZE = 100
TIER1_MAX_LEN = 5000
TIER1_BIN_SIZE = 1000
TIER2_MAX_LEN = 1_000_000
TIER2_BIN_SIZE = 50_000
LONG_QUERY_LEN = 200_000
# Use a single thread for indexed fetch when merged padded regions total < 50 Mb
# to reduce htslib thread-pool creation/destruction overhead
SMALL_TARGET_BP = 50_000_000


def parse_args() -> argparse.Namespace:
    epilog = """\
Input file format examples:
  # bam.lst (col 1: sample name, col 2: BAM path, col 3: group; tab- or space-delimited)
  SampleA  /data/cfdna/SampleA.dedup.bam  Case
  SampleB  /data/cfdna/SampleB.dedup.bam  Case
  SampleC  /data/cfdna/SampleC.dedup.bam  Control
  SampleD  /data/cfdna/SampleD.dedup.bam  Control

  # regions.bed (standard 0-based half-open intervals; col 4 is optional region_id)
  chr1  1000000  1002000  TSS_GENE1
  chr2  5050000  5052000  ENH_01
  chrM  1000     2500     MT_region1

Output files generated for default --bins "50-500,50-150,151-220,221-400":
  1. <prefix>.CPM_50_500.tsv               (all fragments: 50-500 bp CPM)
  2. <prefix>.CPM_50_150.tsv               (short fragments: 50-150 bp CPM)
  3. <prefix>.CPM_151_220.tsv              (medium fragments: 151-220 bp CPM)
  4. <prefix>.CPM_221_400.tsv              (long fragments: 221-400 bp CPM)
  5. <prefix>.ratio_50_150_vs_151_220.tsv  (short/medium CPM ratio)
  6. <prefix>.ratio_221_400_vs_151_220.tsv (long/medium CPM ratio)

Usage examples:
  # 1) Default bins and Welch's t-test, excluding chrM/MT from genome denominator
  python3 %(prog)s bam.lst regions.bed \\
    -p results/cfdna_bed \\
    --exclude-chrs "chrM,MT" \\
    --min-mapq 30 \\
    --workers 4 --threads 4

  # 2) Explicitly set comparison direction (log2FC = log2(Case / Control)) and pseudocounts
  python3 %(prog)s bam.lst regions.bed \\
    -p results/cfdna_case_vs_ctrl \\
    --contrast Case,Control \\
    --ratio-pseudocount 0.01 \\
    --fc-pseudocount 0.01 \\
    --min-mapq 30

  # 3) Fragment midpoint overlap + Student's t-test (equal_var) + both-mate MAPQ check
  python3 %(prog)s bam.lst windows.bed \\
    -p results/win_center \\
    --overlap-mode center \\
    --equal-var \\
    --min-mapq 30 \\
    --check-mate-mapq

  # 4) Optional workaround if process teardown occasionally hangs on your cluster
  python3 %(prog)s bam.lst regions.bed \\
    -p results/cfdna_bed \\
    --min-mapq 30 \\
    --fast-exit
"""

    parser = argparse.ArgumentParser(
        description=(
            "Calculate 4 fragment-length CPM matrices (default: 50-500, 50-150, 151-220, 221-400 bp)\n"
            "and 2 CPM ratio matrices relative to medium fragments (50-150/151-220, 221-400/151-220) across BED regions.\n"
            "Each output file includes per-sample values, per-group n/mean/std, and two-group log2FC & t-test p-value."
        ),
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "bam_list",
        help="Path to 3-column bam.lst (col 1: sample name, col 2: BAM path, col 3: group; blank lines and # comments ignored)",
    )
    parser.add_argument(
        "bed_file",
        help="Standard 0-based half-open BED file (at least 3 columns: chrom start end; optional col 4 as region_id)",
    )
    parser.add_argument(
        "-p",
        "--prefix",
        required=True,
        help="Output file prefix (creates parent directory if needed; writes 6 TSV files)",
    )
    parser.add_argument(
        "--bins",
        default="50-500,50-150,151-220,221-400",
        help=(
            "Exactly 4 comma-separated length bins as start-end representing "
            "all,short,medium,long (default: %(default)s)"
        ),
    )
    parser.add_argument(
        "--contrast",
        default=None,
        help=(
            "Two-group comparison as GROUP1,GROUP2 (log2FC = log2((mean_GROUP1 + eps) / (mean_GROUP2 + eps))). "
            "If omitted and exactly 2 groups exist, uses order of first appearance in bam.lst"
        ),
    )
    parser.add_argument(
        "--equal-var",
        action="store_true",
        help="Use Student's t-test assuming equal variances (default: Welch's unequal-variance t-test)",
    )
    parser.add_argument(
        "--ratio-pseudocount",
        type=float,
        default=0.0,
        help=(
            "Non-negative pseudocount added to both numerator and denominator CPM values before computing ratios "
            "(default: %(default)s; when 0, zero-denominator ratios are output as NA)"
        ),
    )
    parser.add_argument(
        "--fc-pseudocount",
        type=float,
        default=0.0,
        help=(
            "Non-negative pseudocount added to both group means before computing log2FC "
            "(default: %(default)s; when 0, non-positive group means yield NA)"
        ),
    )
    parser.add_argument(
        "--overlap-mode",
        choices=("any", "center"),
        default="any",
        help="Overlap mode: any (>=1 bp overlap) or center (fragment midpoint falls in region) (default: %(default)s)",
    )
    parser.add_argument(
        "--denom",
        choices=("genome", "bed_total", "bed_range"),
        default="genome",
        help=(
            "CPM denominator mode (default: %(default)s): "
            "genome=valid fragments genome-wide; "
            "bed_total=deduplicated fragments overlapping BED; "
            "bed_range=deduplicated fragments overlapping BED and falling within --bins"
        ),
    )
    parser.add_argument(
        "--exclude-chrs",
        default="",
        help="Comma-separated chromosomes to exclude from denominator when --denom genome (e.g., chrM,MT)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="samtools/BGZF decompression threads per BAM (default: %(default)s)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of samples to process in parallel (default: %(default)s; total threads approx. workers x threads)",
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        help="Minimum mapping quality MAPQ (default: %(default)s; 20 or 30 is commonly used for cfDNA)",
    )
    parser.add_argument(
        "--check-mate-mapq",
        action="store_true",
        help="When --min-mapq > 0, also require mate MQ tag >= --min-mapq (reads missing MQ are skipped)",
    )
    parser.add_argument(
        "--req-flags",
        type=int,
        default=67,
        help="Required SAM flag bits (default: %(default)s, i.e., paired + proper pair + R1)",
    )
    parser.add_argument(
        "--excl-flags",
        type=int,
        default=3852,
        help="Excluded SAM flag bits (default: %(default)s, excluding unmapped/mate unmapped/secondary/QC-fail/dup/supp)",
    )
    parser.add_argument(
        "--stats-out",
        default=None,
        help="Optional: write per-sample denominator and overlap fragment count QC summary to this TSV file",
    )
    parser.add_argument(
        "--fast-exit",
        action="store_true",
        help="Exit via os._exit() after closing output files, cleaning temp files, reaping workers, and flushing stdout/stderr to avoid atexit hangs",
    )
    return parser.parse_args()


def parse_bins(bins_str: str) -> tuple[list[tuple[int, int]], int]:
    bins_list: list[tuple[int, int]] = []
    seen_bins: set[tuple[int, int]] = set()
    max_hi = 0

    for raw in bins_str.split(","):
        token = raw.strip()
        if not token:
            continue
        parts = token.split("-")
        if len(parts) != 2 or not INT_RE.match(parts[0]) or not INT_RE.match(parts[1]):
            raise ValueError(f"Invalid length bin format (expected start-end): {token}")
        lo, hi = int(parts[0]), int(parts[1])
        if lo < 1 or lo > hi:
            raise ValueError(f"Invalid length bin range (must satisfy 1 <= start <= end): {token}")
        if (lo, hi) in seen_bins:
            raise ValueError(f"Duplicate length bin detected (would overwrite output file): {lo}-{hi}")
        seen_bins.add((lo, hi))
        bins_list.append((lo, hi))
        if hi > max_hi:
            max_hi = hi

    if len(bins_list) != 4:
        raise ValueError(
            "--bins must specify exactly 4 comma-separated intervals (all,short,medium,long), "
            f"e.g., 50-500,50-150,151-220,221-400 (got {len(bins_list)})."
        )
    return bins_list, max_hi


def parse_contrast(contrast_str: str | None) -> tuple[str, str] | None:
    if contrast_str is None:
        return None
    parts = [p.strip() for p in contrast_str.split(",")]
    if len(parts) != 2 or not parts[0] or not parts[1]:
        raise ValueError(f"Invalid --contrast format (expected GROUP1,GROUP2): {contrast_str}")
    if parts[0] == parts[1]:
        raise ValueError(f"--contrast groups must be distinct: {contrast_str}")
    return parts[0], parts[1]


def parse_exclude_chrs(excl_str: str) -> list[str]:
    result: list[str] = []
    seen: set[str] = set()
    for raw in excl_str.split(","):
        chrom = raw.strip()
        if chrom and chrom not in seen:
            seen.add(chrom)
            result.append(chrom)
    return result


def parse_bed(bed_path: str) -> list[tuple[str, int, int, str]]:
    if not os.path.isfile(bed_path):
        raise FileNotFoundError(f"BED file not found: {bed_path}")

    regions: list[tuple[str, int, int, str]] = []
    with open(bed_path, "r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n").lstrip()
            if (
                not line
                or line.startswith("#")
                or line.startswith("track ")
                or line == "track"
                or line.startswith("browser ")
                or line == "browser"
            ):
                continue

            fields = line.split("\t") if "\t" in line else line.split()
            if len(fields) < 3 or not fields[1] or not fields[2]:
                raise ValueError(
                    f"Invalid BED format at line {line_no} (requires at least chrom start end): {raw.rstrip()}"
                )
            chrom, s_str, e_str = fields[0].strip(), fields[1].strip(), fields[2].strip()
            if not chrom or not INT_RE.match(s_str) or not INT_RE.match(e_str):
                raise ValueError(
                    f"Invalid BED format at line {line_no} (start/end must be non-negative integers): {raw.rstrip()}"
                )

            start, end = int(s_str), int(e_str)
            if end <= start:
                raise ValueError(
                    f"Invalid BED interval at line {line_no} (must satisfy end > start): {raw.rstrip()}"
                )

            if len(fields) >= 4:
                name = fields[3].strip()
                region_id = name if name and name != "." else f"{chrom}:{start}-{end}"
            else:
                region_id = f"{chrom}:{start}-{end}"
            regions.append((chrom, start, end, region_id))

    if not regions:
        raise ValueError("No valid intervals parsed from BED file.")
    return regions


def parse_bam_list(bam_list_path: str) -> tuple[list[tuple[int, str, str, str]], list[str]]:
    if not os.path.isfile(bam_list_path):
        raise FileNotFoundError(f"bam.lst not found: {bam_list_path}")

    entries: list[tuple[int, str, str, str]] = []
    warnings: list[str] = []
    seen_samples: set[str] = set()

    with open(bam_list_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n").lstrip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 3:
                warnings.append(
                    f"Warning: skipping line with fewer than 3 columns (expected sample, bam, group): {raw.rstrip()}"
                )
                continue

            sample, bam_path, group = parts[0].strip(), parts[1].strip(), parts[2].strip()
            if not sample or not bam_path or not group:
                warnings.append(f"Warning: skipping malformed line: {raw.rstrip()}")
                continue
            if sample in seen_samples:
                warnings.append(
                    f"Warning: duplicate sample name detected, skipping to avoid column collision: {sample}"
                )
                continue
            if not os.path.isfile(bam_path):
                warnings.append(f"Warning: BAM file not found ({sample}): {bam_path}")
                continue

            seen_samples.add(sample)
            entries.append((len(entries), sample, bam_path, group))

    return entries, warnings


def suggest_chr_hints(missing_chrs: list[str], sq_set: set[str]) -> str:
    hints: list[str] = []
    for c in missing_chrs:
        if c == "chrM" and "MT" in sq_set:
            hints.append("chrM->MT")
        elif c == "MT" and "chrM" in sq_set:
            hints.append("MT->chrM")
        elif c.startswith("chr") and c[3:] in sq_set:
            hints.append(f"{c}->{c[3:]}")
        elif not c.startswith("chr") and f"chr{c}" in sq_set:
            hints.append(f"{c}->chr{c}")
    return " ".join(hints)


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals.sort()
    merged: list[tuple[int, int]] = []
    cs, ce = intervals[0]
    for ns, ne in intervals[1:]:
        if ns <= ce:
            if ne > ce:
                ce = ne
        else:
            merged.append((cs, ce))
            cs, ce = ns, ne
    merged.append((cs, ce))
    return merged


def load_regions_norm(regions_norm_path: str) -> list[tuple[str, int, int]]:
    regions: list[tuple[str, int, int]] = []
    with open(regions_norm_path, "r", encoding="utf-8") as fh:
        for line in fh:
            chrom, s_str, e_str = line.rstrip("\n").split("\t")
            regions.append((chrom, int(s_str), int(e_str)))
    return regions


def count_valid_fragments_via_samtools(
    samtools_bin: str,
    bam_path: str,
    threads: int,
    req_flags: int,
    excl_flags: int,
    min_mapq: int,
    contigs: list[str] | None = None,
) -> int:
    """Count fragments in an isolated samtools subprocess to avoid in-process pysam.view thread-pool issues."""
    cmd = [
        samtools_bin,
        "view",
        "-@",
        str(threads),
        "-c",
        "-f",
        str(req_flags),
        "-F",
        str(excl_flags),
        "-q",
        str(min_mapq),
        bam_path,
    ]
    if contigs:
        cmd.extend(contigs)

    proc = subprocess.run(
        cmd,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        err_msg = (proc.stderr or "").strip() or f"samtools exited with code {proc.returncode}"
        raise RuntimeError(err_msg)
    return int((proc.stdout or "").strip() or "0")


def betacf(a: float, b: float, x: float) -> float:
    """Continued fraction expansion for incomplete beta function using Lentz's method."""
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-300

    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d

    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c

        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = 0.0 if log_bt < -745.0 else math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return min(1.0, max(0.0, bt * betacf(a, b, x) / a))
    return min(1.0, max(0.0, 1.0 - bt * betacf(b, a, 1.0 - x) / b))


def mean_and_std(vals: list[float]) -> tuple[float | None, float | None]:
    """Compute sample mean and sample standard deviation (ddof=1)."""
    n = len(vals)
    if n == 0:
        return None, None
    mean_v = sum(vals) / n
    if n < 2:
        return mean_v, None
    var_v = sum((x - mean_v) ** 2 for x in vals) / (n - 1)
    if var_v < 0.0:
        var_v = 0.0
    return mean_v, math.sqrt(var_v)


def two_sample_ttest(
    vals1: list[float],
    vals2: list[float],
    equal_var: bool = False,
) -> float | None:
    """Return two-sided p-value for Welch's (default) or Student's two-sample t-test."""
    n1 = len(vals1)
    n2 = len(vals2)
    if n1 < 2 or n2 < 2:
        return None

    m1 = sum(vals1) / n1
    m2 = sum(vals2) / n2
    v1 = sum((x - m1) ** 2 for x in vals1) / (n1 - 1)
    v2 = sum((x - m2) ** 2 for x in vals2) / (n2 - 1)
    if v1 < 0.0:
        v1 = 0.0
    if v2 < 0.0:
        v2 = 0.0

    if equal_var:
        df = float(n1 + n2 - 2)
        sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / df
        se2 = sp2 * (1.0 / n1 + 1.0 / n2)
        if se2 == 0.0:
            return None if m1 == m2 else 0.0
    else:
        u1 = v1 / n1
        u2 = v2 / n2
        se2 = u1 + u2
        if se2 == 0.0:
            return None if m1 == m2 else 0.0
        denom_df = (u1 * u1) / (n1 - 1) + (u2 * u2) / (n2 - 1)
        df = (se2 * se2) / denom_df

    t_stat = abs(m1 - m2) / math.sqrt(se2)
    if t_stat == 0.0:
        return 1.0
    if t_stat > 1.0e150:
        return 0.0
    x = df / (df + t_stat * t_stat)
    return betainc(0.5 * df, 0.5, x)


def compute_log2fc(m1: float | None, m2: float | None, eps: float) -> float | None:
    if m1 is None or m2 is None:
        return None
    num = m1 + eps
    den = m2 + eps
    if num <= 0.0 or den <= 0.0:
        return None
    return math.log2(num / den)


def process_one_sample(task: tuple) -> dict:
    (
        order_idx,
        sample,
        bam_path,
        group,
        regions_norm_path,
        bins_list,
        max_bin_hi,
        exclude_chrs,
        overlap_mode,
        denom_mode,
        ratio_pseudocount,
        threads,
        min_mapq,
        check_mate_mapq,
        req_flags,
        excl_flags,
        metric_col_paths,
        samtools_bin,
    ) = task

    warnings: list[str] = []
    regions = load_regions_norm(regions_norm_path)
    num_regions = len(regions)
    nb = len(bins_list)
    lo_arr = [b[0] for b in bins_list]
    hi_arr = [b[1] for b in bins_list]
    is_center = overlap_mode == "center"
    use_mate_mq = check_mate_mapq and min_mapq > 0
    has_proper_flag = (req_flags & 2) != 0

    # 1) Open the BAM single-threaded to inspect header/index and build bucketed BED indices,
    #    then close immediately so no BAM handle/thread pool stays open while samtools runs.
    t1_buckets: dict[int, dict[int, list[int]]] = {}
    t2_buckets: dict[int, dict[int, list[int]]] = {}
    t3_lists: dict[int, list[int]] = {}
    chr_all: dict[int, list[int]] = {}
    padded_by_tid: dict[int, list[tuple[int, int]]] = {}
    reg_s = [0] * num_regions
    reg_e = [0] * num_regions
    tid_to_name: dict[int, str] = {}
    excl_found: list[str] = []
    excl_miss: list[str] = []
    excl_tids: set[int] = set()

    try:
        with pysam.AlignmentFile(bam_path, "rb") as af:
            sq_lengths = dict(zip(af.references, af.lengths))
            sq_set = set(sq_lengths.keys())
            genome_bp = sum(af.lengths)

            missing_bed_chrs: list[str] = []
            missing_bed_seen: set[str] = set()
            found_chr_cnt = 0

            for rid, (chrom, rs, re_pos) in enumerate(regions):
                reg_s[rid] = rs
                reg_e[rid] = re_pos

                if chrom not in sq_set:
                    if chrom not in missing_bed_seen:
                        missing_bed_seen.add(chrom)
                        missing_bed_chrs.append(chrom)
                    continue

                tid = af.get_tid(chrom)
                if tid < 0:
                    continue
                if tid not in tid_to_name:
                    tid_to_name[tid] = chrom
                    found_chr_cnt += 1

                chr_all.setdefault(tid, []).append(rid)

                rlen = re_pos - rs
                if rlen <= TIER1_MAX_LEN:
                    bdict = t1_buckets.setdefault(tid, {})
                    b0 = rs // TIER1_BIN_SIZE
                    b1 = (re_pos - 1) // TIER1_BIN_SIZE
                    for b in range(b0, b1 + 1):
                        bdict.setdefault(b, []).append(rid)
                elif rlen <= TIER2_MAX_LEN:
                    bdict = t2_buckets.setdefault(tid, {})
                    b0 = rs // TIER2_BIN_SIZE
                    b1 = (re_pos - 1) // TIER2_BIN_SIZE
                    for b in range(b0, b1 + 1):
                        bdict.setdefault(b, []).append(rid)
                else:
                    t3_lists.setdefault(tid, []).append(rid)

                ln = sq_lengths[chrom]
                ps = max(0, rs - max_bin_hi)
                pe = min(ln, re_pos + max_bin_hi) if ln > 0 else (re_pos + max_bin_hi)
                if pe > ps:
                    padded_by_tid.setdefault(tid, []).append((ps, pe))

            if missing_bed_chrs:
                hint = suggest_chr_hints(missing_bed_chrs, sq_set)
                miss_csv = ",".join(missing_bed_chrs)
                if hint:
                    warnings.append(
                        f"Warning: BED chromosomes [{miss_csv}] not found in header for sample {sample} "
                        f"(did you mean: {hint}?)"
                    )
                else:
                    warnings.append(
                        f"Warning: BED chromosomes [{miss_csv}] not found in header for sample {sample}"
                    )

            if found_chr_cnt == 0:
                warnings.append(
                    f"Warning: no matching chromosomes between header and BED for sample {sample}; skipping."
                )
                return {
                    "order_idx": order_idx,
                    "sample": sample,
                    "group": group,
                    "ok": False,
                    "warnings": warnings,
                }

            for c in exclude_chrs:
                if c in sq_set:
                    tid = af.get_tid(c)
                    if tid >= 0:
                        excl_found.append(c)
                        excl_tids.add(tid)
                else:
                    excl_miss.append(c)

            if excl_miss and denom_mode == "genome":
                warnings.append(
                    f"Warning: EXCLUDE_CHRS [{','.join(excl_miss)}] not found in header for sample {sample}"
                )

            has_index = af.has_index()
    except (OSError, ValueError) as exc:
        return {
            "order_idx": order_idx,
            "sample": sample,
            "group": group,
            "ok": False,
            "warnings": [f"Warning: failed to open BAM file ({sample}): {bam_path} ({exc})"],
        }

    # 2) Decide whether to use indexed padded-BED fetch; for --denom genome, only enable indexed
    #    fetch when the genome-wide denominator is obtained via samtools view -c.
    padded_merged: dict[int, list[tuple[int, int]]] = {}
    padded_bp = 0
    use_index_l = False
    ext_denom: int | None = None

    if has_index:
        for tid, ivs in padded_by_tid.items():
            merged = merge_intervals(ivs)
            padded_merged[tid] = merged
            padded_bp += sum(e - s for s, e in merged)

        can_use_padded = genome_bp <= 0 or padded_bp <= genome_bp * 0.5
        if can_use_padded:
            if denom_mode in ("bed_total", "bed_range"):
                use_index_l = True
            elif has_proper_flag and not use_mate_mq and samtools_bin is not None:
                try:
                    genome_all = count_valid_fragments_via_samtools(
                        samtools_bin, bam_path, threads, req_flags, excl_flags, min_mapq
                    )
                    if excl_found:
                        excl_cnt = count_valid_fragments_via_samtools(
                            samtools_bin, bam_path, threads, req_flags, excl_flags, min_mapq, excl_found
                        )
                        ext_denom = max(0, genome_all - excl_cnt)
                    else:
                        ext_denom = genome_all
                    use_index_l = True
                except (RuntimeError, ValueError, OSError) as exc:
                    warnings.append(
                        f"Note: samtools view counting failed for sample {sample} ({exc}); "
                        "falling back to single-pass sequential scan."
                    )
                    use_index_l = False
                    ext_denom = None
    else:
        warnings.append(
            f"Note: no index (.bai/.csi) detected for {bam_path}; running single-pass "
            "sequential scan (run samtools index to speed up)."
        )

    # 3) Use a single thread for small indexed fetches to reduce htslib thread-pool overhead.
    fetch_threads = 1 if (use_index_l and padded_bp < SMALL_TARGET_BP) else threads

    counts = array("Q", [0]) * (num_regions * nb)
    seen_gen = [0] * num_regions
    gen = 0
    genome_total = 0
    bed_total = 0
    bed_range = 0
    missing_mq_cnt = 0
    matched_b: list[int] = []
    need_genome_scan_cnt = ext_denom is None and denom_mode == "genome"

    def consume_iter(read_iter, prev_e: int | None) -> None:
        nonlocal gen, genome_total, bed_total, bed_range, missing_mq_cnt
        for read in read_iter:
            r_start = read.reference_start
            # Skip reads already emitted by the previous indexed interval across small gaps
            if prev_e is not None and r_start < prev_e:
                continue

            flag = read.flag
            if (flag & req_flags) != req_flags or (flag & excl_flags) != 0:
                continue
            if read.mapping_quality < min_mapq:
                continue
            if use_mate_mq:
                try:
                    mq_val = read.get_tag("MQ")
                except KeyError:
                    missing_mq_cnt += 1
                    continue
                if mq_val < min_mapq:
                    continue

            tid = read.reference_id
            if tid < 0 or tid != read.next_reference_id:
                continue
            pnext = read.next_reference_start
            if r_start < 0 or pnext < 0:
                continue

            tlen = read.template_length
            if tlen < 0:
                tlen = -tlen
            if tlen == 0:
                continue

            if need_genome_scan_cnt and tid not in excl_tids:
                genome_total += 1

            if tid not in chr_all:
                continue

            matched_b.clear()
            for j in range(nb):
                if lo_arr[j] <= tlen <= hi_arr[j]:
                    matched_b.append(j)

            if not matched_b and denom_mode != "bed_total":
                continue

            fs = r_start if r_start < pnext else pnext
            fe = fs + tlen
            if is_center:
                qs = (fs + fe) // 2
                qe = qs + 1
            else:
                qs = fs
                qe = fe

            hit_any = False
            if qe - qs > LONG_QUERY_LEN:
                for rid in chr_all[tid]:
                    if reg_e[rid] > qs and reg_s[rid] < qe:
                        hit_any = True
                        base = rid * nb
                        for j in matched_b:
                            counts[base + j] += 1
            else:
                gen += 1
                t1_b = t1_buckets.get(tid)
                if t1_b is not None:
                    qb0 = qs // TIER1_BIN_SIZE
                    qb1 = (qe - 1) // TIER1_BIN_SIZE
                    same_b = qb0 == qb1
                    for b in range(qb0, qb1 + 1):
                        bucket = t1_b.get(b)
                        if bucket is None:
                            continue
                        for rid in bucket:
                            if reg_e[rid] > qs and reg_s[rid] < qe:
                                if same_b or seen_gen[rid] != gen:
                                    if not same_b:
                                        seen_gen[rid] = gen
                                    hit_any = True
                                    base = rid * nb
                                    for j in matched_b:
                                        counts[base + j] += 1

                t2_b = t2_buckets.get(tid)
                if t2_b is not None:
                    qb0 = qs // TIER2_BIN_SIZE
                    qb1 = (qe - 1) // TIER2_BIN_SIZE
                    same_b = qb0 == qb1
                    for b in range(qb0, qb1 + 1):
                        bucket = t2_b.get(b)
                        if bucket is None:
                            continue
                        for rid in bucket:
                            if reg_e[rid] > qs and reg_s[rid] < qe:
                                if same_b or seen_gen[rid] != gen:
                                    if not same_b:
                                        seen_gen[rid] = gen
                                    hit_any = True
                                    base = rid * nb
                                    for j in matched_b:
                                        counts[base + j] += 1

                t3_l = t3_lists.get(tid)
                if t3_l is not None:
                    for rid in t3_l:
                        if reg_e[rid] > qs and reg_s[rid] < qe:
                            hit_any = True
                            base = rid * nb
                            for j in matched_b:
                                counts[base + j] += 1

            if hit_any:
                bed_total += 1
                if matched_b:
                    bed_range += 1

    if not use_index_l or padded_merged:
        try:
            with pysam.AlignmentFile(bam_path, "rb", threads=fetch_threads) as af:
                if use_index_l:
                    for tid in sorted(padded_merged.keys()):
                        contig_name = tid_to_name[tid]
                        prev_end: int | None = None
                        for s_iv, e_iv in padded_merged[tid]:
                            consume_iter(af.fetch(contig_name, s_iv, e_iv), prev_end)
                            prev_end = e_iv
                else:
                    consume_iter(af.fetch(until_eof=True), None)
        except (OSError, ValueError) as exc:
            warnings.append(f"Warning: failed to scan BAM ({sample}): {bam_path} ({exc})")
            return {
                "order_idx": order_idx,
                "sample": sample,
                "group": group,
                "ok": False,
                "warnings": warnings,
            }

    if use_mate_mq and missing_mq_cnt > 0:
        warnings.append(
            f"Warning: {missing_mq_cnt} R1 reads in sample {sample} lacked the MQ tag and were skipped "
            "(run samtools fixmate to populate MQ)."
        )

    if ext_denom is not None:
        denom = ext_denom
    elif denom_mode == "genome":
        denom = genome_total
    elif denom_mode == "bed_total":
        denom = bed_total
    else:
        denom = bed_range

    # Write 6 single-column temp files (no header, full float precision via repr)
    with ExitStack() as stack:
        fhs = [stack.enter_context(open(p, "w", encoding="utf-8")) for p in metric_col_paths]
        if denom == 0:
            for _ in range(num_regions):
                for fh in fhs:
                    fh.write("NA\n")
        else:
            scale = 1_000_000.0 / denom
            use_ratio_eps = ratio_pseudocount > 0.0
            for rid in range(num_regions):
                base = rid * nb
                c0 = counts[base]
                c1 = counts[base + 1]
                c2 = counts[base + 2]
                c3 = counts[base + 3]

                cpm0 = c0 * scale
                cpm1 = c1 * scale
                cpm2 = c2 * scale
                cpm3 = c3 * scale

                fhs[0].write(f"{repr(cpm0)}\n")
                fhs[1].write(f"{repr(cpm1)}\n")
                fhs[2].write(f"{repr(cpm2)}\n")
                fhs[3].write(f"{repr(cpm3)}\n")

                if use_ratio_eps:
                    # Both short/medium and long/medium use medium (bin 2) as denominator
                    fhs[4].write(f"{repr((cpm1 + ratio_pseudocount) / (cpm2 + ratio_pseudocount))}\n")
                    fhs[5].write(f"{repr((cpm3 + ratio_pseudocount) / (cpm2 + ratio_pseudocount))}\n")
                else:
                    fhs[4].write("NA\n" if c2 == 0 else f"{repr(c1 / c2)}\n")
                    fhs[5].write("NA\n" if c2 == 0 else f"{repr(c3 / c2)}\n")
        for fh in fhs:
            fh.flush()

    return {
        "order_idx": order_idx,
        "sample": sample,
        "group": group,
        "ok": True,
        "warnings": warnings,
        "denom_mode": denom_mode,
        "denom": denom,
        "bed_total": bed_total,
        "bed_range": bed_range,
        "metric_col_paths": metric_col_paths,
    }


def batch_paste_no_header(paths: list[str], tmp_dir: str, tag: str, num_regions: int) -> str:
    """Paste single-column files in batches to avoid exceeding open file descriptor limits."""
    cur_path = paths[0]
    if len(paths) == 1:
        return cur_path

    step = 0
    idx = 1
    while idx < len(paths):
        batch = paths[idx : idx + BATCH_MERGE_SIZE]
        step += 1
        out_tmp = os.path.join(tmp_dir, f"{tag}_paste_{step}.tsv")
        row_cnt = 0
        with open(out_tmp, "w", encoding="utf-8") as out_fh:
            with ExitStack() as stack:
                handles = [
                    stack.enter_context(open(p, "r", encoding="utf-8")) for p in [cur_path] + batch
                ]
                for lines in zip(*handles):
                    row_cnt += 1
                    out_fh.write("\t".join(line.rstrip("\n") for line in lines) + "\n")
            out_fh.flush()
        if row_cnt != num_regions:
            raise RuntimeError(
                f"Row count mismatch while merging {tag}: expected {num_regions}, got {row_cnt}."
            )
        cur_path = out_tmp
        idx += BATCH_MERGE_SIZE
    return cur_path


def write_metric_output(
    out_path: str,
    base_cols_path: str,
    sample_col_paths: list[str],
    sample_names: list[str],
    group_indices: list[tuple[str, list[int]]],
    compare_pair: tuple[str, str] | None,
    val_fmt: str,
    fc_pseudocount: float,
    equal_var: bool,
    tmp_dir: str,
    metric_tag: str,
    num_regions: int,
) -> None:
    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)

    header_cols = ["chrom", "start", "end", "region_id"] + sample_names
    for g_name, _ in group_indices:
        header_cols.extend([f"{g_name}_n", f"{g_name}_mean", f"{g_name}_std"])
    if compare_pair is not None:
        g1_name, g2_name = compare_pair
        header_cols.extend([f"log2FC_{g1_name}_vs_{g2_name}", "pvalue"])

    n_samples = len(sample_names)
    use_batched = n_samples > BATCH_MERGE_SIZE
    if use_batched:
        merged_samples_path = batch_paste_no_header(sample_col_paths, tmp_dir, metric_tag, num_regions)
        stream_paths = [base_cols_path, merged_samples_path]
    else:
        stream_paths = [base_cols_path] + sample_col_paths

    g1_idx_list: list[int] = []
    g2_idx_list: list[int] = []
    if compare_pair is not None:
        g_map = dict(group_indices)
        g1_idx_list = g_map[compare_pair[0]]
        g2_idx_list = g_map[compare_pair[1]]

    row_cnt = 0
    with open(out_path, "w", encoding="utf-8") as out_fh, ExitStack() as stack:
        out_fh.write("\t".join(header_cols) + "\n")
        handles = [stack.enter_context(open(p, "r", encoding="utf-8")) for p in stream_paths]
        for lines in zip(*handles):
            row_cnt += 1
            base_part = lines[0].rstrip("\n")
            if use_batched:
                raw_vals = lines[1].rstrip("\n").split("\t")
            else:
                raw_vals = [line.rstrip("\n") for line in lines[1:]]

            if len(raw_vals) != n_samples:
                raise RuntimeError(
                    f"Column count mismatch in {metric_tag} row {row_cnt}: "
                    f"expected {n_samples}, got {len(raw_vals)}."
                )

            parsed_vals: list[float | None] = [None] * n_samples
            formatted_samples: list[str] = ["NA"] * n_samples
            for i, s in enumerate(raw_vals):
                if s != "NA":
                    v = float(s)
                    parsed_vals[i] = v
                    formatted_samples[i] = val_fmt.format(v)

            stat_fields: list[str] = []
            group_means: dict[str, float | None] = {}
            for g_name, idxs in group_indices:
                g_vals = [parsed_vals[i] for i in idxs if parsed_vals[i] is not None]
                m_val, s_val = mean_and_std(g_vals)
                group_means[g_name] = m_val
                stat_fields.append(str(len(g_vals)))
                stat_fields.append("NA" if m_val is None else f"{m_val:.6f}")
                stat_fields.append("NA" if s_val is None else f"{s_val:.6f}")

            if compare_pair is not None:
                g1_name, g2_name = compare_pair
                fc_val = compute_log2fc(group_means[g1_name], group_means[g2_name], fc_pseudocount)
                vals1 = [parsed_vals[i] for i in g1_idx_list if parsed_vals[i] is not None]
                vals2 = [parsed_vals[i] for i in g2_idx_list if parsed_vals[i] is not None]
                p_val = two_sample_ttest(vals1, vals2, equal_var=equal_var)
                stat_fields.append("NA" if fc_val is None else f"{fc_val:.6f}")
                stat_fields.append("NA" if p_val is None else f"{p_val:.6g}")

            out_fh.write(
                base_part
                + "\t"
                + "\t".join(formatted_samples)
                + "\t"
                + "\t".join(stat_fields)
                + "\n"
            )
        out_fh.flush()

    if row_cnt != num_regions:
        raise RuntimeError(
            f"Row count mismatch while writing {out_path}: expected {num_regions}, got {row_cnt}."
        )


def main() -> int:
    args = parse_args()

    if args.threads < 1:
        print(f"Error: --threads must be a positive integer: {args.threads}", file=sys.stderr, flush=True)
        return 1
    if args.workers < 1:
        print(f"Error: --workers must be a positive integer: {args.workers}", file=sys.stderr, flush=True)
        return 1
    if args.min_mapq < 0:
        print(f"Error: --min-mapq must be a non-negative integer: {args.min_mapq}", file=sys.stderr, flush=True)
        return 1
    if args.req_flags < 0 or args.excl_flags < 0:
        print("Error: --req-flags and --excl-flags must be non-negative integers.", file=sys.stderr, flush=True)
        return 1
    if args.ratio_pseudocount < 0.0 or not math.isfinite(args.ratio_pseudocount):
        print(
            f"Error: --ratio-pseudocount must be a finite non-negative number: {args.ratio_pseudocount}",
            file=sys.stderr,
            flush=True,
        )
        return 1
    if args.fc_pseudocount < 0.0 or not math.isfinite(args.fc_pseudocount):
        print(
            f"Error: --fc-pseudocount must be a finite non-negative number: {args.fc_pseudocount}",
            file=sys.stderr,
            flush=True,
        )
        return 1

    try:
        bins_list, max_bin_hi = parse_bins(args.bins)
        contrast_req = parse_contrast(args.contrast)
        exclude_chrs = parse_exclude_chrs(args.exclude_chrs)
        regions = parse_bed(args.bed_file)
        entries, list_warnings = parse_bam_list(args.bam_list)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr, flush=True)
        return 1

    for w in list_warnings:
        print(w, file=sys.stderr, flush=True)
    failed = len(list_warnings)

    if not entries:
        print("Error: no valid samples found in bam.lst.", file=sys.stderr, flush=True)
        sys.stdout.flush()
        sys.stderr.flush()
        return 1

    # Validate --contrast groups up front before scanning BAM files
    initial_groups: list[str] = []
    for _, _, _, grp in entries:
        if grp not in initial_groups:
            initial_groups.append(grp)
    if contrast_req is not None:
        missing_c = [g for g in contrast_req if g not in initial_groups]
        if missing_c:
            print(
                f"Error: --contrast group(s) not found in bam.lst: {','.join(missing_c)} "
                f"(available: {','.join(initial_groups)})",
                file=sys.stderr,
                flush=True,
            )
            return 1

    (b0_lo, b0_hi), (b1_lo, b1_hi), (b2_lo, b2_hi), (b3_lo, b3_hi) = bins_list
    metric_specs = [
        (f"CPM_{b0_lo}_{b0_hi}", "{:.4f}"),
        (f"CPM_{b1_lo}_{b1_hi}", "{:.4f}"),
        (f"CPM_{b2_lo}_{b2_hi}", "{:.4f}"),
        (f"CPM_{b3_lo}_{b3_hi}", "{:.4f}"),
        (f"ratio_{b1_lo}_{b1_hi}_vs_{b2_lo}_{b2_hi}", "{:.6f}"),
        (f"ratio_{b3_lo}_{b3_hi}_vs_{b2_lo}_{b2_hi}", "{:.6f}"),
    ]

    bins_display = ",".join(f"{lo}-{hi}" for lo, hi in bins_list)
    print(
        f"Loaded BED intervals: {len(regions)} | Length bins: {bins_display} | "
        f"Overlap mode: {args.overlap_mode} | Denominator: {args.denom}",
        file=sys.stderr,
        flush=True,
    )

    need_samtools = (
        args.denom == "genome"
        and (args.req_flags & 2) != 0
        and not (args.check_mate_mapq and args.min_mapq > 0)
    )
    samtools_bin = shutil.which("samtools") if need_samtools else None
    if need_samtools and samtools_bin is None:
        print(
            "Note: samtools not found in PATH; using pysam single-pass sequential scan "
            "(install samtools to enable indexed fast counting).",
            file=sys.stderr,
            flush=True,
        )

    num_regions = len(regions)
    written_files: list[str] = []

    with tempfile.TemporaryDirectory() as tmp_dir:
        regions_norm_path = os.path.join(tmp_dir, "regions.norm.tsv")
        base_cols_path = os.path.join(tmp_dir, "base_cols.tsv")

        with open(regions_norm_path, "w", encoding="utf-8") as rfh, open(
            base_cols_path, "w", encoding="utf-8"
        ) as bfh:
            for chrom, start, end, region_id in regions:
                rfh.write(f"{chrom}\t{start}\t{end}\n")
                bfh.write(f"{chrom}\t{start}\t{end}\t{region_id}\n")
            rfh.flush()
            bfh.flush()

        tasks = []
        for order_idx, sample, bam_path, group in entries:
            metric_col_paths = [
                os.path.join(tmp_dir, f"metric_{m}_sample_{order_idx}.tsv")
                for m in range(len(metric_specs))
            ]
            tasks.append(
                (
                    order_idx,
                    sample,
                    bam_path,
                    group,
                    regions_norm_path,
                    bins_list,
                    max_bin_hi,
                    exclude_chrs,
                    args.overlap_mode,
                    args.denom,
                    args.ratio_pseudocount,
                    args.threads,
                    args.min_mapq,
                    args.check_mate_mapq,
                    args.req_flags,
                    args.excl_flags,
                    metric_col_paths,
                    samtools_bin,
                )
            )

        results: dict[int, dict] = {}
        if args.workers == 1 or len(tasks) == 1:
            for t in tasks:
                print(f"[Processing] {t[1]} (group={t[3]}) -> {t[2]}", file=sys.stderr, flush=True)
                res = process_one_sample(t)
                results[res["order_idx"]] = res
                for w in res["warnings"]:
                    print(w, file=sys.stderr, flush=True)
                if res["ok"]:
                    print(
                        f"      [{res['sample']}] group={res['group']} | denom({res['denom_mode']})={res['denom']} | "
                        f"bed_overlap_fragments={res['bed_total']} | bed_in_bins_fragments={res['bed_range']}",
                        file=sys.stderr,
                        flush=True,
                    )
        else:
            # Use spawn to avoid corrupted HTSlib state from forking in a multithreaded environment
            mp_ctx = multiprocessing.get_context("spawn")
            max_w = min(args.workers, len(tasks))
            print(
                f"Starting parallel processing: workers={max_w}, threads/sample={args.threads}",
                file=sys.stderr,
                flush=True,
            )
            with ProcessPoolExecutor(max_workers=max_w, mp_context=mp_ctx) as ex:
                fut_map = {ex.submit(process_one_sample, t): t for t in tasks}
                for fut in as_completed(fut_map):
                    t = fut_map[fut]
                    try:
                        res = fut.result()
                    except Exception as exc:
                        res = {
                            "order_idx": t[0],
                            "sample": t[1],
                            "group": t[3],
                            "ok": False,
                            "warnings": [f"Warning: exception while processing sample {t[1]}: {exc}"],
                        }
                    results[res["order_idx"]] = res
                    for w in res["warnings"]:
                        print(w, file=sys.stderr, flush=True)
                    if res["ok"]:
                        print(
                            f"[Done] {res['sample']} (group={res['group']}) | denom({res['denom_mode']})={res['denom']} | "
                            f"bed_overlap_fragments={res['bed_total']} | bed_in_bins_fragments={res['bed_range']}",
                            file=sys.stderr,
                            flush=True,
                        )

        ordered_ok: list[dict] = []
        for order_idx, _, _, _ in entries:
            res = results[order_idx]
            if res["ok"]:
                ordered_ok.append(res)
            else:
                failed += 1

        if not ordered_ok:
            print("Error: no samples completed successfully.", file=sys.stderr, flush=True)
            sys.stdout.flush()
            sys.stderr.flush()
            return 1

        sample_names = [r["sample"] for r in ordered_ok]
        sample_groups = [r["group"] for r in ordered_ok]

        # Build ordered groups and determine two-group comparison pair
        seen_groups: list[str] = []
        group_to_idxs: dict[str, list[int]] = {}
        for i, g in enumerate(sample_groups):
            if g not in group_to_idxs:
                seen_groups.append(g)
                group_to_idxs[g] = []
            group_to_idxs[g].append(i)

        compare_pair: tuple[str, str] | None = None
        if contrast_req is not None:
            g1, g2 = contrast_req
            if g1 in group_to_idxs and g2 in group_to_idxs:
                compare_pair = (g1, g2)
                ordered_group_names = [g1, g2] + [g for g in seen_groups if g not in (g1, g2)]
            else:
                ordered_group_names = seen_groups
                print(
                    f"Warning: --contrast group(s) missing after sample filtering ({g1}, {g2}); "
                    "skipping log2FC and t-test columns.",
                    file=sys.stderr,
                    flush=True,
                )
        elif len(seen_groups) == 2:
            compare_pair = (seen_groups[0], seen_groups[1])
            ordered_group_names = seen_groups
        else:
            ordered_group_names = seen_groups
            print(
                f"Warning: found {len(seen_groups)} group(s) ({','.join(seen_groups)}); "
                "log2FC and t-test columns require exactly 2 groups (or pass --contrast GROUP1,GROUP2). "
                "Outputting per-group n/mean/std only.",
                file=sys.stderr,
                flush=True,
            )

        if compare_pair is not None:
            test_name = "Student's t-test (equal_var)" if args.equal_var else "Welch's t-test (unequal_var)"
            print(
                f"Comparison: {compare_pair[0]} vs {compare_pair[1]} "
                f"(positive log2FC = higher in {compare_pair[0]}) | Test: {test_name}",
                file=sys.stderr,
                flush=True,
            )

        group_indices = [(g, group_to_idxs[g]) for g in ordered_group_names]

        if args.stats_out:
            parent = os.path.dirname(args.stats_out)
            if parent:
                os.makedirs(parent, exist_ok=True)
            with open(args.stats_out, "w", encoding="utf-8") as sfh:
                sfh.write(
                    "sample\tgroup\tdenom_mode\tdenom_fragments\tbed_overlap_fragments\tbed_in_bins_fragments\n"
                )
                for res in ordered_ok:
                    sfh.write(
                        f"{res['sample']}\t{res['group']}\t{res['denom_mode']}\t{res['denom']}\t"
                        f"{res['bed_total']}\t{res['bed_range']}\n"
                    )
                sfh.flush()

        for m_idx, (m_name, m_fmt) in enumerate(metric_specs):
            out_path = f"{args.prefix}.{m_name}.tsv"
            m_sample_paths = [r["metric_col_paths"][m_idx] for r in ordered_ok]
            write_metric_output(
                out_path=out_path,
                base_cols_path=base_cols_path,
                sample_col_paths=m_sample_paths,
                sample_names=sample_names,
                group_indices=group_indices,
                compare_pair=compare_pair,
                val_fmt=m_fmt,
                fc_pseudocount=args.fc_pseudocount,
                equal_var=args.equal_var,
                tmp_dir=tmp_dir,
                metric_tag=f"metric_{m_idx}",
                num_regions=num_regions,
            )
            written_files.append(out_path)

    processed = len(ordered_ok)
    print(f"Finished: {processed} succeeded, {failed} failed.", file=sys.stderr, flush=True)
    print("Output files written:", file=sys.stderr, flush=True)
    for wf in written_files:
        print(f"  {wf}", file=sys.stderr, flush=True)
    if args.stats_out:
        print(f"Denominator stats written to: {args.stats_out}", file=sys.stderr, flush=True)

    exit_code = 1 if failed > 0 else 0
    sys.stdout.flush()
    sys.stderr.flush()
    if args.fast_exit:
        os._exit(exit_code)
    return exit_code


if __name__ == "__main__":
    sys.exit(main())

