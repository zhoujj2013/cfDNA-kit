#!/usr/bin/env python3
"""Calculate CPM of cfDNA paired fragments across target chromosomes (e.g., chrM) and fragment length bins."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
import os
import re
import shutil
import subprocess
import sys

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
# Use a single thread for indexed fetch when target chromosomes total < 50 Mb (e.g., chrM)
# to reduce htslib thread-pool creation/destruction overhead
SMALL_TARGET_BP = 50_000_000


def parse_args() -> argparse.Namespace:
    epilog = """\
Input file format example:
  # bam.lst (col 1: sample name, col 2: BAM path; tab- or space-delimited)
  SampleA  /data/cfdna/SampleA.dedup.bam
  SampleB  /data/cfdna/SampleB.dedup.bam

Usage examples:
  # 1) Default: 5 bins across 50-300 bp on chrM; denominator = genome-wide valid fragments
  python3 %(prog)s bam.lst -o chrM_len_cpm.tsv --min-mapq 30

  # 2) Custom short-fragment bins on chrM with multi-sample parallelism
  python3 %(prog)s bam.lst \\
    -o chrM_custom_cpm.tsv \\
    --target-chrs chrM \\
    --bins "40-80,81-120,121-160,161-200,201-300" \\
    --min-mapq 30 \\
    --workers 4 --threads 4

  # 3) Length distribution normalized within chrM itself (typically seconds when indexed)
  python3 %(prog)s bam.lst \\
    -o chrM_internal_cpm.tsv \\
    --target-chrs chrM \\
    --denom target \\
    --min-mapq 30

  # 4) Other target chromosomes (merged across multiple contigs, e.g., chr1 and chr2)
  python3 %(prog)s bam.lst \\
    -o chr1_2_cpm.tsv \\
    --target-chrs chr1,chr2 \\
    --bins "50-150,151-220,221-350" \\
    --denom genome

  # 5) Autosomes-only denominator (exclude chrM/chrX/chrY) for chrM relative to nuclear genome
  python3 %(prog)s bam.lst \\
    -o chrM_vs_auto_cpm.tsv \\
    --target-chrs chrM \\
    --denom genome \\
    --exclude-chrs chrM,chrX,chrY \\
    --min-mapq 30

  # 6) Genome-wide counting while enforcing MAPQ >= 30 on both mates
  python3 %(prog)s bam.lst \\
    -o genome_len_cpm.tsv \\
    --target-chrs all \\
    --exclude-chrs chrM,MT \\
    --min-mapq 30 \\
    --check-mate-mapq

  # 7) Optional workaround if process teardown occasionally hangs on your cluster
  python3 %(prog)s bam.lst \\
    -o chrM_vs_auto_cpm.tsv \\
    --target-chrs chrM \\
    --denom genome \\
    --exclude-chrs chrM,chrX,chrY \\
    --min-mapq 30 \\
    --fast-exit
"""

    parser = argparse.ArgumentParser(
        description=(
            "Calculate CPM of cfDNA paired fragments across specified chromosomes (or the whole genome)\n"
            "and fragment length bins. Output has one row per sample and one column per length bin."
        ),
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "bam_list",
        help="Path to bam.lst (col 1: sample name, col 2: BAM path; tab- or space-delimited; blank lines and # comments ignored)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output TSV path (writes to stdout if omitted)",
    )
    parser.add_argument(
        "--target-chrs",
        default="chrM",
        help="Comma-separated target chromosomes; use 'all' for the whole genome (default: %(default)s)",
    )
    parser.add_argument(
        "--bins",
        default="50-100,101-150,151-200,201-250,251-300",
        help="Comma-separated length bins as start-end (default: %(default)s)",
    )
    parser.add_argument(
        "--denom",
        choices=("genome", "target", "range"),
        default="genome",
        help=(
            "CPM denominator mode (default: %(default)s): "
            "genome=valid fragments genome-wide; "
            "target=valid fragments on target chromosome(s); "
            "range=valid fragments on target chromosome(s) falling within --bins"
        ),
    )
    parser.add_argument(
        "--exclude-chrs",
        default="",
        help="Comma-separated chromosomes to exclude from denominator/counts when --denom genome or --target-chrs all (e.g., chrM,MT)",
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
        help="Minimum mapping quality MAPQ (default: %(default)s; 20 or 30 is commonly used for chrM/cfDNA)",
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
        "--fast-exit",
        action="store_true",
        help="Exit via os._exit() after closing output files, reaping workers, and flushing stdout/stderr to avoid atexit hangs",
    )
    return parser.parse_args()


def parse_bins(bins_str: str) -> tuple[list[tuple[int, int]], list[str]]:
    bins_list: list[tuple[int, int]] = []
    headers: list[str] = []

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
        bins_list.append((lo, hi))
        headers.append(f"CPM_{lo}_{hi}")

    if not bins_list:
        raise ValueError("--bins cannot be empty.")
    return bins_list, headers


def parse_chr_list(chr_str: str) -> list[str]:
    result: list[str] = []
    seen: set[str] = set()
    for raw in chr_str.split(","):
        chrom = raw.strip()
        if chrom and chrom not in seen:
            seen.add(chrom)
            result.append(chrom)
    return result


def parse_target_chrs(target_str: str) -> tuple[bool, list[str], str]:
    targets = parse_chr_list(target_str)
    if not targets:
        raise ValueError("--target-chrs cannot be empty.")
    if len(targets) == 1 and targets[0].lower() == "all":
        return True, [], "all"
    return False, targets, ",".join(targets)


def parse_bam_list(bam_list_path: str) -> tuple[list[tuple[int, str, str]], list[str]]:
    if not os.path.isfile(bam_list_path):
        raise FileNotFoundError(f"bam.lst not found: {bam_list_path}")

    entries: list[tuple[int, str, str]] = []
    warnings: list[str] = []
    seen_samples: set[str] = set()

    with open(bam_list_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n").lstrip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 2:
                warnings.append(f"Warning: skipping malformed line: {raw.rstrip()}")
                continue

            sample, bam_path = parts[0].strip(), parts[1].strip()
            if not sample or not bam_path:
                warnings.append(f"Warning: skipping malformed line: {raw.rstrip()}")
                continue
            if sample in seen_samples:
                warnings.append(f"Warning: duplicate sample name detected, skipping: {sample}")
                continue
            if not os.path.isfile(bam_path):
                warnings.append(f"Warning: BAM file not found ({sample}): {bam_path}")
                continue

            seen_samples.add(sample)
            entries.append((len(entries), sample, bam_path))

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


def count_valid_fragments_via_samtools(
    samtools_bin: str,
    bam_path: str,
    threads: int,
    req_flags: int,
    excl_flags: int,
    min_mapq: int,
    contigs: list[str] | None = None,
) -> int:
    """Count fragments in an isolated samtools subprocess to avoid repeated in-process pysam.view thread-pool creation and C global state issues."""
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


def process_one_sample(task: tuple) -> dict:
    (
        order_idx,
        sample,
        bam_path,
        target_is_all,
        target_chrs,
        bins_list,
        denom_mode,
        exclude_chrs,
        threads,
        min_mapq,
        check_mate_mapq,
        req_flags,
        excl_flags,
        samtools_bin,
    ) = task

    warnings: list[str] = []
    nb = len(bins_list)
    lo_arr = [b[0] for b in bins_list]
    hi_arr = [b[1] for b in bins_list]
    use_mate_mq = check_mate_mapq and min_mapq > 0
    has_proper_flag = (req_flags & 2) != 0

    # 1) Open the BAM single-threaded to check header and index, then close immediately
    #    so no BAM handle/thread pool stays open while the samtools subprocess runs.
    excl_found: list[str] = []
    excl_miss: list[str] = []
    excl_tids: set[int] = set()
    found_chrs: list[str] = []
    found_tids: set[int] = set()
    contig_tids: dict[str, int] = {}
    target_bp = 0

    try:
        with pysam.AlignmentFile(bam_path, "rb") as af:
            sq_lengths = dict(zip(af.references, af.lengths))
            sq_set = set(sq_lengths.keys())

            for c in exclude_chrs:
                if c in sq_set:
                    tid = af.get_tid(c)
                    if tid >= 0:
                        excl_found.append(c)
                        excl_tids.add(tid)
                else:
                    excl_miss.append(c)

            if excl_miss and (denom_mode == "genome" or target_is_all):
                warnings.append(
                    f"Warning: EXCLUDE_CHRS [{','.join(excl_miss)}] not found in header for sample {sample}"
                )

            missing_chrs: list[str] = []
            if target_is_all:
                target_label = "all"
            else:
                for c in target_chrs:
                    if c in sq_set:
                        tid = af.get_tid(c)
                        if tid >= 0:
                            found_chrs.append(c)
                            found_tids.add(tid)
                            contig_tids[c] = tid
                            target_bp += sq_lengths[c]
                        else:
                            missing_chrs.append(c)
                    else:
                        missing_chrs.append(c)

                if missing_chrs:
                    hint = suggest_chr_hints(missing_chrs, sq_set)
                    miss_csv = ",".join(missing_chrs)
                    if hint:
                        warnings.append(
                            f"Warning: [{miss_csv}] not found in header for sample {sample} (did you mean: {hint}?)"
                        )
                    else:
                        warnings.append(
                            f"Warning: [{miss_csv}] not found in header for sample {sample}"
                        )

                if not found_chrs:
                    warnings.append(
                        f"Warning: no matching target chromosomes found for sample {sample}; skipping."
                    )
                    return {
                        "order_idx": order_idx,
                        "sample": sample,
                        "ok": False,
                        "warnings": warnings,
                    }
                target_label = ",".join(found_chrs)

            has_index = af.has_index()
    except (OSError, ValueError) as exc:
        return {
            "order_idx": order_idx,
            "sample": sample,
            "ok": False,
            "warnings": [f"Warning: failed to open BAM file ({sample}): {bam_path} ({exc})"],
        }

    # 2) Decide whether to use indexed fetch; for proper pairs without mate MQ check,
    #    compute the denominator quickly with an isolated samtools view -c subprocess.
    use_index_fetch = False
    ext_denom: int | None = None

    if not target_is_all:
        if has_index:
            if denom_mode in ("target", "range"):
                use_index_fetch = True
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
                    use_index_fetch = True
                except (RuntimeError, ValueError, OSError) as exc:
                    warnings.append(
                        f"Note: samtools view counting failed for sample {sample} ({exc}); "
                        "falling back to single-pass sequential scan."
                    )
                    use_index_fetch = False
                    ext_denom = None
        else:
            warnings.append(
                f"Note: no index (.bai/.csi) detected for {bam_path}; running single-pass "
                "sequential scan (run samtools index to speed up)."
            )

    # 3) Use a single thread for indexed fetch on small target chromosomes to reduce htslib thread-pool overhead.
    fetch_threads = 1 if (use_index_fetch and target_bp < SMALL_TARGET_BP) else threads

    cnt = [0] * nb
    genome_total = 0
    target_total = 0
    in_range = 0
    missing_mq_cnt = 0
    need_genome_scan_cnt = ext_denom is None and denom_mode == "genome"

    def consume_iter(read_iter, expected_tid: int | None) -> None:
        nonlocal genome_total, target_total, in_range, missing_mq_cnt
        for read in read_iter:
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
            if expected_tid is not None and tid != expected_tid:
                continue

            tlen = read.template_length
            if tlen < 0:
                tlen = -tlen
            if tlen == 0:
                continue

            if target_is_all:
                if tid in excl_tids:
                    continue
                genome_total += 1
                in_target = True
            else:
                if need_genome_scan_cnt and tid not in excl_tids:
                    genome_total += 1
                in_target = True if expected_tid is not None else (tid in found_tids)

            if in_target:
                target_total += 1
                matched = False
                for j in range(nb):
                    if lo_arr[j] <= tlen <= hi_arr[j]:
                        cnt[j] += 1
                        matched = True
                if matched:
                    in_range += 1

    try:
        with pysam.AlignmentFile(bam_path, "rb", threads=fetch_threads) as af:
            if use_index_fetch:
                for contig in found_chrs:
                    c_tid = contig_tids[contig]
                    consume_iter(af.fetch(contig), c_tid)
            else:
                consume_iter(af.fetch(until_eof=True), None)
    except (OSError, ValueError) as exc:
        warnings.append(f"Warning: failed to scan BAM ({sample}): {bam_path} ({exc})")
        return {
            "order_idx": order_idx,
            "sample": sample,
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
    elif denom_mode == "target":
        denom = target_total
    else:
        denom = in_range

    if denom == 0:
        cpm_fields = ["NA"] * nb
    else:
        scale = 1_000_000.0 / denom
        cpm_fields = [f"{c * scale:.4f}" for c in cnt]

    row = "\t".join([sample, target_label, str(target_total), str(denom), *cpm_fields])

    return {
        "order_idx": order_idx,
        "sample": sample,
        "ok": True,
        "warnings": warnings,
        "row": row,
        "target_total": target_total,
        "denom": denom,
    }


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

    try:
        bins_list, bin_headers = parse_bins(args.bins)
        target_is_all, target_chrs, target_norm = parse_target_chrs(args.target_chrs)
        exclude_chrs = parse_chr_list(args.exclude_chrs)
        entries, list_warnings = parse_bam_list(args.bam_list)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr, flush=True)
        return 1

    for w in list_warnings:
        print(w, file=sys.stderr, flush=True)
    failed = len(list_warnings)

    if not entries:
        print("Error: no valid samples found in bam.lst.", file=sys.stderr, flush=True)
        return 1

    need_samtools = (
        args.denom == "genome"
        and not target_is_all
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

    header = "\t".join(["sample", "target_chrs", "target_fragments", "denom_fragments", *bin_headers])
    tasks = [
        (
            order_idx,
            sample,
            bam_path,
            target_is_all,
            target_chrs,
            bins_list,
            args.denom,
            exclude_chrs,
            args.threads,
            args.min_mapq,
            args.check_mate_mapq,
            args.req_flags,
            args.excl_flags,
            samtools_bin,
        )
        for order_idx, sample, bam_path in entries
    ]

    results: dict[int, dict] = {}
    if args.workers == 1 or len(tasks) == 1:
        for t in tasks:
            print(
                f"[Processing] {t[1]} (target={target_norm}, denom={args.denom}) -> {t[2]}",
                file=sys.stderr,
                flush=True,
            )
            res = process_one_sample(t)
            results[res["order_idx"]] = res
            for w in res["warnings"]:
                print(w, file=sys.stderr, flush=True)
            if res["ok"]:
                print(
                    f"      [{res['sample']}] target_fragments={res['target_total']} | "
                    f"denom({args.denom})={res['denom']}",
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
                        "ok": False,
                        "warnings": [f"Warning: exception while processing sample {t[1]}: {exc}"],
                    }
                results[res["order_idx"]] = res
                for w in res["warnings"]:
                    print(w, file=sys.stderr, flush=True)
                if res["ok"]:
                    print(
                        f"[Done] {res['sample']} | target_fragments={res['target_total']} | "
                        f"denom({args.denom})={res['denom']}",
                        file=sys.stderr,
                        flush=True,
                    )

    ordered_rows: list[str] = []
    for order_idx, _, _ in entries:
        res = results[order_idx]
        if res["ok"]:
            ordered_rows.append(res["row"])
        else:
            failed += 1

    if not ordered_rows:
        print("Error: no samples completed successfully.", file=sys.stderr, flush=True)
        sys.stdout.flush()
        sys.stderr.flush()
        return 1

    if args.output:
        parent = os.path.dirname(args.output)
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(args.output, "w", encoding="utf-8") as out_fh:
            out_fh.write(header + "\n")
            for row in ordered_rows:
                out_fh.write(row + "\n")
            out_fh.flush()
    else:
        sys.stdout.write(header + "\n")
        for row in ordered_rows:
            sys.stdout.write(row + "\n")

    processed = len(ordered_rows)
    print(f"Finished: {processed} succeeded, {failed} failed.", file=sys.stderr, flush=True)
    if args.output:
        print(f"Output written to: {args.output}", file=sys.stderr, flush=True)

    exit_code = 1 if failed > 0 else 0
    sys.stdout.flush()
    sys.stderr.flush()
    if args.fast_exit:
        os._exit(exit_code)
    return exit_code


if __name__ == "__main__":
    sys.exit(main())

