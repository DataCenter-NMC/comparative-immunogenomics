"""Record Slurm job resource metrics into logs/execution_summary.tsv safely."""

from __future__ import annotations

import argparse
import datetime as dt
import fcntl
import os
import re
import subprocess
from pathlib import Path

HEADER = (
    "job_id\tmilestone\tdataset\tscript\tpartition\tcpus\treq_mem_gb\t"
    "max_rss_gb\telapsed\twall_seconds\texit_code\tstate\ttimestamp_utc\n"
)


def parse_mem_to_gb(mem_str: str) -> str:
    s = mem_str.strip()
    if not s or s in {"NA", "N/A"}:
        return "NA"
    m = re.match(r"^([0-9.]+)([KMGTP]?)$", s, re.IGNORECASE)
    if not m:
        return "NA"
    val = float(m.group(1))
    unit = m.group(2).upper()
    scale = {
        "": 1.0 / (1024**3),
        "K": 1.0 / (1024**2),
        "M": 1.0 / 1024.0,
        "G": 1.0,
        "T": 1024.0,
        "P": 1024.0 * 1024.0,
    }[unit]
    return f"{val * scale:.3f}"


def query_sacct(job_id: str) -> tuple[str, str, str]:
    """Query sacct on discovery8 for MaxRSS, Elapsed, State if available."""
    if not job_id or job_id.startswith("local_"):
        return "NA", "NA", "NA"
    try:
        cmd = [
            "sacct",
            "-M",
            "discovery8",
            "-j",
            str(job_id),
            "--format=JobIDRaw,MaxRSS,Elapsed,State",
            "--parsable2",
            "--noheader",
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
        if res.returncode != 0 or not res.stdout.strip():
            return "NA", "NA", "NA"
        max_rss_gb = "NA"
        elapsed = "NA"
        state = "NA"
        best_rss_val = -1.0
        for line in res.stdout.strip().splitlines():
            parts = line.split("|")
            if len(parts) < 4:
                continue
            _, rss, elap, st = parts[:4]
            if elap and elapsed == "NA":
                elapsed = elap
            if st and state == "NA":
                state = st
            parsed = parse_mem_to_gb(rss)
            if parsed != "NA" and float(parsed) > best_rss_val:
                best_rss_val = float(parsed)
                max_rss_gb = parsed
        return max_rss_gb, elapsed, state
    except Exception:
        return "NA", "NA", "NA"


def format_hms(seconds: int) -> str:
    h = seconds // 3600
    m = (seconds % 3600) // 60
    s = seconds % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


def reconcile_tsv(tsv_path: Path) -> None:
    """Backfill max_rss_gb and elapsed from sacct for completed jobs where sacct lagged at exit."""
    if not tsv_path.exists():
        return
    lines = tsv_path.read_text(encoding="utf-8").splitlines(keepends=True)
    if len(lines) <= 1:
        return
    header = lines[0]
    new_lines = [header]
    changed = False
    for line in lines[1:]:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 13 and parts[7] == "NA" and not parts[0].startswith("local_"):
            rss, elap, _ = query_sacct(parts[0])
            if rss != "NA":
                parts[7] = rss
                changed = True
            if elap != "NA" and parts[8] == "NA":
                parts[8] = elap
                changed = True
        new_lines.append("\t".join(parts) + "\n")
    if changed:
        tsv_path.write_text("".join(new_lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reconcile", action="store_true")
    parser.add_argument("--job-id", default="")
    parser.add_argument("--milestone", default="UNKNOWN")
    parser.add_argument("--dataset", default="BOTH")
    parser.add_argument("--script", default="unknown")
    parser.add_argument("--partition", default="standard")
    parser.add_argument("--cpus", default="8")
    parser.add_argument("--req-mem-gb", default="64.00")
    parser.add_argument("--max-rss-gb", default="NA")
    parser.add_argument("--wall-seconds", type=int, default=0)
    parser.add_argument("--exit-code", type=int, default=0)
    parser.add_argument("--state", default="COMPLETED")
    default_repo = Path(os.environ.get("REPO_ROOT", str(Path(__file__).resolve().parents[2])))
    default_scratch = Path(os.environ.get("SCRATCH_ROOT", str(default_repo / "work")))
    parser.add_argument(
        "--output",
        default=str(default_repo / "logs" / "execution_summary.tsv"),
    )
    args = parser.parse_args()

    out_path = Path(args.output)
    lock_path = default_scratch / "logs" / ".execution_summary.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)

    if args.reconcile:
        with open(lock_path, "w") as lock_fh:
            fcntl.flock(lock_fh, fcntl.LOCK_EX)
            reconcile_tsv(out_path)
            fcntl.flock(lock_fh, fcntl.LOCK_UN)
        return

    if not args.job_id:
        parser.error("--job-id is required unless --reconcile is set")

    sacct_rss, sacct_elapsed, _ = query_sacct(args.job_id)
    max_rss = args.max_rss_gb if args.max_rss_gb != "NA" else sacct_rss
    elapsed = sacct_elapsed if sacct_elapsed != "NA" else format_hms(args.wall_seconds)
    ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    out_path.parent.mkdir(parents=True, exist_ok=True)

    row = (
        f"{args.job_id}\t{args.milestone}\t{args.dataset}\t{args.script}\t"
        f"{args.partition}\t{args.cpus}\t{args.req_mem_gb}\t{max_rss}\t"
        f"{elapsed}\t{args.wall_seconds}\t{args.exit_code}\t{args.state}\t{ts_utc}\n"
    )

    with open(lock_path, "w") as lock_fh:
        fcntl.flock(lock_fh, fcntl.LOCK_EX)
        need_header = not out_path.exists() or out_path.stat().st_size == 0
        with open(out_path, "a", encoding="utf-8") as out_fh:
            if need_header:
                out_fh.write(HEADER)
            out_fh.write(row)
        reconcile_tsv(out_path)
        fcntl.flock(lock_fh, fcntl.LOCK_UN)


if __name__ == "__main__":
    main()
