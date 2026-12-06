#!/usr/bin/env python
"""A random sample of the records of a FASTQ stream: stdin -> stdout.

    gzip -cd reads_R1.fastq.gz | subsample_fastq.py --fastp-json s_fastp.json --paired --n 1000000 > sub_R1.fastq

Exactly `--n` records are kept (all of them when the file has no more), drawn without replacement with a fixed seed
from the record numbers 0 .. total - 1 and written in their order in the file. The total is given (`--total`) or read
from the sample's fastp report (`--fastp-json`: reads after filtering; with `--paired` half of it, the number of pairs).
The same total, n and seed give the same record numbers, so the two mates of a paired-end sample, sampled one after
the other, keep the same pairs. Used by the Centrifuge rules (`centrifuge_max_reads`).
"""
from __future__ import annotations

import argparse
import json
import random
import sys

SEED = 1


def total_from_fastp(path: str, paired: bool) -> int:
    with open(path, encoding="utf-8") as fh:
        reads = int(json.load(fh)["summary"]["after_filtering"]["total_reads"])
    return reads // 2 if paired else reads


def chosen(total: int, n: int, seed: int = SEED) -> list:
    """Sorted record numbers to keep: all of them when n >= total."""
    if n <= 0 or n >= total:
        return list(range(total))
    return sorted(random.Random(seed).sample(range(total), n))


def subsample(src, dst, total: int, n: int, seed: int = SEED) -> int:
    """Copy the chosen records of the FASTQ stream `src` (binary) to `dst`; returns how many were written. Fails when
    the stream does not hold `total` records, since the choice was made for that number."""
    keep = chosen(total, n, seed)
    everything = len(keep) == total
    k = written = seen = 0
    while True:
        record = [src.readline() for _ in range(4)]
        if not record[0]:
            break
        if not record[3]:
            raise SystemExit("subsample_fastq: the input ends inside a record")
        if everything or (k < len(keep) and keep[k] == seen):
            dst.write(b"".join(record))
            written += 1
            k += 1
        seen += 1
    if seen != total:
        raise SystemExit(f"subsample_fastq: the input holds {seen} records, {total} were expected")
    return written


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n", type=int, required=True, help="records to keep (0: all)")
    ap.add_argument("--total", type=int, help="records in the input")
    ap.add_argument("--fastp-json", help="the sample's fastp report: the total is its reads after filtering")
    ap.add_argument("--paired", action="store_true", help="with --fastp-json: the input is one mate of a paired-end sample")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args(argv)
    if (args.total is None) == (args.fastp_json is None):
        ap.error("give --total or --fastp-json")
    total = args.total if args.total is not None else total_from_fastp(args.fastp_json, args.paired)
    written = subsample(sys.stdin.buffer, sys.stdout.buffer, total, args.n, args.seed)
    print(f"subsample_fastq: kept {written} of {total} records", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
