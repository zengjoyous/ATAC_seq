#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import re

def infer_pairs(files: list[Path]) -> list[tuple[Path, Path]]:
    r1_map: dict[str, Path] = {}
    r2_map: dict[str, Path] = {}
    for p in files:
        stem = p.name
        if re.search(r"(_R?1|_1)(?=\.fastq|\.fq|\.gz)", stem):
            key = re.sub(r"(_R?1|_1)(?=\.fastq|\.fq|\.gz)", "", stem)
            r1_map[key] = p
        elif re.search(r"(_R?2|_2)(?=\.fastq|\.fq|\.gz)", stem):
            key = re.sub(r"(_R?2|_2)(?=\.fastq|\.fq|\.gz)", "", stem)
            r2_map[key] = p
    if len(r1_map) != len(r2_map):
        raise SystemExit(f"Unequal read counts: {len(r1_map)} R1 vs {len(r2_map)} R2")
    pairs: list[tuple[Path, Path]] = []
    for key in sorted(r1_map):
        if key not in r2_map:
            raise SystemExit(f"Missing R2 for {r1_map[key].name}")
        pairs.append((r1_map[key], r2_map[key]))
    return pairs

def main() -> int:
    parser = argparse.ArgumentParser(description="Build samples.tsv from FASTQ files")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--condition", required=True)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    files = sorted(input_dir.glob("*.fastq.gz"))
    if not files:
        raise SystemExit(f"No fastq.gz found in {input_dir}")
    pairs = infer_pairs(files)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tcondition\tread1\tread2\n")
        for idx, (r1, r2) in enumerate(pairs, start=1):
            sample_id = f"{args.sample_id}_rep{idx}"
            handle.write(f"{sample_id}\t{args.condition}\t{r1}\t{r2}\n")
    print(f"Wrote {out}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())