from __future__ import annotations
import argparse
from pathlib import Path
from config import load_config, load_samples
from pipeline import build_pipeline_commands

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="ATAC-seq pipeline command generator")
    parser.add_argument("--config", required=True, help="Path to YAML config")
    parser.add_argument("--samples", required=True, help="Path to sample TSV")
    parser.add_argument("--dry-run", action="store_true", help="Print commands only")
    parser.add_argument(
        "--emit-shell",
        help="Write a runnable shell script to this path",
    )
    return parser.parse_args()

def main() -> int:
    args = parse_args()
    cfg = load_config(args.config)
    samples = load_samples(args.samples)
    commands = build_pipeline_commands(cfg, samples)
    if args.dry_run:
        print("\n".join(commands))
        return 0
    if args.emit_shell:
        path = Path(args.emit_shell)
        path.parent.mkdir(parents=True, exist_ok=True)
        content = "#!/usr/bin/env bash\n" + "\n".join(commands) + "\n"
        path.write_text(content, encoding="utf-8")
        path.chmod(0o755)
        print(f"Wrote shell script to {path}")
        return 0
    print("\n".join(commands))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())