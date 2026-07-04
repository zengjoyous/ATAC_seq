#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
from _bootstrap import *  # noqa: F401,F403
from config import load_config, load_samples
from stages import stage_adapter_trim

def main() -> int:
    parser = argparse.ArgumentParser(description="ATAC-seq adapter trimming stage")
    parser.add_argument("--config", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--emit-shell")
    args = parser.parse_args()

    cfg = load_config(args.config)
    samples = load_samples(args.samples)
    commands = [
        "set -euo pipefail",
        f'mkdir -p "{cfg.output_dir}"',
    ]
    for sample in samples:
        commands.extend(stage_adapter_trim(cfg, sample))

    if args.emit_shell:
        path = Path(args.emit_shell)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("#!/usr/bin/env bash\n" + "\n".join(commands) + "\n", encoding="utf-8")
        path.chmod(0o755)
        print(f"Wrote shell script to {path}")
        return 0
    print("\n".join(commands))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
