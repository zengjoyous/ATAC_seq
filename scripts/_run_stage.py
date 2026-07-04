from __future__ import annotations
from pathlib import Path
from _bootstrap import ROOT  # noqa: F401
from config import load_config, load_samples

def run_stage(stage_name: str, build_stage_func, config: str, samples: str, emit_shell: str | None = None) -> int:
    """通用单阶段执行器，build_stage_func 接收 (cfg, sample) 单样本参数"""
    cfg = load_config(config)
    sample_list = load_samples(samples)
    commands = ["set -euo pipefail", f'echo "Running stage: {stage_name}"']
    commands.append(f'mkdir -p "{cfg.output_dir}"')
    for sample in sample_list:
        commands.extend(build_stage_func(cfg, sample))
    commands.append(f'echo "Stage {stage_name} completed"')

    if emit_shell:
        path = Path(emit_shell)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("#!/usr/bin/env bash\n" + "\n".join(commands) + "\n", encoding="utf-8")
        path.chmod(0o755)
        print(f"Wrote shell script to {path}")
        return 0
    print("\n".join(commands))
    return 0