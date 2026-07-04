from __future__ import annotations
from pathlib import Path
from typing import List
from config import PipelineConfig, SampleConfig
from layout import project_dirs, sample_dirs
from stages import (
    stage_adapter_trim,
    stage_alignment,
    stage_annotation,
    stage_coverage,
    stage_finalize,
    stage_filtering,
    stage_motif,
    stage_peaks,
    stage_qc,
    stage_qc_reports,
    stage_visualization,
)

def _mkdir_commands(paths: list[Path]) -> list[str]:
    return [f'mkdir -p "{path}"' for path in paths]

def build_pipeline_commands(cfg: PipelineConfig, samples: List[SampleConfig]) -> List[str]:
    commands: List[str] = [
        "set -euo pipefail",
        "ulimit -n 4096 || true",
    ]
    commands.extend(_mkdir_commands(project_dirs(cfg)))
    for sample in samples:
        commands.append(f'echo "Processing {sample.sample_id} ({sample.condition})"')
        commands.extend(stage_adapter_trim(cfg, sample))
        commands.extend(stage_qc(cfg, sample))
        commands.extend(stage_alignment(cfg, sample))
        commands.extend(stage_filtering(cfg, sample))
        commands.extend(stage_peaks(cfg, sample))
        commands.extend(stage_coverage(cfg, sample))
        commands.extend(stage_qc_reports(cfg, sample))
        commands.extend(stage_annotation(cfg, sample))
        commands.extend(stage_motif(cfg, sample))
        commands.extend(stage_finalize(cfg, sample))
    commands.extend(stage_visualization(cfg, samples))
    commands.append('echo "Pipeline completed"')
    return commands

__all__ = [
    "build_pipeline_commands",
    "sample_dirs",
]
