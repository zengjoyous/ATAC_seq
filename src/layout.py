from __future__ import annotations
from pathlib import Path
from config import PipelineConfig, SampleConfig

def sample_dirs(cfg: PipelineConfig, sample: SampleConfig) -> dict[str, Path]:
    base = cfg.output_dir
    return {
        "qc": base / "qc" / sample.sample_id,
        "trimmed": base / "trimmed" / sample.sample_id,
        "alignment": base / "alignment" / sample.sample_id,
        "filtered": base / "filtered" / sample.sample_id,
        "peaks": base / "peaks" / sample.sample_id,
        "coverage": base / "coverage" / sample.sample_id,
        "fragments": base / "fragments" / sample.sample_id,
        "fingerprint": base / "qc" / sample.sample_id / "fingerprint",
        "tss": base / "qc" / sample.sample_id / "tss",
        "logs": base / "logs" / sample.sample_id,
    }

def project_dirs(cfg: PipelineConfig) -> list[Path]:
    return [
        cfg.output_dir,
        cfg.output_dir / "qc",
        cfg.output_dir / "trimmed",
        cfg.output_dir / "alignment",
        cfg.output_dir / "filtered",
        cfg.output_dir / "peaks",
        cfg.output_dir / "coverage",
        cfg.output_dir / "fragments",
        cfg.output_dir / "annotation",
        cfg.output_dir / "motif",
        cfg.output_dir / "visualization",
        cfg.output_dir / "logs",
    ]
