from __future__ import annotations
from pathlib import Path

def ensure_parent(path: str | Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)

def stage_dir(output_dir: str | Path, stage: str, sample_id: str | None = None) -> Path:
    base = Path(output_dir) / stage
    return base if sample_id is None else base / sample_id

def write_text(path: str | Path, content: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path