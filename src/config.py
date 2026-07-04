from __future__ import annotations
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional
import csv
import yaml

@dataclass
class SampleConfig:
    sample_id: str
    condition: str
    read1: Path
    read2: Path

@dataclass
class ToolPaths:
    fastqc: str = "fastqc"
    fastp: str = "fastp"
    bowtie2: str = "bowtie2"
    samtools: str = "samtools"
    bedtools: str = "bedtools"
    macs3: str = "macs3"
    bamcoverage: str = "bamCoverage"
    compute_matrix: str = "computeMatrix"
    plot_profile: str = "plotProfile"
    plot_fingerprint: str = "plotFingerprint"
    alignmentsieve: str = "alignmentSieve"
    meme_chip: str = "meme-chip"
    rscript: str = "Rscript"

@dataclass
class PipelineConfig:
    project_name: str
    genome_name: str
    bowtie2_index: str
    genome_size: str
    genome_fasta: Optional[str] = None
    effective_genome_size: int = 0
    gtf: Optional[str] = None
    tss_bed: Optional[str] = None
    blacklist_bed: Optional[str] = None
    chrom_sizes: Optional[str] = None
    output_dir: Path = Path("output")
    tools: ToolPaths = field(default_factory=ToolPaths)
    qc_min_mapq: int = 30
    qc_fragment_max: int = 1000
    fragment_bin_size: int = 1000
    macs3_qvalue: float = 0.01
    macs3_extsize: Optional[int] = None
    alignmentsieve_threads: int = 1
    enable_adapter_trim: bool = False
    adapter_5prime: Optional[str] = None
    adapter_3prime: Optional[str] = None
    use_shifted_bam_for_peak_calling: bool = False
    remove_mito: bool = True
    mito_chr_name: str = "chrM"
    remove_duplicates: bool = True
    generate_fragment_size_qc: bool = True
    generate_fingerprint_qc: bool = True
    generate_tss_profile: bool = True
    skip_motif: bool = False
    motif_db: Optional[str] = None
    skip_annotation: bool = False
    max_peaks_for_motif: int = 500
    threads: int = 8

def _as_path(value: Any) -> Optional[str]:
    if value is None:
        return None
    return str(value)

def _as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if value is None:
        return False
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)

def load_samples(samples_tsv: str | Path) -> List[SampleConfig]:
    path = Path(samples_tsv)
    samples: List[SampleConfig] = []
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample_id", "condition", "read1", "read2"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Sample sheet missing columns: {sorted(missing)}")
        for row in reader:
            samples.append(
                SampleConfig(
                    sample_id=row["sample_id"].strip(),
                    condition=row["condition"].strip(),
                    read1=Path(row["read1"].strip()),
                    read2=Path(row["read2"].strip()),
                )
            )
    if not samples:
        raise ValueError(f"No samples found in {path}")
    return samples

def load_config(config_path: str | Path) -> PipelineConfig:
    path = Path(config_path)
    with path.open("r", encoding="utf-8") as handle:
        raw: Dict[str, Any] = yaml.safe_load(handle) or {}
    tools = ToolPaths(**(raw.get("tools") or {}))
    cfg = PipelineConfig(
        project_name=raw.get("project_name", "atacseq_project"),
        genome_name=raw.get("genome_name", "genome"),
        bowtie2_index=raw["bowtie2_index"],
        genome_fasta=_as_path(raw.get("genome_fasta")),
        genome_size=raw.get("genome_size", "hs"),
        effective_genome_size=int(raw.get("effective_genome_size", 0)),
        gtf=_as_path(raw.get("gtf")),
        tss_bed=_as_path(raw.get("tss_bed")),
        blacklist_bed=_as_path(raw.get("blacklist_bed")),
        chrom_sizes=_as_path(raw.get("chrom_sizes")),
        output_dir=Path(raw.get("output_dir", "output")),
        tools=tools,
        qc_min_mapq=int(raw.get("qc_min_mapq", 30)),
        qc_fragment_max=int(raw.get("qc_fragment_max", 1000)),
        fragment_bin_size=int(raw.get("fragment_bin_size", 1000)),
        macs3_qvalue=float(raw.get("macs3_qvalue", 0.01)),
        macs3_extsize=(
            int(raw["macs3_extsize"]) if raw.get("macs3_extsize") is not None else None
        ),
        alignmentsieve_threads=int(raw.get("alignmentsieve_threads", 2)),
        enable_adapter_trim=_as_bool(raw.get("enable_adapter_trim", False)),
        adapter_5prime=_as_path(raw.get("adapter_5prime")),
        adapter_3prime=_as_path(raw.get("adapter_3prime")),
        use_shifted_bam_for_peak_calling=_as_bool(
            raw.get("use_shifted_bam_for_peak_calling", False)
        ),
        remove_mito=_as_bool(raw.get("remove_mito", True)),
        mito_chr_name=str(raw.get("mito_chr_name", "chrM")),
        remove_duplicates=_as_bool(raw.get("remove_duplicates", True)),
        generate_fragment_size_qc=_as_bool(raw.get("generate_fragment_size_qc", True)),
        generate_fingerprint_qc=_as_bool(raw.get("generate_fingerprint_qc", True)),
        generate_tss_profile=_as_bool(raw.get("generate_tss_profile", True)),
        skip_motif=_as_bool(raw.get("skip_motif", False)),
        motif_db=_as_path(raw.get("motif_db")),
        skip_annotation=_as_bool(raw.get("skip_annotation", False)),
        max_peaks_for_motif=int(raw.get("max_peaks_for_motif", 500)),
        threads=int(raw.get("threads", 8)),
    )

    need_effective_size = cfg.generate_fingerprint_qc or cfg.generate_tss_profile
    if need_effective_size and cfg.effective_genome_size <= 0:
        raise ValueError(
            "effective_genome_size must be set to a positive integer "
            "when fingerprint QC or TSS profile is enabled. "
            "For hg38, use 2913022398; for mm10, use 2652783500."
        )

    if not cfg.skip_motif and cfg.motif_db is None:
        raise ValueError(
            "motif_db path must be configured when motif analysis is enabled. "
            "Provide a MEME-format database file (e.g. JASPAR CORE)."
        )

    if not cfg.skip_motif and cfg.genome_fasta is None:
        raise ValueError(
            "genome_fasta path must be configured when motif analysis is enabled. "
            "It is required to extract peak sequences before running meme-chip."
        )

    if not cfg.skip_motif and cfg.chrom_sizes is None:
        raise ValueError(
            "chrom_sizes path must be configured when motif analysis is enabled. "
            "It is required to build fixed-width summit windows safely."
        )

    return cfg
