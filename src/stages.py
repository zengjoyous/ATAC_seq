from __future__ import annotations
from pathlib import Path
from typing import List
from config import PipelineConfig, SampleConfig
from layout import sample_dirs

def stage_header(title: str, sample_id: str) -> List[str]:
    return [
        f'echo "[$(date +%F\\ %T)] [{sample_id}] {title} START"',
        f'echo "[$(date +%F\\ %T)] [{sample_id}] running..."',
    ]

def stage_footer(title: str, sample_id: str) -> List[str]:
    return [f'echo "[$(date +%F\\ %T)] [{sample_id}] {title} DONE"']

def stage_mkdirs(*paths: Path) -> List[str]:
    return [f'mkdir -p "{path}"' for path in paths]

def sample_reads_for_alignment(cfg: PipelineConfig, sample: SampleConfig) -> tuple[Path, Path]:
    dirs = sample_dirs(cfg, sample)
    if not cfg.enable_adapter_trim:
        return sample.read1, sample.read2
    return (
        dirs["trimmed"] / f"{sample.sample_id}.R1.trimmed.fastq.gz",
        dirs["trimmed"] / f"{sample.sample_id}.R2.trimmed.fastq.gz",
    )

def stage_qc(cfg: PipelineConfig, sample: SampleConfig, include_trimmed: bool = True) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    raw_fastqc_dir = dirs["qc"] / "raw_fastqc"
    trimmed_fastqc_dir = dirs["qc"] / "trimmed_fastqc"
    commands = stage_mkdirs(dirs["qc"], dirs["logs"], raw_fastqc_dir)
    commands += stage_header("FastQC", sample_id)
    commands.append(
        f'{cfg.tools.fastqc} -t {cfg.threads} -o "{raw_fastqc_dir}" '
        f'"{sample.read1}" "{sample.read2}" > "{dirs["logs"]}/{sample_id}.raw_fastqc.log" 2>&1'
    )
    if include_trimmed and cfg.enable_adapter_trim:
        trimmed_r1, trimmed_r2 = sample_reads_for_alignment(cfg, sample)
        commands.extend(stage_mkdirs(trimmed_fastqc_dir))
        commands.append(
            f'if [ -s "{trimmed_r1}" ] && [ -s "{trimmed_r2}" ]; then '
            f'{cfg.tools.fastqc} -t {cfg.threads} -o "{trimmed_fastqc_dir}" '
            f'"{trimmed_r1}" "{trimmed_r2}" > "{dirs["logs"]}/{sample_id}.trimmed_fastqc.log" 2>&1; '
            f'else '
            f'echo "[{sample_id}] Trimmed FASTQ missing; run 00_trim before 01_qc" '
            f'| tee "{dirs["logs"]}/{sample_id}.trimmed_fastqc.log"; '
            f'fi'
        )
    commands += stage_footer("FastQC", sample_id)
    return commands

def stage_adapter_trim(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    trimmed_r1, trimmed_r2 = sample_reads_for_alignment(cfg, sample)
    html = dirs["trimmed"] / f"{sample_id}.fastp.html"
    json = dirs["trimmed"] / f"{sample_id}.fastp.json"
    commands = stage_mkdirs(dirs["trimmed"], dirs["logs"])
    commands += stage_header("Adapter trimming", sample_id)

    if not cfg.enable_adapter_trim:
        commands.append(f'echo "[{sample_id}] Adapter trimming disabled"')
        commands += stage_footer("Adapter trimming", sample_id)
        return commands

    commands.append(f'rm -f "{trimmed_r1}" "{trimmed_r2}" "{html}" "{json}"')
    commands.append(
        f'{cfg.tools.fastp} -i "{sample.read1}" -I "{sample.read2}" '
        f'-o "{trimmed_r1}" -O "{trimmed_r2}" '
        f'--detect_adapter_for_pe --thread {cfg.threads} '
        f'--html "{html}" --json "{json}" '
        f'> "{dirs["logs"]}/{sample_id}.fastp.log" 2>&1'
    )
    commands += stage_footer("Adapter trimming", sample_id)
    return commands

def stage_alignment(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    out_bam = dirs["alignment"] / f"{sample_id}.sorted.bam"
    read1, read2 = sample_reads_for_alignment(cfg, sample)
    commands = stage_mkdirs(dirs["alignment"], dirs["logs"])
    commands += stage_header("Alignment", sample_id)
    if cfg.enable_adapter_trim:
        commands.append(
            f'if [ ! -s "{read1}" ] || [ ! -s "{read2}" ]; then '
            f'echo "[{sample_id}] Trimmed FASTQ missing; run 00_trim before 02_align_filter" >&2; '
            f'exit 1; '
            f'fi'
        )
    commands.append(f'rm -f "{out_bam}" "{out_bam}".tmp.*')
    commands.append(
        f'{cfg.tools.bowtie2} -x "{cfg.bowtie2_index}" -1 "{read1}" -2 "{read2}" '
        f'--very-sensitive -X 2000 -p {cfg.threads} 2> "{dirs["logs"]}/{sample_id}.bowtie2.log" | '
        f'{cfg.tools.samtools} view -bS - | {cfg.tools.samtools} sort -@ {cfg.threads} -o "{out_bam}"'
    )
    commands.append(f'{cfg.tools.samtools} index "{out_bam}"')
    commands.append(f'{cfg.tools.samtools} flagstat "{out_bam}" > "{dirs["logs"]}/{sample_id}.flagstat.txt"')
    commands += stage_footer("Alignment", sample_id)
    return commands

def stage_filtering(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    out_bam = dirs["alignment"] / f"{sample_id}.sorted.bam"
    filtered_bam = dirs["filtered"] / f"{sample_id}.filtered.bam"
    fragment_bam = dirs["filtered"] / f"{sample_id}.fragment_filtered.bam"
    name_sorted_bam = dirs["filtered"] / f"{sample_id}.name_sorted.bam"
    fixmate_bam = dirs["filtered"] / f"{sample_id}.fixmate.bam"
    coord_bam = dirs["filtered"] / f"{sample_id}.coord.bam"
    dedup_bam = dirs["filtered"] / f"{sample_id}.dedup.bam"
    no_mito_bam = dirs["filtered"] / f"{sample_id}.no_mito.bam"
    pre_shift_bam = dirs["filtered"] / f"{sample_id}.pre_shifted.bam"
    tmp_shifted = dirs["filtered"] / f"{sample_id}.tmp_shifted.bam"
    shifted_bam = dirs["filtered"] / f"{sample_id}.shifted.bam"

    commands: List[str] = stage_mkdirs(dirs["filtered"], dirs["logs"])
    commands += stage_header("Filtering", sample_id)
    commands.append(
        f'rm -f "{filtered_bam}" "{fragment_bam}" "{name_sorted_bam}" "{fixmate_bam}" '
        f'"{coord_bam}" "{dedup_bam}" "{no_mito_bam}" "{pre_shift_bam}" '
        f'"{tmp_shifted}" "{shifted_bam}"'
    )
    commands.append(
        f'{cfg.tools.samtools} view -@ {cfg.threads} -b -q {cfg.qc_min_mapq} -f 2 -F 1804 "{out_bam}" | '
        f'{cfg.tools.samtools} sort -@ {cfg.threads} -o "{filtered_bam}"'
    )
    commands.append(f'{cfg.tools.samtools} index "{filtered_bam}"')
    commands.append(
        f'{cfg.tools.samtools} view -@ {cfg.threads} -h "{filtered_bam}" | '
        f"awk 'BEGIN {{OFS=\"\\t\"}} /^@/ || ($9 > 0 && $9 <= {cfg.qc_fragment_max}) "
        f"|| ($9 < 0 && -$9 <= {cfg.qc_fragment_max})' | "
        f'{cfg.tools.samtools} view -@ {cfg.threads} -b - | '
        f'{cfg.tools.samtools} sort -@ {cfg.threads} -o "{fragment_bam}"'
    )
    commands.append(f'{cfg.tools.samtools} index "{fragment_bam}"')

    if cfg.remove_duplicates:
        commands.append(
            f'{cfg.tools.samtools} sort -n -@ {cfg.threads} -o "{name_sorted_bam}" "{fragment_bam}"'
        )
        commands.append(
            f'{cfg.tools.samtools} fixmate -m -@ {cfg.threads} "{name_sorted_bam}" "{fixmate_bam}"'
        )
        commands.append(
            f'{cfg.tools.samtools} sort -@ {cfg.threads} -o "{coord_bam}" "{fixmate_bam}"'
        )
        commands.append(
            f'{cfg.tools.samtools} markdup -r -@ {cfg.threads} "{coord_bam}" "{dedup_bam}"'
        )
        commands.append(f'{cfg.tools.samtools} index "{dedup_bam}"')
        source_bam = dedup_bam
    else:
        source_bam = fragment_bam

    if cfg.remove_mito:
        commands.append(
            f'{cfg.tools.samtools} view -@ {cfg.threads} -h "{source_bam}" | '
            f"awk '$1 ~ /^@/ || $3 != \"{cfg.mito_chr_name}\"' | "
            f'{cfg.tools.samtools} view -@ {cfg.threads} -b - | '
            f'{cfg.tools.samtools} sort -@ {cfg.threads} -o "{no_mito_bam}"'
        )
        commands.append(f'{cfg.tools.samtools} index "{no_mito_bam}"')
        source_bam = no_mito_bam

    if cfg.blacklist_bed:
        commands.append(
            f'{cfg.tools.bedtools} intersect -v -abam "{source_bam}" -b "{cfg.blacklist_bed}" | '
            f'{cfg.tools.samtools} sort -@ {cfg.threads} -o "{pre_shift_bam}"'
        )
    else:
        commands.append(f'cp "{source_bam}" "{pre_shift_bam}"')

    commands.append(f'{cfg.tools.samtools} index "{pre_shift_bam}"')
    commands.append(
        f'{cfg.tools.alignmentsieve} --ATACshift -b "{pre_shift_bam}" -o "{tmp_shifted}" '
        f'--numberOfProcessors {cfg.alignmentsieve_threads}'
    )
    commands.append(f'{cfg.tools.samtools} sort -@ {cfg.threads} "{tmp_shifted}" -o "{shifted_bam}"')
    commands.append(f'{cfg.tools.samtools} index "{shifted_bam}"')
    commands.append(f'rm -f "{tmp_shifted}"')
    commands += stage_footer("Filtering", sample_id)
    return commands

def stage_peaks(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    peak_bam = (
        dirs["filtered"] / f"{sample_id}.shifted.bam"
        if cfg.use_shifted_bam_for_peak_calling
        else dirs["filtered"] / f"{sample_id}.pre_shifted.bam"
    )
    peak_dir = dirs["peaks"]
    commands = stage_mkdirs(peak_dir, dirs["logs"])
    commands += stage_header("Peak calling", sample_id)
    extsize_arg = f" --extsize {cfg.macs3_extsize}" if cfg.macs3_extsize else ""
    commands.append(
        f'{cfg.tools.macs3} callpeak -t "{peak_bam}" -f BAMPE -g {cfg.genome_size} -n "{sample_id}" '
        f'--outdir "{peak_dir}" -q {cfg.macs3_qvalue}{extsize_arg} '
        f'> "{dirs["logs"]}/{sample_id}.macs3.log" 2>&1'
    )
    commands += stage_footer("Peak calling", sample_id)
    return commands

def stage_coverage(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    shifted_bam = dirs["filtered"] / f"{sample_id}.shifted.bam"
    bw = dirs["coverage"] / f"{sample_id}.bw"
    commands = stage_mkdirs(dirs["coverage"], dirs["logs"])
    commands += stage_header("Coverage", sample_id)
    commands.append(
        f'{cfg.tools.bamcoverage} -b "{shifted_bam}" -o "{bw}" --binSize 10 '
        f'--normalizeUsing RPGC --effectiveGenomeSize {cfg.effective_genome_size} '
        f'--numberOfProcessors {cfg.threads}'
    )
    commands += stage_footer("Coverage", sample_id)
    return commands

def stage_qc_reports(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    shifted_bam = dirs["filtered"] / f"{sample_id}.shifted.bam"
    commands = stage_mkdirs(dirs["fragments"], dirs["fingerprint"], dirs["tss"], dirs["logs"])
    commands += stage_header("QC reports", sample_id)
    commands.append(f'{cfg.tools.samtools} stats "{shifted_bam}" > "{dirs["logs"]}/{sample_id}.samtools.stats.txt"')
    commands.append(f'{cfg.tools.samtools} idxstats "{shifted_bam}" > "{dirs["logs"]}/{sample_id}.idxstats.txt"')

    if cfg.generate_fingerprint_qc:
        commands.append(
            f'{cfg.tools.plot_fingerprint} -b "{shifted_bam}" --plotFile "{dirs["fingerprint"]}/{sample_id}.fingerprint.pdf" '
            f'--outRawCounts "{dirs["fingerprint"]}/{sample_id}.fingerprint_counts.tab" --labels "{sample_id}" '
            f'--numberOfProcessors {cfg.threads} --binSize 5000 || true'
        )

    if cfg.generate_tss_profile and cfg.tss_bed:
        bw = dirs["coverage"] / f"{sample_id}.bw"
        commands.append(
            f'{cfg.tools.compute_matrix} reference-point --referencePoint TSS -S "{bw}" -R "{cfg.tss_bed}" '
            f'--beforeRegionStartLength 3000 --afterRegionStartLength 3000 --skipZeros '
            f'-o "{dirs["tss"]}/{sample_id}.tss.matrix.gz" --outFileSortedRegions "{dirs["tss"]}/{sample_id}.tss.sorted.bed"'
        )
        commands.append(
            f'{cfg.tools.plot_profile} -m "{dirs["tss"]}/{sample_id}.tss.matrix.gz" -out "{dirs["tss"]}/{sample_id}.tss.profile.pdf" '
            f'--plotTitle "{sample_id} TSS profile" || true'
        )

    if cfg.generate_fragment_size_qc:
        commands.append(
            f'{cfg.tools.samtools} view -f 2 "{shifted_bam}" | '
            f'awk \'$9 != 0 {{print ($9 < 0 ? -$9 : $9)}}\' | sort -n '
            f'> "{dirs["fragments"]}/{sample_id}.fraglen.txt"'
        )

    commands += stage_footer("QC reports", sample_id)
    return commands

def stage_annotation(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    peak_dir = dirs["peaks"]
    commands = stage_mkdirs(cfg.output_dir / "annotation", dirs["logs"])
    commands += stage_header("Annotation", sample_id)
    if cfg.skip_annotation:
        commands.append(f'echo "[{sample_id}] Skip annotation as configured"')
        commands += stage_footer("Annotation", sample_id)
        return commands

    commands.append(
        f'{cfg.tools.rscript} scripts/annotate_peaks.R --peaks "{peak_dir}/{sample_id}_peaks.narrowPeak" '
        f'--gtf "{cfg.gtf or ""}" --sample-id "{sample_id}" --output-dir "{cfg.output_dir / "annotation"}" '
        f'> "{dirs["logs"]}/{sample_id}.annotation.log" 2>&1'
    )
    commands += stage_footer("Annotation", sample_id)
    return commands

def stage_motif(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    dirs = sample_dirs(cfg, sample)
    sample_id = sample.sample_id
    peak_dir = dirs["peaks"]
    peak_file = peak_dir / f"{sample_id}_peaks.narrowPeak"
    motif_dir = cfg.output_dir / "motif" / sample_id
    top_peaks = peak_dir / f"{sample_id}.top_peaks.narrowPeak"
    top_bed = peak_dir / f"{sample_id}.top_peaks.bed"
    summit_bed = peak_dir / f"{sample_id}.top_peak_summits.bed"
    top_fasta = motif_dir / f"{sample_id}.top_peaks.fa"
    commands = stage_mkdirs(motif_dir, dirs["logs"])
    commands += stage_header("Motif discovery", sample_id)

    if cfg.skip_motif:
        commands.append(f'echo "[{sample_id}] Skip motif analysis as configured"')
        commands += stage_footer("Motif discovery", sample_id)
        return commands

    commands.append(
        f'if [ ! -s "{peak_file}" ]; then '
        f'echo "[{sample_id}] Peak file missing: {peak_file}" | tee "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'printf "Peak file missing\\n" > "{motif_dir}/PEAK_FILE_MISSING.txt"; '
        f'elif [ ! -s "{cfg.genome_fasta}" ]; then '
        f'echo "[{sample_id}] Genome FASTA missing: {cfg.genome_fasta}" | tee "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'printf "Genome FASTA missing\\n" > "{motif_dir}/GENOME_FASTA_MISSING.txt"; '
        f'elif [ ! -s "{cfg.chrom_sizes}" ]; then '
        f'echo "[{sample_id}] chrom.sizes missing: {cfg.chrom_sizes}" | tee "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'printf "chrom.sizes missing\\n" > "{motif_dir}/CHROM_SIZES_MISSING.txt"; '
        f'elif [ ! -s "{cfg.motif_db}" ]; then '
        f'echo "[{sample_id}] Motif DB missing: {cfg.motif_db}" | tee "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'printf "Motif DB missing\\n" > "{motif_dir}/MOTIF_DB_MISSING.txt"; '
        f'else'
    )
    commands.append(
        f'sort -k9,9nr "{peak_file}" | '
        f'head -n {cfg.max_peaks_for_motif} > "{top_peaks}"'
    )
    commands.append(
        f'awk \'BEGIN {{OFS="\\t"}} {{$2=$2+0; $10=$10+0; if ($10 >= 0) {{s=$2+$10; print $1,s,s+1,$4}}}}\' '
        f'"{top_peaks}" > "{summit_bed}"'
    )
    commands.append(
        f'{cfg.tools.bedtools} slop -i "{summit_bed}" -g "{cfg.chrom_sizes}" -b 100 > "{top_bed}"'
    )
    commands.append(
        f'{cfg.tools.bedtools} getfasta -fi "{cfg.genome_fasta}" -bed "{top_bed}" -fo "{top_fasta}"'
    )

    commands.append(
        f'  if [ ! -s "{top_fasta}" ]; then '
        f'echo "[{sample_id}] Peak FASTA missing or empty: {top_fasta}" | tee "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'printf "Peak FASTA missing or empty\\n" > "{motif_dir}/PEAK_FASTA_MISSING.txt"; '
        f'elif {cfg.tools.meme_chip} -oc "{motif_dir}" --db "{cfg.motif_db}" '
        f'"{top_fasta}" > "{dirs["logs"]}/{sample_id}.memechip.log" 2>&1; then '
        f'echo "[{sample_id}] Motif discovery completed" >> "{dirs["logs"]}/{sample_id}.memechip.log"; '
        f'else '
        f'printf "meme-chip failed; see log\\n" > "{motif_dir}/MOTIF_FAILED.txt"; '
        f'fi; '
        f'if [ ! -s "{motif_dir}/meme-chip.html" ]; then '
        f'printf "meme-chip.html not produced; see log\\n" > "{motif_dir}/MOTIF_OUTPUT_MISSING.txt"; '
        f'fi'
    )
    commands.append("fi")
    commands += stage_footer("Motif discovery", sample_id)
    return commands

def stage_finalize(cfg: PipelineConfig, sample: SampleConfig) -> List[str]:
    return [f'echo "[$(date +%F\\ %T)] [{sample.sample_id}] Done"']

def stage_visualization(cfg: PipelineConfig, samples: List[SampleConfig]) -> List[str]:
    viz_dir = cfg.output_dir / "visualization"
    logs_dir = cfg.output_dir / "logs"
    report_script = cfg.output_dir / "visualization" / "make_report.R"
    sample_sheet = cfg.output_dir / "visualization" / "viz_inputs.tsv"

    commands = stage_mkdirs(viz_dir, logs_dir)
    commands.append('echo "[visualization] Preparing inputs"')
    commands.append(
        f'cat > "{sample_sheet}" <<\'EOF\'\n'
        "sample_id\tcondition\talignment_bam\tfiltered_bam\tpeak_file\tannotation_tsv\tmotif_dir\tflagstat_file\n"
        + "\n".join(
            [
                "\t".join(
                    [
                        sample.sample_id,
                        sample.condition,
                        str((cfg.output_dir / "alignment" / sample.sample_id / f"{sample.sample_id}.sorted.bam")),
                        str((cfg.output_dir / "filtered" / sample.sample_id / f"{sample.sample_id}.shifted.bam")),
                        str((cfg.output_dir / "peaks" / sample.sample_id / f"{sample.sample_id}_peaks.narrowPeak")),
                        str((cfg.output_dir / "annotation" / f"{sample.sample_id}_peak_annotation.tsv")),
                        str((cfg.output_dir / "motif" / sample.sample_id)),
                        str((cfg.output_dir / "logs" / sample.sample_id / f"{sample.sample_id}.flagstat.txt")),
                    ]
                )
                for sample in samples
            ]
        )
        + "\nEOF"
    )

    commands.append(f'cat > "{report_script}" <<\'EOF\'')
    commands.append(
        r'''suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(stringr)
})

option_list <- list(
  make_option(c("--inputs"), type = "character", help = "Visualization input manifest"),
  make_option(c("--output-dir"), type = "character", help = "Output directory")
)
opts <- parse_args(OptionParser(option_list = option_list))

first_present <- function(options, keys) {
  for (key in keys) {
    value <- options[[key]]
    if (!is.null(value) && nzchar(value)) return(value)
  }
  NULL
}

inputs_file <- first_present(opts, c("inputs"))
outdir <- first_present(opts, c("output_dir", "output.dir", "output-dir"))
if (is.null(inputs_file) || is.null(outdir)) stop("Missing required arguments")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

table_to_html <- function(df) {
  if (is.null(df) || nrow(df) == 0) return("<p><em>No rows available.</em></p>")
  df <- as.data.frame(df)
  header <- paste0("<tr>", paste0("<th>", html_escape(names(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table>", header, paste(rows, collapse = ""), "</table>")
}

safe_read_lines <- function(path) {
  if (file.exists(path)) readLines(path, warn = FALSE) else character(0)
}

safe_read_tsv <- function(path, ...) {
  if (file.exists(path) && file.info(path)$size > 0) {
    readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, ...)
  } else {
    tibble::tibble()
  }
}

read_flagstat <- function(path) {
  x <- safe_read_lines(path)
  total_line <- x[str_detect(x, " in total")][1]
  mapped_line <- x[str_detect(x, " mapped \\(")][1]
  proper_line <- x[str_detect(x, " properly paired")][1]
  total <- suppressWarnings(as.numeric(str_match(total_line, "^(\\d+)")[,2]))
  mapped <- suppressWarnings(as.numeric(str_match(mapped_line, "^(\\d+)")[,2]))
  proper <- suppressWarnings(as.numeric(str_match(proper_line, "^(\\d+)")[,2]))
  tibble::tibble(total_reads = total, mapped_reads = mapped, properly_paired = proper)
}

count_peaks <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) return(0L)
  length(readLines(path, warn = FALSE))
}

annotation_stats <- function(anno) {
  if (nrow(anno) == 0) return(tibble::tibble(region = character(), count = integer(), fraction = double()))
  region_col <- intersect(c("annotation", "Annotation"), names(anno))[1]
  if (is.na(region_col)) return(tibble::tibble(region = character(), count = integer(), fraction = double()))
  anno %>%
    mutate(region = str_squish(as.character(.data[[region_col]]))) %>%
    mutate(region = case_when(
      str_detect(region, regex("promoter", ignore_case = TRUE)) ~ "promoter",
      str_detect(region, regex("exon", ignore_case = TRUE)) ~ "exon",
      str_detect(region, regex("intron", ignore_case = TRUE)) ~ "intron",
      TRUE ~ "intergenic/other"
    )) %>%
    count(region, name = "count") %>%
    mutate(fraction = count / sum(count))
}

top_genes <- function(anno) {
  if (nrow(anno) == 0) return(tibble::tibble(gene = character(), count = integer()))
  gene_col <- intersect(c("SYMBOL", "geneName", "gene_name", "geneId", "gene_id"), names(anno))[1]
  if (is.na(gene_col)) return(tibble::tibble(gene = character(), count = integer()))
  anno %>%
    transmute(gene = as.character(.data[[gene_col]])) %>%
    filter(!is.na(gene), gene != "", gene != "NA") %>%
    count(gene, sort = TRUE, name = "count")
}

inputs <- readr::read_tsv(inputs_file, show_col_types = FALSE, progress = FALSE)

qc_rows <- lapply(seq_len(nrow(inputs)), function(i) {
  row <- inputs[i, ]
  fs <- read_flagstat(row$flagstat_file)
  tibble::tibble(
    sample_id = row$sample_id,
    condition = row$condition,
    total_reads = fs$total_reads,
    mapped_reads = fs$mapped_reads,
    properly_paired = fs$properly_paired,
    mapping_rate = fs$mapped_reads / fs$total_reads,
    proper_pair_rate = fs$properly_paired / fs$total_reads,
    peak_n = count_peaks(row$peak_file)
  )
})
qc_tbl <- bind_rows(qc_rows)
readr::write_tsv(qc_tbl, file.path(outdir, "sample_qc_summary.tsv"))

annotation_summary_rows <- list()
annotation_region_rows <- list()
top_gene_rows <- list()
for (i in seq_len(nrow(inputs))) {
  row <- inputs[i, ]
  anno <- safe_read_tsv(row$annotation_tsv)
  annotation_summary_rows[[i]] <- tibble::tibble(
    sample_id = row$sample_id,
    condition = row$condition,
    annotation_total = nrow(anno)
  )

  regions <- annotation_stats(anno)
  if (nrow(regions) > 0) {
    annotation_region_rows[[i]] <- regions %>%
      mutate(sample_id = row$sample_id, fraction = sprintf("%.1f%%", 100 * fraction)) %>%
      select(sample_id, region, count, fraction)
  }

  genes <- top_genes(anno)
  if (nrow(genes) > 0) {
    top_gene_rows[[i]] <- genes %>% mutate(sample_id = row$sample_id, condition = row$condition)
  }
}

annotation_summary <- bind_rows(annotation_summary_rows)
annotation_region_table <- bind_rows(annotation_region_rows)
top_gene_tbl <- bind_rows(top_gene_rows) %>%
  { if (nrow(.) == 0) tibble::tibble(gene = character(), total_peaks = integer()) else . } %>%
  { if (nrow(.) == 0) . else group_by(., gene) %>%
      summarise(total_peaks = sum(count), .groups = "drop") %>%
      arrange(desc(total_peaks)) %>%
      slice_head(n = 20) }

readr::write_tsv(annotation_summary, file.path(outdir, "annotation_summary.tsv"))
readr::write_tsv(annotation_region_table, file.path(outdir, "annotation_region_summary.tsv"))
readr::write_tsv(top_gene_tbl, file.path(outdir, "top_gene_summary.tsv"))

motif_note <- inputs %>%
  mutate(motif_log = file.path(motif_dir, "meme-chip.html")) %>%
  transmute(sample_id, condition, motif_report_exists = file.exists(motif_log))
readr::write_tsv(motif_note, file.path(outdir, "motif_summary.tsv"))

html <- c(
  "<html><head><meta charset='utf-8'><title>ATAC-seq Visualization Summary</title>",
  "<style>",
  "body{font-family:Arial,Helvetica,sans-serif;max-width:1200px;margin:24px auto;padding:0 16px;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0 28px 0;}",
  "th,td{border:1px solid #ddd;padding:8px;text-align:left;font-size:14px;}",
  "th{background:#f2f4f7;}",
  "h1,h2{margin-top:28px;}",
  "</style></head><body>",
  "<h1>ATAC-seq Visualization Summary</h1>",
  "<h2>Sample QC summary</h2>",
  table_to_html(qc_tbl),
  "<h2>Peak annotation summary</h2>",
  table_to_html(annotation_summary),
  "<h2>Top genes by annotated peak count</h2>",
  table_to_html(top_gene_tbl),
  "<h2>Motif availability</h2>",
  table_to_html(motif_note),
  "</body></html>"
)
writeLines(html, file.path(outdir, "visualization_summary.html"))
'''
    )
    commands.append("EOF")
    commands.append(
        f'{cfg.tools.rscript} "{report_script}" --inputs "{sample_sheet}" --output-dir "{viz_dir}" > "{logs_dir}/visualization.log" 2>&1'
    )
    commands.append('echo "[visualization] Done"')
    return commands
