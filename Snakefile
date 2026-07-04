import csv
from pathlib import Path

configfile: "examples/config.yaml"

shell.executable("/bin/bash")

SAMPLES_TSV = config.get("samples", "examples/samples.tsv")


def read_samples(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample_id", "condition", "read1", "read2"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Sample sheet missing columns: {sorted(missing)}")
        rows = []
        for row in reader:
            rows.append({
                "sample_id": row["sample_id"].strip(),
                "condition": row["condition"].strip(),
                "read1": row["read1"].strip(),
                "read2": row["read2"].strip(),
            })
        if not rows:
            raise ValueError(f"No samples found in {path}")
        return rows


SAMPLES = read_samples(SAMPLES_TSV)
SAMPLE_IDS = [row["sample_id"] for row in SAMPLES]
READ1 = {row["sample_id"]: row["read1"] for row in SAMPLES}
READ2 = {row["sample_id"]: row["read2"] for row in SAMPLES}
CONDITION = {row["sample_id"]: row["condition"] for row in SAMPLES}

OUT = config.get("output_dir", "output")
THREADS = int(config.get("threads", 8))
AS_THREADS = int(config.get("alignmentsieve_threads", 1))
TRIM_ENABLED = bool(config.get("enable_adapter_trim", True))
REMOVE_DUP = bool(config.get("remove_duplicates", True))
REMOVE_MITO = bool(config.get("remove_mito", True))
BLACKLIST = config.get("blacklist_bed")
MOTIF_ENABLED = not bool(config.get("skip_motif", False))
ANNOTATION_ENABLED = not bool(config.get("skip_annotation", False))

TOOLS = config.get("tools", {})
FASTQC = TOOLS.get("fastqc", "fastqc")
FASTP = TOOLS.get("fastp", "fastp")
BOWTIE2 = TOOLS.get("bowtie2", "bowtie2")
SAMTOOLS = TOOLS.get("samtools", "samtools")
BEDTOOLS = TOOLS.get("bedtools", "bedtools")
MACS3 = TOOLS.get("macs3", "macs3")
BAMCOVERAGE = TOOLS.get("bamcoverage", "bamCoverage")
COMPUTE_MATRIX = TOOLS.get("compute_matrix", "computeMatrix")
PLOT_PROFILE = TOOLS.get("plot_profile", "plotProfile")
PLOT_FINGERPRINT = TOOLS.get("plot_fingerprint", "plotFingerprint")
ALIGNMENTSIEVE = TOOLS.get("alignmentsieve", "alignmentSieve")
MEME_CHIP = TOOLS.get("meme_chip", "meme-chip")
RSCRIPT = TOOLS.get("rscript", "Rscript")


def p(*parts):
    return str(Path(*parts)).replace("\\", "/")


def raw_fastqc_outputs(wildcards):
    r1 = Path(READ1[wildcards.sample]).name
    r2 = Path(READ2[wildcards.sample]).name
    stem1 = r1
    stem2 = r2
    for suffix in [".fastq.gz", ".fq.gz", ".fastq", ".fq"]:
        if stem1.endswith(suffix):
            stem1 = stem1[:-len(suffix)]
        if stem2.endswith(suffix):
            stem2 = stem2[:-len(suffix)]
    return [
        p(OUT, "qc", wildcards.sample, "raw_fastqc", f"{stem1}_fastqc.html"),
        p(OUT, "qc", wildcards.sample, "raw_fastqc", f"{stem2}_fastqc.html"),
    ]


rule all:
    input:
        expand(p(OUT, "qc", "{sample}", "raw_fastqc.done"), sample=SAMPLE_IDS),
        expand(p(OUT, "qc", "{sample}", "trimmed_fastqc.done"), sample=SAMPLE_IDS),
        expand(p(OUT, "filtered", "{sample}", "{sample}.shifted.bam.bai"), sample=SAMPLE_IDS),
        expand(p(OUT, "peaks", "{sample}", "{sample}_peaks.narrowPeak"), sample=SAMPLE_IDS),
        expand(p(OUT, "coverage", "{sample}", "{sample}.bw"), sample=SAMPLE_IDS),
        expand(p(OUT, "fragments", "{sample}", "{sample}.fraglen.txt"), sample=SAMPLE_IDS),
        expand(p(OUT, "annotation", "{sample}_peak_annotation.tsv"), sample=SAMPLE_IDS),
        expand(p(OUT, "motif", "{sample}", "motif.done"), sample=SAMPLE_IDS),
        p(OUT, "visualization", "visualization_summary.html")


rule trim:
    input:
        r1=lambda wc: READ1[wc.sample],
        r2=lambda wc: READ2[wc.sample]
    output:
        r1=p(OUT, "trimmed", "{sample}", "{sample}.R1.trimmed.fastq.gz"),
        r2=p(OUT, "trimmed", "{sample}", "{sample}.R2.trimmed.fastq.gz"),
        html=p(OUT, "trimmed", "{sample}", "{sample}.fastp.html"),
        json=p(OUT, "trimmed", "{sample}", "{sample}.fastp.json")
    log:
        p(OUT, "logs", "{sample}", "{sample}.fastp.log")
    threads: THREADS
    shell:
        r"""
        mkdir -p $(dirname "{output.r1}") $(dirname "{log}")
        {FASTP} -i "{input.r1}" -I "{input.r2}" \
          -o "{output.r1}" -O "{output.r2}" \
          --detect_adapter_for_pe --thread {threads} \
          --html "{output.html}" --json "{output.json}" \
          > "{log}" 2>&1
        """


rule fastqc_raw:
    input:
        r1=lambda wc: READ1[wc.sample],
        r2=lambda wc: READ2[wc.sample]
    output:
        done=p(OUT, "qc", "{sample}", "raw_fastqc.done")
    log:
        p(OUT, "logs", "{sample}", "{sample}.raw_fastqc.log")
    threads: THREADS
    shell:
        r"""
        mkdir -p "{OUT}/qc/{wildcards.sample}/raw_fastqc" $(dirname "{log}")
        {FASTQC} -t {threads} -o "{OUT}/qc/{wildcards.sample}/raw_fastqc" \
          "{input.r1}" "{input.r2}" > "{log}" 2>&1
        touch "{output.done}"
        """


rule fastqc_trimmed:
    input:
        r1=p(OUT, "trimmed", "{sample}", "{sample}.R1.trimmed.fastq.gz"),
        r2=p(OUT, "trimmed", "{sample}", "{sample}.R2.trimmed.fastq.gz")
    output:
        done=p(OUT, "qc", "{sample}", "trimmed_fastqc.done")
    log:
        p(OUT, "logs", "{sample}", "{sample}.trimmed_fastqc.log")
    threads: THREADS
    shell:
        r"""
        mkdir -p "{OUT}/qc/{wildcards.sample}/trimmed_fastqc" $(dirname "{log}")
        {FASTQC} -t {threads} -o "{OUT}/qc/{wildcards.sample}/trimmed_fastqc" \
          "{input.r1}" "{input.r2}" > "{log}" 2>&1
        touch "{output.done}"
        """


rule align:
    input:
        r1=p(OUT, "trimmed", "{sample}", "{sample}.R1.trimmed.fastq.gz"),
        r2=p(OUT, "trimmed", "{sample}", "{sample}.R2.trimmed.fastq.gz")
    output:
        bam=p(OUT, "alignment", "{sample}", "{sample}.sorted.bam"),
        bai=p(OUT, "alignment", "{sample}", "{sample}.sorted.bam.bai"),
        flagstat=p(OUT, "logs", "{sample}", "{sample}.flagstat.txt")
    log:
        p(OUT, "logs", "{sample}", "{sample}.bowtie2.log")
    threads: THREADS
    params:
        index=config["bowtie2_index"]
    shell:
        r"""
        mkdir -p $(dirname "{output.bam}") $(dirname "{log}")
        {BOWTIE2} -x "{params.index}" -1 "{input.r1}" -2 "{input.r2}" \
          --very-sensitive -X 2000 -p {threads} 2> "{log}" \
        | {SAMTOOLS} view -bS - \
        | {SAMTOOLS} sort -@ {threads} -o "{output.bam}"
        {SAMTOOLS} index "{output.bam}"
        {SAMTOOLS} flagstat "{output.bam}" > "{output.flagstat}"
        """


rule filter_shift:
    input:
        bam=p(OUT, "alignment", "{sample}", "{sample}.sorted.bam"),
        bai=p(OUT, "alignment", "{sample}", "{sample}.sorted.bam.bai")
    output:
        pre=p(OUT, "filtered", "{sample}", "{sample}.pre_shifted.bam"),
        pre_bai=p(OUT, "filtered", "{sample}", "{sample}.pre_shifted.bam.bai"),
        shifted=p(OUT, "filtered", "{sample}", "{sample}.shifted.bam"),
        shifted_bai=p(OUT, "filtered", "{sample}", "{sample}.shifted.bam.bai")
    log:
        p(OUT, "logs", "{sample}", "{sample}.filter_shift.log")
    threads: THREADS
    params:
        mapq=int(config.get("qc_min_mapq", 30)),
        fragmax=int(config.get("qc_fragment_max", 1000)),
        mito=config.get("mito_chr_name", "chrM"),
        blacklist=BLACKLIST or ""
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname "{output.pre}") $(dirname "{log}")
        workdir=$(dirname "{output.pre}")
        filtered="$workdir/{wildcards.sample}.filtered.bam"
        fragment="$workdir/{wildcards.sample}.fragment_filtered.bam"
        name_sorted="$workdir/{wildcards.sample}.name_sorted.bam"
        fixmate="$workdir/{wildcards.sample}.fixmate.bam"
        coord="$workdir/{wildcards.sample}.coord.bam"
        dedup="$workdir/{wildcards.sample}.dedup.bam"
        no_mito="$workdir/{wildcards.sample}.no_mito.bam"
        tmp_shifted="$workdir/{wildcards.sample}.tmp_shifted.bam"

        {
          {SAMTOOLS} view -@ {threads} -b -q {params.mapq} -f 2 -F 1804 "{input.bam}" \
          | {SAMTOOLS} sort -@ {threads} -o "$filtered"
          {SAMTOOLS} index "$filtered"

          {SAMTOOLS} view -@ {threads} -h "$filtered" \
          | awk 'BEGIN {{OFS="\t"}} /^@/ || ($9 > 0 && $9 <= {params.fragmax}) || ($9 < 0 && -$9 <= {params.fragmax})' \
          | {SAMTOOLS} view -@ {threads} -b - \
          | {SAMTOOLS} sort -@ {threads} -o "$fragment"
          {SAMTOOLS} index "$fragment"

          {SAMTOOLS} sort -n -@ {threads} -o "$name_sorted" "$fragment"
          {SAMTOOLS} fixmate -m -@ {threads} "$name_sorted" "$fixmate"
          {SAMTOOLS} sort -@ {threads} -o "$coord" "$fixmate"
          {SAMTOOLS} markdup -r -@ {threads} "$coord" "$dedup"
          {SAMTOOLS} index "$dedup"

          {SAMTOOLS} view -@ {threads} -h "$dedup" \
          | awk '$1 ~ /^@/ || $3 != "{params.mito}"' \
          | {SAMTOOLS} view -@ {threads} -b - \
          | {SAMTOOLS} sort -@ {threads} -o "$no_mito"
          {SAMTOOLS} index "$no_mito"

          if [ -n "{params.blacklist}" ]; then
            {BEDTOOLS} intersect -v -abam "$no_mito" -b "{params.blacklist}" \
            | {SAMTOOLS} sort -@ {threads} -o "{output.pre}"
          else
            cp "$no_mito" "{output.pre}"
          fi
          {SAMTOOLS} index "{output.pre}"

          {ALIGNMENTSIEVE} --ATACshift -b "{output.pre}" -o "$tmp_shifted" \
            --numberOfProcessors {AS_THREADS}
          {SAMTOOLS} sort -@ {threads} "$tmp_shifted" -o "{output.shifted}"
          {SAMTOOLS} index "{output.shifted}"
          rm -f "$tmp_shifted"
        } > "{log}" 2>&1
        """


rule peaks:
    input:
        bam=p(OUT, "filtered", "{sample}", "{sample}.pre_shifted.bam"),
        bai=p(OUT, "filtered", "{sample}", "{sample}.pre_shifted.bam.bai")
    output:
        narrow=p(OUT, "peaks", "{sample}", "{sample}_peaks.narrowPeak"),
        summits=p(OUT, "peaks", "{sample}", "{sample}_summits.bed"),
        xls=p(OUT, "peaks", "{sample}", "{sample}_peaks.xls")
    log:
        p(OUT, "logs", "{sample}", "{sample}.macs3.log")
    params:
        genome=config.get("genome_size", "hs"),
        q=config.get("macs3_qvalue", 0.01),
        outdir=lambda wc: p(OUT, "peaks", wc.sample)
    shell:
        r"""
        mkdir -p "{params.outdir}" $(dirname "{log}")
        {MACS3} callpeak -t "{input.bam}" -f BAMPE -g {params.genome} \
          -n "{wildcards.sample}" --outdir "{params.outdir}" -q {params.q} \
          > "{log}" 2>&1
        """


rule coverage:
    input:
        bam=p(OUT, "filtered", "{sample}", "{sample}.shifted.bam"),
        bai=p(OUT, "filtered", "{sample}", "{sample}.shifted.bam.bai")
    output:
        bw=p(OUT, "coverage", "{sample}", "{sample}.bw")
    threads: THREADS
    params:
        eff=int(config.get("effective_genome_size", 0))
    shell:
        r"""
        mkdir -p $(dirname "{output.bw}")
        {BAMCOVERAGE} -b "{input.bam}" -o "{output.bw}" --binSize 10 \
          --normalizeUsing RPGC --effectiveGenomeSize {params.eff} \
          --numberOfProcessors {threads}
        """


rule fragment_lengths:
    input:
        bam=p(OUT, "filtered", "{sample}", "{sample}.shifted.bam")
    output:
        frag=p(OUT, "fragments", "{sample}", "{sample}.fraglen.txt")
    shell:
        r"""
        mkdir -p $(dirname "{output.frag}")
        {SAMTOOLS} view -f 2 "{input.bam}" \
        | awk '$9 != 0 {{print ($9 < 0 ? -$9 : $9)}}' \
        | sort -n > "{output.frag}"
        """


rule annotation:
    input:
        peak=p(OUT, "peaks", "{sample}", "{sample}_peaks.narrowPeak")
    output:
        tsv=p(OUT, "annotation", "{sample}_peak_annotation.tsv"),
        summary=p(OUT, "annotation", "{sample}_annotation_summary.txt")
    log:
        p(OUT, "logs", "{sample}", "{sample}.annotation.log")
    params:
        gtf=config.get("gtf", "")
    shell:
        r"""
        mkdir -p "{OUT}/annotation" $(dirname "{log}")
        {RSCRIPT} scripts/annotate_peaks.R --peaks "{input.peak}" \
          --gtf "{params.gtf}" --sample-id "{wildcards.sample}" \
          --output-dir "{OUT}/annotation" > "{log}" 2>&1
        """


rule motif:
    input:
        peak=p(OUT, "peaks", "{sample}", "{sample}_peaks.narrowPeak")
    output:
        done=p(OUT, "motif", "{sample}", "motif.done")
    log:
        p(OUT, "logs", "{sample}", "{sample}.memechip.log")
    params:
        motif_dir=lambda wc: p(OUT, "motif", wc.sample),
        top_peaks=lambda wc: p(OUT, "peaks", wc.sample, f"{wc.sample}.top_peaks.narrowPeak"),
        summit_bed=lambda wc: p(OUT, "peaks", wc.sample, f"{wc.sample}.top_peak_summits.bed"),
        top_bed=lambda wc: p(OUT, "peaks", wc.sample, f"{wc.sample}.top_peaks.bed"),
        fasta=lambda wc: p(OUT, "motif", wc.sample, f"{wc.sample}.top_peaks.fa"),
        genome=config.get("genome_fasta", ""),
        chrom_sizes=config.get("chrom_sizes", ""),
        motif_db=config.get("motif_db", ""),
        n=int(config.get("max_peaks_for_motif", 500))
    shell:
        r"""
        set +e
        mkdir -p "{params.motif_dir}" $(dirname "{log}")
        if [ ! -s "{input.peak}" ]; then
          echo "[{wildcards.sample}] Peak file missing: {input.peak}" | tee "{log}"
          echo "Peak file missing" > "{params.motif_dir}/PEAK_FILE_MISSING.txt"
        elif [ ! -s "{params.genome}" ]; then
          echo "[{wildcards.sample}] Genome FASTA missing: {params.genome}" | tee "{log}"
          echo "Genome FASTA missing" > "{params.motif_dir}/GENOME_FASTA_MISSING.txt"
        elif [ ! -s "{params.chrom_sizes}" ]; then
          echo "[{wildcards.sample}] chrom.sizes missing: {params.chrom_sizes}" | tee "{log}"
          echo "chrom.sizes missing" > "{params.motif_dir}/CHROM_SIZES_MISSING.txt"
        elif [ ! -s "{params.motif_db}" ]; then
          echo "[{wildcards.sample}] Motif DB missing: {params.motif_db}" | tee "{log}"
          echo "Motif DB missing" > "{params.motif_dir}/MOTIF_DB_MISSING.txt"
        else
          sort -k9,9nr "{input.peak}" | head -n {params.n} > "{params.top_peaks}"
          awk 'BEGIN {{OFS="\t"}} {{$2=$2+0; $10=$10+0; if ($10 >= 0) {{s=$2+$10; print $1,s,s+1,$4}}}}' \
            "{params.top_peaks}" > "{params.summit_bed}"
          {BEDTOOLS} slop -i "{params.summit_bed}" -g "{params.chrom_sizes}" -b 100 > "{params.top_bed}"
          {BEDTOOLS} getfasta -fi "{params.genome}" -bed "{params.top_bed}" -fo "{params.fasta}"
          if [ ! -s "{params.fasta}" ]; then
            echo "[{wildcards.sample}] Peak FASTA missing or empty: {params.fasta}" | tee "{log}"
            echo "Peak FASTA missing or empty" > "{params.motif_dir}/PEAK_FASTA_MISSING.txt"
          elif {MEME_CHIP} -oc "{params.motif_dir}" --db "{params.motif_db}" "{params.fasta}" > "{log}" 2>&1; then
            echo "[{wildcards.sample}] Motif discovery completed" >> "{log}"
          else
            echo "meme-chip failed; see log" > "{params.motif_dir}/MOTIF_FAILED.txt"
          fi
          if [ ! -s "{params.motif_dir}/meme-chip.html" ]; then
            echo "meme-chip.html not produced; see log" > "{params.motif_dir}/MOTIF_OUTPUT_MISSING.txt"
          fi
        fi
        touch "{output.done}"
        """


rule visualization:
    input:
        peaks=expand(p(OUT, "peaks", "{sample}", "{sample}_peaks.narrowPeak"), sample=SAMPLE_IDS),
        annotations=expand(p(OUT, "annotation", "{sample}_peak_annotation.tsv"), sample=SAMPLE_IDS),
        motifs=expand(p(OUT, "motif", "{sample}", "motif.done"), sample=SAMPLE_IDS),
        flagstats=expand(p(OUT, "logs", "{sample}", "{sample}.flagstat.txt"), sample=SAMPLE_IDS)
    output:
        html=p(OUT, "visualization", "visualization_summary.html")
    shell:
        r"""
        python scripts/06_visualization.py --config examples/config.yaml \
          --samples {SAMPLES_TSV} --emit-shell "{OUT}/visualization/06_visualization.sh"
        bash "{OUT}/visualization/06_visualization.sh"
        """
