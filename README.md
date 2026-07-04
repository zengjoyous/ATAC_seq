# ATAC-seq Analysis Pipeline

本项目是一个双端 bulk ATAC-seq 分析流程。它可以生成每一步单独运行的 shell 脚本，也可以生成一个完整的全流程 shell 脚本，还可以用 Snakemake 调度运行。

当前版本重点处理 ATAC-seq 里最容易出问题的几个环节：接头污染、双端片段长度质控、线粒体 reads 去除、重复 reads 处理、blacklist 过滤、Tn5 shift、peak calling、peak 注释、motif 分析和最终汇总报告。

## 当前流程

| 步骤 | 脚本 | 主要输出 | 作用 |
| --- | --- | --- | --- |
| 00 | `scripts/00_trim.py` | `output/trimmed/` | 用 `fastp` 修剪双端接头。 |
| 01 | `scripts/01_qc.py` | `output/qc/` | 对原始 FASTQ 和修剪后的 FASTQ 都做 FastQC。 |
| 02 | `scripts/02_align_filter.py` | `output/alignment/`, `output/filtered/` | Bowtie2 比对、proper-pair/MAPQ/片段长度过滤、去重复、去线粒体、blacklist 过滤、Tn5 shift。 |
| 03 | `scripts/03_peak_call.py` | `output/peaks/`, `output/coverage/`, `output/fragments/` | MACS3 call peak、生成 bigWig、输出片段长度质控。 |
| 04 | `scripts/04_annotation.py` | `output/annotation/` | 用 ChIPseeker 和配置的 GTF 注释 peaks。 |
| 05 | `scripts/05_motif.py` | `output/motif/` | 从 peak summit 附近提取 FASTA，然后用 MEME Suite 做 motif 分析。 |
| 06 | `scripts/06_visualization.py` | `output/visualization/` | 生成最终 TSV/HTML 汇总报告。 |

## ATAC-seq 关键逻辑

- 接头修剪是单独的第 00 步。如果 `enable_adapter_trim: true`，后续 Bowtie2 使用的是 `output/trimmed/<sample>/<sample>.R1/R2.trimmed.fastq.gz`，不是原始 FASTQ。
- 第 01 步 QC 会同时跑 raw FastQC 和 trimmed FastQC，方便确认接头污染是否被修掉。
- 比对使用 Bowtie2 双端模式，参数为 `--very-sensitive -X 2000`。
- 过滤逻辑包括：保留 proper pair、MAPQ 过滤、根据 `qc_fragment_max` 去掉过长片段、按配置去 PCR duplicates、按配置去线粒体 reads、按配置去 ENCODE blacklist 区域。
- 片段长度 QC 使用双端模板长度 `abs(TLEN)`，这是 ATAC-seq nucleosome banding pattern 应该看的指标。质量较好的 bulk ATAC-seq 通常能看到 nucleosome-free、mono-nucleosome、di-nucleosome 等片段长度峰。
- Tn5 shift 使用 `alignmentSieve --ATACshift` 生成。shifted BAM 主要用于 cut-site 信号轨道和 QC。
- MACS3 默认使用 `pre_shifted.bam` 做 `BAMPE` peak calling，即 `use_shifted_bam_for_peak_calling: false`。这样 MACS3 可以利用真实双端片段范围。
- Motif 分析会按 peak score 取 top peaks，以 summit 为中心取 +/-100 bp，使用 `bedtools getfasta` 提取序列，再运行 `meme-chip`。如果参考文件缺失，会在 `output/motif/<sample>/` 写出明确的标记文件，例如 `MOTIF_DB_MISSING.txt`、`GENOME_FASTA_MISSING.txt`、`MOTIF_FAILED.txt`。

## 安装环境

创建 conda 环境：

```bash
conda env create -f environment.yml
conda activate atac_seq
```

如果环境已经存在：

```bash
conda env update -f environment.yml --prune
conda activate atac_seq
```

主要依赖包括 `fastqc`、`fastp`、`bowtie2`、`samtools`、`bedtools`、`macs3`、`deeptools`、`meme-chip`、`Rscript`、ChIPseeker 和 Snakemake。

## 输入文件

运行前需要修改：

- `examples/config.yaml`：参考基因组文件、工具路径、过滤参数、流程开关。
- `examples/samples.tsv`：样本信息和双端 FASTQ 路径。

样本表必须是 tab 分隔，并包含这四列：

```text
sample_id	condition	read1	read2
```

示例：

```text
Tcell_female_activated	activated	/path/to/sample_R1.fastq.gz	/path/to/sample_R2.fastq.gz
Tcell_female_unactivated	unactivated	/path/to/sample2_R1.fastq.gz	/path/to/sample2_R2.fastq.gz
```

注意：一定要确认 `read1` 和 `read2` 路径在服务器上真实存在。示例文件里的路径可能是本地/服务器特定路径，正式运行前需要改成你自己的。

也可以从 FASTQ 文件夹生成一个简单的样本表：

```bash
python scripts/build_samples_tsv.py \
  --sample-id SAMPLE \
  --condition CONDITION \
  --input-dir /path/to/fastq_dir \
  --output examples/samples.tsv
```

## 必需参考文件

完整 hg38 分析需要在 `examples/config.yaml` 里配置：

- `bowtie2_index`：Bowtie2 index 前缀，不是单个 `.bt2` 文件。
- `genome_fasta`：motif 提取 FASTA 时使用的基因组序列。
- `chrom_sizes`：`bedtools slop` 使用的染色体长度文件。
- `genome_size`：MACS3 使用的 genome size，可以是 `hs`，也可以是数字。
- `effective_genome_size`：bigWig RPGC normalization 和 deepTools QC 需要。
- `gtf`：ChIPseeker peak 注释使用的 GTF。
- `tss_bed`：TSS profile QC 使用的 TSS BED。
- `blacklist_bed`：需要从 BAM 中去除的 blacklist 区域。
- `motif_db`：MEME 格式 motif 数据库，例如 JASPAR CORE 的 MEME 版本。

hg38 示例中使用：

```yaml
effective_genome_size: 2913022398
mito_chr_name: chrM
```

如果换物种或换参考版本，需要同步修改 `effective_genome_size`、`mito_chr_name`、`genome_size`、所有参考文件路径和 motif 数据库物种。

## 重要配置

本项目建议默认值：

```yaml
enable_adapter_trim: true
remove_mito: true
remove_duplicates: true
qc_min_mapq: 30
qc_fragment_max: 1000
use_shifted_bam_for_peak_calling: false
generate_fragment_size_qc: true
generate_fingerprint_qc: true
generate_tss_profile: true
skip_annotation: false
skip_motif: false
```

说明：

- 如果 raw FastQC 有 adapter contamination，建议保持 `enable_adapter_trim: true`。
- MACS3 `BAMPE` 模式建议保持 `use_shifted_bam_for_peak_calling: false`，除非你明确想在 shifted cut sites 上 call peak。
- `mito_chr_name` 必须和 BAM header 里的线粒体染色体名一致。UCSC hg38 通常是 `chrM`，Ensembl 风格参考可能是 `MT`。
- 如果开启 motif 分析，`genome_fasta`、`chrom_sizes`、`motif_db` 必须都存在。
- 如果开启 TSS profile 或 fingerprint QC，`effective_genome_size` 必须是正整数。

## 单步脚本运行

生成每一步 shell 脚本：

```bash
python scripts/00_trim.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/00_trim.sh
python scripts/01_qc.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/01_qc.sh
python scripts/02_align_filter.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/02_align_filter.sh
python scripts/03_peak_call.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/03_peak_call.sh
python scripts/04_annotation.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/04_annotation.sh
python scripts/05_motif.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/05_motif.sh
python scripts/06_visualization.py --config examples/config.yaml --samples examples/samples.tsv --emit-shell output/06_visualization.sh
```

按顺序运行：

```bash
bash output/00_trim.sh
bash output/01_qc.sh
bash output/02_align_filter.sh
bash output/03_peak_call.sh
bash output/04_annotation.sh
bash output/05_motif.sh
bash output/06_visualization.sh
```

如果 `enable_adapter_trim: true`，不要跳过 `00_trim.sh`，因为第 02 步会默认读取 trimmed FASTQ。

## 一键全流程 shell

生成完整流程脚本：

```bash
python scripts/run_pipeline.py \
  --config examples/config.yaml \
  --samples examples/samples.tsv \
  --emit-shell output/run_all.sh
```

运行：

```bash
bash output/run_all.sh
```

只预览命令、不写脚本：

```bash
python scripts/run_pipeline.py \
  --config examples/config.yaml \
  --samples examples/samples.tsv \
  --dry-run
```

## Snakemake 运行

先 dry run：

```bash
snakemake -n --cores 8
```

正式运行：

```bash
snakemake --cores 8
```

使用其他 config：

```bash
snakemake --cores 8 --configfile path/to/config.yaml
```

使用其他 samples.tsv：

```bash
snakemake --cores 8 --config samples=path/to/samples.tsv
```

如果 VS Code 里 `Snakefile` 出现很多红色波浪线，通常是因为编辑器把 Snakemake DSL 当成普通 Python。以 Snakemake 自己的 dry run 为准：

```bash
snakemake -n --cores 8
```

## 输出目录

```text
output/
  trimmed/        fastp 修剪后的 FASTQ 和 fastp HTML/JSON 报告
  qc/             raw/trimmed FastQC 报告，以及片段长度、TSS、fingerprint QC
  alignment/      Bowtie2 coordinate-sorted BAM
  filtered/       过滤、去重复、去线粒体、blacklist 过滤、Tn5 shift 后的 BAM
  peaks/          MACS3 peak 文件
  coverage/       bigWig 信号轨道
  fragments/      nucleosome banding QC 使用的片段长度表
  annotation/     peak 注释表和汇总
  motif/          MEME 输出或明确的失败原因标记文件
  visualization/  最终 TSV/HTML 汇总
  logs/           每个样本的日志
```

## 结果检查建议

`00_trim` 和 `01_qc` 后：

- 查看 `output/trimmed/<sample>/<sample>.fastp.html`。
- 比较 `output/qc/<sample>/` 下 raw FastQC 和 trimmed FastQC。
- 接头污染应在 trimmed FastQC 中明显改善。

`02_align_filter` 后：

- 查看 `output/logs/<sample>/<sample>.bowtie2.log` 的总体比对率。
- 查看 `output/logs/<sample>/<sample>.flagstat.txt`。
- 确认 `output/filtered/<sample>/<sample>.pre_shifted.bam` 和 `<sample>.shifted.bam` 都存在并已建 index。
- 确认线粒体 reads 按 `mito_chr_name` 被去除。

`03_peak_call` 后：

- 查看 `output/logs/<sample>/<sample>.macs3.log`。
- 确认 `output/peaks/<sample>/<sample>_peaks.narrowPeak` 非空。
- 查看 `output/fragments/<sample>/<sample>.fraglen.txt`，确认 ATAC-seq 片段长度分布是否合理。

`04_annotation` 后：

- 查看 `output/annotation/<sample>_peak_annotation.tsv`。
- 如果出现染色体命名相关 warning，检查 peak 文件和 GTF 是否一个用 `chr1`、另一个用 `1`。

`05_motif` 后：

- 查看 `output/motif/<sample>/meme-chip.html`。
- 如果没有 HTML，查看 `output/motif/<sample>/` 下的标记文件，例如 `MOTIF_DB_MISSING.txt`、`PEAK_FASTA_MISSING.txt`、`MOTIF_FAILED.txt`。

`06_visualization` 后：

- 打开 `output/visualization/visualization_summary.html`。

## 常见问题

`IsADirectoryError: [Errno 21] Is a directory: '.'`

: 通常是 config 变量为空或没有正确展开。请直接写文件名，例如 `--config examples/config.yaml`，不要传空的 `$CONFIG`。

第 02 步找不到 trimmed FASTQ

: 先运行第 00 步；如果你确实想直接比对 raw FASTQ，则把 `enable_adapter_trim` 设为 `false`。

Motif 没有生成 HTML

: 检查 `genome_fasta`、`chrom_sizes` 和 `motif_db`。当前版本会在 `output/motif/<sample>/` 写出明确失败原因。

FastQC 仍然提示 per-base sequence content 异常

: ATAC-seq/Tn5 文库中这类偏倚可能是正常现象。更需要关注 adapter content 是否改善、片段长度分布是否合理、TSS enrichment 是否足够。

没有明显 nucleosome banding

: 可能是文库质量差、过度片段化、有效核 reads 太少、双端片段处理错误或过滤过严。请确认片段长度使用的是双端 TLEN，而不是单端 read length。

线粒体比例很高

: 这是 ATAC-seq 常见的文库质量问题。流程会在比对后去除线粒体 reads，但高线粒体比例仍代表可用 nuclear reads 减少。

`chrM` 没有被去掉

: 检查参考基因组里线粒体染色体名到底是 `chrM`、`MT` 还是其他名字，然后修改 `mito_chr_name`。
