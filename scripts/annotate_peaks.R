#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(GenomicFeatures)
  library(ChIPseeker)
  library(rtracklayer)
})

option_list <- list(
  make_option(c("--peaks"), type = "character", help = "Peak file in narrowPeak format"),
  make_option(c("--gtf"), type = "character", default = "", help = "Gene annotation GTF file"),
  make_option(c("--sample-id"), type = "character", default = "sample", help = "Sample identifier"),
  make_option(c("--output-dir"), type = "character", help = "Output directory")
)

parser <- OptionParser(option_list = option_list)
opts <- parse_args(parser)

first_present <- function(options, keys) {
  for (key in keys) {
    value <- options[[key]]
    if (!is.null(value) && nzchar(value)) {
      return(value)
    }
  }
  NULL
}

peaks_path <- first_present(opts, c("peaks"))
gtf_path <- first_present(opts, c("gtf"))
sample_id <- first_present(opts, c("sample_id", "sample.id", "sample-id"))
output_dir <- first_present(opts, c("output_dir", "output.dir", "output-dir"))

if (is.null(peaks_path) || is.null(output_dir)) {
  stop("Error: --peaks and --output-dir are required arguments.")
}
if (is.null(sample_id)) {
  sample_id <- "sample"
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(output_dir, paste0(sample_id, "_peak_annotation.tsv"))
summary_file <- file.path(output_dir, paste0(sample_id, "_annotation_summary.txt"))

write_empty_outputs <- function(message) {
  writeLines(message, con = summary_file)
  write.table(
    data.frame(),
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

tryCatch({
  if (!file.exists(peaks_path)) {
    stop(paste("Peak file not found:", peaks_path))
  }

  peak <- readPeakFile(peaks_path)

  if (!is.null(gtf_path) && nzchar(gtf_path) && file.exists(gtf_path)) {
    txdb <- makeTxDbFromGFF(gtf_path, format = "gtf")
  } else {
    if (!requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
      stop("No valid GTF provided and TxDb.Hsapiens.UCSC.hg38.knownGene is not installed.")
    }
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
  }

  peak_anno <- annotatePeak(
    peak,
    TxDb = txdb,
    tssRegion = c(-3000, 3000),
    level = "gene"
  )

  anno_df <- as.data.frame(peak_anno)

  if (!is.null(gtf_path) && nzchar(gtf_path) && file.exists(gtf_path)) {
    gtf_genes <- import(gtf_path, format = "gtf")
    gtf_genes <- as.data.frame(gtf_genes[gtf_genes$type == "gene", ])

    if (all(c("gene_id", "gene_name") %in% colnames(gtf_genes)) &&
        "geneId" %in% colnames(anno_df)) {
      gene_map <- unique(gtf_genes[, c("gene_id", "gene_name")])
      anno_df <- merge(
        anno_df,
        gene_map,
        by.x = "geneId",
        by.y = "gene_id",
        all.x = TRUE,
        sort = FALSE
      )
      colnames(anno_df)[colnames(anno_df) == "gene_name"] <- "SYMBOL"
    }
  }

  write.table(
    anno_df,
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )

  capture.output(print(summary(peak_anno)), file = summary_file)
}, error = function(e) {
  write_empty_outputs(c(
    paste("Annotation failed:", e$message),
    "",
    "Troubleshooting:",
    "1. Check that the peak and GTF file paths are correct.",
    "2. Install ChIPseeker, GenomicFeatures, and rtracklayer.",
    "3. For fallback hg38 annotation, install TxDb.Hsapiens.UCSC.hg38.knownGene."
  ))
  quit(status = 0)
})
