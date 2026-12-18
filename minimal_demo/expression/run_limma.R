#!/usr/bin/env Rscript
# Single-comparison adaptation of GEO/geo_data/run_geo_deg_limma.R.
suppressPackageStartupMessages(library(limma))
MIN_GROUP_SIZE <- 3

read_expression <- function(expr_path) {
  input <- gzfile(expr_path, open = "rt")
  on.exit(close(input))
  lines <- readLines(input, warn = FALSE, encoding = "UTF-8")
  start_idx <- which(startsWith(lines, "!series_matrix_table_begin"))[1] + 1
  end_idx <- which(startsWith(lines, "!series_matrix_table_end"))[1] - 1
  if (is.na(start_idx) || is.na(end_idx) || start_idx > end_idx) {
    stop(sprintf("Unable to locate expression matrix table in %s", expr_path))
  }

  expr <- read.delim(
    text = paste(lines[start_idx:end_idx], collapse = "\n"),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = ""
  )
  colnames(expr) <- trimws(gsub('"', "", colnames(expr), fixed = TRUE))
  expr$ID_REF <- trimws(gsub('"', "", expr$ID_REF, fixed = TRUE))

  sample_cols <- setdiff(colnames(expr), "ID_REF")
  for (col in sample_cols) {
    expr[[col]] <- suppressWarnings(as.numeric(gsub('"', "", expr[[col]], fixed = TRUE)))
  }

  mat <- as.matrix(expr[, sample_cols, drop = FALSE])
  rownames(mat) <- expr$ID_REF
  mode(mat) <- "numeric"

  qx <- suppressWarnings(as.numeric(quantile(mat, probs = c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE, names = FALSE)))
  needs_log2 <- isTRUE(qx[5] > 100 || ((qx[6] - qx[1]) > 50 && qx[2] > 0))
  if (needs_log2) {
    mat[mat <= -1] <- NA_real_
    mat <- log2(mat + 1)
  }

  keep_rows <- rowSums(is.finite(mat)) >= max(2, ceiling(ncol(mat) * 0.5))
  mat <- mat[keep_rows, , drop = FALSE]
  list(mat = mat, needs_log2 = needs_log2)
}

parse_gpl_annotation <- function(path) {
  input <- gzfile(path, open = "rt")
  on.exit(close(input))
  lines <- readLines(input, warn = FALSE, encoding = "UTF-8")
  header_idx <- which(startsWith(lines, "ID\t"))[1]
  if (is.na(header_idx)) {
    stop(sprintf("Unable to locate annotation table header in %s", path))
  }

  annot <- read.delim(
    text = paste(lines[header_idx:length(lines)], collapse = "\n"),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )

  lowered <- tolower(colnames(annot))
  symbol_idx <- grep("gene[[:space:]_]*symbol|^symbol$", lowered)[1]
  id_idx <- grep("^id$", lowered)[1]
  if (is.na(symbol_idx) || is.na(id_idx)) {
    stop(sprintf("Unable to locate Gene symbol column in %s", path))
  }

  out <- annot[, c(id_idx, symbol_idx)]
  colnames(out) <- c("Probe", "GeneSymbol")
  out$Probe <- trimws(gsub('"', "", as.character(out$Probe), fixed = TRUE))
  gene_vals <- as.character(out$GeneSymbol)
  gene_vals[is.na(gene_vals)] <- ""
  out$GeneSymbol <- trimws(sapply(strsplit(gene_vals, "\\s*///\\s*|;|,", perl = TRUE), `[`, 1))
  out <- out[!duplicated(out$Probe), , drop = FALSE]
  out
}

compute_deg_limma <- function(expr, control_samples, treat_samples) {
  control <- intersect(control_samples, colnames(expr))
  treat <- intersect(treat_samples, colnames(expr))
  if (length(control) < MIN_GROUP_SIZE || length(treat) < MIN_GROUP_SIZE) {
    return(NULL)
  }

  sub_expr <- expr[, c(control, treat), drop = FALSE]
  keep_rows <- rowSums(is.finite(sub_expr)) >= 2
  sub_expr <- sub_expr[keep_rows, , drop = FALSE]
  if (nrow(sub_expr) == 0) {
    return(NULL)
  }

  group <- factor(c(rep("control", length(control)), rep("treat", length(treat))), levels = c("control", "treat"))
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)

  fit <- lmFit(sub_expr, design)
  contrast <- makeContrasts(treat - control, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contrast))
  tt <- topTable(fit2, coef = 1, number = Inf, sort.by = "none", adjust.method = "BH")
  if (nrow(tt) == 0) {
    return(NULL)
  }

  data.frame(
    Probe = rownames(tt),
    log2FC = tt$logFC,
    P = tt$P.Value,
    FDR = tt$adj.P.Val,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript run_limma.R MATRIX.txt.gz GPL.annot.gz sample_groups.tsv output.tsv")
}
class_df <- read.delim(args[3], colClasses = "character", na.strings = character(0))
control <- class_df$samples[class_df$control == "Normal"]
treat <- class_df$samples[class_df$treat == "Ankylosing_spondylitis"]
expr <- read_expression(args[1])
stopifnot(length(control) == 16, length(treat) == 16,
          !anyDuplicated(c(control, treat)), all(c(control, treat) %in% colnames(expr$mat)))
deg <- compute_deg_limma(expr$mat, control, treat)
if (is.null(deg)) stop("No differential expression results for the specified comparison")
annot <- parse_gpl_annotation(args[2])
deg <- merge(deg, annot, by = "Probe", all.x = TRUE)
deg$GeneSymbol[is.na(deg$GeneSymbol)] <- ""
deg <- deg[, c("Probe", "GeneSymbol", "log2FC", "P", "FDR")]
dir.create(dirname(args[4]), recursive = TRUE, showWarnings = FALSE)
write.table(deg, args[4], sep = "\t", row.names = FALSE, quote = FALSE)
cat("R", as.character(getRversion()), "| limma", as.character(packageVersion("limma")),
    "| log2(x+1) applied:", expr$needs_log2, "| probe-level rows:", nrow(deg), "\n")
