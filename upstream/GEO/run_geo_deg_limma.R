#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
  library(readxl)
})

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || is.na(x) || identical(x, "")) y else x
}

args <- commandArgs(trailingOnly = TRUE)
mode <- "human"
for (arg in args) {
  if (startsWith(arg, "--mode=")) {
    mode <- sub("^--mode=", "", arg)
  }
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
BASE_DIR <- file.path(dirname(normalizePath(script)), "..", "..", "work", "GEO", "geo_data")
GPL_DIR <- file.path(BASE_DIR, "GPL_Annotation")
MIN_GROUP_SIZE <- 3

if (identical(mode, "human")) {
  DATA_DIR <- file.path(BASE_DIR, "Homo_sapians")
  CLASS_DIR <- file.path(DATA_DIR, "class")
  EXPR_DIR <- file.path(DATA_DIR, "expression")
  OUTPUT_DIR <- file.path(DATA_DIR, "deg_results")
  RUN_LOG <- file.path(OUTPUT_DIR, "deg_run_log.tsv")
  QC_LOG <- file.path(OUTPUT_DIR, "deg_qc_log.tsv")
  SUMMARY_MD <- NULL
  CLASS_RECURSIVE <- TRUE
} else if (identical(mode, "mouse")) {
  DATA_DIR <- file.path(BASE_DIR, "Mus_musculus")
  CLASS_DIR <- file.path(DATA_DIR, "class")
  EXPR_DIR <- file.path(DATA_DIR, "expression")
  OUTPUT_DIR <- file.path(DATA_DIR, "deg_results")
  RUN_LOG <- file.path(OUTPUT_DIR, "deg_run_log.tsv")
  QC_LOG <- file.path(OUTPUT_DIR, "deg_qc_log.tsv")
  SUMMARY_MD <- file.path(OUTPUT_DIR, "DEG_RUN_SUMMARY_CN.md")
  CLASS_RECURSIVE <- FALSE
  MOUSE_XLSX <- file.path(BASE_DIR, "..", "小鼠数据.xlsx")
  MOUSE_XLSX_FALLBACK <- file.path(BASE_DIR, "..", "mouse_data_before_path_update.xlsx")
} else {
  stop(sprintf("Unsupported mode: %s", mode))
}

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

sanitize_token <- function(value) {
  value <- trimws(as.character(value %||% ""))
  value <- gsub("\\s+", "_", value, perl = TRUE)
  value <- gsub("[^A-Za-z0-9._+=-]+", "_", value, perl = TRUE)
  value <- gsub("^_+|_+$", "", value, perl = TRUE)
  ifelse(nzchar(value), value, "NA")
}

sanitize_folder_name <- function(value) {
  value <- trimws(as.character(value %||% ""))
  value <- gsub('[<>:"/\\\\|?*]+', "_", value, perl = TRUE)
  ifelse(nzchar(value), value, "UNCLASSIFIED")
}

read_text_table_with_fallback <- function(path, sep = "\t") {
  encodings <- c("UTF-8", "UTF-8-BOM", "GB18030", "CP1252", "latin1")
  last_error <- NULL
  for (enc in encodings) {
    out <- tryCatch(
      read.delim(
        path,
        sep = sep,
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        fill = TRUE,
        quote = "",
        comment.char = "",
        fileEncoding = enc
      ),
      error = function(e) e
    )
    if (!inherits(out, "error")) {
      return(out)
    }
    last_error <- out
  }
  stop(last_error)
}

parse_gpl_annotation <- function(gpl_id) {
  candidates <- file.path(GPL_DIR, c(sprintf("%s.annot.gz", gpl_id), sprintf("%s.soft.gz", gpl_id)))
  path <- candidates[file.exists(candidates)][1]
  if (is.na(path)) {
    stop(sprintf("Missing GPL annotation file: %s", file.path(GPL_DIR, sprintf("%s.annot.gz", gpl_id))))
  }

  lines <- readLines(gzfile(path, open = "rt"), warn = FALSE, encoding = "UTF-8")
  header_idx <- which(startsWith(lines, "ID\t"))[1]
  if (is.na(header_idx)) {
    stop(sprintf("Unable to locate annotation table header in %s", path))
  }

  annot <- read.delim(
    gzfile(path, open = "rt"),
    sep = "\t",
    header = TRUE,
    skip = header_idx - 1,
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

extract_gpl_id <- function(expr_path) {
  header <- readLines(gzfile(expr_path, open = "rt"), n = 80, warn = FALSE, encoding = "UTF-8")
  gpl_line <- grep("^!Series_platform_id", header, value = TRUE)[1]
  if (is.na(gpl_line)) {
    stop(sprintf("Unable to extract GPL ID from %s", expr_path))
  }
  trimws(gsub('"', "", sub("^!Series_platform_id\\s+", "", gpl_line)))
}

read_expression <- function(expr_path) {
  lines <- readLines(gzfile(expr_path, open = "rt"), warn = FALSE, encoding = "UTF-8")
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

read_class_file <- function(class_path) {
  df <- read_text_table_with_fallback(class_path, sep = "\t")
  keep_cols <- which(trimws(colnames(df)) != "")
  df <- df[, keep_cols, drop = FALSE]
  colnames(df) <- trimws(colnames(df))
  if (ncol(df) < 3) {
    stop(sprintf("Class file has fewer than 3 columns: %s", class_path))
  }
  df
}

build_comparisons <- function(class_df) {
  sample_col <- colnames(class_df)[1]
  control_col <- colnames(class_df)[2]
  treat_col <- colnames(class_df)[3]
  strat_cols <- colnames(class_df)[-(1:3)]

  groups <- list(list(keys = character(0), df = class_df))
  if (length(strat_cols) > 0) {
    key_df <- class_df[, strat_cols, drop = FALSE]
    key_df[is.na(key_df)] <- ""
    key_strings <- apply(key_df, 1, function(x) paste(x, collapse = "\r"))
    split_idx <- split(seq_len(nrow(class_df)), key_strings)
    groups <- lapply(split_idx, function(idx) {
      sub_df <- class_df[idx, , drop = FALSE]
      keys <- as.character(sub_df[1, strat_cols, drop = TRUE])
      list(keys = keys, df = sub_df)
    })
  }

  comparisons <- list()
  for (grp in groups) {
    sub_df <- grp$df
    strat_pairs <- list()
    if (length(strat_cols) > 0) {
      for (i in seq_along(strat_cols)) {
        value <- trimws(as.character(grp$keys[i] %||% ""))
        if (!nzchar(value)) next
        strat_pairs[[length(strat_pairs) + 1]] <- c(strat_cols[i], value)
      }
    }

    control_labels <- unique(trimws(as.character(sub_df[[control_col]])))
    control_labels <- control_labels[nzchar(control_labels)]
    treat_labels <- unique(trimws(as.character(sub_df[[treat_col]])))
    treat_labels <- treat_labels[nzchar(treat_labels)]

    for (control_label in control_labels) {
      control_samples <- trimws(as.character(sub_df[sub_df[[control_col]] == control_label, sample_col]))
      control_samples <- control_samples[nzchar(control_samples)]
      for (treat_label in treat_labels) {
        treat_samples <- trimws(as.character(sub_df[sub_df[[treat_col]] == treat_label, sample_col]))
        treat_samples <- treat_samples[nzchar(treat_samples)]
        if (length(control_samples) < MIN_GROUP_SIZE || length(treat_samples) < MIN_GROUP_SIZE) next

        parts <- character(0)
        if (length(strat_pairs) > 0) {
          parts <- vapply(strat_pairs, function(x) sprintf("%s=%s", sanitize_token(x[[1]]), sanitize_token(x[[2]])), character(1))
        }
        context <- if (length(parts) > 0) paste(parts, collapse = "__") else "overall"
        comp_id <- sprintf("%s__%s_vs_%s", context, sanitize_token(treat_label), sanitize_token(control_label))
        comparisons[[length(comparisons) + 1]] <- list(
          comparison_id = comp_id,
          control_samples = control_samples,
          treat_samples = treat_samples
        )
      }
    }
  }
  comparisons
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

merge_comparisons <- function(results) {
  if (length(results) == 0) {
    return(data.frame(Probe = character(), GeneSymbol = character(), stringsAsFactors = FALSE))
  }
  wide <- NULL
  for (item in results) {
    comp_id <- item[[1]]
    df <- item[[2]]
    colnames(df)[colnames(df) == "log2FC"] <- sprintf("log2FC__%s", comp_id)
    colnames(df)[colnames(df) == "P"] <- sprintf("P__%s", comp_id)
    colnames(df)[colnames(df) == "FDR"] <- sprintf("FDR__%s", comp_id)
    if (is.null(wide)) {
      wide <- df
    } else {
      wide <- merge(wide, df, by = c("Probe", "GeneSymbol"), all = TRUE)
    }
  }
  wide
}

read_mouse_type_mapping <- function() {
  candidate_paths <- c(MOUSE_XLSX, MOUSE_XLSX_FALLBACK)
  for (path in candidate_paths) {
    if (!file.exists(path)) next
    tbl <- tryCatch(readxl::read_xlsx(path), error = function(e) NULL)
    if (is.null(tbl) || nrow(tbl) == 0) next
    if (!all(c("Series", "对比类型") %in% colnames(tbl))) next
    series_vals <- as.character(tbl$Series)
    type_vals <- as.character(tbl$`对比类型`)
    series_vals[is.na(series_vals)] <- ""
    type_vals[is.na(type_vals)] <- ""
    mapping <- setNames(type_vals, series_vals)
    mapping <- mapping[nzchar(names(mapping))]
    if (length(mapping) > 0) return(mapping)
  }
  stop("Unable to locate Series/对比类型 columns in mouse workbook")
}

resolve_category <- function(gse, type_map) {
  category <- trimws(as.character(type_map[gse] %||% ""))
  match_mode <- "exact"
  if (!nzchar(category) && grepl("-", gse, fixed = TRUE)) {
    base_gse <- sub("-.*$", "", gse)
    category <- trimws(as.character(type_map[base_gse] %||% ""))
    match_mode <- if (nzchar(category)) "prefix" else "missing"
  } else if (!nzchar(category)) {
    match_mode <- "missing"
  }
  if (!nzchar(category)) category <- "UNCLASSIFIED"
  list(category = category, match_mode = match_mode)
}

write_summary <- function(run_df, qc_df) {
  if (is.null(SUMMARY_MD)) return(invisible(NULL))
  ok_count <- sum(run_df$Status == "OK")
  skip_count <- sum(run_df$Status == "SKIP")
  err_count <- sum(run_df$Status == "ERROR")
  warn_count <- if (nrow(qc_df) > 0) sum(qc_df$Status == "WARN") else 0
  category_counts <- sort(table(run_df$CategoryFolder[run_df$Status == "OK"]), decreasing = FALSE)
  missing_map <- run_df$GSE[run_df$CategoryMatch == "missing"]

  lines <- c(
    "# GEO 小鼠数据 limma 差异分析结果汇总",
    "",
    sprintf("结果目录：`%s`", OUTPUT_DIR),
    "",
    "## 本次计算范围",
    "",
    sprintf("- 仅处理 `%s` 根目录下以 `GSE` 开头的 class 文件", CLASS_DIR),
    sprintf("- 每个 comparison 必须满足 `control >= %d` 且 `treat >= %d`", MIN_GROUP_SIZE, MIN_GROUP_SIZE),
    sprintf("- 表达矩阵来自 `%s`", EXPR_DIR),
    sprintf("- GPL 注释来自 `%s`", GPL_DIR),
    "",
    "## 结果概况",
    "",
    sprintf("- class 文件数：%d", nrow(run_df)),
    sprintf("- 成功生成结果的数据集数：%d", ok_count),
    sprintf("- 跳过的数据集数：%d", skip_count),
    sprintf("- 报错的数据集数：%d", err_count),
    sprintf("- 质控提示 comparison 数：%d", warn_count),
    "",
    "## 分类目录计数",
    ""
  )

  if (length(category_counts) > 0) {
    for (i in seq_along(category_counts)) {
      lines <- c(lines, sprintf("- `%s`：%d", names(category_counts)[i], as.integer(category_counts[[i]])))
    }
  }
  if (length(missing_map) > 0) {
    lines <- c(lines, "", "## 未从表格直接匹配到分类的 GSE", "")
    for (gse in missing_map) {
      lines <- c(lines, sprintf("- `%s`", gse))
    }
  }
  writeLines(lines, SUMMARY_MD, useBytes = TRUE)
}

process_one_human <- function(class_path, annot_cache) {
  gse <- sub("_series_matrix_sample_class_table.txt$", "", basename(class_path))
  class_folder <- basename(dirname(class_path))
  parent_tag <- sanitize_token(class_folder)
  output_stem <- if (nzchar(parent_tag)) sprintf("%s_%s", gse, parent_tag) else gse
  expr_path <- file.path(EXPR_DIR, sprintf("%s_series_matrix.txt.gz", gse))
  output_dir <- file.path(OUTPUT_DIR, class_folder)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  run_info <- data.frame(
    GSE = gse,
    ClassFolder = class_folder,
    Status = "OK",
    Reason = "",
    Comparisons = 0,
    Output = "",
    stringsAsFactors = FALSE
  )
  qc_rows <- list()

  result <- tryCatch({
    class_df <- read_class_file(class_path)
    expr_info <- read_expression(expr_path)
    expr <- expr_info$mat
    gpl_id <- extract_gpl_id(expr_path)
    if (is.null(annot_cache[[gpl_id]])) {
      annot_cache[[gpl_id]] <- parse_gpl_annotation(gpl_id)
    }
    annot <- annot_cache[[gpl_id]]

    comparisons <- build_comparisons(class_df)
    if (length(comparisons) == 0) {
      run_info$Status <- "SKIP"
      run_info$Reason <- sprintf("No valid comparison with >=%d samples per group", MIN_GROUP_SIZE)
      return(list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache))
    }

    deg_results <- list()
    for (comp in comparisons) {
      deg <- compute_deg_limma(expr, comp$control_samples, comp$treat_samples)
      if (is.null(deg) || nrow(deg) == 0) {
        qc_rows[[length(qc_rows) + 1]] <- data.frame(
          GSE = gse,
          ClassFolder = class_folder,
          Comparison = comp$comparison_id,
          Status = "SKIP",
          Reason = "Insufficient matched expression samples or empty matrix",
          UniqueP = 0,
          UniqueFDR = 0,
          Rows = 0,
          stringsAsFactors = FALSE
        )
        next
      }

      deg <- merge(deg, annot, by = "Probe", all.x = TRUE)
      deg$GeneSymbol[is.na(deg$GeneSymbol)] <- ""
      deg <- deg[, c("Probe", "GeneSymbol", "log2FC", "P", "FDR")]
      unique_p <- length(unique(round(deg$P[is.finite(deg$P)], 12)))
      unique_fdr <- length(unique(round(deg$FDR[is.finite(deg$FDR)], 12)))
      status <- "OK"
      reason <- ""
      if (unique_p <= 1) {
        status <- "WARN"
        reason <- "P values are identical or nearly identical"
      } else if (unique_fdr <= 1) {
        status <- "WARN"
        reason <- "FDR values are identical or nearly identical"
      }
      qc_rows[[length(qc_rows) + 1]] <- data.frame(
        GSE = gse,
        ClassFolder = class_folder,
        Comparison = comp$comparison_id,
        Status = status,
        Reason = reason,
        UniqueP = unique_p,
        UniqueFDR = unique_fdr,
        Rows = nrow(deg),
        stringsAsFactors = FALSE
      )
      deg_results[[length(deg_results) + 1]] <- list(comp$comparison_id, deg)
    }

    if (length(deg_results) == 0) {
      run_info$Status <- "SKIP"
      run_info$Reason <- "No DEG result generated"
      return(list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache))
    }

    wide <- merge_comparisons(deg_results)
    out_path <- file.path(output_dir, sprintf("%s_DEG_FC_P_FDR_wide.tsv", output_stem))
    write.table(wide, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
    run_info$Comparisons <- length(deg_results)
    run_info$Output <- out_path
    run_info$Reason <- sprintf("GPL=%s; log2=%s; method=limma", gpl_id, expr_info$needs_log2)
    list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache)
  }, error = function(e) {
    run_info$Status <- "ERROR"
    run_info$Reason <- conditionMessage(e)
    list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache)
  })
  result
}

process_one_mouse <- function(class_path, annot_cache, type_map) {
  gse <- sub("_series_matrix_sample_class_table.txt$", "", basename(class_path))
  expr_path <- file.path(EXPR_DIR, sprintf("%s_series_matrix.txt.gz", gse))
  resolved <- resolve_category(gse, type_map)
  category_raw <- resolved$category
  category_folder <- sanitize_folder_name(category_raw)
  category_match <- resolved$match_mode
  output_dir <- file.path(OUTPUT_DIR, category_folder)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_stem <- sprintf("%s_%s", gse, sanitize_token(category_folder))

  run_info <- data.frame(
    GSE = gse,
    CategoryRaw = category_raw,
    CategoryFolder = category_folder,
    CategoryMatch = category_match,
    Status = "OK",
    Reason = "",
    Comparisons = 0,
    Output = "",
    stringsAsFactors = FALSE
  )
  qc_rows <- list()

  result <- tryCatch({
    class_df <- read_class_file(class_path)
    expr_info <- read_expression(expr_path)
    expr <- expr_info$mat
    gpl_id <- extract_gpl_id(expr_path)
    if (is.null(annot_cache[[gpl_id]])) {
      annot_cache[[gpl_id]] <- parse_gpl_annotation(gpl_id)
    }
    annot <- annot_cache[[gpl_id]]

    comparisons <- build_comparisons(class_df)
    if (length(comparisons) == 0) {
      run_info$Status <- "SKIP"
      run_info$Reason <- sprintf("No valid comparison with >=%d samples per group", MIN_GROUP_SIZE)
      return(list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache))
    }

    deg_results <- list()
    for (comp in comparisons) {
      deg <- compute_deg_limma(expr, comp$control_samples, comp$treat_samples)
      if (is.null(deg) || nrow(deg) == 0) {
        qc_rows[[length(qc_rows) + 1]] <- data.frame(
          GSE = gse,
          CategoryFolder = category_folder,
          Comparison = comp$comparison_id,
          Status = "SKIP",
          Reason = "Insufficient matched expression samples or empty matrix",
          UniqueP = 0,
          UniqueFDR = 0,
          Rows = 0,
          stringsAsFactors = FALSE
        )
        next
      }

      deg <- merge(deg, annot, by = "Probe", all.x = TRUE)
      deg$GeneSymbol[is.na(deg$GeneSymbol)] <- ""
      deg <- deg[, c("Probe", "GeneSymbol", "log2FC", "P", "FDR")]
      unique_p <- length(unique(round(deg$P[is.finite(deg$P)], 12)))
      unique_fdr <- length(unique(round(deg$FDR[is.finite(deg$FDR)], 12)))
      status <- "OK"
      reason <- ""
      if (unique_p <= 1) {
        status <- "WARN"
        reason <- "P values are identical or nearly identical"
      } else if (unique_fdr <= 1) {
        status <- "WARN"
        reason <- "FDR values are identical or nearly identical"
      }
      qc_rows[[length(qc_rows) + 1]] <- data.frame(
        GSE = gse,
        CategoryFolder = category_folder,
        Comparison = comp$comparison_id,
        Status = status,
        Reason = reason,
        UniqueP = unique_p,
        UniqueFDR = unique_fdr,
        Rows = nrow(deg),
        stringsAsFactors = FALSE
      )
      deg_results[[length(deg_results) + 1]] <- list(comp$comparison_id, deg)
    }

    if (length(deg_results) == 0) {
      run_info$Status <- "SKIP"
      run_info$Reason <- "No DEG result generated"
      return(list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache))
    }

    wide <- merge_comparisons(deg_results)
    out_path <- file.path(output_dir, sprintf("%s_DEG_FC_P_FDR_wide.tsv", output_stem))
    write.table(wide, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
    run_info$Comparisons <- length(deg_results)
    run_info$Output <- out_path
    run_info$Reason <- sprintf("GPL=%s; log2=%s; method=limma", gpl_id, expr_info$needs_log2)
    list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache)
  }, error = function(e) {
    run_info$Status <- "ERROR"
    run_info$Reason <- conditionMessage(e)
    list(run_info = run_info, qc_rows = qc_rows, annot_cache = annot_cache)
  })
  result
}

main <- function() {
  pattern <- "^GSE.*_sample_class_table\\.txt$"
  class_files <- list.files(CLASS_DIR, pattern = pattern, recursive = CLASS_RECURSIVE, full.names = TRUE)
  class_files <- sort(class_files)
  annot_cache <- new.env(parent = emptyenv())
  run_rows <- list()
  qc_rows <- list()

  if (identical(mode, "mouse")) {
    type_map <- read_mouse_type_mapping()
  } else {
    type_map <- NULL
  }

  for (i in seq_along(class_files)) {
    class_path <- class_files[[i]]
    cat(sprintf("[%d/%d] %s\n", i, length(class_files), basename(class_path)))
    if (identical(mode, "human")) {
      res <- process_one_human(class_path, annot_cache)
    } else {
      res <- process_one_mouse(class_path, annot_cache, type_map)
    }
    annot_cache <- res$annot_cache
    run_rows[[length(run_rows) + 1]] <- res$run_info
    if (length(res$qc_rows) > 0) {
      qc_rows <- c(qc_rows, res$qc_rows)
    }
  }

  run_df <- do.call(rbind, run_rows)
  qc_df <- if (length(qc_rows) > 0) do.call(rbind, qc_rows) else data.frame()
  write.table(run_df, RUN_LOG, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(qc_df, QC_LOG, sep = "\t", row.names = FALSE, quote = FALSE)
  write_summary(run_df, qc_df)
  cat(sprintf("Finished. Outputs in: %s\n", OUTPUT_DIR))
}

main()
