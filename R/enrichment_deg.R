#' Capture and persist g:Profiler database version info for a given module.
#'
#' Records the currently active g:Profiler database version/build used for
#' over-representation analysis, addressing the reviewer request to track
#' versions of external knowledge resources for reproducibility. Writes to
#' <output_dir>/metadata/gprofiler_version_<module_label>.txt. Failures
#' (e.g. no network access) are caught and logged as a warning rather than
#' interrupting the pipeline.
capture_gprofiler_version_info <- function(config, output_dir, module_label) {
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

  organism <- config$enrichment$organism %||% "hsapiens"

  result <- tryCatch(
    {
      if (!requireNamespace("gprofiler2", quietly = TRUE)) {
        stop("Package 'gprofiler2' not available.")
      }
      library(gprofiler2)
      db_info <- get_version_info(organism = organism)
      list(db_info = db_info, error = NULL)
    },
    error = function(e) list(db_info = NULL, error = conditionMessage(e))
  )

  out_file <- file.path(metadata_dir, paste0("gprofiler_version_", module_label, ".txt"))
  con <- file(out_file, open = "wt")
  on.exit(close(con), add = TRUE)

  writeLines(paste0("module: ", module_label), con)
  writeLines(paste0("organism: ", organism), con)
  writeLines(paste0("captured_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), con)
  writeLines("", con)

  if (!is.null(result$error)) {
    writeLines(paste0("status: failed"), con)
    writeLines(paste0("reason: ", result$error), con)
    warning(
      "g:Profiler version info capture failed for module '", module_label,
      "': ", result$error
    )
  } else {
    writeLines("status: ok", con)
    writeLines("", con)
    writeLines(capture.output(print(result$db_info)), con)
  }

  invisible(result$db_info)
}

run_deg_enrichment <- function(config) {
  if (isFALSE(config$analysis$run_deg_enrichment)) {
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  tables_dir <- file.path(output_dir, "tables", "enrichment", "deg")
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

  capture_gprofiler_version_info(config, output_dir, module_label = "deg")

  gprofiler_results <- list()
  gsea_results <- list()
  summary_rows <- list()
  skip_rows <- list()

  analysis_specs <- list(
    list(
      analysis_label = "deg_findmarkers",
      full_path = file.path(output_dir, "tables", "deg", "deg_full.tsv"),
      filtered_path = file.path(output_dir, "tables", "deg", "deg_filtered.tsv")
    ),
    list(
      analysis_label = "deg_pseudobulk",
      full_path = file.path(output_dir, "tables", "pseudobulk", "pseudobulk_full.tsv"),
      filtered_path = file.path(output_dir, "tables", "pseudobulk", "pseudobulk_filtered.tsv")
    )
  )

  pathways <- NULL
  if (isTRUE(config$enrichment$run_fgsea %||% TRUE)) {
    pathways <- tryCatch(
      build_fgsea_pathways(config),
      error = function(e) {
        warning("FGSEA pathway preparation failed: ", conditionMessage(e))
        NULL
      }
    )
  }

  for (spec in analysis_specs) {
    analysis_label <- spec$analysis_label

    if (!file.exists(spec$full_path)) {
      skip_rows[[length(skip_rows) + 1L]] <- data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = NA_character_,
        direction = NA_character_,
        method = NA_character_,
        reason = paste0("missing DEG full table: ", spec$full_path),
        stringsAsFactors = FALSE
      )
      next
    }

    deg_full <- read_tsv_table(spec$full_path)
    deg_filtered <- if (file.exists(spec$filtered_path)) read_tsv_table(spec$filtered_path) else NULL

    gp <- run_gprofiler_for_deg_analysis(
      deg_filtered = deg_filtered,
      deg_full = deg_full,
      config = config,
      analysis_label = analysis_label
    )
    if (!is.null(gp$results) && nrow(gp$results) > 0) {
      gprofiler_results[[analysis_label]] <- gp$results
      write_table(gp$results, file.path(tables_dir, paste0(analysis_label, "_gprofiler.tsv")))
    }
    summary_rows <- c(summary_rows, gp$summary)
    skip_rows <- c(skip_rows, gp$skips)

    fg <- run_fgsea_for_deg_analysis(
      deg_full = deg_full,
      pathways = pathways,
      config = config,
      analysis_label = analysis_label,
      tables_dir = tables_dir
    )
    if (!is.null(fg$results) && nrow(fg$results) > 0) {
      gsea_results[[analysis_label]] <- fg$results
      write_table(fg$results, file.path(tables_dir, paste0(analysis_label, "_fgsea.tsv")))
    }
    summary_rows <- c(summary_rows, fg$summary)
    skip_rows <- c(skip_rows, fg$skips)
  }

  summary_df <- bind_rows_or_null(summary_rows)
  skip_df <- bind_rows_or_null(skip_rows)
  gprofiler_df <- bind_rows_or_null(gprofiler_results)
  fgsea_df <- bind_rows_or_null(gsea_results)

  if (!is.null(summary_df) && nrow(summary_df) > 0) {
    write_table(summary_df, file.path(metadata_dir, "deg_enrichment_run_summary.tsv"))
  }
  if (!is.null(skip_df) && nrow(skip_df) > 0) {
    write_table(skip_df, file.path(metadata_dir, "deg_enrichment_skips.tsv"))
  }
  if (!is.null(gprofiler_df) && nrow(gprofiler_df) > 0) {
    write_table(gprofiler_df, file.path(tables_dir, "deg_gprofiler_combined.tsv"))
  }
  if (!is.null(fgsea_df) && nrow(fgsea_df) > 0) {
    write_table(fgsea_df, file.path(tables_dir, "deg_fgsea_combined.tsv"))
  }

  invisible(
    list(
      gprofiler = gprofiler_df,
      fgsea = fgsea_df,
      summary = summary_df,
      skips = skip_df
    )
  )
}

run_gprofiler_for_deg_analysis <- function(deg_filtered, deg_full, config, analysis_label) {
  if (isFALSE(config$enrichment$run_gprofiler %||% TRUE)) {
    return(list(results = NULL, summary = list(), skips = list()))
  }

  if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    return(list(
      results = NULL,
      summary = list(),
      skips = list(data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = NA_character_,
        direction = NA_character_,
        method = "gprofiler2::gost",
        reason = "package gprofiler2 not available",
        stringsAsFactors = FALSE
      ))
    ))
  }

  if (is.null(deg_filtered) || nrow(deg_filtered) == 0) {
    return(list(
      results = NULL,
      summary = list(),
      skips = list(data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = NA_character_,
        direction = NA_character_,
        method = "gprofiler2::gost",
        reason = "filtered DEG table empty",
        stringsAsFactors = FALSE
      ))
    ))
  }

  min_genes <- config$enrichment$min_genes_for_ora %||% 5
  rows <- split(deg_filtered, list(deg_filtered$cell_type, deg_filtered$direction), drop = TRUE)

  results <- list()
  summary <- list()
  skips <- list()

  for (name in names(rows)) {
    sub <- rows[[name]]
    cell_type <- unique(as.character(sub$cell_type))[[1]]
    direction <- unique(as.character(sub$direction))[[1]]
    genes <- unique(as.character(sub$gene))
    genes <- genes[!is.na(genes) & genes != ""]

    if (length(genes) < min_genes) {
      skips[[length(skips) + 1L]] <- data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = cell_type,
        direction = direction,
        method = "gprofiler2::gost",
        reason = paste0("fewer than ", min_genes, " genes for ORA"),
        stringsAsFactors = FALSE
      )
      next
    }

    custom_bg <- build_detected_gene_background(
      deg_full_celltype = deg_full[as.character(deg_full$cell_type) == cell_type, , drop = FALSE],
      config = config,
      cell_type = cell_type
    )

    gost_res <- tryCatch(
      do.call(
        gprofiler2::gost,
        build_gost_args(
          query = genes,
          organism = config$enrichment$organism,
          config = config,
          custom_bg = custom_bg
        )
      ),
      error = function(e) e
    )

    if (inherits(gost_res, "error")) {
      skips[[length(skips) + 1L]] <- data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = cell_type,
        direction = direction,
        method = "gprofiler2::gost",
        reason = paste0("gost failed: ", conditionMessage(gost_res)),
        stringsAsFactors = FALSE
      )
      next
    }

    if (is.null(gost_res$result) || nrow(gost_res$result) == 0) {
      summary[[length(summary) + 1L]] <- data.frame(
        analysis = analysis_label,
        method = "gprofiler2::gost",
        cell_type = cell_type,
        direction = direction,
        n_input_genes = length(genes),
        n_result_terms = 0,
        status = "completed",
        stringsAsFactors = FALSE
      )
      next
    }

    out <- standardize_gprofiler_results(
      gost_table = gost_res$result,
      analysis_label = analysis_label,
      comparison_name = unique(as.character(sub$comparison))[[1]],
      cell_type = cell_type,
      direction = direction,
      group1 = unique(as.character(sub$group1))[[1]],
      group2 = unique(as.character(sub$group2))[[1]],
      query_size = length(genes)
    )
    results[[length(results) + 1L]] <- out
    summary[[length(summary) + 1L]] <- data.frame(
      analysis = analysis_label,
      method = "gprofiler2::gost",
      cell_type = cell_type,
      direction = direction,
      n_input_genes = length(genes),
      n_result_terms = nrow(out),
      status = "completed",
      stringsAsFactors = FALSE
    )
  }

  list(
    results = bind_rows_or_null(results),
    summary = summary,
    skips = skips
  )
}

run_fgsea_for_deg_analysis <- function(deg_full, pathways, config, analysis_label, tables_dir) {
  if (isFALSE(config$enrichment$run_fgsea %||% TRUE)) {
    return(list(results = NULL, summary = list(), skips = list()))
  }

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    return(list(
      results = NULL,
      summary = list(),
      skips = list(data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = NA_character_,
        direction = NA_character_,
        method = "fgsea::fgsea",
        reason = "package fgsea not available",
        stringsAsFactors = FALSE
      ))
    ))
  }

  if (is.null(pathways) || length(pathways) == 0) {
    return(list(
      results = NULL,
      summary = list(),
      skips = list(data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = NA_character_,
        direction = NA_character_,
        method = "fgsea::fgsea",
        reason = "FGSEA pathways unavailable",
        stringsAsFactors = FALSE
      ))
    ))
  }

  cell_types <- sort(unique(as.character(deg_full$cell_type)))
  results <- list()
  summary <- list()
  skips <- list()
  min_ranked_genes <- config$enrichment$min_ranked_genes_for_fgsea %||% 20
  rank_metric <- config$enrichment$fgsea_rank_metric %||% "signed_log2fc"
  custom_gmt_path <- config$enrichment$custom_gmt_path
  pathway_source <- if (!is.null(custom_gmt_path) && nzchar(custom_gmt_path)) {
    paste0("custom_gmt:", basename(custom_gmt_path))
  } else {
    "MSigDB"
  }

  for (cell_type in cell_types) {
    sub <- deg_full[deg_full$cell_type == cell_type, , drop = FALSE]
    ranks <- build_ranked_gene_vector(sub, rank_metric = rank_metric)

    ranks_out <- data.frame(
      gene = names(ranks),
      rank_value = as.numeric(ranks),
      rank_metric = rank_metric,
      stringsAsFactors = FALSE
    )
    write_table(
      ranks_out,
      file.path(tables_dir, paste0(analysis_label, "_", sanitize_celltype_name(cell_type), "_fgsea_ranks.tsv"))
    )

    if (length(ranks) < min_ranked_genes) {
      skips[[length(skips) + 1L]] <- data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = cell_type,
        direction = NA_character_,
        method = "fgsea::fgsea",
        reason = paste0("fewer than ", min_ranked_genes, " ranked genes for FGSEA"),
        stringsAsFactors = FALSE
      )
      next
    }

    fgsea_res <- tryCatch(
      fgsea::fgsea(
        pathways = pathways,
        stats = ranks,
        minSize = config$enrichment$fgsea_min_size %||% 15,
        maxSize = config$enrichment$fgsea_max_size %||% 500,
        eps = config$enrichment$fgsea_eps %||% 1e-10
      ),
      error = function(e) e
    )

    if (inherits(fgsea_res, "error")) {
      skips[[length(skips) + 1L]] <- data.frame(
        analysis = analysis_label,
        module = "deg_enrichment",
        cell_type = cell_type,
        direction = NA_character_,
        method = "fgsea::fgsea",
        reason = paste0("fgsea failed: ", conditionMessage(fgsea_res)),
        stringsAsFactors = FALSE
      )
      next
    }

    if (is.null(fgsea_res) || nrow(fgsea_res) == 0) {
      summary[[length(summary) + 1L]] <- data.frame(
        analysis = analysis_label,
        method = "fgsea::fgsea",
        cell_type = cell_type,
        direction = NA_character_,
        n_input_genes = length(ranks),
        n_result_terms = 0,
        status = "completed",
        stringsAsFactors = FALSE
      )
      next
    }

    out <- standardize_fgsea_results(
      fgsea_table = as.data.frame(fgsea_res, stringsAsFactors = FALSE),
      analysis_label = analysis_label,
      comparison_name = unique(as.character(sub$comparison))[[1]],
      cell_type = cell_type,
      group1 = unique(as.character(sub$group1))[[1]],
      group2 = unique(as.character(sub$group2))[[1]],
      rank_metric = rank_metric,
      pathway_source = pathway_source
    )
    results[[length(results) + 1L]] <- out
    summary[[length(summary) + 1L]] <- data.frame(
      analysis = analysis_label,
      method = "fgsea::fgsea",
      cell_type = cell_type,
      direction = NA_character_,
      n_input_genes = length(ranks),
      n_result_terms = nrow(out),
      status = "completed",
      stringsAsFactors = FALSE
    )
  }

  list(
    results = bind_rows_or_null(results),
    summary = summary,
    skips = skips
  )
}

standardize_gprofiler_results <- function(gost_table, analysis_label, comparison_name, cell_type, direction, group1, group2, query_size) {
  term_col <- detect_first_existing(gost_table, c("term_name"))
  source_col <- detect_first_existing(gost_table, c("source"))
  pval_col <- detect_first_existing(gost_table, c("p_value", "p_value"))
  padj_col <- detect_first_existing(gost_table, c("p_value"))
  term_id_col <- detect_first_existing(gost_table, c("term_id", "native"))
  intersection_size_col <- detect_first_existing(gost_table, c("intersection_size"))
  term_size_col <- detect_first_existing(gost_table, c("term_size"))
  query_col <- detect_optional_existing(gost_table, c("query_size", "query"))
  genes_col <- detect_optional_existing(gost_table, c("intersection", "intersections", "query"))

  genes_value <- if (!is.null(genes_col)) {
    vapply(gost_table[[genes_col]], format_gene_list_string, character(1))
  } else {
    rep("", nrow(gost_table))
  }

  query_size_value <- if (!is.null(query_col) && query_col %in% colnames(gost_table)) {
    gost_table[[query_col]]
  } else {
    rep(query_size, nrow(gost_table))
  }

  term_ids <- as.character(gost_table[[term_id_col]])
  term_names <- as.character(gost_table[[term_col]])
  missing_term_names <- is.na(term_names) | trimws(term_names) == ""
  term_names[missing_term_names] <- term_ids[missing_term_names]

  data.frame(
    analysis = analysis_label,
    comparison = comparison_name,
    cell_type = cell_type,
    direction = direction,
    group1 = group1,
    group2 = group2,
    method = "gprofiler2::gost",
    source = gost_table[[source_col]],
    term_id = term_ids,
    term_name = term_names,
    p_value = gost_table[[pval_col]],
    adjusted_p_value = gost_table[[padj_col]],
    intersection_size = gost_table[[intersection_size_col]],
    query_size = query_size_value,
    term_size = gost_table[[term_size_col]],
    effect_direction = direction,
    genes = genes_value,
    stringsAsFactors = FALSE
  )
}

standardize_fgsea_results <- function(fgsea_table, analysis_label, comparison_name, cell_type, group1, group2,
                                       rank_metric = "signed_log2fc", pathway_source = "MSigDB") {
  leading_edge <- if ("leadingEdge" %in% colnames(fgsea_table)) {
    vapply(fgsea_table$leadingEdge, format_gene_list_string, character(1))
  } else {
    rep("", nrow(fgsea_table))
  }

  data.frame(
    analysis = analysis_label,
    comparison = comparison_name,
    cell_type = cell_type,
    direction = ifelse(fgsea_table$NES >= 0, "up_in_group1", "up_in_group2"),
    group1 = group1,
    group2 = group2,
    method = "fgsea::fgsea",
    source = pathway_source,
    rank_metric = rank_metric,
    term_id = fgsea_table$pathway,
    term_name = fgsea_table$pathway,
    p_value = fgsea_table$pval,
    adjusted_p_value = fgsea_table$padj,
    enrichment_score = fgsea_table$ES,
    normalized_enrichment_score = fgsea_table$NES,
    pathway_size = fgsea_table$size,
    effect_direction = ifelse(fgsea_table$NES >= 0, "up_in_group1", "up_in_group2"),
    leading_edge = leading_edge,
    stringsAsFactors = FALSE
  )
}

build_fgsea_pathways <- function(config) {
  custom_gmt_path <- config$enrichment$custom_gmt_path

  if (!is.null(custom_gmt_path) && nzchar(custom_gmt_path)) {
    if (!requireNamespace("fgsea", quietly = TRUE)) {
      stop("Package 'fgsea' is required to read a custom GMT file for enrichment.custom_gmt_path.")
    }
    if (!file.exists(custom_gmt_path)) {
      stop("Configured enrichment.custom_gmt_path does not exist: ", custom_gmt_path)
    }
    message(
      "[scFlowReport] Using custom GMT file for FGSEA (enrichment.custom_gmt_path): ", custom_gmt_path,
      ". Note: enrichment.fgsea_collection/fgsea_subcollection are ignored while custom_gmt_path is set."
    )
    pathways <- fgsea::gmtPathways(custom_gmt_path)
    if (length(pathways) == 0) {
      stop("No pathways were parsed from enrichment.custom_gmt_path: ", custom_gmt_path)
    }
    return(pathways)
  }

  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required for FGSEA pathway preparation.")
  }

  collection <- config$enrichment$fgsea_collection %||% "H"
  subcollection <- config$enrichment$fgsea_subcollection

  msig <- if (!is.null(subcollection) && nzchar(subcollection)) {
    msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = collection,
      subcollection = subcollection
    )
  } else {
    msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = collection
    )
  }

  split(as.character(msig$gene_symbol), as.character(msig$gs_name))
}

build_ranked_gene_vector <- function(deg_full_celltype, rank_metric = "signed_log2fc") {
  deg_full_celltype <- deg_full_celltype[!is.na(deg_full_celltype$gene) & !is.na(deg_full_celltype$log2FC), , drop = FALSE]
  if (nrow(deg_full_celltype) == 0) {
    return(numeric(0))
  }

  ord <- order(-abs(deg_full_celltype$log2FC), deg_full_celltype$adjusted_p_value, na.last = TRUE)
  deg_full_celltype <- deg_full_celltype[ord, , drop = FALSE]
  deg_full_celltype <- deg_full_celltype[!duplicated(deg_full_celltype$gene), , drop = FALSE]

  padj_vals <- deg_full_celltype$adjusted_p_value
  padj_vals[is.na(padj_vals)] <- 1
  padj_floor <- pmax(padj_vals, 1e-300)

  score <- switch(
    rank_metric,
    signed_log2fc = deg_full_celltype$log2FC,
    signed_neg_log10_padj = sign(deg_full_celltype$log2FC) * -log10(padj_floor),
    pi_value = deg_full_celltype$log2FC * -log10(padj_floor),
    stop(
      "Unknown enrichment.fgsea_rank_metric: '", rank_metric,
      "'. Supported values: 'signed_log2fc', 'signed_neg_log10_padj', 'pi_value'."
    )
  )

  ranks <- score
  names(ranks) <- deg_full_celltype$gene
  ranks <- sort(ranks, decreasing = TRUE)
  ranks
}

bind_rows_or_null <- function(x) {
  if (length(x) == 0) {
    return(NULL)
  }

  x <- Filter(Negate(is.null), x)
  if (length(x) == 0) {
    return(NULL)
  }

  do.call(rbind, x)
}

format_gene_list_string <- function(x) {
  if (is.null(x)) {
    return("")
  }

  values <- unlist(x, use.names = FALSE)
  values <- as.character(values)
  values <- values[!is.na(values) & values != ""]
  paste(unique(values), collapse = ",")
}

detect_optional_existing <- function(df, candidates) {
  found <- candidates[candidates %in% colnames(df)]
  if (length(found) == 0) {
    return(NULL)
  }
  found[[1]]
}

resolve_gprofiler_sources <- function(config) {
  sources <- config$enrichment$sources
  if (is.null(sources)) {
    return(NULL)
  }

  sources <- as.character(unlist(sources, use.names = FALSE))
  sources <- trimws(sources)
  sources <- sources[!is.na(sources) & nzchar(sources)]
  if (length(sources) == 0) {
    return(NULL)
  }

  if (any(tolower(sources) %in% c("all", "available", "*"))) {
    return(NULL)
  }

  unique(sources)
}

#' Compute a detected-gene background for a given cell type from the
#' complete (unfiltered) DEG table's per-group detection fractions.
#'
#' This implements the Line 123/169/190 reviewer request (Wijesooriya et al.,
#' 2022) to restrict the g:Profiler background to genes actually measurable
#' in the experiment, using a user-configurable minimum detection fraction
#' (enrichment$background_min_pct) rather than the entire annotated genome.
#' Opt-in only: returns NULL (i.e., default whole-genome background) unless
#' enrichment$background_mode == "detected" is explicitly set.
build_detected_gene_background <- function(deg_full_celltype, config, cell_type = "unknown") {
  background_mode <- config$enrichment$background_mode %||% "genome"
  if (!identical(background_mode, "detected")) {
    return(NULL)
  }

  if (is.null(deg_full_celltype) || nrow(deg_full_celltype) == 0) {
    message(
      "[scFlowReport] background_mode='detected' requested for cell type '", cell_type,
      "' but no DEG rows are available; falling back to whole-genome background."
    )
    return(NULL)
  }

  min_pct <- config$enrichment$background_min_pct %||% 0.05
  pct1 <- suppressWarnings(as.numeric(deg_full_celltype$pct_group1))
  pct2 <- suppressWarnings(as.numeric(deg_full_celltype$pct_group2))
  pct1[is.na(pct1)] <- 0
  pct2[is.na(pct2)] <- 0

  detected <- deg_full_celltype$gene[pmax(pct1, pct2) >= min_pct]
  detected <- unique(detected[!is.na(detected) & nzchar(detected)])

  if (length(detected) == 0) {
    message(
      "[scFlowReport] background_mode='detected' (min_pct=", min_pct, ") for cell type '",
      cell_type, "' matched 0 genes out of ", nrow(deg_full_celltype),
      " tested; falling back to whole-genome background. Consider lowering enrichment.background_min_pct."
    )
    return(NULL)
  }

  message(
    "[scFlowReport] background_mode='detected' (min_pct=", min_pct, ") for cell type '",
    cell_type, "': using ", length(detected), " / ", nrow(deg_full_celltype),
    " tested genes as custom g:Profiler background."
  )

  detected
}

build_gost_args <- function(query, organism, config, custom_bg = NULL) {
  args <- list(
    query = query,
    organism = organism,
    significant = FALSE,
    correction_method = "fdr"
  )

  sources <- resolve_gprofiler_sources(config)
  if (!is.null(sources) && length(sources) > 0) {
    args$sources <- sources
  }

  if (!is.null(custom_bg) && length(custom_bg) > 0) {
    args$domain_scope <- "custom"
    args$custom_bg <- custom_bg
  }

  args
}
