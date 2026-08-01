run_deg_enrichment <- function(config) {
  if (isFALSE(config$analysis$run_deg_enrichment)) {
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  tables_dir <- file.path(output_dir, "tables", "enrichment", "deg")
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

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
      analysis_label = analysis_label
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

run_gprofiler_for_deg_analysis <- function(deg_filtered, config, analysis_label) {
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

    gost_res <- tryCatch(
      do.call(
        gprofiler2::gost,
        build_gost_args(
          query = genes,
          organism = config$enrichment$organism,
          config = config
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

run_fgsea_for_deg_analysis <- function(deg_full, pathways, config, analysis_label) {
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

  for (cell_type in cell_types) {
    sub <- deg_full[deg_full$cell_type == cell_type, , drop = FALSE]
    ranks <- build_ranked_gene_vector(sub)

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
      group2 = unique(as.character(sub$group2))[[1]]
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

standardize_fgsea_results <- function(fgsea_table, analysis_label, comparison_name, cell_type, group1, group2) {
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
    source = "MSigDB",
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

build_ranked_gene_vector <- function(deg_full_celltype) {
  deg_full_celltype <- deg_full_celltype[!is.na(deg_full_celltype$gene) & !is.na(deg_full_celltype$log2FC), , drop = FALSE]
  if (nrow(deg_full_celltype) == 0) {
    return(numeric(0))
  }

  ord <- order(-abs(deg_full_celltype$log2FC), deg_full_celltype$adjusted_p_value, na.last = TRUE)
  deg_full_celltype <- deg_full_celltype[ord, , drop = FALSE]
  deg_full_celltype <- deg_full_celltype[!duplicated(deg_full_celltype$gene), , drop = FALSE]

  ranks <- deg_full_celltype$log2FC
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

build_gost_args <- function(query, organism, config) {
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

  args
}
