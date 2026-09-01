run_liana_postprocess <- function(config) {
  if (isFALSE(config$analysis$run_liana)) {
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  liana_dir <- file.path(output_dir, "tables", "liana")
  enrichment_dir <- file.path(output_dir, "tables", "enrichment", "liana")
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(enrichment_dir, recursive = TRUE, showWarnings = FALSE)

  capture_gprofiler_version_info(config, output_dir, module_label = "liana")

  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  df_g1 <- read_liana_aggregate_for_postprocess(liana_dir, group1)
  df_g2 <- read_liana_aggregate_for_postprocess(liana_dir, group2)

  comparative_tbl <- build_liana_comparative_table(df_g1, df_g2, config, group1, group2)
  if (!is.null(comparative_tbl) && nrow(comparative_tbl) > 0) {
    write_table(comparative_tbl, file.path(liana_dir, "liana_comparative_interactions.tsv"))
    write_table(
      summarize_liana_comparative_table(comparative_tbl),
      file.path(metadata_dir, "liana_comparative_summary.tsv")
    )
  }

  enrichment_res <- run_liana_ligand_receptor_enrichment(comparative_tbl, config)
  if (!is.null(enrichment_res$results) && nrow(enrichment_res$results) > 0) {
    write_table(enrichment_res$results, file.path(enrichment_dir, "liana_gprofiler.tsv"))
  }
  if (!is.null(enrichment_res$gene_sets) && nrow(enrichment_res$gene_sets) > 0) {
    write_table(enrichment_res$gene_sets, file.path(liana_dir, "liana_enrichment_gene_sets.tsv"))
  }
  if (!is.null(enrichment_res$summary) && nrow(enrichment_res$summary) > 0) {
    write_table(enrichment_res$summary, file.path(metadata_dir, "liana_enrichment_run_summary.tsv"))
  }
  if (!is.null(enrichment_res$skips) && nrow(enrichment_res$skips) > 0) {
    write_table(enrichment_res$skips, file.path(metadata_dir, "liana_enrichment_skips.tsv"))
  }

  invisible(
    list(
      comparative = comparative_tbl,
      enrichment = enrichment_res
    )
  )
}

read_liana_aggregate_for_postprocess <- function(liana_dir, group_value) {
  path <- file.path(liana_dir, paste0("liana_", sanitize_celltype_name(group_value), "_aggregate.tsv"))
  if (!file.exists(path)) {
    return(NULL)
  }

  df <- read_tsv_table(path)
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }

  ligand_col <- detect_first_existing(df, c("ligand.complex", "ligand_complex", "ligand"))
  receptor_col <- detect_first_existing(df, c("receptor.complex", "receptor_complex", "receptor"))

  df$group <- group_value
  df$source <- as.character(df$source)
  df$target <- as.character(df$target)
  df$ligand <- as.character(df[[ligand_col]])
  df$receptor <- as.character(df[[receptor_col]])
  df$aggregate_rank <- suppressWarnings(as.numeric(df$aggregate_rank))
  df$mean_rank <- suppressWarnings(as.numeric(df$mean_rank))
  df$interaction_id <- paste(df$source, df$target, df$ligand, df$receptor, sep = "||")
  df
}

filter_liana_prioritized_for_postprocess <- function(df, rank_cutoff = 0.01, min_rows = 30) {
  if (is.null(df) || nrow(df) == 0) {
    return(df)
  }

  if (!"aggregate_rank" %in% colnames(df) || all(is.na(df$aggregate_rank))) {
    return(df)
  }

  keep <- is.finite(df$aggregate_rank) & df$aggregate_rank <= rank_cutoff
  filtered <- df[keep, , drop = FALSE]
  if (nrow(filtered) >= min_rows) {
    return(filtered)
  }

  ordered <- df[order(df$aggregate_rank, df$mean_rank, na.last = TRUE), , drop = FALSE]
  ordered[seq_len(min(min_rows, nrow(ordered))), , drop = FALSE]
}

build_liana_comparative_table <- function(df_g1, df_g2, config, group1, group2) {
  if (is.null(df_g1) && is.null(df_g2)) {
    return(NULL)
  }

  prioritized_g1 <- filter_liana_prioritized_for_postprocess(df_g1)
  prioritized_g2 <- filter_liana_prioritized_for_postprocess(df_g2)

  key_cols <- c("interaction_id", "source", "target", "ligand", "receptor", "aggregate_rank", "mean_rank")
  g1_tbl <- prioritized_g1[, intersect(key_cols, colnames(prioritized_g1)), drop = FALSE]
  g2_tbl <- prioritized_g2[, intersect(key_cols, colnames(prioritized_g2)), drop = FALSE]

  if (nrow(g1_tbl) == 0) {
    g1_tbl <- data.frame(
      interaction_id = character(),
      source = character(),
      target = character(),
      ligand = character(),
      receptor = character(),
      aggregate_rank = numeric(),
      mean_rank = numeric(),
      stringsAsFactors = FALSE
    )
  }
  if (nrow(g2_tbl) == 0) {
    g2_tbl <- data.frame(
      interaction_id = character(),
      source = character(),
      target = character(),
      ligand = character(),
      receptor = character(),
      aggregate_rank = numeric(),
      mean_rank = numeric(),
      stringsAsFactors = FALSE
    )
  }

  colnames(g1_tbl)[colnames(g1_tbl) == "aggregate_rank"] <- "aggregate_rank_group1"
  colnames(g1_tbl)[colnames(g1_tbl) == "mean_rank"] <- "mean_rank_group1"
  colnames(g2_tbl)[colnames(g2_tbl) == "aggregate_rank"] <- "aggregate_rank_group2"
  colnames(g2_tbl)[colnames(g2_tbl) == "mean_rank"] <- "mean_rank_group2"

  merged <- merge(g1_tbl, g2_tbl, by = c("interaction_id", "source", "target", "ligand", "receptor"), all = TRUE)
  merged$present_group1 <- !is.na(merged$aggregate_rank_group1)
  merged$present_group2 <- !is.na(merged$aggregate_rank_group2)
  merged$comparison <- config$comparison$name
  merged$group1 <- group1
  merged$group2 <- group2
  merged$comparative_label <- ifelse(
    merged$present_group1 & merged$present_group2,
    "shared_prioritized",
    ifelse(merged$present_group1, "group1_specific", "group2_specific")
  )
  merged$priority_group <- vapply(seq_len(nrow(merged)), function(i) {
    r1 <- merged$aggregate_rank_group1[[i]]
    r2 <- merged$aggregate_rank_group2[[i]]
    if (is.na(r1) && is.na(r2)) {
      return(NA_character_)
    }
    if (is.na(r1)) {
      return(group2)
    }
    if (is.na(r2)) {
      return(group1)
    }
    if (isTRUE(all.equal(r1, r2))) {
      return("similar")
    }
    if (r1 < r2) {
      return(group1)
    }
    group2
  }, character(1))
  merged$rank_delta_group2_minus_group1 <- merged$aggregate_rank_group2 - merged$aggregate_rank_group1

  merged[order(merged$comparative_label, merged$aggregate_rank_group1, merged$aggregate_rank_group2, na.last = TRUE), , drop = FALSE]
}

summarize_liana_comparative_table <- function(comparative_tbl) {
  if (is.null(comparative_tbl) || nrow(comparative_tbl) == 0) {
    return(NULL)
  }

  labels <- split(comparative_tbl, comparative_tbl$comparative_label, drop = TRUE)
  rows <- lapply(names(labels), function(label) {
    sub <- labels[[label]]
    data.frame(
      comparative_label = label,
      n_interactions = nrow(sub),
      n_unique_ligands = length(unique(sub$ligand)),
      n_unique_receptors = length(unique(sub$receptor)),
      n_source_cells = length(unique(sub$source)),
      n_target_cells = length(unique(sub$target)),
      stringsAsFactors = FALSE
    )
  })

  bind_rows_or_null(rows)
}

run_liana_ligand_receptor_enrichment <- function(comparative_tbl, config) {
  empty <- list(results = NULL, gene_sets = NULL, summary = NULL, skips = NULL)

  if (is.null(comparative_tbl) || nrow(comparative_tbl) == 0) {
    empty$skips <- data.frame(
      analysis = "liana",
      module = "liana_enrichment",
      comparative_label = NA_character_,
      feature_type = NA_character_,
      method = "gprofiler2::gost",
      reason = "comparative interaction table unavailable",
      stringsAsFactors = FALSE
    )
    return(empty)
  }

  if (isFALSE(config$enrichment$run_gprofiler %||% TRUE)) {
    empty$skips <- data.frame(
      analysis = "liana",
      module = "liana_enrichment",
      comparative_label = NA_character_,
      feature_type = NA_character_,
      method = "gprofiler2::gost",
      reason = "g:Profiler disabled by config",
      stringsAsFactors = FALSE
    )
    return(empty)
  }

  if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    empty$skips <- data.frame(
      analysis = "liana",
      module = "liana_enrichment",
      comparative_label = NA_character_,
      feature_type = NA_character_,
      method = "gprofiler2::gost",
      reason = "package gprofiler2 not available",
      stringsAsFactors = FALSE
    )
    return(empty)
  }

  target_labels <- c("group1_specific", "group2_specific", "shared_prioritized")
  min_genes <- config$enrichment$min_genes_for_ora %||% 5
  result_rows <- list()
  gene_set_rows <- list()
  summary_rows <- list()
  skip_rows <- list()

  for (label in target_labels) {
    sub <- comparative_tbl[comparative_tbl$comparative_label == label, , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    for (feature_type in c("ligand", "receptor")) {
      genes <- unique(as.character(sub[[feature_type]]))
      genes <- genes[!is.na(genes) & genes != ""]

      gene_set_rows[[length(gene_set_rows) + 1L]] <- data.frame(
        comparison = unique(sub$comparison)[[1]],
        group1 = unique(sub$group1)[[1]],
        group2 = unique(sub$group2)[[1]],
        comparative_label = label,
        feature_type = feature_type,
        n_genes = length(genes),
        genes = paste(genes, collapse = ","),
        stringsAsFactors = FALSE
      )

      if (length(genes) < min_genes) {
        skip_rows[[length(skip_rows) + 1L]] <- data.frame(
          analysis = "liana",
          module = "liana_enrichment",
          comparative_label = label,
          feature_type = feature_type,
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
        skip_rows[[length(skip_rows) + 1L]] <- data.frame(
          analysis = "liana",
          module = "liana_enrichment",
          comparative_label = label,
          feature_type = feature_type,
          method = "gprofiler2::gost",
          reason = paste0("gost failed: ", conditionMessage(gost_res)),
          stringsAsFactors = FALSE
        )
        next
      }

      if (is.null(gost_res$result) || nrow(gost_res$result) == 0) {
        summary_rows[[length(summary_rows) + 1L]] <- data.frame(
          analysis = "liana",
          method = "gprofiler2::gost",
          comparative_label = label,
          feature_type = feature_type,
          n_input_genes = length(genes),
          n_result_terms = 0,
          status = "completed",
          stringsAsFactors = FALSE
        )
        next
      }

      standardized <- standardize_liana_gprofiler_results(
        gost_table = gost_res$result,
        config = config,
        comparative_label = label,
        feature_type = feature_type,
        query_size = length(genes)
      )
      result_rows[[length(result_rows) + 1L]] <- standardized
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        analysis = "liana",
        method = "gprofiler2::gost",
        comparative_label = label,
        feature_type = feature_type,
        n_input_genes = length(genes),
        n_result_terms = nrow(standardized),
        status = "completed",
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    results = bind_rows_or_null(result_rows),
    gene_sets = bind_rows_or_null(gene_set_rows),
    summary = bind_rows_or_null(summary_rows),
    skips = bind_rows_or_null(skip_rows)
  )
}

standardize_liana_gprofiler_results <- function(gost_table, config, comparative_label, feature_type, query_size) {
  term_col <- detect_first_existing(gost_table, c("term_name"))
  source_col <- detect_first_existing(gost_table, c("source"))
  pval_col <- detect_first_existing(gost_table, c("p_value", "p_value"))
  padj_col <- detect_first_existing(gost_table, c("p_value"))
  term_id_col <- detect_first_existing(gost_table, c("term_id", "native"))
  intersection_size_col <- detect_first_existing(gost_table, c("intersection_size"))
  term_size_col <- detect_first_existing(gost_table, c("term_size"))
  genes_col <- detect_optional_existing(gost_table, c("intersection", "intersections", "query"))

  genes_value <- if (!is.null(genes_col)) {
    vapply(gost_table[[genes_col]], format_gene_list_string, character(1))
  } else {
    rep("", nrow(gost_table))
  }

  term_ids <- as.character(gost_table[[term_id_col]])
  term_names <- as.character(gost_table[[term_col]])
  missing_term_names <- is.na(term_names) | trimws(term_names) == ""
  term_names[missing_term_names] <- term_ids[missing_term_names]

  data.frame(
    analysis = "liana",
    comparison = config$comparison$name,
    group1 = as.character(config$comparison$group1),
    group2 = as.character(config$comparison$group2),
    comparative_label = comparative_label,
    feature_type = feature_type,
    method = "gprofiler2::gost",
    source = gost_table[[source_col]],
    term_id = term_ids,
    term_name = term_names,
    p_value = gost_table[[pval_col]],
    adjusted_p_value = gost_table[[padj_col]],
    intersection_size = gost_table[[intersection_size_col]],
    query_size = query_size,
    term_size = gost_table[[term_size_col]],
    genes = genes_value,
    stringsAsFactors = FALSE
  )
}
