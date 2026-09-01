run_scenic_import <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_scenic_import)) {
    return(invisible(NULL))
  }

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping SCENIC import plotting.")
  }

  output_dir <- config$project$output_dir
  scenic_root_dir <- file.path(output_dir, "scenic")
  scenic_output_dir <- resolve_scenic_output_dir(scenic_root_dir)
  scenic_table_dir <- file.path(output_dir, "tables", "scenic")
  scenic_enrichment_dir <- file.path(output_dir, "tables", "enrichment", "scenic")
  scenic_figure_dir <- file.path(output_dir, "figures", "scenic")

  capture_gprofiler_version_info(config, output_dir, module_label = "scenic")
  scenic_enrichment_figure_dir <- file.path(output_dir, "figures", "scenic_enrichment")
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(scenic_table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(scenic_enrichment_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(scenic_figure_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(scenic_enrichment_figure_dir, recursive = TRUE, showWarnings = FALSE)

  target_celltypes <- resolve_scenic_target_celltypes(seurat_obj, config)
  manifests <- lapply(target_celltypes, function(cell_type) {
    import_scenic_for_celltype(
      seurat_obj = seurat_obj,
      config = config,
      cell_type = cell_type,
      scenic_output_dir = scenic_output_dir,
      scenic_table_dir = scenic_table_dir,
      scenic_figure_dir = scenic_figure_dir
    )
  })

  manifest_df <- bind_rows_or_null(lapply(manifests, `[[`, "manifest"))
  if (!is.null(manifest_df) && nrow(manifest_df) > 0) {
    write_table(manifest_df, file.path(scenic_table_dir, "scenic_import_manifest.tsv"))
  }

  regulon_summary_df <- bind_rows_or_null(lapply(manifests, `[[`, "regulon_summary"))
  if (!is.null(regulon_summary_df) && nrow(regulon_summary_df) > 0) {
    write_table(regulon_summary_df, file.path(scenic_table_dir, "scenic_regulon_summary_combined.tsv"))
  }

  aucell_group_df <- bind_rows_or_null(lapply(manifests, `[[`, "aucell_group_summary"))
  if (!is.null(aucell_group_df) && nrow(aucell_group_df) > 0) {
    write_table(aucell_group_df, file.path(scenic_table_dir, "scenic_aucell_group_summary.tsv"))
  }

  adjacency_summary_df <- bind_rows_or_null(lapply(manifests, `[[`, "adjacency_summary"))
  if (!is.null(adjacency_summary_df) && nrow(adjacency_summary_df) > 0) {
    write_table(adjacency_summary_df, file.path(scenic_table_dir, "scenic_adjacency_summary.tsv"))
  }

  scenic_diff_full_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_diff_full"))
  if (!is.null(scenic_diff_full_df) && nrow(scenic_diff_full_df) > 0) {
    write_table(scenic_diff_full_df, file.path(scenic_table_dir, "scenic_regulon_differential_full.tsv"))
  }

  scenic_diff_filtered_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_diff_filtered"))
  if (!is.null(scenic_diff_filtered_df) && nrow(scenic_diff_filtered_df) > 0) {
    write_table(scenic_diff_filtered_df, file.path(scenic_table_dir, "scenic_regulon_differential_filtered.tsv"))
  }

  scenic_target_sets_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_target_gene_sets"))
  if (!is.null(scenic_target_sets_df) && nrow(scenic_target_sets_df) > 0) {
    write_table(scenic_target_sets_df, file.path(scenic_table_dir, "scenic_target_gene_sets.tsv"))
  }

  scenic_gprofiler_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_gprofiler"))
  if (!is.null(scenic_gprofiler_df) && nrow(scenic_gprofiler_df) > 0) {
    write_table(scenic_gprofiler_df, file.path(scenic_enrichment_dir, "scenic_gprofiler.tsv"))
    generate_scenic_gprofiler_dotplots(
      gprofiler_df = scenic_gprofiler_df,
      output_dir = scenic_enrichment_figure_dir,
      prefix = "scenic_gprofiler"
    )
  }

  import_summary_df <- summarize_scenic_import_status(manifests)
  if (!is.null(import_summary_df) && nrow(import_summary_df) > 0) {
    write_table(import_summary_df, file.path(metadata_dir, "scenic_import_run_summary.tsv"))
  }

  scenic_enrichment_summary_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_enrichment_summary"))
  if (!is.null(scenic_enrichment_summary_df) && nrow(scenic_enrichment_summary_df) > 0) {
    write_table(scenic_enrichment_summary_df, file.path(metadata_dir, "scenic_enrichment_run_summary.tsv"))
  }

  scenic_enrichment_skips_df <- bind_rows_or_null(lapply(manifests, `[[`, "scenic_enrichment_skips"))
  if (!is.null(scenic_enrichment_skips_df) && nrow(scenic_enrichment_skips_df) > 0) {
    write_table(scenic_enrichment_skips_df, file.path(metadata_dir, "scenic_enrichment_skips.tsv"))
  }

  invisible(
    list(
      manifest = manifest_df,
      regulon_summary = regulon_summary_df,
      aucell_group_summary = aucell_group_df,
      adjacency_summary = adjacency_summary_df,
      scenic_diff_full = scenic_diff_full_df,
      scenic_diff_filtered = scenic_diff_filtered_df,
      scenic_target_gene_sets = scenic_target_sets_df,
      scenic_gprofiler = scenic_gprofiler_df,
      import_summary = import_summary_df,
      enrichment_summary = scenic_enrichment_summary_df,
      enrichment_skips = scenic_enrichment_skips_df
    )
  )
}

resolve_scenic_output_dir <- function(scenic_root_dir) {
  preferred <- file.path(scenic_root_dir, "SCENIC_output")
  legacy <- file.path(scenic_root_dir, "output")

  if (dir.exists(preferred)) {
    return(preferred)
  }
  if (dir.exists(legacy)) {
    return(legacy)
  }

  preferred
}

resolve_scenic_target_celltypes <- function(seurat_obj, config) {
  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)
  scenic_selected <- normalize_requested_celltypes(config$scenic$selected_celltypes)

  selected <- requested_celltypes
  if (is.null(selected)) {
    selected <- sort(unique(as.character(meta[[celltype_col]])))
  }
  if (!is.null(scenic_selected)) {
    selected <- intersect(selected, scenic_selected)
  }

  selected
}

import_scenic_for_celltype <- function(seurat_obj, config, cell_type, scenic_output_dir, scenic_table_dir, scenic_figure_dir) {
  safe_cell_type <- sanitize_celltype_name(cell_type)
  paths <- detect_scenic_output_paths(scenic_output_dir, safe_cell_type)

  manifest <- data.frame(
    cell_type = cell_type,
    scenic_cell_type = safe_cell_type,
    output_dir = paths$output_dir %||% NA_character_,
    regulon_summary_path = paths$regulon_summary_path %||% NA_character_,
    aucell_matrix_path = paths$aucell_matrix_path %||% NA_character_,
    adjacencies_path = paths$adjacencies_path %||% NA_character_,
    motifs_path = paths$motifs_path %||% NA_character_,
    status = if (isTRUE(paths$complete)) "ready" else "incomplete",
    stringsAsFactors = FALSE
  )

  if (!isTRUE(paths$complete)) {
    return(list(
      manifest = manifest,
      regulon_summary = NULL,
      aucell_group_summary = NULL,
      adjacency_summary = NULL,
      status = "incomplete"
    ))
  }

  regulon_summary <- read_scenic_csv(paths$regulon_summary_path)
  aucell_matrix <- read_scenic_csv(paths$aucell_matrix_path)
  adjacencies <- read_scenic_csv(paths$adjacencies_path)

  standardized_regulon <- standardize_scenic_regulon_summary(
    regulon_summary,
    adjacency_summary = adjacencies,
    cell_type = cell_type
  )
  standardized_aucell <- standardize_scenic_aucell_summary(
    aucell_matrix = aucell_matrix,
    seurat_obj = seurat_obj,
    config = config,
    cell_type = cell_type
  )
  standardized_adjacency <- standardize_scenic_adjacency_summary(adjacencies, cell_type)
  scenic_diff <- compute_scenic_regulon_differential(
    aucell_matrix = aucell_matrix,
    seurat_obj = seurat_obj,
    config = config,
    cell_type = cell_type
  )
  scenic_target_sets <- derive_scenic_target_gene_sets(
    scenic_diff_filtered = scenic_diff$filtered,
    adjacencies = adjacencies,
    config = config,
    cell_type = cell_type
  )
  scenic_gprofiler <- run_scenic_target_enrichment(
    target_gene_sets = scenic_target_sets,
    config = config,
    cell_type = cell_type
  )

  write_table(
    standardized_regulon,
    file.path(scenic_table_dir, paste0("scenic_regulon_summary_", safe_cell_type, ".tsv"))
  )
  write_table(
    standardized_aucell,
    file.path(scenic_table_dir, paste0("scenic_aucell_group_summary_", safe_cell_type, ".tsv"))
  )
  write_table(
    standardized_adjacency,
    file.path(scenic_table_dir, paste0("scenic_adjacency_summary_", safe_cell_type, ".tsv"))
  )
  if (!is.null(scenic_diff$full) && nrow(scenic_diff$full) > 0) {
    write_table(
      scenic_diff$full,
      file.path(scenic_table_dir, paste0("scenic_regulon_differential_full_", safe_cell_type, ".tsv"))
    )
  }
  if (!is.null(scenic_diff$filtered) && nrow(scenic_diff$filtered) > 0) {
    write_table(
      scenic_diff$filtered,
      file.path(scenic_table_dir, paste0("scenic_regulon_differential_filtered_", safe_cell_type, ".tsv"))
    )
  }
  if (!is.null(scenic_target_sets) && nrow(scenic_target_sets) > 0) {
    write_table(
      scenic_target_sets,
      file.path(scenic_table_dir, paste0("scenic_target_gene_sets_", safe_cell_type, ".tsv"))
    )
  }

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_scenic_top_regulons(
      standardized_regulon,
      file.path(scenic_figure_dir, paste0("scenic_top_regulons_", safe_cell_type, ".png")),
      title = paste0("Top regulons: ", cell_type)
    )
    plot_scenic_group_heatmap(
      standardized_aucell,
      file.path(scenic_figure_dir, paste0("scenic_regulon_activity_heatmap_", safe_cell_type, ".png")),
      title = paste0("Regulon activity by group: ", cell_type)
    )
    plot_scenic_top_regulators(
      standardized_adjacency,
      file.path(scenic_figure_dir, paste0("scenic_top_regulators_", safe_cell_type, ".png")),
      title = paste0("Top TF target counts: ", cell_type)
    )
    plot_scenic_regulon_volcano(
      scenic_diff$full,
      file.path(scenic_figure_dir, paste0("scenic_regulon_volcano_", safe_cell_type, ".png")),
      title = paste0("SCENIC regulon differential activity: ", cell_type),
      auc_threshold = get_scenic_auc_threshold(config),
      adjusted_p_threshold = get_scenic_adjusted_p_threshold(config)
    )
    plot_scenic_regulon_delta_barplot(
      scenic_diff$filtered,
      file.path(scenic_figure_dir, paste0("scenic_regulon_delta_barplot_", safe_cell_type, ".png")),
      title = paste0("Top differential regulons: ", cell_type)
    )
  }

  list(
    manifest = manifest,
    regulon_summary = standardized_regulon,
    aucell_group_summary = standardized_aucell,
    adjacency_summary = standardized_adjacency,
    scenic_diff_full = scenic_diff$full,
    scenic_diff_filtered = scenic_diff$filtered,
    scenic_target_gene_sets = scenic_target_sets,
    scenic_gprofiler = scenic_gprofiler$results,
    scenic_enrichment_summary = scenic_gprofiler$summary,
    scenic_enrichment_skips = scenic_gprofiler$skips,
    status = "ready"
  )
}

detect_scenic_output_paths <- function(scenic_output_dir, safe_cell_type) {
  direct_dir <- file.path(scenic_output_dir, safe_cell_type)
  search_dir <- if (dir.exists(direct_dir)) direct_dir else scenic_output_dir

  find_one <- function(pattern) {
    candidates <- list.files(
      search_dir,
      pattern = pattern,
      full.names = TRUE
    )
    if (length(candidates) == 0) {
      return(NULL)
    }
    normalizePath(candidates[[1]], mustWork = FALSE)
  }

  regulon_summary_path <- find_one(paste0("^", safe_cell_type, ".*_regulon_summary\\.csv$"))
  aucell_matrix_path <- find_one(paste0("^", safe_cell_type, ".*_aucell_matrix\\.csv$"))
  adjacencies_path <- find_one(paste0("^", safe_cell_type, ".*_adjacencies\\.csv$"))
  motifs_path <- find_one(paste0("^", safe_cell_type, ".*_motifs\\.gmt$"))

  list(
    output_dir = normalizePath(search_dir, mustWork = FALSE),
    regulon_summary_path = regulon_summary_path,
    aucell_matrix_path = aucell_matrix_path,
    adjacencies_path = adjacencies_path,
    motifs_path = motifs_path,
    complete = !is.null(regulon_summary_path) && !is.null(aucell_matrix_path) && !is.null(adjacencies_path)
  )
}

read_scenic_csv <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

standardize_scenic_regulon_summary <- function(df, adjacency_summary = NULL, cell_type) {
  if (is.null(df) || nrow(df) == 0) {
    return(data.frame())
  }

  name_col <- colnames(df)[[1]]
  out <- df
  out$regulon <- as.character(out[[name_col]])
  out$tf <- extract_tf_from_regulon(out$regulon)

  target_col <- detect_optional_existing(out, c("n_targets", "target_count", "targets", "TargetGenes"))
  if (is.null(target_col)) {
    out$n_targets <- NA_real_
  } else if (target_col %in% c("targets", "TargetGenes")) {
    out$n_targets <- vapply(out[[target_col]], count_delimited_genes, numeric(1))
  } else {
    out$n_targets <- suppressWarnings(as.numeric(out[[target_col]]))
  }

  mean_auc_col <- detect_optional_existing(out, c("mean_auc", "AUC", "MeanAUC", "mean_AUC"))
  out$mean_auc <- if (!is.null(mean_auc_col)) suppressWarnings(as.numeric(out[[mean_auc_col]])) else NA_real_
  out$cell_type <- cell_type

  if (all(is.na(out$n_targets)) && !is.null(adjacency_summary) && nrow(adjacency_summary) > 0) {
    tf_col <- detect_optional_existing(adjacency_summary, c("TF", "tf", "regulator"))
    target_gene_col <- detect_optional_existing(adjacency_summary, c("target", "Target", "gene"))
    if (!is.null(tf_col) && !is.null(target_gene_col)) {
      regulators <- split(
        as.character(adjacency_summary[[target_gene_col]]),
        extract_tf_from_regulon(as.character(adjacency_summary[[tf_col]])),
        drop = TRUE
      )
      target_counts <- vapply(regulators, function(x) {
        length(unique(x[!is.na(x) & x != ""]))
      }, numeric(1))
      regulon_lookup <- setNames(target_counts, names(target_counts))
      out$n_targets <- as.numeric(regulon_lookup[out$tf])
    }
  }

  out <- out[, c("cell_type", "regulon", "n_targets", "mean_auc"), drop = FALSE]
  out[order(out$n_targets, out$mean_auc, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
}

standardize_scenic_aucell_summary <- function(aucell_matrix, seurat_obj, config, cell_type) {
  empty <- data.frame(
    cell_type = character(),
    group = character(),
    regulon = character(),
    mean_auc = numeric(),
    stringsAsFactors = FALSE
  )

  if (is.null(aucell_matrix) || nrow(aucell_matrix) == 0) {
    return(empty)
  }

  parsed <- parse_scenic_aucell_matrix(aucell_matrix, seurat_obj)
  if (is.null(parsed$matrix) || nrow(parsed$matrix) == 0 || ncol(parsed$matrix) == 0) {
    return(empty)
  }

  meta <- seurat_obj[[]]
  group_col <- config$metadata$group_col
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)
  common_cells <- intersect(rownames(parsed$matrix), rownames(meta))
  if (length(common_cells) == 0) {
    return(empty)
  }

  mat <- parsed$matrix[common_cells, , drop = FALSE]
  meta_sub <- meta[common_cells, , drop = FALSE]
  keep_groups <- as.character(meta_sub[[group_col]]) %in% c(group1, group2)
  mat <- mat[keep_groups, , drop = FALSE]
  meta_sub <- meta_sub[keep_groups, , drop = FALSE]
  if (nrow(mat) == 0 || nrow(meta_sub) == 0) {
    return(empty)
  }
  groups <- as.character(meta_sub[[group_col]])

  top_regulons <- select_top_regulons_from_aucell(mat, top_n = 15L)
  mat <- mat[, top_regulons, drop = FALSE]
  if (ncol(mat) == 0) {
    return(empty)
  }

  rows <- lapply(sort(unique(groups)), function(group_value) {
    idx <- groups == group_value
    means <- colMeans(mat[idx, , drop = FALSE], na.rm = TRUE)
    data.frame(
      cell_type = cell_type,
      group = group_value,
      regulon = names(means),
      mean_auc = as.numeric(means),
      stringsAsFactors = FALSE
    )
  })

  bind_rows_or_null(rows)
}

parse_scenic_aucell_matrix <- function(df, seurat_obj) {
  if (nrow(df) == 0 || ncol(df) < 2) {
    return(list(matrix = NULL, orientation = NA_character_))
  }

  possible_ids <- as.character(df[[1]])
  candidate_colnames <- colnames(df)[-1]
  cell_ids <- colnames(seurat_obj)

  row_overlap <- sum(possible_ids %in% cell_ids)
  col_overlap <- sum(candidate_colnames %in% cell_ids)

  numeric_block <- as.matrix(df[, -1, drop = FALSE])
  suppressWarnings(storage.mode(numeric_block) <- "numeric")

  if (row_overlap >= col_overlap) {
    rownames(numeric_block) <- possible_ids
    return(list(matrix = numeric_block, orientation = "cells_by_regulons"))
  }

  rownames(numeric_block) <- possible_ids
  transposed <- t(numeric_block)
  return(list(matrix = transposed, orientation = "regulons_by_cells"))
}

select_top_regulons_from_aucell <- function(mat, top_n = 15L) {
  if (is.null(mat) || ncol(mat) == 0) {
    return(character(0))
  }

  vars <- apply(mat, 2, stats::var, na.rm = TRUE)
  vars[is.na(vars)] <- -Inf
  names(sort(vars, decreasing = TRUE))[seq_len(min(top_n, length(vars)))]
}

standardize_scenic_adjacency_summary <- function(df, cell_type) {
  empty <- data.frame(
    cell_type = character(),
    regulator = character(),
    n_targets = numeric(),
    mean_importance = numeric(),
    stringsAsFactors = FALSE
  )

  if (is.null(df) || nrow(df) == 0) {
    return(empty)
  }

  tf_col <- detect_first_existing(df, c("TF", "tf", "regulator"))
  target_col <- detect_first_existing(df, c("target", "Target", "gene"))
  importance_col <- detect_optional_existing(df, c("importance", "weight", "score"))

  regulators <- split(df, as.character(df[[tf_col]]), drop = TRUE)
  rows <- lapply(names(regulators), function(reg) {
    sub <- regulators[[reg]]
    data.frame(
      cell_type = cell_type,
      regulator = reg,
      n_targets = length(unique(as.character(sub[[target_col]]))),
      mean_importance = if (!is.null(importance_col)) mean(suppressWarnings(as.numeric(sub[[importance_col]])), na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  out <- bind_rows_or_null(rows)
  if (is.null(out) || nrow(out) == 0) {
    return(empty)
  }

  out[order(out$n_targets, out$mean_importance, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
}

plot_scenic_top_regulons <- function(df, output_path, title) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  sub <- head(df[order(df$n_targets, df$mean_auc, decreasing = TRUE, na.last = TRUE), , drop = FALSE], 10)
  sub$regulon <- factor(sub$regulon, levels = rev(sub$regulon))

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = regulon, y = n_targets, fill = mean_auc)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_gradient(low = "#cbd5e1", high = "#0f766e", na.value = "#94a3b8") +
    ggplot2::labs(
      title = title,
      x = "Regulon",
      y = "Target count",
      fill = "Mean AUC"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  ggplot2::ggsave(output_path, plot = p, width = 7.4, height = 5.6, dpi = 300)
}

plot_scenic_group_heatmap <- function(df, output_path, title) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  df$regulon <- trim_term_labels(df$regulon, max_chars = 50)
  group_order <- sort(unique(as.character(df$group)))
  regulon_levels <- unique(as.character(df$regulon))
  df$group <- factor(df$group, levels = group_order)
  df$regulon <- factor(df$regulon, levels = rev(regulon_levels))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = group, y = regulon, fill = mean_auc)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_gradient(low = "#f8fafc", high = "#1d4ed8") +
    ggplot2::labs(
      title = title,
      x = "Group",
      y = "Regulon",
      fill = "Mean AUC"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid = ggplot2::element_blank()
    )

  plot_height <- max(4.8, min(9.5, 0.33 * length(unique(df$regulon)) + 1.8))
  ggplot2::ggsave(output_path, plot = p, width = 6.6, height = plot_height, dpi = 300)
}

plot_scenic_top_regulators <- function(df, output_path, title) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  sub <- head(df[order(df$n_targets, df$mean_importance, decreasing = TRUE, na.last = TRUE), , drop = FALSE], 10)
  sub$regulator <- factor(sub$regulator, levels = rev(sub$regulator))

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = regulator, y = n_targets, fill = mean_importance)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_gradient(low = "#fed7aa", high = "#c2410c", na.value = "#fdba74") +
    ggplot2::labs(
      title = title,
      x = "TF",
      y = "Unique target count",
      fill = "Mean importance"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  ggplot2::ggsave(output_path, plot = p, width = 7.2, height = 5.6, dpi = 300)
}

summarize_scenic_import_status <- function(manifests) {
  rows <- lapply(manifests, function(x) {
    manifest <- x$manifest
    data.frame(
      cell_type = manifest$cell_type[[1]],
      scenic_cell_type = manifest$scenic_cell_type[[1]],
      status = x$status %||% manifest$status[[1]],
      has_regulon_summary = !is.na(manifest$regulon_summary_path[[1]]) && nzchar(manifest$regulon_summary_path[[1]]),
      has_aucell_matrix = !is.na(manifest$aucell_matrix_path[[1]]) && nzchar(manifest$aucell_matrix_path[[1]]),
      has_adjacencies = !is.na(manifest$adjacencies_path[[1]]) && nzchar(manifest$adjacencies_path[[1]]),
      n_regulons = if (!is.null(x$regulon_summary)) nrow(x$regulon_summary) else 0,
      n_regulators = if (!is.null(x$adjacency_summary)) nrow(x$adjacency_summary) else 0,
      n_diff_regulons = if (!is.null(x$scenic_diff_filtered)) nrow(x$scenic_diff_filtered) else 0,
      stringsAsFactors = FALSE
    )
  })

  bind_rows_or_null(rows)
}

count_delimited_genes <- function(x) {
  values <- unlist(strsplit(as.character(x), "[,;[:space:]]+"))
  values <- values[!is.na(values) & values != ""]
  length(unique(values))
}

compute_scenic_regulon_differential <- function(aucell_matrix, seurat_obj, config, cell_type) {
  empty <- data.frame(
    analysis = character(),
    comparison = character(),
    cell_type = character(),
    group1 = character(),
    group2 = character(),
    tf = character(),
    regulon = character(),
    mean_auc_group1 = numeric(),
    mean_auc_group2 = numeric(),
    delta_auc = numeric(),
    p_value = numeric(),
    adjusted_p_value = numeric(),
    n_cells_group1 = integer(),
    n_cells_group2 = integer(),
    direction = character(),
    stringsAsFactors = FALSE
  )

  parsed <- parse_scenic_aucell_matrix(aucell_matrix, seurat_obj)
  if (is.null(parsed$matrix) || nrow(parsed$matrix) == 0 || ncol(parsed$matrix) == 0) {
    return(list(full = empty, filtered = empty))
  }

  meta <- seurat_obj[[]]
  celltype_col <- config$metadata$celltype_col
  group_col <- config$metadata$group_col
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  common_cells <- intersect(rownames(parsed$matrix), rownames(meta))
  if (length(common_cells) == 0) {
    return(list(full = empty, filtered = empty))
  }

  meta_sub <- meta[common_cells, , drop = FALSE]
  mat <- parsed$matrix[common_cells, , drop = FALSE]
  keep <- as.character(meta_sub[[celltype_col]]) == cell_type &
    as.character(meta_sub[[group_col]]) %in% c(group1, group2)
  meta_sub <- meta_sub[keep, , drop = FALSE]
  mat <- mat[keep, , drop = FALSE]

  if (nrow(mat) == 0 || ncol(mat) == 0) {
    return(list(full = empty, filtered = empty))
  }

  groups <- as.character(meta_sub[[group_col]])
  idx1 <- groups == group1
  idx2 <- groups == group2
  n1 <- sum(idx1, na.rm = TRUE)
  n2 <- sum(idx2, na.rm = TRUE)
  min_cells <- config$eligibility$min_cells_per_group_celltype_deg %||% 20

  if (n1 < min_cells || n2 < min_cells) {
    return(list(full = empty, filtered = empty))
  }

  rows <- lapply(colnames(mat), function(regulon_name) {
    vals1 <- suppressWarnings(as.numeric(mat[idx1, regulon_name, drop = TRUE]))
    vals2 <- suppressWarnings(as.numeric(mat[idx2, regulon_name, drop = TRUE]))
    vals1 <- vals1[is.finite(vals1)]
    vals2 <- vals2[is.finite(vals2)]
    if (length(vals1) == 0 || length(vals2) == 0) {
      return(NULL)
    }

    wt <- tryCatch(
      stats::wilcox.test(vals1, vals2, alternative = "two.sided", exact = FALSE),
      error = function(e) NULL
    )
    mean1 <- mean(vals1, na.rm = TRUE)
    mean2 <- mean(vals2, na.rm = TRUE)
    delta <- mean1 - mean2

    data.frame(
      analysis = "scenic_regulon_diff",
      comparison = config$comparison$name,
      cell_type = cell_type,
      group1 = group1,
      group2 = group2,
      tf = extract_tf_from_regulon(regulon_name),
      regulon = regulon_name,
      mean_auc_group1 = mean1,
      mean_auc_group2 = mean2,
      delta_auc = delta,
      p_value = if (!is.null(wt)) wt$p.value else NA_real_,
      adjusted_p_value = NA_real_,
      n_cells_group1 = length(vals1),
      n_cells_group2 = length(vals2),
      direction = ifelse(delta >= 0, "up_in_group1", "up_in_group2"),
      stringsAsFactors = FALSE
    )
  })

  full <- bind_rows_or_null(rows)
  if (is.null(full) || nrow(full) == 0) {
    return(list(full = empty, filtered = empty))
  }

  full$adjusted_p_value <- stats::p.adjust(full$p_value, method = "BH")
  full <- full[order(full$adjusted_p_value, -abs(full$delta_auc), full$regulon), , drop = FALSE]

  keep_filtered <- abs(full$delta_auc) >= get_scenic_auc_threshold(config) &
    full$adjusted_p_value <= get_scenic_adjusted_p_threshold(config)
  filtered <- full[keep_filtered, , drop = FALSE]

  list(full = full, filtered = filtered)
}

derive_scenic_target_gene_sets <- function(scenic_diff_filtered, adjacencies, config, cell_type) {
  empty <- data.frame(
    analysis = character(),
    comparison = character(),
    cell_type = character(),
    direction = character(),
    group1 = character(),
    group2 = character(),
    n_regulons = integer(),
    n_target_genes = integer(),
    top_n_targets_per_regulon = integer(),
    importance_quantile = numeric(),
    regulons = character(),
    tf_genes = character(),
    target_genes = character(),
    stringsAsFactors = FALSE
  )

  if (is.null(scenic_diff_filtered) || nrow(scenic_diff_filtered) == 0 || is.null(adjacencies) || nrow(adjacencies) == 0) {
    return(empty)
  }

  tf_col <- detect_first_existing(adjacencies, c("TF", "tf", "regulator"))
  target_col <- detect_first_existing(adjacencies, c("target", "Target", "gene"))
  importance_col <- detect_optional_existing(adjacencies, c("importance", "weight", "score"))
  adj_tf <- extract_tf_from_regulon(as.character(adjacencies[[tf_col]]))
  adj_target <- as.character(adjacencies[[target_col]])
  adj_importance <- if (!is.null(importance_col)) suppressWarnings(as.numeric(adjacencies[[importance_col]])) else rep(NA_real_, nrow(adjacencies))
  top_n <- get_scenic_top_n_targets_per_regulon(config)
  importance_quantile <- get_scenic_importance_quantile(config)

  directions <- sort(unique(as.character(scenic_diff_filtered$direction)))
  rows <- lapply(directions, function(direction_value) {
    sub <- scenic_diff_filtered[scenic_diff_filtered$direction == direction_value, , drop = FALSE]
    if (nrow(sub) == 0) {
      return(NULL)
    }

    tf_genes <- unique(extract_tf_from_regulon(sub$tf))
    tf_genes <- tf_genes[!is.na(tf_genes) & tf_genes != ""]
    if (length(tf_genes) == 0) {
      return(NULL)
    }

    selected_targets <- unlist(lapply(tf_genes, function(tf_gene) {
      take_top_scenic_targets(
        tf_gene = tf_gene,
        adj_tf = adj_tf,
        adj_target = adj_target,
        adj_importance = adj_importance,
        top_n = top_n,
        importance_quantile = importance_quantile
      )
    }), use.names = FALSE)
    target_genes <- unique(as.character(selected_targets))
    target_genes <- target_genes[!is.na(target_genes) & target_genes != ""]

    data.frame(
      analysis = "scenic_target_enrichment",
      comparison = config$comparison$name,
      cell_type = cell_type,
      direction = direction_value,
      group1 = as.character(config$comparison$group1),
      group2 = as.character(config$comparison$group2),
      n_regulons = nrow(sub),
      n_target_genes = length(target_genes),
      top_n_targets_per_regulon = top_n,
      importance_quantile = importance_quantile,
      regulons = paste(unique(as.character(sub$regulon)), collapse = ","),
      tf_genes = paste(tf_genes, collapse = ","),
      target_genes = paste(target_genes, collapse = ","),
      stringsAsFactors = FALSE
    )
  })

  out <- bind_rows_or_null(rows)
  if (is.null(out) || nrow(out) == 0) {
    return(empty)
  }
  out
}

run_scenic_target_enrichment <- function(target_gene_sets, config, cell_type) {
  if (isFALSE(config$enrichment$run_gprofiler %||% TRUE)) {
    return(list(results = NULL, summary = NULL, skips = NULL))
  }

  if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    return(list(
      results = NULL,
      summary = NULL,
      skips = data.frame(
        module = "scenic_enrichment",
        cell_type = cell_type,
        direction = NA_character_,
        method = "gprofiler2::gost",
        reason = "package gprofiler2 not available",
        stringsAsFactors = FALSE
      )
    ))
  }

  if (is.null(target_gene_sets) || nrow(target_gene_sets) == 0) {
    return(list(
      results = NULL,
      summary = NULL,
      skips = data.frame(
        module = "scenic_enrichment",
        cell_type = cell_type,
        direction = NA_character_,
        method = "gprofiler2::gost",
        reason = "no SCENIC target gene sets available",
        stringsAsFactors = FALSE
      )
    ))
  }

  min_genes <- config$enrichment$min_genes_for_ora %||% 5
  results <- list()
  summary <- list()
  skips <- list()

  for (i in seq_len(nrow(target_gene_sets))) {
    row <- target_gene_sets[i, , drop = FALSE]
    genes <- unlist(strsplit(as.character(row$target_genes[[1]]), ",", fixed = TRUE))
    genes <- trimws(genes)
    genes <- unique(genes[!is.na(genes) & genes != ""])
    direction_value <- as.character(row$direction[[1]])

    if (length(genes) < min_genes) {
      skips[[length(skips) + 1L]] <- data.frame(
        module = "scenic_enrichment",
        cell_type = cell_type,
        direction = direction_value,
        method = "gprofiler2::gost",
        reason = paste0("fewer than ", min_genes, " target genes for ORA"),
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
        module = "scenic_enrichment",
        cell_type = cell_type,
        direction = direction_value,
        method = "gprofiler2::gost",
        reason = paste0("gost failed: ", conditionMessage(gost_res)),
        stringsAsFactors = FALSE
      )
      next
    }

    if (is.null(gost_res$result) || nrow(gost_res$result) == 0) {
      summary[[length(summary) + 1L]] <- data.frame(
        module = "scenic_enrichment",
        method = "gprofiler2::gost",
        cell_type = cell_type,
        direction = direction_value,
        n_input_genes = length(genes),
        n_result_terms = 0,
        status = "completed",
        stringsAsFactors = FALSE
      )
      next
    }

    standardized <- standardize_scenic_gprofiler_results(
      gost_table = gost_res$result,
      target_set_row = row,
      query_size = length(genes)
    )
    results[[length(results) + 1L]] <- standardized
    summary[[length(summary) + 1L]] <- data.frame(
      module = "scenic_enrichment",
      method = "gprofiler2::gost",
      cell_type = cell_type,
      direction = direction_value,
      n_input_genes = length(genes),
      n_result_terms = nrow(standardized),
      status = "completed",
      stringsAsFactors = FALSE
    )
  }

  list(
    results = bind_rows_or_null(results),
    summary = bind_rows_or_null(summary),
    skips = bind_rows_or_null(skips)
  )
}

standardize_scenic_gprofiler_results <- function(gost_table, target_set_row, query_size) {
  term_col <- detect_first_existing(gost_table, c("term_name"))
  source_col <- detect_first_existing(gost_table, c("source"))
  pval_col <- detect_first_existing(gost_table, c("p_value"))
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
    analysis = as.character(target_set_row$analysis[[1]]),
    comparison = as.character(target_set_row$comparison[[1]]),
    cell_type = as.character(target_set_row$cell_type[[1]]),
    direction = as.character(target_set_row$direction[[1]]),
    group1 = as.character(target_set_row$group1[[1]]),
    group2 = as.character(target_set_row$group2[[1]]),
    n_regulons = as.integer(target_set_row$n_regulons[[1]]),
    n_target_genes = as.integer(target_set_row$n_target_genes[[1]]),
    top_n_targets_per_regulon = as.integer(target_set_row$top_n_targets_per_regulon[[1]]),
    importance_quantile = as.numeric(target_set_row$importance_quantile[[1]]),
    source = gost_table[[source_col]],
    term_id = term_ids,
    term_name = term_names,
    p_value = gost_table[[pval_col]],
    adjusted_p_value = gost_table[[padj_col]],
    intersection_size = gost_table[[intersection_size_col]],
    query_size = rep(query_size, nrow(gost_table)),
    term_size = gost_table[[term_size_col]],
    genes = genes_value,
    stringsAsFactors = FALSE
  )
}

generate_scenic_gprofiler_dotplots <- function(gprofiler_df, output_dir, prefix) {
  if (is.null(gprofiler_df) || nrow(gprofiler_df) == 0) {
    return(character(0))
  }

  split_keys <- unique(gprofiler_df[, c("cell_type", "direction"), drop = FALSE])
  written <- character(0)

  for (i in seq_len(nrow(split_keys))) {
    cell_type <- as.character(split_keys$cell_type[[i]])
    direction <- as.character(split_keys$direction[[i]])
    sub <- gprofiler_df[
      gprofiler_df$cell_type == cell_type & gprofiler_df$direction == direction,
      ,
      drop = FALSE
    ]
    sub <- sub[order(sub$adjusted_p_value, -sub$intersection_size), , drop = FALSE]
    sub <- head(sub, get_enrichment_top_n(config = NULL))
    if (nrow(sub) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(
        prefix, "_",
        sanitize_celltype_name(cell_type), "_",
        sanitize_celltype_name(direction),
        "_dotplot.png"
      )
    )

    plot_gprofiler_dotplot(
      df = sub,
      title = paste0("SCENIC target enrichment: ", cell_type, " (", nice_direction_label(direction), ")"),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

plot_scenic_regulon_volcano <- function(df, output_path, title, auc_threshold, adjusted_p_threshold) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  volcano_df <- df
  volcano_df$neg_log10_adj_p <- -log10(pmax(volcano_df$adjusted_p_value, 1e-300))
  volcano_df$significance <- ifelse(
    volcano_df$adjusted_p_value <= adjusted_p_threshold &
      abs(volcano_df$delta_auc) >= auc_threshold,
    volcano_df$direction,
    "not_significant"
  )

  p <- ggplot2::ggplot(
    volcano_df,
    ggplot2::aes(x = delta_auc, y = neg_log10_adj_p, color = significance)
  ) +
    ggplot2::geom_point(alpha = 0.7, size = 1.2) +
    ggplot2::geom_vline(xintercept = c(-auc_threshold, auc_threshold), linetype = "dashed", color = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(adjusted_p_threshold), linetype = "dashed", color = "grey50") +
    ggplot2::scale_color_manual(
      values = c(
        up_in_group1 = "#b91c1c",
        up_in_group2 = "#1d4ed8",
        not_significant = "#94a3b8"
      )
    ) +
    ggplot2::labs(
      title = title,
      x = "Mean AUCell delta (group1 - group2)",
      y = "-log10 adjusted p-value",
      color = "Direction"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  ggplot2::ggsave(output_path, plot = p, width = 7.2, height = 5.4, dpi = 300)
}

plot_scenic_regulon_delta_barplot <- function(df, output_path, title) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  pos <- df[df$delta_auc > 0, , drop = FALSE]
  neg <- df[df$delta_auc < 0, , drop = FALSE]
  pos <- pos[order(-pos$delta_auc, pos$adjusted_p_value), , drop = FALSE]
  neg <- neg[order(neg$delta_auc, neg$adjusted_p_value), , drop = FALSE]
  sub <- rbind(head(pos, 10), head(neg, 10))
  if (nrow(sub) == 0) {
    return(invisible(NULL))
  }

  sub$regulon_label <- trim_term_labels(sub$regulon, max_chars = 50)
  sub <- sub[order(sub$delta_auc), , drop = FALSE]
  sub$regulon_label <- factor(sub$regulon_label, levels = sub$regulon_label)

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = delta_auc, y = regulon_label, fill = direction)) +
    ggplot2::geom_col() +
    ggplot2::geom_vline(xintercept = 0, color = "grey40", linewidth = 0.4) +
    ggplot2::scale_fill_manual(
      values = c(
        up_in_group1 = "#b91c1c",
        up_in_group2 = "#1d4ed8"
      )
    ) +
    ggplot2::labs(
      title = title,
      x = "Mean AUCell delta (group1 - group2)",
      y = "Regulon",
      fill = "Direction"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  plot_height <- max(4.8, min(10, 0.34 * nrow(sub) + 1.8))
  ggplot2::ggsave(output_path, plot = p, width = 7.4, height = plot_height, dpi = 300)
}

extract_tf_from_regulon <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("\\(.*$", "", x)
  x <- gsub("[\"',]+$", "", x)
  trimws(x)
}

get_scenic_auc_threshold <- function(config = NULL) {
  if (!is.null(config) &&
      !is.null(config$scenic$diff_auc_threshold) &&
      is.numeric(config$scenic$diff_auc_threshold) &&
      config$scenic$diff_auc_threshold[[1]] >= 0) {
    return(as.numeric(config$scenic$diff_auc_threshold[[1]]))
  }
  0.03
}

get_scenic_adjusted_p_threshold <- function(config = NULL) {
  if (!is.null(config) &&
      !is.null(config$scenic$diff_adjusted_p_threshold) &&
      is.numeric(config$scenic$diff_adjusted_p_threshold) &&
      config$scenic$diff_adjusted_p_threshold[[1]] > 0) {
    return(as.numeric(config$scenic$diff_adjusted_p_threshold[[1]]))
  }
  0.05
}

get_scenic_top_n_targets_per_regulon <- function(config = NULL) {
  if (!is.null(config) &&
      !is.null(config$scenic$enrichment_top_n_targets_per_regulon) &&
      is.numeric(config$scenic$enrichment_top_n_targets_per_regulon) &&
      config$scenic$enrichment_top_n_targets_per_regulon[[1]] >= 1) {
    return(as.integer(config$scenic$enrichment_top_n_targets_per_regulon[[1]]))
  }
  200L
}

get_scenic_importance_quantile <- function(config = NULL) {
  if (!is.null(config) &&
      !is.null(config$scenic$enrichment_importance_quantile) &&
      is.numeric(config$scenic$enrichment_importance_quantile)) {
    value <- as.numeric(config$scenic$enrichment_importance_quantile[[1]])
    if (is.finite(value) && value >= 0 && value <= 1) {
      return(value)
    }
  }
  0.9
}

take_top_scenic_targets <- function(tf_gene, adj_tf, adj_target, adj_importance, top_n, importance_quantile) {
  keep_tf <- adj_tf == tf_gene & !is.na(adj_target) & adj_target != ""
  if (!any(keep_tf)) {
    return(character(0))
  }

  sub_targets <- as.character(adj_target[keep_tf])
  sub_importance <- adj_importance[keep_tf]

  if (all(is.na(sub_importance))) {
    sub_df <- data.frame(
      target = sub_targets,
      importance = rep(NA_real_, length(sub_targets)),
      stringsAsFactors = FALSE
    )
    sub_df <- sub_df[!duplicated(sub_df$target), , drop = FALSE]
    return(utils::head(sub_df$target, top_n))
  }

  finite_importance <- sub_importance[is.finite(sub_importance)]
  cutoff <- if (length(finite_importance) > 0) {
    stats::quantile(finite_importance, probs = importance_quantile, na.rm = TRUE, names = FALSE)
  } else {
    -Inf
  }

  keep_importance <- is.finite(sub_importance) & sub_importance >= cutoff
  if (!any(keep_importance)) {
    keep_importance <- is.finite(sub_importance)
  }

  sub_df <- data.frame(
    target = sub_targets[keep_importance],
    importance = sub_importance[keep_importance],
    stringsAsFactors = FALSE
  )
  sub_df <- sub_df[order(-sub_df$importance, sub_df$target), , drop = FALSE]
  sub_df <- sub_df[!duplicated(sub_df$target), , drop = FALSE]
  utils::head(sub_df$target, top_n)
}
