generate_liana_plots <- function(config) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping LIANA plots.")
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  liana_dir <- file.path(output_dir, "tables", "liana")
  figure_dir <- file.path(output_dir, "figures", "liana")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)

  df_g1 <- read_liana_aggregate_if_exists(liana_dir, group1)
  df_g2 <- read_liana_aggregate_if_exists(liana_dir, group2)

  if (!is.null(df_g1)) {
    generate_group_liana_plots(df_g1, group1, figure_dir, config)
  }
  if (!is.null(df_g2)) {
    generate_group_liana_plots(df_g2, group2, figure_dir, config)
  }

  comparison_summary <- build_liana_comparison_summary(df_g1, df_g2, group1, group2)
  if (!is.null(comparison_summary) && nrow(comparison_summary) > 0) {
    plot_liana_comparison_summary(
      comparison_summary,
      file.path(figure_dir, "liana_interaction_counts_by_group.png")
    )
  }

  diff_counts <- build_liana_pair_count_comparison(df_g1, df_g2, group1, group2)
  if (!is.null(diff_counts) && nrow(diff_counts) > 0) {
    plot_liana_pair_count_difference(
      diff_counts,
      title = paste0("LIANA interaction difference: ", group2, " - ", group1),
      output_path = file.path(figure_dir, "liana_interaction_difference_heatmap.png")
    )
  }

  invisible(
    list(
      group1 = df_g1,
      group2 = df_g2,
      comparison_summary = comparison_summary,
      pair_difference = diff_counts
    )
  )
}

read_liana_aggregate_if_exists <- function(liana_dir, group_value) {
  path <- file.path(
    liana_dir,
    paste0("liana_", sanitize_celltype_name(group_value), "_aggregate.tsv")
  )
  if (!file.exists(path)) {
    warning("LIANA aggregate file not found for group ", group_value, ": ", path)
    return(NULL)
  }

  df <- read_tsv_table(path)
  standardize_liana_aggregate_table(df, group_value)
}

standardize_liana_aggregate_table <- function(df, group_value) {
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }

  ligand_col <- detect_first_existing(df, c("ligand.complex", "ligand_complex", "ligand"))
  receptor_col <- detect_first_existing(df, c("receptor.complex", "receptor_complex", "receptor"))

  out <- df
  out$group <- group_value
  out$source <- as.character(out$source)
  out$target <- as.character(out$target)
  out$ligand <- as.character(out[[ligand_col]])
  out$receptor <- as.character(out[[receptor_col]])
  out$interaction_id <- paste0(out$source, "||", out$target, "||", out$ligand, "||", out$receptor)

  if (!"aggregate_rank" %in% colnames(out)) {
    out$aggregate_rank <- NA_real_
  }
  if (!"mean_rank" %in% colnames(out)) {
    out$mean_rank <- NA_real_
  }

  out$aggregate_rank <- suppressWarnings(as.numeric(out$aggregate_rank))
  out$mean_rank <- suppressWarnings(as.numeric(out$mean_rank))

  out
}

generate_group_liana_plots <- function(df, group_value, figure_dir, config) {
  filtered_df <- filter_liana_for_global_plots(df, rank_cutoff = 0.01, min_rows = 30)

  plot_liana_heatmap(
    df = filtered_df,
    title = paste0("LIANA interaction counts: ", group_value),
    output_path = file.path(
      figure_dir,
      paste0("liana_heatmap_", sanitize_celltype_name(group_value), ".png")
    )
  )

  if (isTRUE(config$liana$generate_circos)) {
    plot_liana_circos_safe(
      df = filtered_df,
      title = paste0("LIANA chord diagram: ", group_value),
      output_path = file.path(
        figure_dir,
        paste0("liana_circos_", sanitize_celltype_name(group_value), ".png")
      )
    )
  }

  plot_liana_top_pairs(
    df = filtered_df,
    title = paste0("Top LIANA sender-receiver pairs: ", group_value),
    output_path = file.path(
      figure_dir,
      paste0("liana_top_pairs_", sanitize_celltype_name(group_value), ".png")
    )
  )
}

filter_liana_for_global_plots <- function(df, rank_cutoff = 0.01, min_rows = 30) {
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

plot_liana_heatmap <- function(df, title, output_path) {
  counts <- count_liana_pairs(df)
  if (is.null(counts) || nrow(counts) == 0) {
    return(invisible(NULL))
  }

  p <- ggplot2::ggplot(
    counts,
    ggplot2::aes(x = target, y = source, fill = n_interactions)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_gradient(low = "#fce7f3", high = "#db2777") +
    ggplot2::labs(
      title = title,
      x = "Receiver (Cell types)",
      y = "Sender (Cell types)",
      fill = "Frequency"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(output_path, plot = p, width = 7.5, height = 6.5, dpi = 300)
}

plot_liana_top_pairs <- function(df, title, output_path) {
  counts <- count_liana_pairs(df)
  if (is.null(counts) || nrow(counts) == 0) {
    return(invisible(NULL))
  }

  counts <- counts[order(counts$n_interactions, decreasing = TRUE), , drop = FALSE]
  counts <- counts[seq_len(min(15, nrow(counts))), , drop = FALSE]
  counts$label <- paste0(counts$source, " -> ", counts$target)
  counts$label <- factor(counts$label, levels = rev(counts$label))

  p <- ggplot2::ggplot(
    counts,
    ggplot2::aes(x = label, y = n_interactions, fill = source)
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = title,
      x = "Sender -> Receiver",
      y = "Number of prioritized interactions",
      fill = "Sender"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(output_path, plot = p, width = 8.5, height = 6.5, dpi = 300)
}

count_liana_pairs <- function(df) {
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }

  counts <- as.data.frame(
    table(source = df$source, target = df$target),
    stringsAsFactors = FALSE
  )
  colnames(counts)[3] <- "n_interactions"
  counts <- counts[counts$n_interactions > 0, , drop = FALSE]
  if (nrow(counts) == 0) {
    return(NULL)
  }

  counts$source <- as.character(counts$source)
  counts$target <- as.character(counts$target)
  counts$n_interactions <- as.numeric(counts$n_interactions)
  counts
}

plot_liana_circos_safe <- function(df, title, output_path) {
  if (!requireNamespace("circlize", quietly = TRUE)) {
    warning("Package 'circlize' not available. Skipping LIANA circos plot.")
    return(invisible(NULL))
  }

  counts <- count_liana_pairs(df)
  if (is.null(counts) || nrow(counts) == 0) {
    return(invisible(NULL))
  }

  chord_df <- counts[, c("source", "target", "n_interactions"), drop = FALSE]
  colnames(chord_df) <- c("from", "to", "value")
  chord_df <- chord_df[chord_df$value > 0, , drop = FALSE]

  grid_cols <- build_liana_group_colors(sort(unique(c(chord_df$from, chord_df$to))))

  grDevices::png(output_path, width = 1800, height = 1800, res = 220)
  on.exit({
    circlize::circos.clear()
    grDevices::dev.off()
  }, add = TRUE)

  circlize::circos.clear()
  graphics::par(mar = c(1, 1, 3, 1))
  circlize::chordDiagram(
    x = chord_df,
    transparency = 0.25,
    directional = 1,
    annotationTrack = "grid",
    preAllocateTracks = 1,
    grid.col = grid_cols
  )
  graphics::title(main = title)
  draw_liana_circos_legend(grid_cols)
}

build_liana_group_colors <- function(groups) {
  groups <- as.character(groups)
  base_palette <- c(
    "#16a085", "#a56752", "#6b6b6b", "#2563eb", "#ea580c",
    "#65a30d", "#7c3aed", "#c2410c", "#0f766e", "#be185d",
    "#4f46e5", "#059669", "#92400e", "#0891b2", "#b91c1c"
  )

  if (length(groups) <= length(base_palette)) {
    cols <- base_palette[seq_along(groups)]
  } else {
    cols <- grDevices::colorRampPalette(base_palette)(length(groups))
  }
  stats::setNames(cols, groups)
}

draw_liana_circos_legend <- function(grid_cols) {
  if (is.null(grid_cols) || length(grid_cols) == 0) {
    return(invisible(NULL))
  }

  legend_labels <- names(grid_cols)
  legend_cols <- unname(grid_cols)

  graphics::legend(
    "topleft",
    inset = c(0.02, 0.02),
    legend = legend_labels,
    fill = legend_cols,
    border = NA,
    bty = "n",
    cex = 0.9,
    title = "Cell type",
    y.intersp = 1.1
  )
}

build_liana_comparison_summary <- function(df_g1, df_g2, group1, group2) {
  rows <- list()

  if (!is.null(df_g1)) {
    rows[[length(rows) + 1]] <- data.frame(
      group = group1,
      n_interactions = nrow(df_g1),
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(df_g2)) {
    rows[[length(rows) + 1]] <- data.frame(
      group = group2,
      n_interactions = nrow(df_g2),
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0) {
    return(NULL)
  }

  do.call(rbind, rows)
}

plot_liana_comparison_summary <- function(summary_df, output_path) {
  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(x = group, y = n_interactions, fill = group)
  ) +
    ggplot2::geom_col() +
    ggplot2::labs(
      title = "LIANA interaction counts by group",
      x = "Group",
      y = "Number of interactions"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )

  ggplot2::ggsave(output_path, plot = p, width = 5.5, height = 4.5, dpi = 300)
}

build_liana_pair_count_comparison <- function(df_g1, df_g2, group1, group2) {
  counts1 <- count_liana_pairs(df_g1)
  counts2 <- count_liana_pairs(df_g2)

  if (is.null(counts1) && is.null(counts2)) {
    return(NULL)
  }

  if (is.null(counts1)) {
    counts1 <- data.frame(source = character(), target = character(), n_interactions = numeric(), stringsAsFactors = FALSE)
  }
  if (is.null(counts2)) {
    counts2 <- data.frame(source = character(), target = character(), n_interactions = numeric(), stringsAsFactors = FALSE)
  }

  colnames(counts1)[3] <- "n_group1"
  colnames(counts2)[3] <- "n_group2"
  merged <- merge(counts1, counts2, by = c("source", "target"), all = TRUE)
  merged$n_group1[is.na(merged$n_group1)] <- 0
  merged$n_group2[is.na(merged$n_group2)] <- 0
  merged$difference <- merged$n_group2 - merged$n_group1
  merged$group1 <- group1
  merged$group2 <- group2
  merged
}

plot_liana_pair_count_difference <- function(df, title, output_path) {
  if (is.null(df) || nrow(df) == 0) {
    return(invisible(NULL))
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = target, y = source, fill = difference)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_gradient2(low = "#2563eb", mid = "white", high = "#dc2626", midpoint = 0) +
    ggplot2::labs(
      title = title,
      x = "Receiver (Cell types)",
      y = "Sender (Cell types)",
      fill = "Delta count"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(output_path, plot = p, width = 7.5, height = 6.5, dpi = 300)
}
