generate_deg_enrichment_plots <- function(config) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping DEG enrichment plots.")
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir

  findmarkers_result <- generate_enrichment_plot_set(
    config = config,
    output_dir = output_dir,
    analysis_label = "deg_findmarkers",
    figure_dir_name = "deg_findMarkers_enrichment"
  )

  pseudobulk_result <- generate_enrichment_plot_set(
    config = config,
    output_dir = output_dir,
    analysis_label = "deg_pseudobulk",
    figure_dir_name = "deg_pseudobulk_enrichment"
  )

  invisible(
    list(
      findmarkers = findmarkers_result,
      pseudobulk = pseudobulk_result
    )
  )
}

generate_liana_enrichment_plots <- function(config) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("Package 'ggplot2' not available. Skipping LIANA enrichment plots.")
    return(invisible(NULL))
  }

  output_dir <- config$project$output_dir
  enrichment_dir <- file.path(output_dir, "tables", "enrichment", "liana")
  figure_dir <- file.path(output_dir, "figures", "liana_enrichment")
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  gprof_path <- file.path(enrichment_dir, "liana_gprofiler.tsv")
  gprof_res <- if (file.exists(gprof_path)) read_tsv_table(gprof_path) else NULL
  if (is.null(gprof_res) || nrow(gprof_res) == 0) {
    return(invisible(character(0)))
  }

  generate_liana_gprofiler_dotplots(
    gprofiler_df = gprof_res,
    output_dir = figure_dir,
    prefix = "liana_gprofiler"
  )
}

generate_enrichment_plot_set <- function(config, output_dir, analysis_label, figure_dir_name) {
  enrichment_dir <- file.path(output_dir, "tables", "enrichment", "deg")
  figure_dir <- file.path(output_dir, "figures", figure_dir_name)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  gprof_path <- file.path(enrichment_dir, paste0(analysis_label, "_gprofiler.tsv"))
  fgsea_path <- file.path(enrichment_dir, paste0(analysis_label, "_fgsea.tsv"))

  gprof_res <- if (file.exists(gprof_path)) read_tsv_table(gprof_path) else NULL
  fgsea_res <- if (file.exists(fgsea_path)) read_tsv_table(fgsea_path) else NULL

  gprof_files <- generate_gprofiler_dotplots(
    gprofiler_df = gprof_res,
    output_dir = figure_dir,
    prefix = paste0(analysis_label, "_gprofiler")
  )

  fgsea_files <- generate_fgsea_barplots(
    fgsea_df = fgsea_res,
    output_dir = figure_dir,
    prefix = paste0(analysis_label, "_fgsea")
  )

  fgsea_pvalue_files <- generate_fgsea_barplots_pvalue(
    fgsea_df = fgsea_res,
    output_dir = figure_dir,
    prefix = paste0(analysis_label, "_fgsea")
  )

  list(
    gprofiler_files = gprof_files,
    fgsea_files = fgsea_files,
    fgsea_pvalue_files = fgsea_pvalue_files
  )
}

generate_gprofiler_dotplots <- function(gprofiler_df, output_dir, prefix) {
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
      title = paste0("g:Profiler: ", cell_type, " (", nice_direction_label(direction), ")"),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

generate_liana_gprofiler_dotplots <- function(gprofiler_df, output_dir, prefix) {
  if (is.null(gprofiler_df) || nrow(gprofiler_df) == 0) {
    return(character(0))
  }

  split_keys <- unique(gprofiler_df[, c("comparative_label", "feature_type"), drop = FALSE])
  written <- character(0)

  for (i in seq_len(nrow(split_keys))) {
    comparative_label <- as.character(split_keys$comparative_label[[i]])
    feature_type <- as.character(split_keys$feature_type[[i]])
    sub <- gprofiler_df[
      gprofiler_df$comparative_label == comparative_label &
        gprofiler_df$feature_type == feature_type,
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
        sanitize_celltype_name(comparative_label), "_",
        sanitize_celltype_name(feature_type),
        "_dotplot.png"
      )
    )

    plot_gprofiler_dotplot(
      df = sub,
      title = paste0(
        "LIANA g:Profiler: ",
        nice_comparative_label(comparative_label),
        " (", feature_type, ")"
      ),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

generate_fgsea_barplots <- function(fgsea_df, output_dir, prefix) {
  if (is.null(fgsea_df) || nrow(fgsea_df) == 0) {
    return(character(0))
  }

  cell_types <- sort(unique(as.character(fgsea_df$cell_type)))
  written <- character(0)

  for (cell_type in cell_types) {
    sub <- fgsea_df[fgsea_df$cell_type == cell_type, , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    sub <- sub[!is.na(sub$normalized_enrichment_score), , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    sub_pos <- sub[sub$normalized_enrichment_score > 0, , drop = FALSE]
    sub_neg <- sub[sub$normalized_enrichment_score < 0, , drop = FALSE]
    sub_pos <- sub_pos[order(sub_pos$adjusted_p_value, -sub_pos$normalized_enrichment_score), , drop = FALSE]
    sub_neg <- sub_neg[order(sub_neg$adjusted_p_value, sub_neg$normalized_enrichment_score), , drop = FALSE]
    sub <- rbind(
      head(sub_pos, get_enrichment_top_n(config = NULL)),
      head(sub_neg, get_enrichment_top_n(config = NULL))
    )
    if (nrow(sub) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(prefix, "_", sanitize_celltype_name(cell_type), "_nes_direction_barplot.png")
    )

    plot_fgsea_barplot(
      df = sub,
      title = paste0("FGSEA: ", cell_type),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

plot_gprofiler_dotplot <- function(df, title, output_path) {
  df$neg_log10_adj_p <- -log10(pmax(df$adjusted_p_value, 1e-300))
  df$term_name <- trim_term_labels(df$term_name)
  df <- df[order(df$adjusted_p_value, df$term_name), , drop = FALSE]
  df$term_name <- factor(df$term_name, levels = rev(unique(df$term_name)))

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = neg_log10_adj_p, y = term_name, size = intersection_size, color = source)
  ) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::labs(
      title = title,
      x = "-log10 adjusted p-value",
      y = "Term",
      size = "Overlap",
      color = "Source"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  plot_height <- max(4.5, min(10, 0.35 * nrow(df) + 1.8))
  ggplot2::ggsave(output_path, plot = p, width = 7.2, height = plot_height, dpi = 300)
}

plot_fgsea_barplot <- function(df, title, output_path) {
  df$term_name <- trim_term_labels(df$term_name)
  df$direction_group <- ifelse(df$normalized_enrichment_score >= 0, "up_in_group1", "up_in_group2")
  df <- df[order(df$normalized_enrichment_score), , drop = FALSE]
  df$term_name <- factor(df$term_name, levels = df$term_name)

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = normalized_enrichment_score, y = term_name, fill = direction_group)
  ) +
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
      x = "Normalized enrichment score",
      y = "Pathway",
      fill = "Direction"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  plot_height <- max(4.5, min(10, 0.35 * nrow(df) + 1.8))
  ggplot2::ggsave(output_path, plot = p, width = 7.6, height = plot_height, dpi = 300)
}

plot_fgsea_barplot_pvalue <- function(df, title, output_path) {
  df$term_name <- trim_term_labels(df$term_name)
  df$neg_log10_adj_p <- -log10(pmax(df$adjusted_p_value, 1e-300))
  df$p_label <- format_p_label(df$adjusted_p_value)
  df <- df[order(df$normalized_enrichment_score), , drop = FALSE]
  df$term_name <- factor(df$term_name, levels = df$term_name)

  label_hjust <- ifelse(df$normalized_enrichment_score >= 0, -0.1, 1.1)

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = normalized_enrichment_score, y = term_name, fill = neg_log10_adj_p)
  ) +
    ggplot2::geom_col() +
    ggplot2::geom_vline(xintercept = 0, color = "grey40", linewidth = 0.4) +
    ggplot2::geom_text(
      ggplot2::aes(label = p_label),
      hjust = label_hjust,
      size = 3,
      color = "grey20"
    ) +
    ggplot2::scale_fill_gradient(
      low = "#fde68a",
      high = "#b91c1c",
      name = "-log10\nadjusted P"
    ) +
    ggplot2::labs(
      title = title,
      x = "Normalized enrichment score",
      y = "Pathway"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  x_range <- range(df$normalized_enrichment_score, na.rm = TRUE)
  pad <- max(0.4, diff(x_range) * 0.15)
  p <- p + ggplot2::expand_limits(x = c(x_range[1] - pad, x_range[2] + pad))

  plot_height <- max(4.5, min(10, 0.35 * nrow(df) + 1.8))
  ggplot2::ggsave(output_path, plot = p, width = 8.2, height = plot_height, dpi = 300)
}

format_p_label <- function(p) {
  ifelse(
    p < 0.001,
    formatC(p, format = "e", digits = 1),
    formatC(p, format = "f", digits = 3)
  )
}

generate_fgsea_barplots_pvalue <- function(fgsea_df, output_dir, prefix) {
  if (is.null(fgsea_df) || nrow(fgsea_df) == 0) {
    return(character(0))
  }

  cell_types <- sort(unique(as.character(fgsea_df$cell_type)))
  written <- character(0)

  for (cell_type in cell_types) {
    sub <- fgsea_df[fgsea_df$cell_type == cell_type, , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    sub <- sub[!is.na(sub$normalized_enrichment_score), , drop = FALSE]
    if (nrow(sub) == 0) {
      next
    }

    sub_pos <- sub[sub$normalized_enrichment_score > 0, , drop = FALSE]
    sub_neg <- sub[sub$normalized_enrichment_score < 0, , drop = FALSE]
    sub_pos <- sub_pos[order(sub_pos$adjusted_p_value, -sub_pos$normalized_enrichment_score), , drop = FALSE]
    sub_neg <- sub_neg[order(sub_neg$adjusted_p_value, sub_neg$normalized_enrichment_score), , drop = FALSE]
    sub <- rbind(
      head(sub_pos, get_enrichment_top_n(config = NULL)),
      head(sub_neg, get_enrichment_top_n(config = NULL))
    )
    if (nrow(sub) == 0) {
      next
    }

    out_file <- file.path(
      output_dir,
      paste0(prefix, "_", sanitize_celltype_name(cell_type), "_nes_barplot.png")
    )

    plot_fgsea_barplot_pvalue(
      df = sub,
      title = paste0("FGSEA (adjusted P colored): ", cell_type),
      output_path = out_file
    )
    written <- c(written, out_file)
  }

  written
}

trim_term_labels <- function(x, max_chars = 70) {
  values <- as.character(x)
  values[values %in% c("NA", "NaN", "NULL")] <- NA_character_
  too_long <- !is.na(values) & nchar(values) > max_chars
  values[too_long] <- paste0(substr(values[too_long], 1, max_chars - 3), "...")
  values
}

get_enrichment_top_n <- function(config = NULL) {
  if (!is.null(config) && !is.null(config$enrichment$plot_top_n) &&
      is.numeric(config$enrichment$plot_top_n) &&
      config$enrichment$plot_top_n >= 1) {
    return(as.integer(config$enrichment$plot_top_n[[1]]))
  }

  10L
}

nice_direction_label <- function(direction) {
  switch(
    as.character(direction),
    up_in_group1 = "up in group1",
    up_in_group2 = "up in group2",
    as.character(direction)
  )
}

nice_comparative_label <- function(label) {
  switch(
    as.character(label),
    shared_prioritized = "shared prioritized",
    group1_specific = "group1-specific",
    group2_specific = "group2-specific",
    as.character(label)
  )
}
