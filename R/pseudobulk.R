run_pseudobulk_edger <- function(seurat_obj, config) {
  if (isFALSE(config$analysis$run_pseudobulk)) {
    return(invisible(NULL))
  }

  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Package 'edgeR' is required for pseudobulk analysis.")
  }

  output_dir <- config$project$output_dir
  tables_dir <- file.path(output_dir, "tables")
  metadata_dir <- file.path(output_dir, "metadata")
  eligibility_path <- file.path(tables_dir, "celltype_eligibility.tsv")

  if (!file.exists(eligibility_path)) {
    stop("Eligibility table not found: ", eligibility_path)
  }

  eligibility <- utils::read.table(
    eligibility_path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    quote = ""
  )

  pb_dir <- file.path(tables_dir, "pseudobulk")
  dir.create(pb_dir, recursive = TRUE, showWarnings = FALSE)

  results <- lapply(seq_len(nrow(eligibility)), function(i) {
    run_pseudobulk_for_celltype(
      seurat_obj = seurat_obj,
      config = config,
      eligibility_row = eligibility[i, , drop = FALSE]
    )
  })

  result_rows <- do.call(rbind, lapply(results, `[[`, "result"))
  skip_rows <- do.call(rbind, lapply(results, `[[`, "skip"))

  full_results <- do.call(rbind, Filter(Negate(is.null), lapply(results, `[[`, "pb_table")))
  filtered_results <- NULL
  if (!is.null(full_results) && nrow(full_results) > 0) {
    filtered_results <- filter_pseudobulk_table(full_results, config)
  }

  count_summaries <- do.call(rbind, Filter(Negate(is.null), lapply(results, `[[`, "count_summary")))
  design_summaries <- do.call(rbind, Filter(Negate(is.null), lapply(results, `[[`, "design_summary")))

  write_table(result_rows, file.path(metadata_dir, "pseudobulk_run_summary.tsv"))
  write_table(skip_rows, file.path(metadata_dir, "pseudobulk_skipped_celltypes.tsv"))

  if (!is.null(count_summaries) && nrow(count_summaries) > 0) {
    write_table(count_summaries, file.path(pb_dir, "pseudobulk_count_summary.tsv"))
  }

  if (!is.null(design_summaries) && nrow(design_summaries) > 0) {
    write_table(design_summaries, file.path(pb_dir, "pseudobulk_design_summary.tsv"))
  }

  if (!is.null(full_results) && nrow(full_results) > 0) {
    write_table(full_results, file.path(pb_dir, "pseudobulk_full.tsv"))
  }

  if (!is.null(filtered_results) && nrow(filtered_results) > 0) {
    write_table(filtered_results, file.path(pb_dir, "pseudobulk_filtered.tsv"))
  }

  invisible(
    list(
      summary = result_rows,
      skipped = skip_rows,
      full = full_results,
      filtered = filtered_results,
      count_summary = count_summaries,
      design_summary = design_summaries
    )
  )
}

run_pseudobulk_for_celltype <- function(seurat_obj, config, eligibility_row) {
  cell_type <- eligibility_row$cell_type[[1]]
  group1 <- as.character(config$comparison$group1)
  group2 <- as.character(config$comparison$group2)
  sample_col <- config$metadata$sample_col
  group_col <- config$metadata$group_col
  celltype_col <- config$metadata$celltype_col
  assay_name <- config$input$assay
  requested_celltypes <- normalize_requested_celltypes(config$metadata$celltypes)

  if (!is.null(requested_celltypes) && !cell_type %in% requested_celltypes) {
    return(list(
      result = data.frame(
        cell_type = cell_type,
        status = "skipped",
        reason = "not selected in metadata.celltypes",
        n_genes = 0,
        n_samples_used = 0,
        stringsAsFactors = FALSE
      ),
      skip = data.frame(
        cell_type = cell_type,
        module = "pseudobulk_edger",
        reason = "not selected in metadata.celltypes",
        stringsAsFactors = FALSE
      ),
      pb_table = NULL,
      count_summary = NULL,
      design_summary = NULL
    ))
  }

  if (!isTRUE(eligibility_row$pseudobulk_eligible[[1]])) {
    return(list(
      result = data.frame(
        cell_type = cell_type,
        status = "skipped",
        reason = eligibility_row$pseudobulk_reason[[1]],
        n_genes = 0,
        n_samples_used = 0,
        stringsAsFactors = FALSE
      ),
      skip = data.frame(
        cell_type = cell_type,
        module = "pseudobulk_edger",
        reason = eligibility_row$pseudobulk_reason[[1]],
        stringsAsFactors = FALSE
      ),
      pb_table = NULL,
      count_summary = NULL,
      design_summary = NULL
    ))
  }

  meta <- seurat_obj[[]]
  keep <- as.character(meta[[celltype_col]]) == cell_type &
    as.character(meta[[group_col]]) %in% c(group1, group2)
  cells_keep <- colnames(seurat_obj)[keep]

  subset_obj <- subset(seurat_obj, cells = cells_keep)
  subset_meta <- subset_obj[[]]

  counts <- Seurat::GetAssayData(subset_obj, assay = assay_name, slot = "counts")
  sample_ids <- as.character(subset_meta[[sample_col]])
  group_ids <- as.character(subset_meta[[group_col]])

  sample_count_table <- data.frame(
    sample_id = sample_ids,
    group = group_ids,
    stringsAsFactors = FALSE
  )
  sample_count_table$n_cells <- 1L
  sample_count_table <- stats::aggregate(
    n_cells ~ sample_id + group,
    data = sample_count_table,
    FUN = sum
  )

  min_cells <- config$pseudobulk$min_cells_per_sample_celltype %||% 10
  eligible_samples <- sample_count_table$sample_id[sample_count_table$n_cells >= min_cells]

  if (length(eligible_samples) == 0) {
    reason <- paste0("no samples reached minimum cells per sample-celltype threshold (", min_cells, ")")
    return(list(
      result = data.frame(
        cell_type = cell_type,
        status = "skipped",
        reason = reason,
        n_genes = 0,
        n_samples_used = 0,
        stringsAsFactors = FALSE
      ),
      skip = data.frame(
        cell_type = cell_type,
        module = "pseudobulk_edger",
        reason = reason,
        stringsAsFactors = FALSE
      ),
      pb_table = NULL,
      count_summary = sample_count_table,
      design_summary = NULL
    ))
  }

  sample_count_table <- sample_count_table[sample_count_table$sample_id %in% eligible_samples, , drop = FALSE]
  keep2 <- sample_ids %in% eligible_samples
  counts <- counts[, keep2, drop = FALSE]
  sample_ids <- sample_ids[keep2]
  group_ids <- group_ids[keep2]

  # Per-gene, per-group cell detection fractions, computed on the same
  # per-cell count matrix used to build the pseudobulk sums (i.e. before
  # aggregation and before edgeR::filterByExpr subsets the gene set).
  # This mirrors Seurat::FindMarkers' pct.1/pct.2 (fraction of cells with
  # nonzero counts) so that enrichment.background_mode = "detected" can use
  # the same definition for pseudobulk DEG enrichment as for cell-level DEG
  # enrichment (see docs/config_reference.md).
  detection_fraction <- function(mat, cells) {
    if (length(cells) == 0 || sum(cells) == 0) {
      return(stats::setNames(rep(0, nrow(mat)), rownames(mat)))
    }
    Matrix::rowMeans(mat[, cells, drop = FALSE] > 0)
  }
  pct_group1_by_gene <- detection_fraction(counts, group_ids == group1)
  pct_group2_by_gene <- detection_fraction(counts, group_ids == group2)

  pseudobulk_counts <- rowsum(t(as.matrix(counts)), group = sample_ids, reorder = FALSE)
  pseudobulk_counts <- t(pseudobulk_counts)

  design_summary <- unique(data.frame(
    sample_id = sample_ids,
    group = group_ids,
    cell_type = cell_type,
    stringsAsFactors = FALSE
  ))
  design_summary <- design_summary[match(colnames(pseudobulk_counts), design_summary$sample_id), , drop = FALSE]

  design <- stats::model.matrix(~ 0 + group, data = design_summary)
  colnames(design) <- sub("^group", "", colnames(design))

  y <- edgeR::DGEList(counts = pseudobulk_counts, samples = design_summary)
  keep_genes <- edgeR::filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)

  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)

  contrast <- rep(0, ncol(design))
  names(contrast) <- colnames(design)
  contrast[group1] <- 1
  contrast[group2] <- -1

  qlf <- edgeR::glmQLFTest(fit, contrast = contrast)
  top <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  top$gene <- rownames(top)

  standardized <- standardize_pseudobulk_columns(
    results = top,
    comparison_name = config$comparison$name,
    cell_type = cell_type,
    group1 = group1,
    group2 = group2,
    pct_group1_by_gene = pct_group1_by_gene,
    pct_group2_by_gene = pct_group2_by_gene
  )

  list(
    result = data.frame(
      cell_type = cell_type,
      status = "completed",
      reason = "completed",
      n_genes = nrow(standardized),
      n_samples_used = nrow(design_summary),
      stringsAsFactors = FALSE
    ),
    skip = data.frame(
      cell_type = cell_type,
      module = "pseudobulk_edger",
      reason = "not_skipped",
      stringsAsFactors = FALSE
    ),
    pb_table = standardized,
    count_summary = transform(sample_count_table, cell_type = cell_type),
    design_summary = design_summary
  )
}

standardize_pseudobulk_columns <- function(results, comparison_name, cell_type, group1, group2,
                                            pct_group1_by_gene = NULL, pct_group2_by_gene = NULL) {
  pct_group1 <- lookup_pct_by_gene(pct_group1_by_gene, results$gene)
  pct_group2 <- lookup_pct_by_gene(pct_group2_by_gene, results$gene)

  data.frame(
    analysis = "deg_pseudobulk",
    comparison = comparison_name,
    cell_type = cell_type,
    group1 = group1,
    group2 = group2,
    gene = results$gene,
    log2FC = results$logFC,
    p_value = results$PValue,
    adjusted_p_value = results$FDR,
    pct_group1 = pct_group1,
    pct_group2 = pct_group2,
    direction = ifelse(results$logFC >= 0, "up_in_group1", "up_in_group2"),
    method = "edgeR::glmQLFTest",
    stringsAsFactors = FALSE
  )
}

# Looks up per-gene detection fractions by name, returning NA (not an error)
# for any gene missing from the lookup vector so this stays robust even if
# it's ever called without pct_group1_by_gene/pct_group2_by_gene supplied.
lookup_pct_by_gene <- function(pct_by_gene, genes) {
  if (is.null(pct_by_gene)) {
    return(rep(NA_real_, length(genes)))
  }
  as.numeric(pct_by_gene[genes])
}

filter_pseudobulk_table <- function(pb_table, config) {
  keep <- abs(pb_table$log2FC) >= config$pseudobulk$log2fc_threshold &
    pb_table$adjusted_p_value <= config$pseudobulk$adjusted_p_threshold
  pb_table[keep, , drop = FALSE]
}
