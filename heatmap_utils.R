
for (.pkg in c("ComplexHeatmap", "circlize", "grid")) {
  if (!requireNamespace(.pkg, quietly = TRUE))
    stop(sprintf("Package '%s' is required. Install with BiocManager::install('%s').", .pkg, .pkg))
}
library(ComplexHeatmap)
library(circlize)
library(grid)



hm_color_zscore <- function(low    = "#2166AC",
                              mid    = "white",
                              high   = "#B2182B",
                              breaks = c(-2, 0, 2)) {
  if (length(breaks) != 3L)
    stop("`breaks` must have exactly 3 values: c(low_break, mid_break, high_break).")
  colorRamp2(breaks, c(low, mid, high))
}


hm_color_fdr <- function(low    = "#CAB2D6",
                           mid    = "white",
                           high   = "#FDBF6F",
                           breaks = c(0, 1.3, 10)) {
  if (length(breaks) != 3L)
    stop("`breaks` must have exactly 3 values.")
  colorRamp2(breaks, c(low, mid, high))
}



hm_prepare_matrix <- function(mat, scale_rows = TRUE) {
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (scale_rows) {
    mat <- t(scale(t(mat)))
    mat[is.nan(mat)] <- 0
  }
  mat
}



.safe_neglog10 <- function(x, floor = 1e-20) {
  x[is.na(x) | x <= 0] <- floor
  -log10(x)
}



hm_top_annotation <- function(group_vec,
                                group_colors,
                                anno_name  = "Group",
                                show_name  = FALSE,
                                name_side  = "left",
                                bar_height = unit(5, "mm")) {
  group_vec <- as.character(group_vec)

  missing_g <- setdiff(unique(group_vec), names(group_colors))
  if (length(missing_g) > 0L) {
    warning("hm_top_annotation: no color defined for group(s): ",
            paste(missing_g, collapse = ", "), ". Assigning grey70.")
    extra <- setNames(rep("grey70", length(missing_g)), missing_g)
    group_colors <- c(group_colors, extra)
  }

  anno_list <- list(
    anno_simple(group_vec, col = group_colors, height = bar_height)
  )
  names(anno_list) <- anno_name

  do.call(HeatmapAnnotation, c(anno_list, list(
    show_annotation_name = show_name,
    annotation_name_side = name_side
  )))
}



hm_row_annotations <- function(feature_labels   = NULL,
                                 fdr_data         = NULL,
                                 feature_id_order,
                                 fdr_col_fun      = hm_color_fdr(),
                                 fdr_threshold    = 0.05,
                                 sig_mark         = "*",
                                 nonsig_mark      = "ns",
                                 font_size_label  = 10,
                                 font_size_anno   = 12,
                                 font_size_mark   = 7,
                                 label_fontface   = getOption("easylipidvis_label_fontface", "plain")) {

  ha_right <- NULL
  if (!is.null(feature_labels) && length(feature_labels) > 0L) {
    ha_right <- rowAnnotation(
      Labels = anno_text(
        feature_labels,
        which = "row",
        gp    = gpar(fontsize = font_size_label, fontface = label_fontface)
      )
    )
  }

  ha_left <- NULL
  if (!is.null(fdr_data) && length(fdr_data) > 0L) {
    anno_slots <- list()




comp_idx <- 1

for (comp_name in names(fdr_data)) {
  df   <- fdr_data[[comp_name]]
  
  current_label <- as.character(comp_idx)
  
  fdr_vec <- df$fdr[match(feature_id_order, df$feature_id)]
  fdr_vec[is.na(fdr_vec)] <- 1
  neglog_vec <- .safe_neglog10(fdr_vec)

  anno_slots[[current_label]] <- anno_simple(
    neglog_vec,
    col     = fdr_col_fun,
    pch     = ifelse(fdr_vec < fdr_threshold, sig_mark, nonsig_mark),
    pt_gp   = gpar(fontsize = font_size_mark + 3L, col = "black"),
    pt_size = unit(font_size_mark, "pt"),
    which   = "row"
  )
  comp_idx <- comp_idx + 1
}

    ha_left <- do.call(rowAnnotation, c(anno_slots, list(
      annotation_name_gp   = gpar(fontsize = font_size_anno),
      annotation_name_side = "top",
      annotation_name_rot  = 0,
      show_annotation_name = TRUE
    )))
  }

  list(left = ha_left, right = ha_right)
}



hm_legends <- function(group_colors,
                         fdr_data        = NULL,
                         fdr_threshold   = 0.05,
                         fdr_colors      = c("#CAB2D6", "white", "#FDBF6F"),
                         sig_mark        = "*",
                         nonsig_mark     = "ns",
                         font_size_title = 13,
                         font_size_label = 12,
                         font_size_mark  = 10,
                         pack_direction  = "horizontal",
                         pack_gap        = unit(20, "mm"),
                         groups_ncol     = getOption("easylipidvis_groups_legend_ncol", 1L)) {

  if (is.null(group_colors) || length(group_colors) == 0L) return(NULL)

  title_gp <- gpar(fontsize = font_size_title, fontface = "bold")
  label_gp <- gpar(fontsize = font_size_label)
  groups_by_row <- isTRUE(getOption("easylipidvis_groups_legend_by_row", FALSE))
  if (identical(pack_direction, "vertical")) {
    groups_ncol <- 1L
    groups_by_row <- FALSE
  }

  lgd_grp <- Legend(
    title     = "Groups",
    legend_gp = gpar(fill = group_colors),
    labels    = names(group_colors),
    title_gp  = title_gp,
    labels_gp = label_gp,
    ncol      = groups_ncol,
    by_row    = groups_by_row
  )

  all_lgds <- list(lgd_grp)

  if (!is.null(fdr_data) && length(fdr_data) > 0L) {

    lgd_fdr <- Legend(
      title        = "FDR",
      col_fun      = colorRamp2(c(1, 0.5, 0), fdr_colors),
      at           = c(1, 0),
      labels       = c("FDR = 1", "FDR = 0"),
      title_gp     = title_gp,
      labels_gp    = label_gp,
      direction    = "horizontal",
      legend_width = unit(6, "cm")
    )

    lgd_sig <- Legend(
      title     = "Significance",
      labels    = c(paste0("FDR < ", fdr_threshold), "Not significant"),
      type      = "points",
      pch       = c(NA_integer_, NA_integer_),
      size      = unit(8, "mm"),
      title_gp  = title_gp,
      labels_gp = label_gp,
      graphics  = list(
        function(x, y, w, h)
          grid.text(sig_mark,    x, y, gp = gpar(fontsize = font_size_mark, fontface = "bold")),
        function(x, y, w, h)
          grid.text(nonsig_mark, x, y, gp = gpar(fontsize = font_size_mark, fontface = "bold"))
      )
    )

    fdr_pair <- packLegend(lgd_fdr, lgd_sig,
                            direction = "vertical",
                            row_gap   = unit(2, "mm"))
    all_lgds[[length(all_lgds) + 1L]] <- fdr_pair

    comp_names <- names(fdr_data)
    lgd_cmp <- Legend(
      title      = "Comparison",
      labels     = comp_names,
      pch        = as.character(seq_along(comp_names)),
      type       = "points",
      size       = unit(5, "mm"),
      title_gp   = title_gp,
      labels_gp  = label_gp,
      background = "white",
      border     = "black"
    )
    all_lgds[[length(all_lgds) + 1L]] <- lgd_cmp
  }

  do.call(packLegend, c(all_lgds, list(
    direction  = pack_direction,
    column_gap = pack_gap
  )))
}



hm_build <- function(mat_scaled,
                      col_fun                = hm_color_zscore(),
                      plot_title             = "",
                      top_annotation         = NULL,
                      left_annotation        = NULL,
                      right_annotation       = NULL,
                      row_split              = NULL,
                      col_split              = NULL,
                      cluster_rows           = TRUE,
                      cluster_columns        = FALSE,
                      cluster_row_slices     = FALSE,
                      show_row_dend          = FALSE,
                      row_gap                = unit(2, "mm"),
                      col_gap                = unit(1, "mm"),
                      border                 = TRUE,
                      show_col_names         = FALSE,
                      heatmap_name           = "Z-score",
                      font_size_title        = 14,
                      font_size_row_title    = 13,
                      font_size_legend_title = 13,
                      font_size_legend_label = 12,
                      ...) {

  ht_args <- list(
    mat_scaled,
    name                 = heatmap_name,
    col                  = col_fun,
    cluster_rows         = cluster_rows,
    show_row_names       = FALSE,
    show_row_dend        = show_row_dend,
    cluster_columns      = cluster_columns,
    cluster_row_slices   = cluster_row_slices,
    border               = border,
    show_column_names    = show_col_names,
    column_title         = plot_title,
    column_title_gp      = gpar(fontsize = font_size_title, fontface = "bold"),
    row_gap              = row_gap,
    column_gap           = col_gap,
    row_title_gp         = gpar(fontsize = font_size_row_title, fontface = "bold"),
    heatmap_legend_param = list(
      legend_direction = "horizontal",
      title_gp         = gpar(fontsize = font_size_legend_title, fontface = "bold"),
      labels_gp        = gpar(fontsize = font_size_legend_label),
      legend_width     = unit(6, "cm")
    )
  )

  if (!is.null(top_annotation))   ht_args$top_annotation   <- top_annotation
  if (!is.null(left_annotation))  ht_args$left_annotation  <- left_annotation
  if (!is.null(right_annotation)) ht_args$right_annotation <- right_annotation
  if (!is.null(row_split))        ht_args$row_split        <- row_split
  if (!is.null(col_split))        ht_args$column_split     <- col_split

  do.call(Heatmap, c(ht_args, list(...)))
}



make_heatmap <- function(mat,
                          sample_meta,
                          group_colors,
                          feature_labels        = NULL,
                          fdr_data              = NULL,
                          row_split             = NULL,
                          col_fun               = hm_color_zscore(),
                          fdr_col_fun           = hm_color_fdr(),
                          scale_rows            = TRUE,
                          plot_title            = "",
                          fdr_threshold         = 0.05,
                          fdr_legend_colors     = c("#CAB2D6", "white", "#FDBF6F"),
                          sig_mark              = "*",
                          nonsig_mark           = "ns",
                          base_font_size        = 12,
                          font_sizes            = list(),
                          label_fontface        = getOption("easylipidvis_label_fontface", "plain"),
                          cluster_rows          = TRUE,
                          cluster_columns       = FALSE,
                          cluster_row_slices    = FALSE,
                          show_row_dend         = FALSE,
                          border                = TRUE,
                          show_col_names        = FALSE,
                          pack_legend_direction = "horizontal",
                          ...) {

  .fs <- function(key, offset = 0) {
    v <- font_sizes[[key]]
    if (!is.null(v)) return(as.numeric(v))
    base_font_size + offset
  }

  if (!all(c("sample_id", "group") %in% names(sample_meta)))
    stop("sample_meta must contain columns 'sample_id' and 'group'.")

  common_samples <- intersect(colnames(mat), sample_meta$sample_id)
  if (length(common_samples) == 0L)
    stop("No matching sample IDs between colnames(mat) and sample_meta$sample_id.")

  sample_meta <- sample_meta[sample_meta$sample_id %in% common_samples, , drop = FALSE]
  mat <- mat[, sample_meta$sample_id, drop = FALSE]

  if (is.null(feature_labels)) {
    feature_labels <- rownames(mat)
    if (is.null(feature_labels))
      feature_labels <- as.character(seq_len(nrow(mat)))
  }
  if (length(feature_labels) != nrow(mat))
    stop("length(feature_labels) must equal nrow(mat).")

  mat_scaled <- hm_prepare_matrix(mat, scale_rows = scale_rows)

  col_split <- NULL
  if ("col_split_var" %in% names(sample_meta)) {
    v <- sample_meta$col_split_var
    if (length(unique(v[!is.na(v)])) >= 2L) col_split <- factor(v)
  }

  active_groups <- unique(as.character(sample_meta$group))
  active_colors <- group_colors[names(group_colors) %in% active_groups]
  missing_g     <- setdiff(active_groups, names(active_colors))
  if (length(missing_g) > 0L) {
    warning("make_heatmap: no color for group(s): ",
            paste(missing_g, collapse = ", "), ". Using grey70.")
    active_colors <- c(active_colors, setNames(rep("grey70", length(missing_g)), missing_g))
  }

  ha_col <- hm_top_annotation(
    group_vec    = as.character(sample_meta$group),
    group_colors = active_colors
  )

  row_annos <- hm_row_annotations(
    feature_labels   = feature_labels,
    fdr_data         = fdr_data,
    feature_id_order = rownames(mat),
    fdr_col_fun      = fdr_col_fun,
    fdr_threshold    = fdr_threshold,
    sig_mark         = sig_mark,
    nonsig_mark      = nonsig_mark,
    font_size_label  = .fs("feature_labels",  -2),
    font_size_anno   = .fs("anno_names",       0),
    font_size_mark   = .fs("sig_marks",       -5),
    label_fontface   = label_fontface
  )

  packed_legend <- hm_legends(
    group_colors    = active_colors,
    fdr_data        = fdr_data,
    fdr_threshold   = fdr_threshold,
    fdr_colors = fdr_legend_colors,
    sig_mark        = sig_mark,
    nonsig_mark     = nonsig_mark,
    font_size_title = .fs("legend_titles",  1),
    font_size_label = .fs("legend_labels",  0),
    font_size_mark  = .fs("sig_marks",     -5),
    pack_direction  = pack_legend_direction
  )

  ht <- hm_build(
    mat_scaled             = mat_scaled,
    col_fun                = col_fun,
    plot_title             = plot_title,
    top_annotation         = ha_col,
    left_annotation        = row_annos$left,
    right_annotation       = row_annos$right,
    row_split              = row_split,
    col_split              = col_split,
    cluster_rows           = cluster_rows,
    cluster_columns        = cluster_columns,
    cluster_row_slices     = cluster_row_slices,
    show_row_dend          = show_row_dend,
    border                 = border,
    show_col_names         = show_col_names,
    font_size_title        = .fs("main_title",       2),
    font_size_row_title    = .fs("row_split_titles", 1),
    font_size_legend_title = .fs("legend_titles",    1),
    font_size_legend_label = .fs("legend_labels",    0),
    ...
  )

  list(
    ht         = ht,
    legend     = packed_legend,
    mat_scaled = mat_scaled,
    n_rows     = nrow(mat),
    n_cols     = ncol(mat)
  )
}



hm_draw <- function(result,
                     show_legend = TRUE,
                     legend_side = "bottom",
                     merge       = TRUE,
                     ...) {
  if (show_legend && !is.null(result$legend)) {
    draw(result$ht,
         heatmap_legend_list    = result$legend,
         heatmap_legend_side    = legend_side,
         annotation_legend_side = legend_side,
         merge_legend           = merge,
         ...)
  } else {
    draw(result$ht,
         show_heatmap_legend   = FALSE,
         show_annotation_legend = FALSE,
         ...)
  }
}


hm_calc_height <- function(result, base_px = 500, px_per_row = 10, min_px = 800) {
  if (is.null(result)) return(min_px)
  n <- result$n_rows %||% 0L
  max(min_px, base_px + n * px_per_row)
}


hm_calc_width <- function(result, px_per_col = 25, min_px = 1000) {
  if (is.null(result)) return("100%")
  n <- result$n_cols %||% 0L
  w <- n * px_per_col
  if (w < min_px) "100%" else w
}


hm_export <- function(result,
                       file,
                       format    = NULL,
                       width_in  = 14,
                       height_in = NULL,
                       dpi       = 300,
                       show_legend = TRUE,
                       ...) {
  if (is.null(format)) {
    ext    <- tolower(tools::file_ext(file))
    format <- if (ext %in% c("tiff", "tif", "pdf", "png", "jpeg", "jpg")) {
      sub("tif$", "tiff", sub("jpg$", "jpeg", ext))
    } else {
      "pdf"
    }
  }

  if (is.null(height_in)) {
    n      <- result$n_rows %||% 20L
    height_in <- max(8, 8 + n * 0.12)
  }

  w_px <- width_in  * dpi
  h_px <- height_in * dpi

  switch(format,
    tiff  = tiff(file,  width = w_px, height = h_px, res = dpi, compression = "lzw"),
    png   = png(file,   width = w_px, height = h_px, res = dpi),
    jpeg  = jpeg(file,  width = w_px, height = h_px, res = dpi, quality = 100),
    pdf   = pdf(file,   width = width_in, height = height_in),
    stop("Unsupported format: ", format)
  )

  hm_draw(result, show_legend = show_legend, ...)
  dev.off()
  invisible(file)
}


if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (!is.null(a)) a else b
}


