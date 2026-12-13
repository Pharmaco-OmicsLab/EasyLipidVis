library(shiny)
library(shinythemes)
library(shinyWidgets)
library(shinyalert)
library(shinyjs)
library(MetaboAnalystR)
library(qs2)
source("heatmap_utils.R")

hm_row_annotations_original <- hm_row_annotations
hm_row_annotations <- function(feature_labels = NULL,
                               fdr_data = NULL,
                               feature_id_order,
                               fdr_col_fun = hm_color_fdr(),
                               fdr_threshold = 0.05,
                               sig_mark = "*",
                               nonsig_mark = "ns",
                               font_size_label = 10,
                               font_size_anno = 12,
                               font_size_mark = 7,
                               label_fontface = getOption("easylipidvis_label_fontface", "plain")) {
  hm_row_annotations_original(
    feature_labels = feature_labels,
    fdr_data = fdr_data,
    feature_id_order = feature_id_order,
    fdr_col_fun = fdr_col_fun,
    fdr_threshold = fdr_threshold,
    sig_mark = sig_mark,
    nonsig_mark = nonsig_mark,
    font_size_label = font_size_label,
    font_size_anno = font_size_anno,
    font_size_mark = font_size_mark,
    label_fontface = label_fontface
  )
}

hm_legends_original <- hm_legends
hm_legends <- function(group_colors,
                       fdr_data = NULL,
                       fdr_threshold = 0.05,
                       fdr_colors = c("#CAB2D6", "white", "#FDBF6F"),
                       sig_mark = "*",
                       nonsig_mark = "ns",
                       font_size_title = 13,
                       font_size_label = 12,
                       font_size_mark = 10,
                       pack_direction = "horizontal",
                       pack_gap = unit(5, "mm"),
                       groups_ncol = getOption("easylipidvis_groups_legend_ncol", 1L)) {
  if (is.null(group_colors) || length(group_colors) == 0L) return(NULL)

  title_gp <- gpar(fontsize = font_size_title, fontface = "bold")
  label_gp <- gpar(fontsize = font_size_label)
  groups_by_row <- isTRUE(getOption("easylipidvis_groups_legend_by_row", FALSE))
  if (identical(pack_direction, "vertical")) {
    groups_ncol <- 1L
    groups_by_row <- FALSE
  }

  lgd_grp <- Legend(
    title = "Groups",
    legend_gp = gpar(fill = group_colors),
    labels = names(group_colors),
    title_gp = title_gp,
    labels_gp = label_gp,
    ncol = groups_ncol,
    by_row = groups_by_row
  )

  all_lgds <- list(lgd_grp)
  is_vertical_pack <- identical(pack_direction, "vertical")
  fdr_legend_width <- unit(6, "cm")

  if (!is.null(fdr_data) && length(fdr_data) > 0L) {
    lgd_fdr <- Legend(
      title = "FDR",
      col_fun = colorRamp2(c(1, 0.5, 0), fdr_colors),
      at = c(1, 0),
      labels = c("FDR = 1", "FDR = 0"),
      title_gp = title_gp,
      labels_gp = label_gp,
      direction = "horizontal",
      legend_width = fdr_legend_width
    )
    lgd_sig <- Legend(
      title = "Significance",
      labels = c(paste0("FDR < ", fdr_threshold), "Not significant"),
      type = "points",
      pch = c(NA_integer_, NA_integer_),
      size = unit(8, "mm"),
      title_gp = title_gp,
      labels_gp = label_gp,
      graphics = list(
        function(x, y, w, h) grid.text(sig_mark, x, y, gp = gpar(fontsize = font_size_mark, fontface = "bold")),
        function(x, y, w, h) grid.text(nonsig_mark, x, y, gp = gpar(fontsize = font_size_mark, fontface = "bold"))
      )
    )
    fdr_pair <- packLegend(lgd_fdr, lgd_sig, direction = "vertical", row_gap = unit(3, "mm"))
    all_lgds[[length(all_lgds) + 1L]] <- fdr_pair

    comp_names <- names(fdr_data)
    lgd_cmp <- Legend(
      title = "Comparison",
      labels = comp_names,
      pch = as.character(seq_along(comp_names)),
      type = "points",
      size = unit(5, "mm"),
      title_gp = title_gp,
      labels_gp = label_gp,
      background = "white",
      border = "black"
    )
    all_lgds[[length(all_lgds) + 1L]] <- lgd_cmp
  }

  if (is_vertical_pack) {
    do.call(packLegend, c(all_lgds, list(
      direction = pack_direction,
      row_gap = unit(5, "mm")
    )))
  } else {
    do.call(packLegend, c(all_lgds, list(
      direction = pack_direction,
      column_gap = pack_gap
    )))
  }
}

hm_build_original <- hm_build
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
  zscore_legend_width <- getOption("easylipidvis_zscore_legend_width", unit(6, "cm"))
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
      legend_width     = zscore_legend_width
    )
  )

  if (!is.null(top_annotation))   ht_args$top_annotation   <- top_annotation
  if (!is.null(left_annotation))  ht_args$left_annotation  <- left_annotation
  if (!is.null(right_annotation)) ht_args$right_annotation <- right_annotation
  if (!is.null(row_split))        ht_args$row_split        <- row_split
  if (!is.null(col_split))        ht_args$column_split     <- col_split

  do.call(Heatmap, c(ht_args, list(...)))
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

default_dpi <- 300

APP_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
APP_DATA_DIR <- file.path(APP_ROOT, "data")
SAMPLE_DATA_PATTERN <- "^(Serum|Kidney|Liver)_(Colistin|Puromycin|Indomethacin|Ifosfamide)\\.csv$"
if (dir.exists(file.path(APP_ROOT, "assets"))) {
  addResourcePath("assets", file.path(APP_ROOT, "assets"))
}

toProperCase <- function(s) {
  if (is.null(s) || length(s) == 0) return(s)
  vapply(trimws(s), function(x) {
    if (is.na(x) || !nzchar(x)) return("")
    words <- strsplit(x, "\\s+")[[1]]
    paste(vapply(words, function(w) {
      paste0(toupper(substr(w, 1, 1)), tolower(substr(w, 2, nchar(w))))
    }, character(1)), collapse = " ")
  }, character(1), USE.NAMES = FALSE)
}

guess_peak_table_delim <- function(file_path) {
  ext <- tolower(tools::file_ext(file_path))
  candidates <- switch(ext, csv = c(",", "\t", ";"), tsv = c("\t", ",", ";"),
                       txt = c("\t", ",", ";"), c(",", "\t", ";"))
  lines <- tryCatch(readLines(file_path, n = 3, warn = FALSE), error = function(e) character(0))
  if (length(lines) == 0) return(candidates[[1]])
  counts <- vapply(candidates, function(sep) {
    max(vapply(lines, function(line) length(strsplit(line, sep, fixed = TRUE)[[1]]), integer(1)), na.rm = TRUE)
  }, integer(1))
  candidates[[which.max(counts)]]
}

read_peak_table_raw <- function(file_path) {
  raw_tbl <- tryCatch(
    read.table(file_path, sep = guess_peak_table_delim(file_path), header = FALSE,
               fill = TRUE, quote = "\"", comment.char = "",
               stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) {
      stop(sprintf("Failed to read peak table '%s': %s", basename(file_path), conditionMessage(e)), call. = FALSE)
    }
  )
  if (nrow(raw_tbl) < 3 || ncol(raw_tbl) < 2) {
    stop("Peak table must include sample names, class labels, and at least one feature row.", call. = FALSE)
  }
  raw_tbl
}

extract_peak_table_metadata <- function(file_path) {
  raw_tbl <- read_peak_table_raw(file_path)
  sample_names <- trimws(as.character(unlist(raw_tbl[1, -1], use.names = FALSE)))
  class_labels <- trimws(as.character(unlist(raw_tbl[2, -1], use.names = FALSE)))
  feature_names <- trimws(as.character(unlist(raw_tbl[-c(1, 2), 1], use.names = FALSE)))
  valid_samples <- !is.na(sample_names) & nzchar(sample_names)
  valid_features <- !is.na(feature_names) & nzchar(feature_names)
  list(
    sample_names = sample_names[valid_samples],
    class_labels = class_labels[valid_samples],
    group_names = unique(class_labels[valid_samples & !is.na(class_labels) & nzchar(class_labels)]),
    feature_names = feature_names[valid_features],
    n_samples = sum(valid_samples),
    n_features = sum(valid_features)
  )
}

extract_peak_table_matrix <- function(file_path) {
  raw_tbl <- read_peak_table_raw(file_path)
  sample_names <- trimws(as.character(unlist(raw_tbl[1, -1], use.names = FALSE)))
  class_labels <- trimws(as.character(unlist(raw_tbl[2, -1], use.names = FALSE)))
  feature_names <- trimws(as.character(unlist(raw_tbl[-c(1, 2), 1], use.names = FALSE)))
  valid_samples <- !is.na(sample_names) & nzchar(sample_names)
  valid_features <- !is.na(feature_names) & nzchar(feature_names)
  data_block <- raw_tbl[-c(1, 2), -1, drop = FALSE]
  data_block <- data_block[valid_features, valid_samples, drop = FALSE]
  mat <- t(as.matrix(data_block))
  suppressWarnings(mode(mat) <- "numeric")
  rownames(mat) <- sample_names[valid_samples]
  colnames(mat) <- feature_names[valid_features]
  list(data = as.data.frame(mat, check.names = FALSE), cls = class_labels[valid_samples])
}



LIPID_PREFIX_MAP <- list(
  "FA"       = c("Fatty acyls [FA]",           "Fatty acid",                                  "FA"),
  "CAR"      = c("Fatty acyls [FA]",           "Acylcarnitine",                               "CAR"),
  "FAHFA"    = c("Fatty acyls [FA]",           "Fatty acid ester of hydroxyl fatty acid",      "FAHFA"),
  "NAE"      = c("Fatty acyls [FA]",           "N-acylethanolamine",                          "NAE"),
  "NAGlySer" = c("Fatty acyls [FA]",           "N-acyl glycyl serine",                        "NAGlySer"),
  "NAGly"    = c("Fatty acyls [FA]",           "N-acyl glycine",                              "NAGly"),
  "NAOrn"    = c("Fatty acyls [FA]",           "N-acyl ornithine",                            "NAOrn"),
  "13-Docosenamide" = c("Fatty acyls [FA]",    "Fatty amide",                                 "NA"),
  "BMP"      = c("Glycerophospholipids [GP]",  "Bismonoacylglycerophosphate",                 "BMP"),
  "CL"       = c("Glycerophospholipids [GP]",  "Cardiolipin",                                 "CL"),
  "LPC"      = c("Glycerophospholipids [GP]",  "Lysophophatidylcholine",                      "LPC"),
  "LPE"      = c("Glycerophospholipids [GP]",  "Lysophophatidylethanolamine",                 "LPE"),
  "PC"       = c("Glycerophospholipids [GP]",  "Phophatidylcholine",                          "PC"),
  "PE"       = c("Glycerophospholipids [GP]",  "Phosphatidylethanolamine",                    "PE"),
  "PI"       = c("Glycerophospholipids [GP]",  "Phosphatidylinositol",                        "PI"),
  "PG"       = c("Glycerophospholipids [GP]",  "Phosphatidylglycerol",                        "PG"),
  "PS"       = c("Glycerophospholipids [GP]",  "Phosphatidylserine",                          "PS"),
  "PEtOH"    = c("Glycerophospholipids [GP]",  "Phosphatidylethanol",                         "PEtOH"),
  "PMeOH"    = c("Glycerophospholipids [GP]",  "Phosphatidylmethanol",                        "PMeOH"),
  "LPA"      = c("Glycerophospholipids [GP]",  "Lysophosphatidic acid",                       "LPA"),
  "PA"       = c("Glycerophospholipids [GP]",  "Phosphatidic acid",                           "PA"),
  "LPG"      = c("Glycerophospholipids [GP]",  "Lysophosphatidylglycerol",                    "LPG"),
  "LPI"      = c("Glycerophospholipids [GP]",  "Lysophosphatidylinositol",                    "LPI"),
  "LPS"      = c("Glycerophospholipids [GP]",  "Lysophosphatidylserine",                      "LPS"),
  "DG"       = c("Glycerolipids [GL]",         "Diacylglycerol",                              "DG"),
  "TG"       = c("Glycerolipids [GL]",         "Triacylglycerol",                             "TG"),
  "MG"       = c("Glycerolipids [GL]",         "Monoacylglycerol",                            "MG"),
  "DGDG"     = c("Glycerolipids [GL]",         "Digalactosyldiacylglycerol",                  "DGDG"),
  "MGDG"     = c("Glycerolipids [GL]",         "Monogalactosyldiacylglycerol",                "MGDG"),
  "ADGGA"    = c("Glycerolipids [GL]",         "Acyl diacylglyceryl glucuronide",             "ADGGA"),
  "CoQ"      = c("Prenol Lipids [PR]",         "Coenzyme Q",                                  "CoQ"),
  "VAE"      = c("Prenol Lipids [PR]",         "Vitamin A fatty acid ester",                  "VAE"),
  "SM"       = c("Sphingolipids [SP]",         "Sphingolipid",                                "SM"),
  "Cer"      = c("Sphingolipids [SP]",         "Ceramide",                                    "Cer"),
  "HexCer"   = c("Sphingolipids [SP]",         "Hexosylceramide",                             "HexCer"),
  "Hex2Cer"  = c("Sphingolipids [SP]",         "Dihexosylceramide",                           "Hex2Cer"),
  "Hex3Cer"  = c("Sphingolipids [SP]",         "Trihexosylceramide",                          "Hex3Cer"),
  "SHexCer"  = c("Sphingolipids [SP]",         "Sulfatide",                                   "SHexCer"),
  "AHexCer"  = c("Sphingolipids [SP]",         "Acylhexosylceramide",                         "AHexCer")
)

LIPID_ETHER_MAP <- list(
  "LPC"  = c("Glycerophospholipids [GP]", "Ether-linked lysophophatidylcholine",       "LPC(O-)"),
  "LPE"  = c("Glycerophospholipids [GP]", "Ether-linked lysophophatidylethanolamine",  "LPE(O-)"),
  "PC"   = c("Glycerophospholipids [GP]", "Ether-linked lysophophatidylcholine",       "PC(O-)"),
  "PE"   = c("Glycerophospholipids [GP]", "Ether-linked lysophophatidylethanolamine",  "PE(O-)"),
  "DG"   = c("Glycerolipids [GL]",        "Ether-linked diacylglycerol",               "DG(O-)"),
  "TG"   = c("Glycerolipids [GL]",        "Ether-linked triacylglycerol",              "TG(O-)"),
  "DGDG" = c("Glycerolipids [GL]",        "Ether-linked digalactosyldiacylglycerol",   "DGDG(O-)"),
  "MGDG" = c("Glycerolipids [GL]",        "Ether-linked monogalactosyldiacylglycerol", "MGDG(O-)")
)

LIPID_SE_BILE_MAP <- list(
  "24:1;O3;T" = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O3;T)", "SE(24:1;O3;T)"),
  "24:1;O3;G" = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O3;G)", "SE(24:1;O3;G)"),
  "24:1;O4;T" = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O4;T)", "SE(24:1;O4;T)"),
  "24:1;O4;G" = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O4;G)", "SE(24:1;O4;G)"),
  "24:1;O3"   = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O3)",   "SE(24:1;O3)"),
  "24:1;O4"   = c("Sterol Lipids [ST]", "Esterified bile acid of ST(24:1;O4)",   "SE(24:1;O4)")
)

LIPID_SE_STEROL_MAP <- list(
  "27:1" = c("Sterol Lipids [ST]", "Cholesteryl ester",    "CE/SE(27:1)"),
  "27:2" = c("Sterol Lipids [ST]", "Desmosterol ester",    "SE(27:2)"),
  "28:1" = c("Sterol Lipids [ST]", "Campesterol ester",    "SE(28:1)"),
  "28:2" = c("Sterol Lipids [ST]", "Brassicasterol ester", "SE(28:2)"),
  "28:3" = c("Sterol Lipids [ST]", "Ergosterol ester",     "SE(28:3)"),
  "29:1" = c("Sterol Lipids [ST]", "Sitosterol ester",     "SE(29:1)"),
  "29:2" = c("Sterol Lipids [ST]", "Stigmasterol ester",   "SE(29:2)")
)

LIPID_ASG_MAP <- list(
  "27:1" = c("Sterol Lipids [ST]", "Acylhexosyl cholesterol",    "ASG(27:1)"),
  "28:1" = c("Sterol Lipids [ST]", "Acylhexosyl campesterol",    "ASG(28:1)"),
  "28:2" = c("Sterol Lipids [ST]", "Acylhexosyl brassicasterol", "ASG(28:2)"),
  "29:1" = c("Sterol Lipids [ST]", "Acylhexosyl sitosterol",     "ASG(29:1)"),
  "29:2" = c("Sterol Lipids [ST]", "Acylhexosyl stigmasterol",   "ASG(29:2)")
)

LIPID_PREFIX_ORDERED <- names(LIPID_PREFIX_MAP)[
  order(nchar(names(LIPID_PREFIX_MAP)), decreasing = TRUE)
]

ALL_LIPID_ABBREVIATIONS <- unique(c(
  vapply(LIPID_PREFIX_MAP,    `[`, character(1), 3),
  vapply(LIPID_ETHER_MAP,     `[`, character(1), 3),
  vapply(LIPID_SE_BILE_MAP,   `[`, character(1), 3),
  vapply(LIPID_SE_STEROL_MAP, `[`, character(1), 3),
  vapply(LIPID_ASG_MAP,       `[`, character(1), 3),
  c("BA", "BASulfate", "Ssulfate", "ST")
))

classify_lipid_r <- function(species) {
  if (is.na(species) || !nzchar(trimws(species)))
    return(c("Unknown", "Unknown", "Unknown"))

  raw <- trimws(species)

  if (grepl("^ST(?:[\\s(]|$)", raw, perl = TRUE)) {
    if (grepl("(?<![0-9])24:", raw, perl = TRUE)) {
      if (grepl(";S", raw, fixed = TRUE))
        return(c("Sterol Lipids [ST]", "Bile acid sulfate", "BASulfate"))
      return(c("Sterol Lipids [ST]", "Bile acid", "BA"))
    }
    if (grepl("(?<![0-9])(27:|28:|29:)", raw, perl = TRUE)) {
      if (grepl(";S", raw, fixed = TRUE))
        return(c("Sterol Lipids [ST]", "Sterol sulfate", "Ssulfate"))
      return(c("Sterol Lipids [ST]", "Sterol", "ST"))
    }
  }

  if (grepl("^SE(?:[\\s(]|$)", raw, perl = TRUE)) {
    m <- regmatches(raw,
      regexpr("(?<![0-9])(24|27|28|29):(\\d+)((?:;[A-Za-z0-9]+)*)",
              raw, perl = TRUE))
    if (length(m) > 0 && nzchar(m)) {
      for (key in names(LIPID_SE_BILE_MAP)) {
        if (startsWith(m, key)) return(LIPID_SE_BILE_MAP[[key]])
      }
      short <- sub("^((24|27|28|29):\\d+).*", "\\1", m, perl = TRUE)
      if (!is.null(LIPID_SE_STEROL_MAP[[short]]))
        return(LIPID_SE_STEROL_MAP[[short]])
    }
  }

  if (grepl("^CE(?:[\\s(]|$)", raw, perl = TRUE))
    return(c("Sterol Lipids [ST]", "Cholesteryl ester", "CE/SE(27:1)"))

  if (grepl("^ASG(?:[\\s(]|$)", raw, perl = TRUE)) {
    m <- regmatches(raw,
      regexpr("(?<![0-9])(27|28|29):(\\d+)", raw, perl = TRUE))
    if (length(m) > 0 && nzchar(m)) {
      short <- sub("^((27|28|29):\\d+).*", "\\1", m, perl = TRUE)
      if (!is.null(LIPID_ASG_MAP[[short]]))
        return(LIPID_ASG_MAP[[short]])
    }
  }

  if (grepl("[OP]-", raw, perl = TRUE)) {
    pfx <- sub("^([A-Za-z]+).*", "\\1", raw, perl = TRUE)
    if (!is.null(LIPID_ETHER_MAP[[pfx]]))
      return(LIPID_ETHER_MAP[[pfx]])
  }

  for (pfx in LIPID_PREFIX_ORDERED) {
    if (grepl(paste0("^", pfx, "(?:[^A-Za-z]|$)"), raw, perl = TRUE))
      return(LIPID_PREFIX_MAP[[pfx]])
  }

  c("Unknown", "Unknown", "Unknown")
}

classify_species_df <- function(species_vec) {
  results <- lapply(species_vec, classify_lipid_r)
  data.frame(
    Species        = species_vec,
    Lipid_Class    = vapply(results, `[`, character(1), 1),
    Lipid_Subclass = vapply(results, `[`, character(1), 2),
    Abbreviation   = vapply(results, `[`, character(1), 3),
    stringsAsFactors = FALSE
  )
}


infer_lipid_subclasses <- function(feature_names) {
  feature_names <- trimws(feature_names)
  feature_names <- feature_names[nzchar(feature_names)]
  if (length(feature_names) == 0) return(character(0))
  mapping <- classify_species_df(feature_names)
  known <- mapping$Abbreviation[mapping$Lipid_Subclass != "Unknown" & mapping$Abbreviation != "Unknown"]
  known[!is.na(known) & nzchar(known)]
}

inline_css <- ':root{--blue:#2563eb;--indigo:#4f46e5;--cyan:#06b6d4;--slate:#0f172a;--muted:#64748b;--bg1:#eff6ff;--bg2:#e0e7ff;--border:#e5e7eb}*{box-sizing:border-box}body{margin:0;font-family:Inter,ui-sans-serif,system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:#111827;background:linear-gradient(135deg,var(--bg1),var(--bg2));}.app-shell{min-height:100vh;display:flex;flex-direction:column}.app-header{position:fixed;top:0;left:0;right:0;height:80px;background:rgba(255,255,255,.95);backdrop-filter:blur(10px);border-bottom:1px solid #e5e7eb;box-shadow:0 1px 3px rgba(0,0,0,.08);z-index:40}.app-header>div,.brand-button{height:100%}.brand-button{margin-left:max(16px,calc((100vw - 1280px)/2 + 16px));display:inline-flex;align-items:center;gap:12px;border:0;background:transparent;border-radius:14px;padding:8px 12px;cursor:pointer}.brand-button:hover{background:#f3f4f6}.brand-logo{width:44px;height:44px;object-fit:contain}.brand-name,.hero-title{background:linear-gradient(90deg,#4338ca,#2563eb,#06b6d4);-webkit-background-clip:text;background-clip:text;color:transparent}.brand-name{font-size:20px;font-weight:650;letter-spacing:-.02em}.format-button,.menu-button{position:fixed;top:20px;z-index:50;border:1px solid #d1d5db;background:rgba(255,255,255,.95);color:#374151;border-radius:10px;box-shadow:0 1px 5px rgba(0,0,0,.12);height:40px;display:inline-flex;align-items:center;gap:8px;cursor:pointer}.format-button{right:64px;padding:0 12px}.menu-button{right:16px;width:40px;justify-content:center}.icon svg{width:18px;height:18px;stroke:currentColor;stroke-width:2;fill:none;stroke-linecap:round;stroke-linejoin:round}.app-main{padding-top:80px;flex:1}.page{min-height:calc(100vh - 80px);padding:32px}.selection-wrap{min-height:calc(100vh - 144px);max-width:1024px;margin:0 auto;display:flex;justify-content:center;flex-direction:column}.hero-block{text-align:center;margin-bottom:48px;display:flex;flex-direction:column;align-items:center}.pill{display:inline-flex;gap:8px;align-items:center;padding:4px 12px;border-radius:999px;background:rgba(255,255,255,.7);color:#4338ca;border:1px solid #e0e7ff;font-size:14px;margin-bottom:16px}.hero-title{font-size:clamp(48px,7vw,64px);margin:0 0 12px;font-weight:650;letter-spacing:-.04em}.hero-subtitle{color:#4b5563;margin:0;max-width:650px}.analysis-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:24px;align-items:stretch}.analysis-card{min-height:220px;border:1px solid;border-radius:24px;background:#fff;padding:32px;box-shadow:0 10px 15px rgba(0,0,0,.08);transition:.25s;display:flex;flex-direction:column;align-items:center;justify-content:center;text-align:center;gap:16px;cursor:pointer}.analysis-card:hover{transform:translateY(-4px);box-shadow:0 25px 35px rgba(0,0,0,.12)}.blue-card{border-color:#dbeafe}.blue-card:hover,.blue-card.selected{border-color:#3b82f6}.indigo-card{border-color:#e0e7ff}.indigo-card:hover{border-color:#6366f1}.circle-icon{width:80px;height:80px;border-radius:999px;display:flex;align-items:center;justify-content:center;background:#dbeafe;color:#2563eb;transition:.25s;font-weight:700}.indigo-card .circle-icon{background:#e0e7ff;color:#4f46e5}.analysis-card:hover .circle-icon{background:currentColor;color:white}.circle-icon svg{width:42px;height:42px;stroke:currentColor;fill:none;stroke-width:2;stroke-linecap:round;stroke-linejoin:round}.analysis-title{font-size:24px}.analysis-desc{color:#6b7280;font-size:14px}.content-page{max-width:1280px;margin:0 auto}.narrow-page{max-width:1024px}.back-button{display:inline-flex;align-items:center;gap:8px;padding:8px 16px;border:0;background:transparent;color:#374151;border-radius:10px;margin-bottom:24px;cursor:pointer}.back-button:hover{background:rgba(255,255,255,.5);color:#111827}.page-heading{margin-bottom:32px}.page-heading h1{font-size:30px;font-weight:500;margin:0 0 8px}.split-heading{display:flex;align-items:center;justify-content:space-between;gap:20px}.gradient-button{border:0;border-radius:10px;color:white;padding:12px 24px;background:linear-gradient(90deg,#a855f7,#ec4899);box-shadow:0 10px 15px rgba(0,0,0,.12);cursor:pointer}.module-stack{display:flex;flex-direction:column;gap:24px}.module-card,.config-card,.settings-card,.preview-card{background:white;border-radius:16px;box-shadow:0 10px 15px rgba(0,0,0,.1);padding:24px}.module-title-row{display:flex;align-items:center;gap:12px;margin-bottom:16px}.module-name,input,select{border:1px solid #d1d5db;border-radius:9px;padding:9px 12px;background:white;color:#111827}.module-name{font-size:18px}.icon-button{border:0;border-radius:10px;padding:10px;background:transparent;cursor:pointer}.danger{color:#ef4444}.danger:hover{background:#fef2f2}.upload-zone{display:flex;align-items:center;gap:12px;padding:12px 16px;border:2px dashed #d1d5db;border-radius:10px;color:#374151;margin-bottom:16px;cursor:pointer}.upload-zone:hover{border-color:#3b82f6}.group-area{display:flex;flex-direction:column;gap:12px}.small-strong{font-weight:650;font-size:14px}.chip-row{display:flex;gap:12px;flex-wrap:wrap}.group-chip{display:inline-flex;align-items:center;gap:8px;padding:8px 16px;background:#eff6ff;border:2px solid #bfdbfe;border-radius:10px;font-weight:500}.mini-edit{background:#bfdbfe;border-radius:6px;padding:2px 5px;color:#1d4ed8}.stat-box{background:#f8fafc;border:1px solid #e2e8f0;border-radius:10px;padding:12px;color:#334155;font-size:14px}.add-module-button{width:100%;display:flex;justify-content:center;align-items:center;gap:8px;padding:16px 24px;border:2px dashed #d1d5db;border-radius:16px;background:transparent;color:#4b5563;cursor:pointer}.add-module-button:hover{border-color:#3b82f6;background:#eff6ff;color:#2563eb}.right-actions{display:flex;justify-content:flex-end;gap:12px;flex-wrap:wrap}.primary-button,.success-button,.dark-button,.blue-btn,.amber-btn,.indigo-btn,.green-btn{border:0;border-radius:10px;padding:12px 24px;color:white;box-shadow:0 10px 15px rgba(0,0,0,.1);cursor:pointer}.primary-button{background:#2563eb}.primary-button.indigo{background:#4f46e5}.success-button{background:#059669}.dark-button{background:#334155}.dark-button.light{background:#475569}.full{width:100%}.field-label{display:block;font-size:14px;font-weight:500;color:#374151;margin:12px 0 8px}.help-text{font-size:14px;color:#6b7280;margin:4px 0}.indent{margin-top:-8px;padding-left:28px}.small-input{width:160px}.table-card{border:2px solid #e5e7eb;border-radius:10px;padding:16px;margin-top:16px}table{width:100%;border-collapse:collapse;font-size:14px}th,td{padding:8px 12px;border-bottom:1px solid #e5e7eb;text-align:left}th:nth-child(2),td:nth-child(2),th:nth-child(3),td:nth-child(3){text-align:center}.status{display:inline-flex;padding:2px 10px;border-radius:999px;font-size:12px;font-weight:650}.status.ok{background:#dcfce7;color:#166534}.status.no{background:#fee2e2;color:#991b1b}.settings-card h2,.config-card h2{font-size:20px;font-weight:500;margin:0 0 16px}.check-row{display:flex;align-items:center;gap:12px;cursor:pointer;margin:12px 0}.method-box{border:1px solid #e5e7eb;border-radius:10px;padding:16px;margin-top:16px}.section-label{font-size:14px;color:#374151;margin:0 0 10px}.inline-controls{display:flex;gap:16px;align-items:flex-end;flex-wrap:wrap;margin-bottom:20px}.inline-controls label{display:flex;flex-direction:column;gap:8px;font-size:14px;color:#374151}.wrap-actions{align-items:center}.heatmap-page{max-width:1400px}.heatmap-layout{display:grid;grid-template-columns:minmax(360px,32%) minmax(0,68%);gap:24px}.left-config{display:flex;flex-direction:column;gap:24px;max-height:780px;overflow-y:auto;padding-right:8px}.order-row{display:flex;align-items:center;gap:8px;border:1px solid #e5e7eb;border-radius:10px;padding:8px;margin:8px 0}.order-row b{flex:1;font-size:14px}.order-row input[type=color]{width:40px;height:34px;padding:0}.order-row button{border:1px solid #e5e7eb;background:white;border-radius:8px;padding:6px}.three-col,.two-col,.export-grid{display:grid;gap:10px}.three-col{grid-template-columns:repeat(3,1fr)}.two-col,.export-grid{grid-template-columns:repeat(2,1fr)}.three-col label,.two-col label{display:flex;flex-direction:column;gap:6px;font-size:12px;color:#374151}.three-col input{width:100%}.blue-btn{background:#2563eb}.amber-btn{background:#f59e0b}.indigo-btn{background:#4f46e5}.green-btn{background:#059669}.preview-card{height:100%}.preview-scroll{max-height:780px;overflow:auto;padding-right:8px}.heatmap-card{border:1px solid #e5e7eb;border-radius:10px;background:#f9fafb;padding:16px;width:max-content}.heatmap-card h3{font-size:14px;margin:0 0 8px;color:#374151}.fake-heatmap{display:grid;grid-template-columns:repeat(12,18px);grid-auto-rows:18px;border:1px solid #e5e7eb;background:white}.cell{border:1px solid rgba(255,255,255,.35)}.c0{background:#2166ac}.c1{background:#67a9cf}.c2{background:#f7f7f7}.c3{background:#ef8a62}.c4{background:#b2182b}.legend{display:flex;gap:8px;flex-wrap:wrap;margin-top:12px;font-size:12px}.legend span{display:inline-flex;align-items:center;gap:8px;background:white;border:1px solid #e5e7eb;border-radius:8px;padding:4px 8px}.legend i{display:inline-block;width:12px;height:12px;border-radius:3px}.app-footer{background:#0f1f35;color:#cbd5e1;border-top:2px solid #5eead4;display:flex;justify-content:center;align-items:center;gap:28px;padding:40px 24px;text-align:left}.app-footer img{height:64px}.app-footer h4{color:white;margin:0 0 4px}.app-footer p{margin:4px 0}.app-footer span{color:#67e8f9}@media(max-width:800px){.analysis-grid,.heatmap-layout{grid-template-columns:1fr}.split-heading{align-items:flex-start;flex-direction:column}.hide-sm{display:none}.format-button{right:64px;width:40px;padding:0;justify-content:center}.page{padding:24px 16px}.app-footer{flex-direction:column;text-align:center}.inline-controls{align-items:stretch}.three-col,.two-col,.export-grid{grid-template-columns:1fr}}\n.brand-button,.format-button,.menu-button,.back-button,.analysis-card,.gradient-button,.primary-button,.success-button,.dark-button,.add-module-button{text-decoration:none}.page-link{color:inherit}.nav-note{font-size:12px;color:#64748b;margin-top:8px}.standalone-page{min-height:calc(100vh - 80px)}\n\n\n.shiny-bound-input.action-button, .shiny-bound-input.action-link { text-decoration: none; }\n.action-button.analysis-card, .action-link.analysis-card { color: inherit; }\nbutton.analysis-card, .action-button.analysis-card { width: 100%; }\n.analysis-card .shiny-bound-input { pointer-events: none; }\n.hidden-native { display: none !important; }\n.shiny-input-container { margin-bottom: 0; }\n.shiny-input-container label { font-weight: 400; }\n.shiny-input-checkbox { margin: 0; }\n.inline-controls .shiny-input-container { width: auto; }\n.method-select .shiny-input-container, .method-select select { min-width: 260px; }\n.pvalue-input .shiny-input-container, .pvalue-input input { width: 160px; }\n.color-input input { width: 40px; height: 34px; padding: 0; }\n.title-input input { width: 100%; margin-bottom: 8px; }\n.header-spacer { height: 80px; }\n.progress-panel{position:fixed;top:80px;right:16px;z-index:50;background:white;border:1px solid #e5e7eb;border-radius:16px;box-shadow:0 20px 30px rgba(0,0,0,.15);padding:12px;min-width:230px}.progress-panel-title{font-size:12px;font-weight:700;color:#64748b;margin-bottom:8px}.progress-item{padding:6px 8px;border-radius:8px;font-size:14px;color:#4b5563}.progress-item.active{background:#e0e7ff;color:#4338ca;font-weight:700}.upload-file .form-group{margin:0}.upload-file .input-group{display:none}.upload-file .progress{display:none}.upload-file label{display:none}.upload-file input[type=file]{display:none}.shiny-file-input-progress{display:none}.empty-state{color:#64748b;font-size:14px;padding:12px;border:1px dashed #cbd5e1;border-radius:10px;background:#f8fafc}.module-card .form-group{margin-bottom:0}.module-title-row .form-group{flex:1}.module-title-row input{font-size:18px}.download-anchor{display:none}.fake-heatmap{line-height:0}.legend.hidden{display:none}.footer-link{color:#67e8f9}.page{display:block}.content-page{width:100%;}.selection-wrap{padding-top:24px;padding-bottom:24px;} .app-main{min-height:calc(100vh - 80px);}\n'
app_logo_data <- 'data:image/png;base64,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'



ui <- fluidPage(
  tags$head(
    tags$title("EasyLipidVis"),
    tags$link(rel = "icon", type = "image/png", href = "https://pharmacoomics.com/wp-content/uploads/2025/08/cropped-TWU000008-32x32.png"),
    tags$style(HTML(inline_css)),
    tags$style(HTML("
      .analysis-grid .analysis-card{
        display:flex!important;
        flex-direction:column!important;
        align-items:center!important;
        justify-content:center!important;
        text-align:center!important;
      }
      .analysis-grid .analysis-card .circle-icon{
        margin:0 auto!important;
      }
      .analysis-grid .blue-card:hover .circle-icon,
      .analysis-grid .blue-card.selected .circle-icon{
        background:#dbeafe!important;
        color:#2563eb!important;
      }
      .analysis-grid .indigo-card:hover .circle-icon,
      .analysis-grid .indigo-card.selected .circle-icon{
        background:#e0e7ff!important;
        color:#4f46e5!important;
      }
      .analysis-grid .analysis-card:hover .circle-icon svg,
      .analysis-grid .analysis-card.selected .circle-icon svg{
        stroke:currentColor!important;
      }
      .analysis-grid .analysis-card .analysis-title,
      .analysis-grid .analysis-card .analysis-desc{
        display:block!important;
        width:100%!important;
        text-align:center!important;
      }
      .landing-grid{
        grid-template-columns:repeat(2,minmax(0,420px))!important;
        justify-content:center!important;
        gap:32px!important;
      }
      .landing-grid .analysis-card{
        min-height:460px!important;
        padding:36px 24px 12px 24px!important;
        max-width:420px!important;
        margin:0 auto!important;
        justify-content:flex-start!important;
        gap:108px!important;
      }
      .landing-grid .analysis-title{
        font-size:25px!important;
        font-weight:700!important;
        letter-spacing:-.02em!important;
        line-height:1.1!important;
        margin-top:10px!important;
        background:linear-gradient(90deg,#4338ca,#2563eb,#06b6d4)!important;
        -webkit-background-clip:text!important;
        background-clip:text!important;
        color:transparent!important;
      }
      .landing-grid .landing-icon{
        width:340px!important;
        height:340px!important;
        border-radius:0!important;
        background:transparent!important;
        color:inherit!important;
        margin:18px auto 0 auto!important;
        transform:translateY(16px)!important;
      }
      .landing-grid .landing-icon-img{
        width:320px!important;
        height:320px!important;
        object-fit:contain!important;
        display:block;
      }
      .landing-grid .analysis-card:hover .landing-icon,
      .landing-grid .analysis-card.selected .landing-icon{
        background:transparent!important;
        color:inherit!important;
      }
      .upload-file input[type=file]{display:block!important;position:absolute!important;left:-10000px!important;width:1px!important;height:1px!important;opacity:0!important;}
      .app-header{
        display:flex!important;
        align-items:center!important;
        background:#0f1f35!important;
        border-bottom:2px solid #5eead4!important;
        box-shadow:0 10px 24px rgba(15,31,53,.22)!important;
        backdrop-filter:none!important;
      }
      .app-header-inner{
        width:100%;
        max-width:1280px;
        height:100%;
        margin:0 auto;
        padding:0 16px;
        display:flex;
        align-items:center;
        justify-content:space-between;
        gap:16px;
      }
      .app-header-actions{
        display:flex;
        align-items:center;
        gap:10px;
      }
      .brand-button{
        margin-left:0!important;
        height:56px!important;
        color:#fff!important;
      }
      .brand-button:hover{
        background:rgba(94,234,212,.12)!important;
      }
      .brand-name{
        background:none!important;
        -webkit-background-clip:initial!important;
        background-clip:initial!important;
        color:#fff!important;
      }
      .format-button,.menu-button{
        position:static!important;
        top:auto!important;
        right:auto!important;
        height:40px!important;
        background:rgba(255,255,255,.08)!important;
        border:1px solid rgba(103,232,249,.55)!important;
        color:#e0f2fe!important;
        box-shadow:none!important;
        transition:background .18s ease,border-color .18s ease,color .18s ease!important;
      }
      .format-button:hover,.menu-button:hover,
      .format-button:focus,.menu-button:focus{
        background:rgba(94,234,212,.18)!important;
        border-color:#5eead4!important;
        color:#fff!important;
      }
      .menu-button{
        flex:0 0 40px;
      }
      .primary-button.disabled{opacity:.45;cursor:not-allowed;box-shadow:none;}
      #download_subclass.disabled,
      #download_subclass[disabled],
      #download_subclass.btn.disabled,
      #download_subclass.btn[disabled]{
        opacity:1!important;
        filter:none!important;
        background:#059669!important;
        border-color:#059669!important;
        color:#fff!important;
        cursor:pointer!important;
        pointer-events:auto!important;
        box-shadow:0 10px 15px rgba(0,0,0,.1)!important;
      }
      .container-fluid{padding-left:0!important;padding-right:0!important;}
      .group-chip .shiny-input-container{width:auto;margin:0;}
      .group-chip input{padding:5px 8px;font-size:13px;}
      .analysis-grid + .right-actions{margin-top:18px;}
      .analysis-grid + .config-card{margin-top:18px;}
      .analysis-grid + .analysis-level-actions{margin-top:22px;}
      .analysis-level-actions .right-actions{margin-top:16px;}
      .warning-box + .right-actions{margin-top:16px;}
      .config-card .table-card{margin-top:18px;}
      .config-card .right-actions{margin-top:16px;}
      .settings-card + .right-actions.wrap-actions{margin-top:18px;}
      .right-actions .btn, .right-actions .action-button, .right-actions .download-link{margin-top:4px;}
      .inline-controls > label{display:flex;flex-direction:column;gap:8px;font-size:14px;color:#374151}
      .inline-controls .shiny-input-checkbox{align-self:flex-end;margin:0!important;padding-bottom:8px}
      .inline-controls .shiny-input-checkbox .checkbox{margin:0!important}
      .inline-controls .shiny-input-checkbox label{
        display:inline-flex!important;
        flex-direction:row!important;
        align-items:center!important;
        gap:8px!important;
        margin:0!important;
        white-space:nowrap;
        padding-left:0!important;
      }
      .inline-controls .shiny-input-checkbox input[type=\"checkbox\"]{
        position:static!important;
        float:none!important;
        margin:0!important;
        margin-right:8px!important;
      }
      .inline-controls .pretty{
        align-self:flex-end;
        margin:0 0 9px 0!important;
        display:inline-flex;
        align-items:center;
      }
      .inline-controls .pretty .state label{
        font-size:14px!important;
        font-weight:500!important;
        color:#374151!important;
        line-height:1.2!important;
        position:relative!important;
        top:-1px!important;
      }
      .inline-controls .pretty.p-switch input:focus~.state:before{
        box-shadow:0 0 0 3px rgba(37,99,235,.18)!important;
      }
      .page-heading h1{letter-spacing:0;line-height:1.2}
      .page-heading p{line-height:1.45;max-width:78ch}
      .content-page .page-heading{margin-bottom:26px}
      .transcriptomics-config-actions{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:8px 16px;margin-bottom:24px}
      .transcriptomics-config-actions .back-button{margin-bottom:0}
      .transcriptomics-config-actions .download-button{margin-left:auto}
      .module-stack{gap:20px}
      .module-card,.config-card,.settings-card,.preview-card{
        border:1px solid #e8edf5;
        box-shadow:0 8px 18px rgba(15,23,42,.08);
      }
      .module-card:hover,.config-card:hover,.settings-card:hover,.preview-card:hover{
        box-shadow:0 12px 24px rgba(15,23,42,.11);
      }
      .module-card.excluded-module{
        opacity:.72;
        border-color:#cbd5e1;
        background:#f8fafc;
      }
      .module-card.excluded-module .upload-zone,
      .module-card.excluded-module .group-area{
        filter:saturate(.65);
      }
      .module-footer{
        display:flex;
        justify-content:flex-end;
        margin-top:16px;
      }
      .include-toggle-button,
      .include-toggle-button.btn{
        min-width:112px;
        padding:8px 14px!important;
        border-radius:999px!important;
        border:1px solid #86efac!important;
        background:#dcfce7!important;
        color:#166534!important;
        font-weight:700!important;
        box-shadow:none!important;
      }
      .include-toggle-button.excluded,
      .include-toggle-button.excluded.btn{
        border-color:#cbd5e1!important;
        background:#e2e8f0!important;
        color:#475569!important;
      }
      .module-title-row{margin-bottom:14px}
      .module-title-row input{
        min-height:42px;
        font-weight:600;
        border-color:#d9e2ef;
      }
      .upload-zone{
        background:#f8fbff;
        border-color:#cfd9e8;
      }
      .upload-zone:hover{
        background:#f1f7ff;
      }
      .group-area{gap:10px}
      .group-chip{
        background:#f3f8ff;
        border-color:#c9ddff;
        min-height:38px;
      }
      .group-chip .icon-button{
        padding:6px 8px;
        border-radius:8px;
        background:#dbeafe;
        color:#1e40af;
      }
      .group-chip .icon-button:hover{
        background:#bfdbfe;
      }
      .group-chip .group-edit-button{
        transform:scaleX(-1);
      }
      .group-chip .dark-button{
        min-height:32px;
        border-radius:8px;
      }
      .table-card{
        background:#fbfdff;
        border-color:#d9e5f3;
      }
      table thead th{
        font-weight:700;
        color:#334155;
        background:#f8fafc;
      }
      table tbody tr:hover td{
        background:#f8fbff;
      }
      .settings-card h2,.config-card h2{
        letter-spacing:0;
      }
      .method-box{
        background:#fbfdff;
        border-color:#dbe5f1;
      }
      .inline-controls{
        gap:14px;
      }
      .inline-controls .shiny-input-checkbox{
        align-self:flex-end;
        margin:0!important;
        padding-bottom:8px;
      }
      .inline-controls .shiny-input-checkbox .checkbox{
        margin:0!important;
      }
      .inline-controls .shiny-input-checkbox label{
        margin:0!important;
        white-space:nowrap;
      }
      .inline-controls .shiny-input-container input,
      .inline-controls .shiny-input-container select{
        min-height:40px;
      }
      .right-actions{
        gap:10px;
      }
      .primary-button,.success-button,.dark-button,.gradient-button,.add-module-button,.analysis-card,.back-button{
        transition:transform .18s ease, box-shadow .18s ease, background-color .18s ease, color .18s ease, border-color .18s ease;
      }
      .primary-button:hover,.success-button:hover,.dark-button:hover,.gradient-button:hover{
        transform:translateY(-1px);
        box-shadow:0 14px 22px rgba(15,23,42,.22);
        color:#fff!important;
      }
      .primary-button:focus-visible,.success-button:focus-visible,.dark-button:focus-visible,.gradient-button:focus-visible,.back-button:focus-visible,.analysis-card:focus-visible{
        outline:3px solid rgba(37,99,235,.35);
        outline-offset:2px;
      }
      .add-module-button:hover{
        transform:translateY(-1px);
      }
      #download_stats_results,#download_stats_results.btn{
        background:#334155!important;
        color:#fff!important;
        border-color:#334155!important;
      }
      #download_stats_results:hover,#download_stats_results.btn:hover{
        background:#1f2937!important;
        color:#fff!important;
        border-color:#1f2937!important;
      }
      #download_stats_settings,#download_stats_settings.btn{
        background:#334155!important;
        color:#fff!important;
        border-color:#334155!important;
      }
      #download_stats_settings:hover,#download_stats_settings.btn:hover{
        background:#1f2937!important;
        color:#fff!important;
        border-color:#1f2937!important;
      }
      #download_subclass,
      #download_subclass.btn,
      #download_subclass.shiny-download-link,
      a#download_subclass{
        background:#059669!important;
        color:#fff!important;
        border-color:#059669!important;
      }
      #download_subclass:hover,
      #download_subclass.btn:hover,
      #download_subclass.shiny-download-link:hover,
      a#download_subclass:hover{
        background:#047857!important;
        color:#fff!important;
        border-color:#047857!important;
      }
      #download_subclass:focus,
      #download_subclass:focus-visible,
      a#download_subclass:focus,
      a#download_subclass:focus-visible{
        color:#fff!important;
        border-color:#047857!important;
      }
      #download_subclass.disabled,
      #download_subclass[disabled],
      #download_subclass.btn.disabled,
      #download_subclass.btn[disabled],
      #download_subclass.shiny-download-link.disabled,
      #download_subclass.shiny-download-link[disabled]{
        opacity:1!important;
        filter:none!important;
        background:#059669!important;
        border-color:#059669!important;
        color:#fff!important;
      }
      .dark-button.light{
        background:#506078;
      }
      .dark-button.light:hover{
        background:#43526a;
      }
      .back-button{
        border:1px solid transparent;
      }
      .back-button:hover{
        border-color:#d9e2ef;
      }
      body .app-shell .progress-panel{
        top:92px!important;
        right:max(16px,calc((100vw - 1280px)/2 + 16px))!important;
        background:#0f1f35!important;
        border:1px solid rgba(94,234,212,.55)!important;
        box-shadow:0 18px 34px rgba(15,31,53,.28)!important;
        color:#cbd5e1!important;
        width:260px!important;
        min-width:260px!important;
      }
      body .app-shell .progress-panel .progress-panel-title{
        color:#e0f2fe!important;
      }
      body .app-shell .progress-panel .progress-item{
        margin-top:2px;
        color:#cbd5e1!important;
        border:1px solid transparent;
        width:100%;
        display:block;
        text-align:left;
        box-sizing:border-box;
      }
      body .app-shell .progress-panel .progress-item.active{
        background:rgba(94,234,212,.16)!important;
        border:1px solid #5eead4!important;
        color:#fff!important;
      }
      body .app-shell .progress-panel .progress-item:hover{
        background:rgba(103,232,249,.10)!important;
        color:#fff!important;
      }
      body .app-shell .progress-panel button.progress-item{
        width:100%;
        text-align:left;
        background:transparent;
        border:0;
        cursor:pointer;
      }
      body .app-shell .progress-panel .progress-item.disabled{
        opacity:.45;
        cursor:not-allowed;
      }
      body .app-shell .progress-panel .progress-item.disabled:hover{
        background:transparent!important;
        color:#cbd5e1!important;
      }
      .empty-state{
        background:#f8fbff;
        border-color:#d2deee;
      }
      .circle-icon svg{
        width:44px!important;
        height:44px!important;
      }
      .one-col{
        display:grid;
        grid-template-columns:1fr;
        gap:10px;
      }
      .ramp-grid{
        display:grid;
        grid-template-columns:repeat(3,minmax(0,1fr));
        gap:10px;
      }
      .ramp-grid label{
        display:flex;
        flex-direction:column;
        gap:6px;
        font-size:12px;
        color:#374151;
      }
      .ramp-grid input[type='color']{
        width:40px;
        height:34px;
        padding:0;
        border:1px solid #d1d5db;
        border-radius:8px;
        background:#fff;
      }
      .color-pickr-compact{
        border:0;
        border-radius:0;
        padding:0;
        background:transparent;
      }
      .color-pickr-compact .shiny-input-container,
      .color-pickr-compact .form-group{
        margin:0!important;
        width:100%!important;
      }
      .color-pickr-compact .pickr{
        width:100%;
      }
      .color-pickr-compact .pcr-button{
        width:100%!important;
        min-width:40px!important;
        height:34px!important;
        border:2px solid #111827!important;
        border-radius:8px!important;
        box-shadow:0 0 0 1px #fff!important;
        overflow:hidden!important;
      }
      .color-pickr-compact .pcr-button:before,
      .color-pickr-compact .pcr-button:after{
        border-radius:5px!important;
        box-shadow:inset 0 0 0 1px rgba(0,0,0,.35)!important;
      }
      .order-row .color-pickr-compact{
        width:46px;
        flex:0 0 46px;
      }
      .ramp-grid input[type='number']{
        width:100%;
      }
      @media(max-width:1100px){
        .ramp-grid{
          grid-template-columns:1fr;
        }
      }
      .preview-scroll{
        max-height:780px;
        overflow:auto;
        padding-right:8px;
      }
      .heatmap-scroll-wrap{
        overflow:auto;
        border:2px solid #e2e8f0;
        border-radius:16px;
        background:#fff;
        min-height:400px;
        height:760px;
        width:100%;
        max-width:100%;
      }
      .preview-card{min-width:0;width:100%;max-width:100%;}
      .heatmap-scroll-wrap.width-fit{
        overflow-x:hidden;
      }
      .heatmap-scroll-wrap.width-full{
        overflow-x:auto;
      }
      .heatmap-scroll-wrap.height-fit{
        overflow-y:hidden;
      }
      .heatmap-scroll-wrap.height-full{
        overflow-y:auto;
      }
      .heatmap-scroll-wrap.width-fit .shiny-plot-output img{
        max-width:100% !important;
        width:100% !important;
        height:auto !important;
      }
      .heatmap-scroll-wrap.width-fit .shiny-plot-output{
        min-width:0;
        width:100% !important;
      }
      .heatmap-scroll-wrap.width-full .shiny-plot-output img{
        max-width:none !important;
        width:auto !important;
        height:auto !important;
      }
      .heatmap-scroll-wrap.width-full .shiny-plot-output{
        min-width:max-content;
        width:auto !important;
      }
      .config-card,.settings-card,.method-box{
        display:flex;
        flex-direction:column;
        gap:14px;
      }
      .config-card h2,.settings-card h2,
      .config-card h3,.settings-card h3,
      .config-card h4,.settings-card h4,
      .preview-card h2{
        margin:0 0 2px!important;
        font-weight:650!important;
        line-height:1.25;
      }
      .preview-head{
        display:flex;
        align-items:center;
        justify-content:space-between;
        gap:14px;
        flex-wrap:wrap;
        margin-bottom:10px;
      }
      .preview-mode-control{
        flex:0 0 auto;
        margin-left:auto;
      }
      .preview-mode-control .shiny-input-container{
        margin:0!important;
        width:auto!important;
      }
      .preview-mode-control .form-group{
        margin:0!important;
        display:flex!important;
        align-items:center!important;
      }
      .preview-mode-inline{
        display:inline-flex;
        align-items:center;
        gap:10px;
      }
      .preview-mode-label{
        font-weight:700;
        white-space:nowrap;
      }
      .preview-mode-control select{
        min-height:38px;
        width:160px!important;
        max-width:100%!important;
        padding-right:38px!important;
        box-sizing:border-box;
      }
      .preview-mode-control .selectize-control{
        width:160px!important;
        margin:0!important;
      }
      .preview-mode-control .selectize-input{
        min-height:38px!important;
        padding:8px 38px 8px 12px!important;
        white-space:nowrap!important;
        overflow:hidden!important;
      }
      .preview-mode-control .selectize-control.single .selectize-input:after{
        right:14px!important;
      }
      .config-card h3,.settings-card h3,
      .config-card h4,.settings-card h4,
      .preview-card h2{
        font-size:20px;
      }
      .config-card .field-label,
      .settings-card .field-label,
      .method-box .field-label,
      .section-label,
      .config-card > label,
      .settings-card > label,
      .method-box > label,
      .one-col > label,
      .ramp-grid > label,
      .inline-controls > label > span,
      .config-card .shiny-input-checkbox label,
      .settings-card .shiny-input-checkbox label,
      .method-box .shiny-input-checkbox label,
      .inline-controls .pretty .state label{
        font-weight:650!important;
        color:#374151!important;
      }
      .config-card .field-label,
      .settings-card .field-label,
      .method-box .field-label{
        margin:0 0 8px!important;
      }
      .group-section-label{
        font-size:17px!important;
        font-weight:750!important;
        color:#1f2937!important;
        line-height:1.25!important;
        margin:2px 0 10px!important;
      }
      .transcriptomics-gene-grid .col-sm-4,
      .transcriptomics-gene-grid .col-sm-6{
        display:flex;
      }
      .transcriptomics-gene-picker-card{
        width:100%;
        display:flex;
        flex-direction:column;
        gap:4px;
      }
      .transcriptomics-gene-picker-title{
        min-height:60px;
        display:flex;
        align-items:flex-start;
        font-size:13px;
        font-weight:400;
        line-height:1.35;
        color:#1f2937;
      }
      .transcriptomics-gene-picker-card .bootstrap-select,
      .transcriptomics-gene-picker-card .shiny-input-container,
      .transcriptomics-gene-picker-card .form-group{
        width:100%!important;
        margin-bottom:0!important;
      }
      .section-label{
        margin:2px 0 0!important;
      }
      .config-card .shiny-input-container,
      .settings-card .shiny-input-container,
      .method-box .shiny-input-container,
      .one-col .shiny-input-container,
      .ramp-grid .shiny-input-container{
        margin-bottom:0!important;
      }
      .config-card .form-group,
      .settings-card .form-group,
      .method-box .form-group{
        margin-bottom:0!important;
      }
      .one-col label,
      .ramp-grid label,
      .inline-controls label{
        margin-bottom:0!important;
      }
      .help-text{
        margin:0!important;
        line-height:1.45;
      }
      .export-grid .btn,
      .export-grid .download-link,
      .export-grid .download-button-disabled{
        width:100%!important;
        min-height:44px;
        display:inline-flex!important;
        align-items:center;
        justify-content:center;
      }
      .heatmap-export-toolbar{
        display:grid;
        grid-template-columns:40px minmax(140px,1fr);
        align-items:end;
        column-gap:14px;
        margin-bottom:14px;
      }
      .heatmap-export-toolbar .field-label{
        align-self:center;
        margin:0!important;
      }
      .heatmap-export-toolbar .shiny-input-container,
      .heatmap-export-toolbar select{
        width:100%!important;
      }
      .heatmap-scroll-settings{
        flex:1;
        overflow-y:auto;
        display:flex;
        flex-direction:column;
        gap:22px;
        padding-right:2px;
      }
      .left-config{
        height:860px;
        max-height:860px;
        overflow:hidden!important;
        gap:12px!important;
        padding-right:8px;
      }
      .left-config .primary-button.full{
        flex:0 0 auto;
      }
      @media(max-width:800px){
        .left-config{
          height:auto;
          max-height:none;
        }
      }
      .stat-chip-row{
        margin-top:2px;
      }
      .subclass-status-stack{
        display:flex;
        flex-direction:column;
        gap:14px;
      }
      .subclass-status-module{
        border:1px solid #d1d5db;
        border-radius:14px;
        padding:14px 16px;
        background:#fff;
      }
      .subclass-status-title,
      .subclass-table-title{
        font-size:20px;
        font-weight:650;
        margin:0 0 12px;
        color:#0f172a;
        line-height:1.25;
      }
      .subclass-status-title{
        font-size:18px;
        margin-bottom:8px;
      }
      .min-species-controls{
        display:flex;
        align-items:flex-end;
        gap:10px;
        flex-wrap:wrap;
      }
      .min-species-controls .dark-button{
        min-height:40px;
      }
      .subclass-picker-row{
        margin-bottom:10px;
      }
      .subclass-picker-row .field-label{
        margin:0 0 6px!important;
      }
      .group-raw-name{
        font-size:12px;
        color:#64748b;
      }
      .group-display-name{
        min-width:140px;
      }
      .compact-button{
        padding:6px 10px!important;
      }
      .warning-box{
        border-color:#fca5a5!important;
        background:#fff7ed!important;
        color:#9a3412!important;
      }
      .order-index{
        width:24px;
        text-align:center;
        color:#6b7280;
        font-size:13px;
      }
      .pdf-btn,
      .pdf-btn.btn{
        background:#dc2626!important;
        border-color:#dc2626!important;
        color:#fff!important;
      }
      .pdf-btn:hover,
      .pdf-btn.btn:hover{
        background:#b91c1c!important;
        border-color:#b91c1c!important;
        color:#fff!important;
      }
      .comparison-area{
        margin-top:12px;
        padding:14px;
        border:1px solid #dbe5f1;
        border-radius:14px;
        background:#fbfdff;
      }
      .comparison-collapse{
        margin-top:12px;
      }
      .comparison-collapse summary{
        list-style:none;
        cursor:pointer;
        user-select:none;
        padding:10px 12px;
        border:1px solid #dbe5f1;
        border-radius:12px;
        background:#f8fbff;
        font-size:14px;
        font-weight:700;
        color:#1f2937;
      }
      .comparison-collapse summary::-webkit-details-marker{
        display:none;
      }
      .comparison-collapse summary::before{
        content:'▸';
        display:inline-block;
        margin-right:8px;
        color:#475569;
        transition:transform .15s ease;
      }
      .comparison-collapse[open] summary::before{
        transform:rotate(90deg);
      }
      .manual-import-collapse summary{
        font-size:13px;
        padding:8px 10px;
        background:#f8fafc;
      }
      .manual-three-col{
        display:grid;
        grid-template-columns:repeat(3,minmax(0,1fr));
        gap:16px;
        align-items:stretch;
      }
      .pathway-two-col{
        display:grid;
        grid-template-columns:repeat(2,minmax(0,1fr));
        gap:16px;
        align-items:stretch;
      }
      .pathway-two-col .config-card{
        height:100%;
      }
      .pathway-two-col #transcriptomics_pathway1,
      .pathway-two-col #transcriptomics_pathway2,
      .pathway-two-col .selectize-control,
      .pathway-two-col .selectize-control .selectize-input{
        width:100% !important;
      }
      .manual-three-col .config-card{
        height:100%;
      }
      .manual-main-card .comparison-area{
        margin-top:10px;
        padding:12px;
      }
      .manual-add-row{
        display:flex;
        align-items:flex-end;
        gap:10px;
      }
      .manual-add-row .manual-add-input{
        flex:1 1 auto;
      }
      .manual-add-row .manual-add-input .form-group{
        margin-bottom:0!important;
      }
      .manual-add-row .manual-add-btn{
        flex:0 0 auto;
      }
      .manual-main-card .comparison-area .help-text{
        margin-top:8px!important;
      }
      .manual-file-input .form-group,
      .manual-file-input .shiny-input-container{
        margin:0!important;
        width:100%!important;
      }
      .manual-file-input .input-group{
        width:100%!important;
      }
      .manual-file-input .btn{
        background:#eef2ff!important;
        color:#1e3a8a!important;
        border:1px solid #c7d2fe!important;
        font-weight:700!important;
        box-shadow:none!important;
      }
      .manual-file-input .form-control{
        background:#f8fafc!important;
        color:#475569!important;
        border:1px solid #d1d5db!important;
      }
      .manual-file-input .progress,
      .manual-file-input .shiny-file-input-progress{
        display:none!important;
      }
      @media(max-width:1200px){
        .pathway-two-col,
        .manual-three-col{
          grid-template-columns:1fr;
        }
      }
      .comparison-group-pool{
        display:flex;
        flex-wrap:wrap;
        gap:8px;
        margin:8px 0 12px;
        padding:10px;
        border:1px dashed #cbd5e1;
        border-radius:12px;
        background:#f8fafc;
      }
      .comparison-group-chip{
        display:inline-flex;
        align-items:center;
        gap:6px;
        padding:7px 11px;
        border:1px solid #bfdbfe;
        border-radius:999px;
        background:#eff6ff;
        color:#1e40af;
        font-size:13px;
        font-weight:700;
        cursor:grab;
        user-select:none;
      }
      .comparison-group-chip:active,
      .comparison-card:active{
        cursor:grabbing;
      }
      .comparison-drop-list{
        display:flex;
        flex-direction:column;
        gap:10px;
        min-height:54px;
        padding:10px;
        border:1px dashed #cbd5e1;
        border-radius:12px;
        background:#f8fafc;
      }
      .comparison-card{
        display:grid;
        grid-template-columns:22px minmax(0,1fr) 28px minmax(0,1fr) 112px;
        gap:6px;
        align-items:center;
        padding:8px 10px;
        border:1px solid #cbd5e1;
        border-radius:12px;
        background:#fff;
        box-shadow:0 3px 8px rgba(15,23,42,.05);
      }
      .comparison-card:hover{
        border-color:#93c5fd;
        box-shadow:0 6px 14px rgba(15,23,42,.08);
      }
      .comparison-drag-handle{
        color:#94a3b8;
        font-size:16px;
        line-height:1;
        text-align:center;
      }
      .comparison-side{
        min-width:0;
        padding:6px 8px;
        border:1px solid #dbeafe;
        border-radius:10px;
        background:#eff6ff;
        color:#1e3a8a;
        font-size:12px;
        font-weight:700;
        text-align:center;
        overflow:hidden;
        text-overflow:ellipsis;
        white-space:nowrap;
      }
      .comparison-actions{
        display:grid;
        grid-template-columns:56px 24px 24px;
        gap:4px;
        justify-self:end;
        width:112px;
      }
      .comparison-actions .compact-button{
        min-height:28px;
        padding:4px 8px!important;
        width:100%!important;
        margin:0!important;
      }
      .comparison-side:hover{
        border-color:#2563eb;
        background:#dbeafe;
      }
      .comparison-vs{
        color:#64748b;
        font-size:12px;
        font-weight:800;
      }
      .export-disabled-button,
      .export-disabled-button:hover,
      .export-disabled-button:focus{
        opacity:.5!important;
        pointer-events:none!important;
        cursor:not-allowed!important;
        box-shadow:none!important;
      }
    ")),
    tags$script(HTML("
      (function(){
        const cmpState = {};
        function clonePairs(pairs){
          return (pairs || []).map(function(p){ return [String(p[0] || ''), String(p[1] || '')]; });
        }
        function byId(id){ return document.getElementById(id); }
        function renderCmp(moduleId){
          const st = cmpState[moduleId];
          if (!st) return;
          st.draft.forEach(function(pair, idx){
            const l = byId('cmp_left_' + moduleId + '_' + (idx + 1));
            const r = byId('cmp_right_' + moduleId + '_' + (idx + 1));
            const n = byId('cmp_no_' + moduleId + '_' + (idx + 1));
            if (l) l.textContent = st.labels[pair[0]] || pair[0];
            if (r) r.textContent = st.labels[pair[1]] || pair[1];
            if (n) n.textContent = String(idx + 1);
          });
        }
        window.elvCmpInit = function(moduleId, pairs, labels){
          cmpState[moduleId] = {
            labels: labels || {},
            original: clonePairs(pairs),
            draft: clonePairs(pairs)
          };
          renderCmp(moduleId);
        };
        window.elvCmpSwap = function(moduleId, idx){
          const st = cmpState[moduleId]; if (!st) return;
          const i = Number(idx) - 1;
          if (i < 0 || i >= st.draft.length) return;
          const p = st.draft[i];
          st.draft[i] = [p[1], p[0]];
          renderCmp(moduleId);
        };
        window.elvCmpMove = function(moduleId, idx, dir){
          const st = cmpState[moduleId]; if (!st) return;
          const i = Number(idx) - 1;
          if (i < 0 || i >= st.draft.length) return;
          if (dir === 'up' && i > 0){
            const t = st.draft[i - 1]; st.draft[i - 1] = st.draft[i]; st.draft[i] = t;
          } else if (dir === 'down' && i < st.draft.length - 1){
            const t = st.draft[i + 1]; st.draft[i + 1] = st.draft[i]; st.draft[i] = t;
          }
          renderCmp(moduleId);
        };
        window.elvCmpSave = function(moduleId){
          const st = cmpState[moduleId]; if (!st) return;
          Shiny.setInputValue('upload_comparison_save_draft', {
            module: moduleId,
            pairs: st.draft,
            nonce: Math.random()
          }, {priority:'event'});
        };
        window.elvCmpToggle = function(moduleId, open){
          if (!open){
            const st = cmpState[moduleId];
            if (st){
              st.draft = clonePairs(st.original);
              renderCmp(moduleId);
            }
          }
        };

        function setDragData(ev, payload){
          if (!ev || !ev.dataTransfer) return;
          ev.dataTransfer.effectAllowed = 'move';
          ev.dataTransfer.setData('text/plain', JSON.stringify(payload));
        }
        function getDragData(ev){
          if (!ev || !ev.dataTransfer) return null;
          try {
            const raw = ev.dataTransfer.getData('text/plain');
            return raw ? JSON.parse(raw) : null;
          } catch(e) {
            return null;
          }
        }
        window.elvAllowDrop = function(ev){
          if (ev) ev.preventDefault();
        };
        window.elvDragGroup = function(ev, moduleId, groupName){
          setDragData(ev, {kind:'group', module:moduleId, group:groupName});
        };
        window.elvDragComparison = function(ev, moduleId, index){
          setDragData(ev, {kind:'comparison', module:moduleId, index:index});
        };
        window.elvDropGroupOnComparison = function(ev, moduleId, index, side){
          if (ev) ev.preventDefault();
          const data = getDragData(ev);
          if (!data || data.kind !== 'group' || data.module !== moduleId) return;
          Shiny.setInputValue('upload_comparison_action', {
            module: moduleId,
            index: index,
            action: side === 'left' ? 'set_left' : 'set_right',
            group: data.group,
            nonce: Math.random()
          }, {priority:'event'});
        };
        window.elvDropComparisonCard = function(ev, moduleId, toIndex){
          if (ev) ev.preventDefault();
          const data = getDragData(ev);
          if (!data || data.kind !== 'comparison' || data.module !== moduleId) return;
          Shiny.setInputValue('upload_comparison_reorder', {
            module: moduleId,
            from: data.index,
            to: toIndex,
            nonce: Math.random()
          }, {priority:'event'});
        };
      })();
    "))
  ),
  tags$div(class = "app-shell",
    tags$header(class = "app-header",
      tags$div(class = "app-header-inner",
        tags$button(id = "home_btn", class = "brand-button action-button", type = "button",
          tags$img(src = app_logo_data, alt = "App logo", class = "brand-logo"),
          tags$span(class = "brand-name", "EasyLipidVis")
        ),
        tags$div(class = "app-header-actions",
          uiOutput("format_button_ui"),
          actionButton("toggle_progress", label = HTML('<span class="icon"><svg viewBox="0 0 24 24"><path d="M4 12h16"/><path d="M4 6h16"/><path d="M4 18h16"/></svg></span>'), class = "menu-button")
        )
      )
    ),
    uiOutput("progress_panel"),
    tags$main(class = "app-main", uiOutput("page_ui")),
    tags$footer(class = "app-footer",
      tags$img(src = app_logo_data, alt = "Pharmaco-Omics Lab"),
      tags$div(
        tags$h4("CGU - The Pharmaco-Omics Lab"),
        tags$p("Graduate Institute of Biomedical Sciences, College of Medicine, Chang Gung University, Taoyuan 333, Taiwan"),
        tags$p("Molecular Medicine Research Center, Chang Gung University, Taoyuan 333, Taiwan"),
        tags$p("Contact: ", tags$span("Dat Le"), " (Main developer) or ", tags$span("Nguyen Phuoc Long"), " (PI)")
      )
    )
  )
)

server <- function(input, output, session) {
  current_view <- reactiveVal("analysis-mode")
  analysis_module <- reactiveVal(NULL)
  analysis_type <- reactiveVal(NULL)
  analysis_level <- reactiveVal(NULL)
  show_progress <- reactiveVal(FALSE)
  module_counter <- reactiveVal(0L)
  modules <- reactiveVal(list())
  upload_modules_snapshot <- reactiveVal(list())
  species_modules_backup <- reactiveVal(list())
  mode_snapshots <- reactiveVal(list())
  group_name_editing <- reactiveVal(character(0))
  registered_inputs <- reactiveVal(character(0))
  registered_group_inputs <- reactiveVal(character(0))
  min_species_applied <- reactiveVal(3L)
  statistical_settings_snapshot <- reactiveVal(NULL)
  stat_results <- reactiveVal(list())
  stat_settings <- reactiveVal(NULL)
  heatmap_result <- reactiveVal(NULL)
  heatmap_autogen_pending <- reactiveVal(FALSE)
  heatmap_init_module <- reactiveVal(character(0))
  hm_group_order <- reactiveVal(character(0))
  hm_group_colors <- reactiveVal(list())
  hm_stack_order <- reactiveVal(character(0))
  hm_group_controls_registered <- reactiveVal(character(0))
  hm_group_color_token <- reactiveVal(0L)
  hm_sigmark_token <- reactiveVal(0L)
  hm_title_token <- reactiveVal(0L)
  transcriptomics_data_source <- reactiveVal(NULL)
  transcriptomics_mode <- reactiveVal(NULL)
  transcriptomics_heatmap_result <- reactiveVal(NULL)
  transcriptomics_heatmap_autogen_pending <- reactiveVal(FALSE)
  transcriptomics_heatmap_use_default_settings_once <- reactiveVal(FALSE)
  transcriptomics_warning_state <- reactiveVal(NULL)
  transcriptomics_group_display_names <- reactiveVal(setNames(character(0), character(0)))
  transcriptomics_group_order <- reactiveVal(character(0))
  transcriptomics_comparison_pairs <- reactiveVal(list())
  transcriptomics_comparisons_selected <- reactiveVal(NULL)
  transcriptomics_comparisons_touched <- reactiveVal(FALSE)
  transcriptomics_group_name_editing <- reactiveVal(character(0))
  transcriptomics_registered_controls <- reactiveVal(character(0))
  transcriptomics_form_snapshot <- reactiveVal(list())
  transcriptomics_pathway_force_all <- reactiveVal(TRUE)
  transcriptomics_user_module_counter <- reactiveVal(0L)
  transcriptomics_user_modules <- reactiveVal(list())
  transcriptomics_user_group_editing <- reactiveVal(character(0))
  transcriptomics_pathway_last_key <- reactiveVal("")
  transcriptomics_pathway_gene_touched <- reactiveVal(list(unified = FALSE, p1 = FALSE, p2 = FALSE, mutual = FALSE))
  transcriptomics_pathway_selected_unified <- reactiveVal(NULL)
  transcriptomics_pathway_selected_p1 <- reactiveVal(NULL)
  transcriptomics_pathway_selected_p2 <- reactiveVal(NULL)
  transcriptomics_pathway_selected_mutual <- reactiveVal(NULL)

  transcriptomics_views <- c("transcriptomics-source", "transcriptomics-upload", "transcriptomics-config", "transcriptomics-pathway", "transcriptomics-manual", "transcriptomics-heatmap")
  transcriptomics_drug_order <- c("PU", "CO", "IF", "IN")
  transcriptomics_drug_names <- c(
    PU = "Puromycin",
    CO = "Colistin",
    IF = "Ifosfamide",
    IN = "Indomethacin"
  )
  transcriptomics_treated_dose <- c(PU = "50", CO = "50", IF = "100", IN = "10")
  transcriptomics_comparison_labels <- c(
    PU = "PU_50 vs PU_0",
    CO = "CO_50 vs CO_0",
    IF = "IF_100 vs IF_0",
    IN = "IN_10 vs IN_0"
  )
  transcriptomics_group_colors <- c(
    "CO_0" = "#9CB5D0",
    "CO_50" = "#203864",
    "IN_0" = "#FFD365",
    "IN_10" = "#FB8500",
    "IF_0" = "#F1DFFF",
    "IF_100" = "#4F0099",
    "PU_0" = "#FFE0E0",
    "PU_50" = "#DE2C2C"
  )
  transcriptomics_input_dir <- file.path(APP_ROOT, "data", "lipid_related_pathway")

  normalize_entrez_id <- function(x) {
    x <- trimws(as.character(x %||% character(0)))
    x <- sub("\\.0$", "", x)
    x[is.na(x)] <- ""
    x
  }

  is_transcriptomics_view <- function(view = current_view()) {
    as.character(view %||% "") %in% transcriptomics_views
  }

  transcriptomics_restore_on_back <- reactiveVal(FALSE)

  transcriptomics_reset_state <- function() {
    transcriptomics_data_source(NULL)
    transcriptomics_mode(NULL)
    transcriptomics_heatmap_result(NULL)
    transcriptomics_warning_state(NULL)
    transcriptomics_group_display_names(setNames(character(0), character(0)))
    transcriptomics_group_order(character(0))
    transcriptomics_comparison_pairs(list())
    transcriptomics_comparisons_selected(NULL)
    transcriptomics_comparisons_touched(FALSE)
    transcriptomics_group_name_editing(character(0))
    transcriptomics_registered_controls(character(0))
    transcriptomics_form_snapshot(list())
    transcriptomics_pathway_last_key("")
    transcriptomics_pathway_gene_touched(list(unified = FALSE, p1 = FALSE, p2 = FALSE, mutual = FALSE))
    transcriptomics_pathway_selected_unified(NULL)
    transcriptomics_pathway_selected_p1(NULL)
    transcriptomics_pathway_selected_p2(NULL)
    transcriptomics_pathway_selected_mutual(NULL)
  }

  save_transcriptomics_form_snapshot <- function() {
    transcriptomics_form_snapshot(list(
      pathway_tissue = input$transcriptomics_tissue %||% "Kidney",
      pathway1 = input$transcriptomics_pathway1 %||% "",
      pathway2 = input$transcriptomics_pathway2 %||% "",
      pathway_sig_only = isTRUE(input$transcriptomics_sig_only %||% FALSE),
      pathway_fdr = input$transcriptomics_fdr_threshold %||% 0.05,
      manual_tissue = input$transcriptomics_heatmap_tissue %||% "Kidney",
      manual_pathway = input$transcriptomics_manual_pathway %||% NULL,
      manual_list = input$transcriptomics_manual_list %||% "",
      manual_fdr = input$transcriptomics_fdr_threshold %||% 0.05,
      heatmap_sig_only = isTRUE(input$transcriptomics_sig_only %||% FALSE),
      heatmap_fdr = input$transcriptomics_fdr_threshold %||% 0.05
    ))
    invisible(NULL)
  }

  restore_transcriptomics_form_snapshot <- function(view_name, snap) {
    if (length(snap) == 0) return(invisible(NULL))
    if (identical(view_name, "transcriptomics-pathway")) {
      updateSelectInput(session, "transcriptomics_tissue", selected = snap$pathway_tissue %||% "Kidney")
      updateSelectizeInput(session, "transcriptomics_pathway1", selected = snap$pathway1 %||% "")
      updateSelectizeInput(session, "transcriptomics_pathway2", selected = snap$pathway2 %||% "")
      return(invisible(NULL))
    }
    if (identical(view_name, "transcriptomics-manual")) {
      refresh_transcriptomics_manual_search(tissue_key = snap$manual_tissue %||% "Kidney")
      updateSelectizeInput(session, "transcriptomics_manual_pathway", selected = snap$manual_pathway %||% NULL)
      updateTextAreaInput(session, "transcriptomics_manual_list", value = snap$manual_list %||% "")
      return(invisible(NULL))
    }
    if (identical(view_name, "transcriptomics-heatmap")) {
      updateCheckboxInput(session, "transcriptomics_sig_only", value = isTRUE((snap$heatmap_sig_only %||% snap$pathway_sig_only %||% FALSE)))
      updateNumericInput(session, "transcriptomics_fdr_threshold", value = suppressWarnings(as.numeric(snap$heatmap_fdr %||% snap$pathway_fdr %||% 0.05)))
      return(invisible(NULL))
    }
    invisible(NULL)
  }

  transcriptomics_label_for_drug_group <- function(drug_code, is_control = TRUE) {
    dose <- if (isTRUE(is_control)) "0" else (transcriptomics_treated_dose[[drug_code]] %||% "High Dose")
    paste0(drug_code, "_", dose)
  }

  transcriptomics_default_group_order <- function() {
    unlist(lapply(transcriptomics_drug_order, function(drug_code) {
      c(
        paste0(drug_code, "_", transcriptomics_treated_dose[[drug_code]] %||% "1"),
        paste0(drug_code, "_0")
      )
    }), use.names = FALSE)
  }

  transcriptomics_default_comparison_pairs <- function() {
    lapply(transcriptomics_drug_order, function(drug_code) {
      c(
        paste0(drug_code, "_", transcriptomics_treated_dose[[drug_code]] %||% "1"),
        paste0(drug_code, "_0")
      )
    })
  }

  transcriptomics_initialize_manage_state <- function(force = FALSE) {
    raw_groups <- transcriptomics_default_group_order()
    display_names <- transcriptomics_group_display_names()
    if (isTRUE(force) || length(display_names) == 0) {
      transcriptomics_group_display_names(stats::setNames(raw_groups, raw_groups))
    } else {
      for (g in raw_groups) {
        if (is.null(display_names[[g]]) || !nzchar(display_names[[g]])) display_names[[g]] <- g
      }
      transcriptomics_group_display_names(display_names[raw_groups])
    }
    ord <- transcriptomics_group_order()
    if (isTRUE(force) || length(ord) == 0) {
      transcriptomics_group_order(raw_groups)
    } else {
      transcriptomics_group_order(c(ord[ord %in% raw_groups], setdiff(raw_groups, ord)))
    }
    cmp <- transcriptomics_comparison_pairs()
    if (isTRUE(force) || length(cmp) == 0) {
      transcriptomics_comparison_pairs(transcriptomics_default_comparison_pairs())
    }
  }

  transcriptomics_display_group <- function(raw_group) {
    transcriptomics_group_display_names()[[raw_group]] %||% raw_group
  }

  transcriptomics_comparison_label <- function(pair) {
    pair <- as.character(pair %||% character(0))
    if (length(pair) != 2) return("")
    paste0(transcriptomics_display_group(pair[[1]]), " vs ", transcriptomics_display_group(pair[[2]]))
  }

  transcriptomics_default_group_order <- function() {
    unlist(lapply(transcriptomics_drug_order, function(drug_code) {
      c(
        paste0(drug_code, "_", transcriptomics_treated_dose[[drug_code]] %||% "1"),
        paste0(drug_code, "_0")
      )
    }), use.names = FALSE)
  }

  transcriptomics_default_comparison_pairs <- function() {
    lapply(transcriptomics_drug_order, function(drug_code) {
      c(
        paste0(drug_code, "_", transcriptomics_treated_dose[[drug_code]] %||% "1"),
        paste0(drug_code, "_0")
      )
    })
  }

  transcriptomics_display_group <- function(raw_group) {
    transcriptomics_group_display_names()[[raw_group]] %||% raw_group
  }

  transcriptomics_comparison_label <- function(pair) {
    pair <- as.character(pair %||% character(0))
    if (length(pair) != 2) return("")
    paste0(transcriptomics_display_group(pair[[1]]), " vs ", transcriptomics_display_group(pair[[2]]))
  }

  transcriptomics_storage_tissue <- function(tissue, drug_code) {
    tissue <- tolower(trimws(as.character(tissue %||% "")))
    tissue
  }

  transcriptomics_pretty_sample_name <- function(x) {
    s <- trimws(as.character(x %||% ""))


    drug_map <- c(
      "CLT" = "CO",
      "IFO" = "IF",
      "IM" = "IN",
      "Puro-D" = "PU"
    )
    drug_raw <- sub("^([^-_]+(?:-[^-_]+)?).*", "\\1", s, perl = TRUE)
    drug_code <- drug_map[[drug_raw]] %||% drug_raw

    tissue <- sub("^.*_(Kidney|Liver)_.*$", "\\1", s, perl = TRUE)
    if (!tissue %in% c("Kidney", "Liver")) tissue <- "Unknown"

    sample_tag <- sub("^.*_(Con-[0-9]+|T[0-9]+-[0-9]+).*$", "\\1", s, perl = TRUE)
    if (!grepl("^(Con-[0-9]+|T[0-9]+-[0-9]+)$", sample_tag)) sample_tag <- "Sample"

    paste0(drug_code, "_", tissue, "_", sample_tag)
  }

  transcriptomics_static_data <- local({
    cache <- NULL
    function() {
      if (!is.null(cache)) return(cache)
      if (!requireNamespace("readxl", quietly = TRUE)) {
        stop("Package 'readxl' is required for transcriptomics pathway input.", call. = FALSE)
      }
      pathway_path <- file.path(transcriptomics_input_dir, "1_gene_ID", "260620_Lipid_pathway_gene_master_v5_2.xlsx")
      if (!file.exists(pathway_path)) {
        stop("Transcriptomics pathway master file was not found.", call. = FALSE)
      }
      pathway_df <- as.data.frame(readxl::read_excel(pathway_path), stringsAsFactors = FALSE)
      need_cols <- c("Lipid_pathway", "Rat_Entrez_ID", "Rat_symbol", "Rat_description")
      missing_cols <- setdiff(need_cols, names(pathway_df))
      if (length(missing_cols) > 0) {
        stop(
          sprintf("Transcriptomics pathway master is missing required columns: %s", paste(missing_cols, collapse = ", ")),
          call. = FALSE
        )
      }
      pathway_df$Lipid_pathway <- trimws(as.character(pathway_df$Lipid_pathway))
      pathway_df$Rat_Entrez_ID <- normalize_entrez_id(pathway_df$Rat_Entrez_ID)
      pathway_df$Rat_symbol <- trimws(as.character(pathway_df$Rat_symbol %||% ""))
      pathway_df$Rat_description <- trimws(as.character(pathway_df$Rat_description %||% ""))
      if ("Human_Entrez_ID" %in% names(pathway_df)) {
        pathway_df$Human_Entrez_ID <- normalize_entrez_id(pathway_df$Human_Entrez_ID)
      } else {
        pathway_df$Human_Entrez_ID <- ""
      }
      if ("Human_symbol" %in% names(pathway_df)) {
        pathway_df$Human_symbol <- trimws(as.character(pathway_df$Human_symbol %||% ""))
      } else {
        pathway_df$Human_symbol <- ""
      }
      keep <- nzchar(pathway_df$Lipid_pathway) & (nzchar(pathway_df$Rat_Entrez_ID) | nzchar(pathway_df$Human_Entrez_ID))
      pathway_df <- pathway_df[keep, c("Lipid_pathway", "Rat_Entrez_ID", "Rat_symbol", "Rat_description", "Human_Entrez_ID", "Human_symbol"), drop = FALSE]
      pathway_df <- unique(pathway_df)

      gene_rows <- split(pathway_df, pathway_df$Rat_Entrez_ID)
      gene_labels <- vapply(gene_rows, function(df) {
        symbol <- df$Rat_symbol[[which.max(nzchar(df$Rat_symbol))]]
        symbol <- trimws(as.character(symbol %||% ""))
        if (nzchar(symbol)) paste0(symbol, " (", df$Rat_Entrez_ID[[1]], ")") else df$Rat_Entrez_ID[[1]]
      }, character(1))
      gene_symbols <- vapply(gene_rows, function(df) {
        symbol <- df$Rat_symbol[[which.max(nzchar(df$Rat_symbol))]]
        symbol <- trimws(as.character(symbol %||% ""))
        if (nzchar(symbol)) symbol else df$Rat_Entrez_ID[[1]]
      }, character(1))

      read_limma_file <- function(tissue, drug_code) {
        fp <- file.path(transcriptomics_input_dir, "2_limma_result", sprintf("limma_%s_%s.csv", tissue, drug_code))
        if (!file.exists(fp)) return(NULL)
        df <- read.csv(fp, stringsAsFactors = FALSE, check.names = FALSE)
        if (!"EntrezID" %in% names(df)) return(NULL)
        if (!"adj.P.Val" %in% names(df)) return(NULL)
        data.frame(
          feature_id = normalize_entrez_id(df$EntrezID),
          fdr = suppressWarnings(as.numeric(df$adj.P.Val)),
          stringsAsFactors = FALSE
        )
      }

      read_norm_file <- function(tissue, drug_code) {
        fp <- file.path(transcriptomics_input_dir, "3_normalized_data", sprintf("data_normalized_%s_%s.csv", tissue, drug_code))
        if (!file.exists(fp)) return(NULL)
        raw <- read.csv(fp, stringsAsFactors = FALSE, check.names = FALSE, header = TRUE)
        if (nrow(raw) < 2 || ncol(raw) < 2) return(NULL)
        sample_ids <- trimws(colnames(raw)[-1])
        sample_labels <- trimws(as.character(unlist(raw[1, -1, drop = TRUE], use.names = FALSE)))
        feature_ids <- normalize_entrez_id(raw[-1, 1, drop = TRUE])
        mat <- as.matrix(raw[-1, -1, drop = FALSE])
        suppressWarnings(mode(mat) <- "numeric")
        rownames(mat) <- feature_ids
        colnames(mat) <- sample_ids
        list(
          mat = mat,
          labels = sample_labels
        )
      }

      fdr_map <- list()
      norm_map <- list()
      for (tissue in c("kidney", "liver")) {
        for (drug_code in transcriptomics_drug_order) {
          key <- paste(tissue, drug_code, sep = "__")
          fdr_map[[key]] <- read_limma_file(tissue, drug_code)
          norm_map[[key]] <- read_norm_file(tissue, drug_code)
        }
      }

      cache <<- list(
        pathway_df = pathway_df,
        pathway_names = sort(unique(pathway_df$Lipid_pathway)),
        gene_labels = gene_labels,
        gene_symbols = gene_symbols,
        fdr_map = fdr_map,
        norm_map = norm_map
      )
      cache
    }
  })

  transcriptomics_selected_drug_codes <- reactive({
    if (identical(transcriptomics_data_source() %||% "our", "your")) return(character(0))
    pairs <- transcriptomics_comparison_pairs()
    if (length(pairs) == 0) pairs <- transcriptomics_default_comparison_pairs()
    pair_keys <- vapply(pairs, function(pair) paste0(pair[[1]], "||", pair[[2]]), character(1))
    selected_raw <- input$transcriptomics_comparisons
    if (is.null(selected_raw)) {
      return(transcriptomics_drug_order)
    }
    selected <- as.character(selected_raw %||% character(0))

    old_codes <- names(transcriptomics_comparison_labels)[match(selected, unname(transcriptomics_comparison_labels))]
    if (all(is.na(old_codes)) && length(selected) > 0) {
      old_codes <- names(transcriptomics_drug_names)[match(selected, unname(transcriptomics_drug_names))]
    }
    old_codes <- old_codes[!is.na(old_codes)]

    key_codes <- character(0)
    if (length(selected) > 0) {
      matched_keys <- intersect(selected, pair_keys)
      if (length(matched_keys) > 0) {
        left_groups <- sub("\\|\\|.*$", "", matched_keys)
        key_codes <- sub("_.*$", "", left_groups)
      }
    }
    codes <- unique(c(key_codes, old_codes))
    transcriptomics_drug_order[transcriptomics_drug_order %in% codes]
  })

  transcriptomics_user_comparison_choices <- reactive({
    mods <- transcriptomics_user_modules()
    if (identical(transcriptomics_data_source() %||% "our", "your")) {
      selected_module_id <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
      if (nzchar(selected_module_id)) {
        mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
      }
    }
    out_keys <- character(0)
    out_labels <- character(0)
    label_seen <- list()
    for (m in mods) {
      if (!isTRUE(m$valid)) next
      groups <- as.character(m$groups %||% character(0))
      pairs <- normalize_comparison_pairs(m$comparisons, groups)
      if (length(pairs) == 0) next
      for (i in seq_along(pairs)) {
        pair <- pairs[[i]]
        left <- as.character(m$group_display[[pair[[1]]]] %||% pair[[1]])
        right <- as.character(m$group_display[[pair[[2]]]] %||% pair[[2]])
        key <- paste0("m", m$id, "::", i)
        base_label <- paste0(left, " vs ", right)
        seen_n <- as.integer(label_seen[[base_label]] %||% 0L)
        seen_n <- seen_n + 1L
        label_seen[[base_label]] <- seen_n
        lbl <- if (seen_n > 1L) paste0(base_label, " #", seen_n) else base_label
        out_keys <- c(out_keys, key)
        out_labels <- c(out_labels, lbl)
      }
    }
    stats::setNames(out_keys, out_labels)
  })

  transcriptomics_selected_heatmap_module_id <- reactive({
    mods <- transcriptomics_user_modules()
    mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$norm_path), mods)
    if (length(mods) == 0) return("")
    choices <- vapply(mods, function(m) as.character(m$id), character(1))
    selected <- as.character(input$transcriptomics_heatmap_module %||% "")
    if (nzchar(selected) && selected %in% choices) return(selected)
    choices[[1]]
  })

  transcriptomics_comparison_choices <- reactive({
    if (identical(transcriptomics_data_source() %||% "our", "your")) {
      return(transcriptomics_user_comparison_choices())
    }
    transcriptomics_initialize_manage_state()
    pairs <- transcriptomics_comparison_pairs()
    if (length(pairs) == 0) pairs <- transcriptomics_default_comparison_pairs()
    keys <- vapply(pairs, function(pair) paste0(pair[[1]], "||", pair[[2]]), character(1))
    labels <- vapply(pairs, transcriptomics_comparison_label, character(1))
    stats::setNames(keys, labels)
  })

  transcriptomics_significant_gene_ids_for_tissue <- function(tissue_key, threshold = 0.05, drug_codes = transcriptomics_drug_order) {
    static <- transcriptomics_static_data()
    sig_ids <- character(0)
    for (drug_code in drug_codes) {
      key <- paste(tissue_key, drug_code, sep = "__")
      fdr_df <- static$fdr_map[[key]]
      if (is.null(fdr_df)) next
      keep <- !is.na(fdr_df$fdr) & (fdr_df$fdr <= threshold)
      sig_ids <- c(sig_ids, fdr_df$feature_id[keep])
    }
    unique(sig_ids[nzchar(sig_ids)])
  }

  transcriptomics_pathway_cols <- function(species = "Rat") {
    sp <- as.character(species %||% "Rat")
    if (identical(sp, "Human")) {
      list(id = c("Human_Entrez_ID"), symbol = c("Human_symbol"))
    } else if (identical(sp, "Others")) {
      list(id = c("Rat_Entrez_ID", "Human_Entrez_ID"), symbol = c("Rat_symbol", "Human_symbol"))
    } else {
      list(id = c("Rat_Entrez_ID"), symbol = c("Rat_symbol"))
    }
  }

  transcriptomics_active_pathway_species <- function() {
    if (!identical(transcriptomics_data_source() %||% "our", "your")) return("Rat")
    module_id <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
    mods <- transcriptomics_user_modules()
    mods <- Filter(function(m) identical(as.character(m$id), module_id), mods)
    if (length(mods) == 0) return("Rat")
    as.character(mods[[1]]$species %||% "Rat")
  }

  transcriptomics_pathway_gene_ids <- function(pathway_name, tissue_key = NULL, apply_sig = FALSE, threshold = 0.05, drug_codes = transcriptomics_drug_order, species = "Rat") {
    static <- transcriptomics_static_data()
    df <- static$pathway_df
    cols <- transcriptomics_pathway_cols(species)
    ids <- character(0)
    for (id_col in cols$id) {
      if (!id_col %in% names(df)) next
      ids <- c(ids, normalize_entrez_id(df[[id_col]][df$Lipid_pathway %in% pathway_name]))
    }
    ids <- unique(ids)
    ids <- ids[nzchar(ids)]
    if (!isTRUE(apply_sig)) return(ids)
    source_kind <- isolate(transcriptomics_data_source() %||% "our")
    if (identical(source_kind, "your")) {
      sig_ids <- transcriptomics_user_selected_sig_ids(threshold = threshold)
      return(intersect(ids, sig_ids))
    }
    sig_ids <- character(0)
    for (nm in names(static$fdr_map)) {
      parts <- strsplit(nm, "__", fixed = TRUE)[[1]]
      data_tissue <- parts[[1]]
      drug_code <- parts[[2]]
      if (!is.null(tissue_key) && nzchar(tissue_key) && !identical(data_tissue, tissue_key)) next
      if (!drug_code %in% drug_codes) next
      fdr_df <- static$fdr_map[[nm]]
      if (is.null(fdr_df)) next
      keep <- !is.na(fdr_df$fdr) & (fdr_df$fdr <= threshold)
      sig_ids <- c(sig_ids, fdr_df$feature_id[keep])
    }
    sig_ids <- unique(sig_ids[nzchar(sig_ids)])
    intersect(ids, sig_ids)
  }

  transcriptomics_pathway_subset_info <- function(path1, path2, tissue_key = NULL, apply_sig = FALSE, threshold = 0.05, drug_codes = transcriptomics_drug_order, species = "Rat") {
    p1 <- trimws(as.character(path1 %||% ""))
    p2 <- trimws(as.character(path2 %||% ""))
    if (!nzchar(p1) || !nzchar(p2) || identical(tolower(p1), tolower(p2))) {
      return(list(is_subset = FALSE, superset = "", subset = ""))
    }
    genes1 <- unique(normalize_entrez_id(transcriptomics_pathway_gene_ids(
      p1,
      tissue_key = tissue_key,
      apply_sig = apply_sig,
      threshold = threshold,
      drug_codes = drug_codes,
      species = species
    )))
    genes2 <- unique(normalize_entrez_id(transcriptomics_pathway_gene_ids(
      p2,
      tissue_key = tissue_key,
      apply_sig = apply_sig,
      threshold = threshold,
      drug_codes = drug_codes,
      species = species
    )))
    genes1 <- genes1[nzchar(genes1)]
    genes2 <- genes2[nzchar(genes2)]
    if (length(genes1) == 0 || length(genes2) == 0) {
      return(list(is_subset = FALSE, superset = "", subset = ""))
    }
    p1_in_p2 <- all(genes1 %in% genes2)
    p2_in_p1 <- all(genes2 %in% genes1)
    if (p1_in_p2 && !p2_in_p1) {
      return(list(is_subset = TRUE, superset = p2, subset = p1))
    }
    if (p2_in_p1 && !p1_in_p2) {
      return(list(is_subset = TRUE, superset = p1, subset = p2))
    }
    list(is_subset = FALSE, superset = "", subset = "")
  }

  transcriptomics_gene_choices <- function(entrez_ids, species = "Rat") {
    static <- transcriptomics_static_data()
    entrez_ids <- unique(normalize_entrez_id(entrez_ids))
    cols <- transcriptomics_pathway_cols(species)
    path_df <- static$pathway_df
    ids <- character(0)
    syms <- character(0)
    for (i in seq_along(cols$id)) {
      id_col <- cols$id[[i]]
      sym_col <- cols$symbol[[min(i, length(cols$symbol))]]
      if (!id_col %in% names(path_df)) next
      ids_i <- normalize_entrez_id(path_df[[id_col]])
      syms_i <- if (sym_col %in% names(path_df)) trimws(as.character(path_df[[sym_col]] %||% "")) else rep("", length(ids_i))
      ids <- c(ids, ids_i)
      syms <- c(syms, syms_i)
    }
    keep <- nzchar(ids)
    ids <- ids[keep]
    syms <- syms[keep]
    lab_map <- tapply(seq_along(ids), ids, function(idx) {
      s <- syms[idx]
      s <- s[nzchar(s)]
      if (length(s) > 0) {
        unique(s)[1]
      } else {
        ids[idx[1]]
      }
    })
    entrez_ids <- entrez_ids[entrez_ids %in% names(lab_map)]
    stats::setNames(entrez_ids, as.character(lab_map[entrez_ids]))
  }

  transcriptomics_normalized_gene_ids_for_tissue <- function(tissue_key, drug_codes = transcriptomics_drug_order, require_all_drugs = FALSE) {
    static <- transcriptomics_static_data()
    tissue_key <- tolower(trimws(as.character(tissue_key %||% "")))
    ids_list <- list()
    for (drug_code in as.character(drug_codes %||% transcriptomics_drug_order)) {
      key <- paste(tissue_key, drug_code, sep = "__")
      norm_entry <- static$norm_map[[key]]
      if (is.null(norm_entry) || is.null(norm_entry$mat)) next
      ids_list[[length(ids_list) + 1L]] <- normalize_entrez_id(rownames(norm_entry$mat))
    }
    if (length(ids_list) == 0) return(character(0))
    if (isTRUE(require_all_drugs)) {
      return(unique(normalize_entrez_id(Reduce(intersect, ids_list))))
    }
    unique(normalize_entrez_id(unlist(ids_list, use.names = FALSE)))
  }

  transcriptomics_manual_token_resolution <- function(tokens, tissue_key = NULL, norm_ids_override = NULL) {
    static <- transcriptomics_static_data()
    pathway_df <- static$pathway_df
    species <- isolate(transcriptomics_active_pathway_species())
    cols <- transcriptomics_pathway_cols(species)
    ids_all <- character(0)
    for (id_col in cols$id) {
      if (!id_col %in% names(pathway_df)) next
      ids_all <- c(ids_all, normalize_entrez_id(pathway_df[[id_col]]))
    }
    ids_all <- unique(ids_all[nzchar(ids_all)])
    pathway_df <- pathway_df[Reduce(`|`, lapply(cols$id, function(id_col) {
      if (!id_col %in% names(pathway_df)) return(rep(FALSE, nrow(pathway_df)))
      nzchar(normalize_entrez_id(pathway_df[[id_col]]))
    })), , drop = FALSE]
    tissue_key <- tolower(trimws(as.character(tissue_key %||% "Kidney")))
    norm_ids <- if (!is.null(norm_ids_override)) {
      unique(normalize_entrez_id(norm_ids_override))
    } else {
      transcriptomics_normalized_gene_ids_for_tissue(
        tissue_key,
        drug_codes = transcriptomics_drug_order,
        require_all_drugs = FALSE
      )
    }
    all_ids <- ids_all
    symbol_records <- lapply(seq_along(cols$id), function(i) {
      id_col <- cols$id[[i]]
      sym_col <- cols$symbol[[i]]
      if (!id_col %in% names(pathway_df) || !sym_col %in% names(pathway_df)) return(NULL)
      ids <- normalize_entrez_id(pathway_df[[id_col]])
      syms <- trimws(as.character(pathway_df[[sym_col]] %||% ""))
      keep <- nzchar(ids) & nzchar(syms)
      if (!any(keep)) return(NULL)
      data.frame(
        ENTREZ_ID = ids[keep],
        SYMBOL = syms[keep],
        stringsAsFactors = FALSE
      )
    })
    symbol_df <- do.call(rbind, Filter(Negate(is.null), symbol_records))
    if (is.null(symbol_df)) {
      symbol_df <- data.frame(ENTREZ_ID = character(0), SYMBOL = character(0), stringsAsFactors = FALSE)
    }
    symbol_df$SYMBOL_KEY <- toupper(trimws(as.character(symbol_df$SYMBOL)))
    symbol_to_entrez_list <- split(symbol_df$ENTREZ_ID, symbol_df$SYMBOL_KEY)
    symbol_to_entrez_list <- lapply(symbol_to_entrez_list, function(x) unique(as.character(x[nzchar(x)])))
    entrez_to_symbol <- tapply(
      trimws(as.character(symbol_df$SYMBOL)),
      symbol_df$ENTREZ_ID,
      function(x) {
        y <- unique(x[nzchar(x)])
        if (length(y) == 0) "" else y[[1]]
      }
    )
    tokens <- trimws(as.character(tokens %||% character(0)))
    tokens <- tokens[nzchar(tokens)]
    accepted_tokens <- character(0)
    accepted_symbols <- character(0)
    mapped_entrez <- character(0)
    missing_tokens <- character(0)
    resolved_rows <- list()
    for (tok in tokens) {
      cand <- symbol_to_entrez_list[[toupper(tok)]]
      if (!is.null(cand) && length(cand) > 0) {
        cand <- unique(cand[nzchar(cand)])
        in_norm <- cand[cand %in% norm_ids]
        mapped <- if (length(in_norm) > 0) in_norm[[1]] else cand[[1]]
        sym <- entrez_to_symbol[[mapped]] %||% tok
        accepted_tokens <- c(accepted_tokens, tok)
        mapped_entrez <- c(mapped_entrez, mapped)
        accepted_symbols <- c(accepted_symbols, sym)
        resolved_rows[[length(resolved_rows) + 1L]] <- list(token = tok, symbol = sym, entrez = mapped, valid_db = TRUE)
        next
      }
      if (tok %in% all_ids) {
        sym <- entrez_to_symbol[[tok]] %||% ""
        if (!nzchar(sym)) {
          missing_tokens <- c(missing_tokens, tok)
          resolved_rows[[length(resolved_rows) + 1L]] <- list(token = tok, symbol = "", entrez = "", valid_db = FALSE)
          next
        }
        accepted_tokens <- c(accepted_tokens, tok)
        mapped_entrez <- c(mapped_entrez, tok)
        accepted_symbols <- c(accepted_symbols, sym)
        resolved_rows[[length(resolved_rows) + 1L]] <- list(token = tok, symbol = sym, entrez = tok, valid_db = TRUE)
        next
      }
      missing_tokens <- c(missing_tokens, tok)
      resolved_rows[[length(resolved_rows) + 1L]] <- list(token = tok, symbol = "", entrez = "", valid_db = FALSE)
    }
    resolved_df <- if (length(resolved_rows) == 0) {
      data.frame(token = character(0), symbol = character(0), entrez = character(0), valid_db = logical(0), stringsAsFactors = FALSE)
    } else {
      do.call(rbind.data.frame, c(resolved_rows, list(stringsAsFactors = FALSE)))
    }
    list(
      tokens = tokens,
      accepted_tokens = unique(accepted_tokens[nzchar(accepted_tokens)]),
      accepted_symbols = unique(accepted_symbols[nzchar(accepted_symbols)]),
      mapped_entrez = unique(mapped_entrez[nzchar(mapped_entrez)]),
      missing_tokens = unique(missing_tokens[nzchar(missing_tokens)]),
      resolved_df = resolved_df
    )
  }

  transcriptomics_manual_list_tokens <- function(text_value = NULL) {
    raw_text <- text_value %||% input$transcriptomics_manual_list %||% ""
    pieces <- unlist(strsplit(as.character(raw_text), "[,\n;\t ]+"))
    pieces <- trimws(pieces)
    unique(pieces[nzchar(pieces)])
  }

  transcriptomics_manual_resolution <- function(tokens = NULL, tissue_key = NULL) {
    tokens <- as.character(tokens %||% transcriptomics_manual_list_tokens())
    tokens <- trimws(tokens)
    tokens <- unique(tokens[nzchar(tokens)])
    source_kind <- isolate(transcriptomics_data_source() %||% "our")
    tissue_key <- tolower(trimws(as.character(tissue_key %||% "Kidney")))
    norm_ids <- if (identical(source_kind, "your")) {
      mods <- isolate(transcriptomics_user_modules())
      mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$norm_path), mods)
      selected_module_id <- as.character(isolate(transcriptomics_selected_heatmap_module_id() %||% ""))
      if (nzchar(selected_module_id)) {
        mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
      }
      if (length(mods) == 0) {
        character(0)
      } else {
        norm_entry <- tryCatch(transcriptomics_read_uploaded_norm(mods[[1]]$norm_path), error = function(e) NULL)
        if (is.null(norm_entry) || is.null(norm_entry$mat)) {
          character(0)
        } else {
          ids <- normalize_entrez_id(rownames(norm_entry$mat))
          unique(ids[nzchar(ids)])
        }
      }
    } else {
      transcriptomics_normalized_gene_ids_for_tissue(
        tissue_key,
        drug_codes = transcriptomics_drug_order,
        require_all_drugs = FALSE
      )
    }
    token_map <- transcriptomics_manual_token_resolution(
      tokens,
      tissue_key = tissue_key,
      norm_ids_override = if (identical(source_kind, "your")) norm_ids else NULL
    )
    valid_entrez <- token_map$mapped_entrez[token_map$mapped_entrez %in% norm_ids]
    missing_norm_ids <- setdiff(token_map$mapped_entrez, norm_ids)
    resolved_df <- token_map$resolved_df
    valid_rows <- resolved_df[resolved_df$valid_db & resolved_df$entrez %in% norm_ids, , drop = FALSE]
    missing_norm_rows <- resolved_df[resolved_df$valid_db & !(resolved_df$entrez %in% norm_ids), , drop = FALSE]
    valid_tokens <- unique(as.character(valid_rows$token %||% character(0)))
    missing_norm_tokens <- unique(as.character(missing_norm_rows$token %||% character(0)))
    valid_symbols <- unique(as.character(valid_rows$symbol %||% character(0)))
    missing_norm_symbols <- unique(as.character(missing_norm_rows$symbol %||% character(0)))
    list(
      tokens = tokens,
      mapped_entrez = token_map$mapped_entrez,
      valid_entrez = unique(valid_entrez),
      valid_symbols = valid_symbols,
      valid_tokens = valid_tokens,
      invalid_tokens = unique(token_map$missing_tokens),
      missing_norm_ids = unique(missing_norm_ids),
      missing_norm_symbols = missing_norm_symbols,
      missing_norm_tokens = missing_norm_tokens
    )
  }

  transcriptomics_manual_warning_payload <- function(resolution) {
    invalid_tokens <- unique(resolution$invalid_tokens %||% character(0))
    msgs <- character(0)
    if (length(invalid_tokens) > 0) {
      token_txt <- paste(invalid_tokens, collapse = ", ")
      if (length(invalid_tokens) == 1) {
        msgs <- c(msgs, paste0(token_txt, " is not found in pathway mapping and is excluded."))
      } else {
        msgs <- c(msgs, paste0(token_txt, " are not found in pathway mapping and are excluded."))
      }
    }
    msgs
  }

  transcriptomics_manual_search_choices <- function(tissue_key = NULL) {
    static <- transcriptomics_static_data()
    tissue_key <- tolower(trimws(as.character(tissue_key %||% "Kidney")))

    species <- isolate(transcriptomics_active_pathway_species())
    cols <- transcriptomics_pathway_cols(species)
    pathway_df <- static$pathway_df
    symbol_records <- lapply(seq_along(cols$id), function(i) {
      id_col <- cols$id[[i]]
      sym_col <- cols$symbol[[i]]
      if (!id_col %in% names(pathway_df) || !sym_col %in% names(pathway_df)) return(NULL)
      ids <- normalize_entrez_id(pathway_df[[id_col]])
      syms <- trimws(as.character(pathway_df[[sym_col]] %||% ""))
      keep <- nzchar(ids)
      if (!any(keep)) return(NULL)
      data.frame(
        ENTREZ_ID = ids[keep],
        SYMBOL = syms[keep],
        stringsAsFactors = FALSE
      )
    })
    pathway_map <- do.call(rbind, Filter(Negate(is.null), symbol_records))
    if (is.null(pathway_map) || nrow(pathway_map) == 0) return(stats::setNames(character(0), character(0)))
    sym_map <- tapply(pathway_map$SYMBOL, pathway_map$ENTREZ_ID, function(x) {
      ux <- unique(trimws(as.character(x)))
      ux <- ux[nzchar(ux)]
      if (length(ux) == 0) "" else ux[[1]]
    })

    ids_all <- unique(normalize_entrez_id(pathway_map$ENTREZ_ID))
    ids_all <- ids_all[nzchar(ids_all)]
    if (length(ids_all) == 0) return(stats::setNames(character(0), character(0)))

    vals <- vapply(ids_all, function(id) {
      sym <- as.character(sym_map[id])
      if (length(sym) == 0 || is.na(sym) || !nzchar(sym)) sym <- ""
      sym
    }, character(1))
    labels <- vapply(ids_all, function(id) {
      sym <- as.character(sym_map[id])
      if (length(sym) == 0 || is.na(sym) || !nzchar(sym)) sym <- ""
      if (nzchar(sym)) {
        paste0(sym, " (", id, ")")
      } else {
        paste0(id, " (", id, ")")
      }
    }, character(1))

    vals[!nzchar(vals)] <- ids_all[!nzchar(vals)]
    keep <- nzchar(vals) & nzchar(labels)
    vals <- vals[keep]
    labels <- labels[keep]
    ord <- order(toupper(labels), vals)
    stats::setNames(vals[ord], labels[ord])
  }

  transcriptomics_manual_token_to_entrez <- function(tokens = NULL, tissue_key = NULL) {
    resolution <- transcriptomics_manual_resolution(tokens = tokens, tissue_key = tissue_key %||% "Kidney")
    resolution$mapped_entrez %||% character(0)
  }

  transcriptomics_tokens_to_symbols <- function(tokens = NULL, tissue_key = NULL) {
    tk <- as.character(tokens %||% character(0))
    tk <- trimws(tk)
    tk <- unique(tk[nzchar(tk)])
    if (length(tk) == 0) return(character(0))
    token_map <- transcriptomics_manual_token_resolution(tk, tissue_key = tissue_key %||% "Kidney")
    rdf <- token_map$resolved_df
    if (is.null(rdf) || nrow(rdf) == 0) return(character(0))
    syms <- trimws(as.character(rdf$symbol %||% character(0)))
    syms <- unique(syms[nzchar(syms)])
    syms
  }

  refresh_transcriptomics_manual_search <- function(tissue_key = NULL) {
    tissue_key <- tolower(trimws(as.character(tissue_key %||% "Kidney")))
    updateSelectizeInput(
      session,
      "transcriptomics_manual_search",
      choices = transcriptomics_manual_search_choices(tissue_key),
      selected = character(0),
      server = TRUE
    )
  }

  observeEvent(current_view(), {
    v <- current_view() %||% ""
    if (!v %in% c("transcriptomics-pathway", "transcriptomics-manual", "transcriptomics-heatmap")) return()
    snap <- transcriptomics_form_snapshot()
    do_restore <- isTRUE(isolate(transcriptomics_restore_on_back()))
    session$onFlushed(function() {
      if (isTRUE(do_restore)) {
        restore_transcriptomics_form_snapshot(v, snap)
        transcriptomics_restore_on_back(FALSE)
      }
      if (identical(v, "transcriptomics-manual")) {
        refresh_transcriptomics_manual_search(tissue_key = snap$manual_tissue %||% "Kidney")
      }
    }, once = TRUE)
  }, ignoreInit = TRUE)

  transcriptomics_collect_gene_selection <- function() {
    mode <- transcriptomics_mode() %||% "pathway"
    if (identical(mode, "manual")) {
      tk <- input$transcriptomics_heatmap_tissue %||% "Kidney"
      return(transcriptomics_manual_resolution(tissue_key = tk)$mapped_entrez)
    }
    if (!identical(mode, "pathway")) return(character(0))
    tissue_key <- tolower(trimws(as.character(input$transcriptomics_heatmap_tissue %||% input$transcriptomics_tissue %||% "Kidney")))
    threshold <- suppressWarnings(as.numeric(input$transcriptomics_fdr_threshold %||% 0.05))
    if (is.na(threshold) || threshold < 0) threshold <- 0.05
    apply_sig <- FALSE
    species <- transcriptomics_active_pathway_species()
    drug_codes <- transcriptomics_selected_drug_codes()
    if (length(drug_codes) == 0) drug_codes <- transcriptomics_drug_order
    path1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    if (!nzchar(path1)) return(character(0))
    genes <- transcriptomics_pathway_gene_ids(
      path1,
      tissue_key = tissue_key,
      apply_sig = apply_sig,
      threshold = threshold,
      drug_codes = drug_codes,
      species = species
    )
    path2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    if (nzchar(path2) && !identical(tolower(path2), tolower(path1))) {
      genes2 <- transcriptomics_pathway_gene_ids(
        path2,
        tissue_key = tissue_key,
        apply_sig = apply_sig,
        threshold = threshold,
        drug_codes = drug_codes,
        species = species
      )
      genes <- unique(c(genes, genes2))
    }
    has_second <- nzchar(path2) && !identical(tolower(path2), tolower(path1))
    touched <- transcriptomics_pathway_gene_touched()
    if (has_second) {
      use_filter <- isTRUE(touched$p1) || isTRUE(touched$p2) || isTRUE(touched$mutual)
      sel1 <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_p1()) %||% character(0)))
      sel2 <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_p2()) %||% character(0)))
      selm <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_mutual()) %||% character(0)))
      genes1_ids <- unique(normalize_entrez_id(transcriptomics_pathway_gene_ids(
        path1,
        tissue_key = tissue_key,
        apply_sig = apply_sig,
        threshold = threshold,
        drug_codes = drug_codes,
        species = species
      )))
      genes2_ids <- unique(normalize_entrez_id(transcriptomics_pathway_gene_ids(
        path2,
        tissue_key = tissue_key,
        apply_sig = apply_sig,
        threshold = threshold,
        drug_codes = drug_codes,
        species = species
      )))
      mutual_ids <- intersect(genes1_ids, genes2_ids)
      selected <- unique(c(
        setdiff(sel1, mutual_ids),
        setdiff(sel2, mutual_ids),
        selm
      ))
      if (isTRUE(use_filter)) genes <- genes[genes %in% selected]
    } else {
      use_filter <- isTRUE(touched$unified)
      selected <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_unified()) %||% character(0)))
      if (isTRUE(use_filter)) genes <- genes[genes %in% selected]
    }
    unique(normalize_entrez_id(genes))
  }

  transcriptomics_species_crosswalk <- function() {
    static <- transcriptomics_static_data()
    df <- static$pathway_df
    if (!("Human_Entrez_ID" %in% names(df)) || !("Rat_Entrez_ID" %in% names(df))) {
      return(list(rat_to_human = stats::setNames(character(0), character(0)), human_to_rat = stats::setNames(character(0), character(0))))
    }
    rat <- normalize_entrez_id(df$Rat_Entrez_ID)
    human <- normalize_entrez_id(df$Human_Entrez_ID)
    keep <- nzchar(rat) & nzchar(human)
    rat <- rat[keep]
    human <- human[keep]
    r2h <- tapply(human, rat, function(x) unique(x)[1])
    h2r <- tapply(rat, human, function(x) unique(x)[1])
    list(rat_to_human = r2h, human_to_rat = h2r)
  }

  transcriptomics_translate_ids_for_module <- function(entrez_ids, species = "Rat") {
    ids <- unique(normalize_entrez_id(entrez_ids))
    if (!identical(species, "Human")) return(ids)
    cw <- transcriptomics_species_crosswalk()
    out <- cw$rat_to_human[ids]
    out <- unique(normalize_entrez_id(out))
    out[nzchar(out)]
  }

  transcriptomics_read_uploaded_norm <- function(path) {
    raw <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, header = TRUE)
    if (nrow(raw) < 2 || ncol(raw) < 3) return(NULL)
    sample_ids <- trimws(colnames(raw)[-1])
    sample_labels <- trimws(as.character(unlist(raw[1, -1, drop = TRUE], use.names = FALSE)))
    feature_ids <- normalize_entrez_id(raw[-1, 1, drop = TRUE])
    mat <- as.matrix(raw[-1, -1, drop = FALSE])
    suppressWarnings(mode(mat) <- "numeric")
    rownames(mat) <- feature_ids
    colnames(mat) <- sample_ids
    list(mat = mat, labels = sample_labels)
  }

  transcriptomics_read_uploaded_dea <- function(path) {
    df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    id_col <- if ("EntrezID" %in% names(df)) "EntrezID" else if ("GeneID" %in% names(df)) "GeneID" else names(df)[1]
    fdr_col <- if ("adj.P.Val" %in% names(df)) "adj.P.Val" else if ("FDR" %in% names(df)) "FDR" else if ("padj" %in% names(df)) "padj" else names(df)[2]
    data.frame(feature_id = normalize_entrez_id(df[[id_col]]), fdr = suppressWarnings(as.numeric(df[[fdr_col]])), stringsAsFactors = FALSE)
  }

  transcriptomics_user_selected_norm_ids <- function() {
    mods <- isolate(transcriptomics_user_modules())
    mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$norm_path), mods)
    selected_module_id <- as.character(isolate(transcriptomics_selected_heatmap_module_id() %||% ""))
    if (nzchar(selected_module_id)) {
      mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
    }
    if (length(mods) == 0) return(character(0))
    norm_entry <- tryCatch(transcriptomics_read_uploaded_norm(mods[[1]]$norm_path), error = function(e) NULL)
    if (is.null(norm_entry) || is.null(norm_entry$mat)) return(character(0))
    ids <- normalize_entrez_id(rownames(norm_entry$mat))
    unique(ids[nzchar(ids)])
  }

  transcriptomics_user_selected_sig_ids <- function(threshold = 0.05) {
    cmp_catalog <- isolate(transcriptomics_user_comparison_choices())
    catalog_keys <- unname(cmp_catalog)
    selected_raw <- isolate(transcriptomics_comparisons_selected())
    if (is.null(selected_raw)) selected_raw <- isolate(input$transcriptomics_comparisons)
    selected_keys <- if (is.null(selected_raw)) catalog_keys else as.character(selected_raw %||% character(0))
    selected_keys <- selected_keys[selected_keys %in% catalog_keys]

    mods <- isolate(transcriptomics_user_modules())
    mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$dea_path), mods)
    selected_module_id <- as.character(isolate(transcriptomics_selected_heatmap_module_id() %||% ""))
    if (nzchar(selected_module_id)) {
      mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
    }
    if (length(mods) == 0 || length(selected_keys) == 0) return(character(0))
    mod_ids <- vapply(mods, function(m) as.character(m$id), character(1))
    names(mods) <- mod_ids

    sig_ids <- character(0)
    for (k in selected_keys) {
      m_id <- sub("^m([0-9]+)::[0-9]+$", "\\1", k)
      m <- mods[[m_id]]
      if (is.null(m)) next
      dea <- tryCatch(transcriptomics_read_uploaded_dea(m$dea_path), error = function(e) NULL)
      if (is.null(dea) || nrow(dea) == 0) next
      keep <- !is.na(dea$fdr) & (dea$fdr <= threshold)
      sig_ids <- c(sig_ids, as.character(dea$feature_id[keep]))
    }
    sig_ids <- unique(normalize_entrez_id(sig_ids))
    sig_ids[nzchar(sig_ids)]
  }

  build_transcriptomics_heatmap <- function() {
    static <- transcriptomics_static_data()
    mode <- transcriptomics_mode() %||% "pathway"
    source_kind <- transcriptomics_data_source() %||% "our"
    data_drug_codes <- transcriptomics_drug_order
    sigmark_drug_codes <- transcriptomics_selected_drug_codes()
    selected_cmp_raw <- if (!is.null(transcriptomics_comparisons_selected())) {
      transcriptomics_comparisons_selected()
    } else {
      input$transcriptomics_comparisons
    }
    matrix_drug_codes <- if (!identical(source_kind, "your")) {
      if (!is.null(selected_cmp_raw) && length(selected_cmp_raw) == 0) {
        stop("No comparisons selected to display. Please select at least one comparison.", call. = FALSE)
      }
      if (length(sigmark_drug_codes) > 0) sigmark_drug_codes else data_drug_codes
    } else {
      data_drug_codes
    }
    pathway_species <- transcriptomics_active_pathway_species()
    tissue <- if (identical(source_kind, "your")) {
      "your"
    } else {
      input$transcriptomics_heatmap_tissue %||%
        if (identical(mode, "manual")) "Kidney" else (input$transcriptomics_tissue %||% "Kidney")
    }
    tissue_key <- tolower(trimws(tissue))
    fdr_threshold <- suppressWarnings(as.numeric(input$transcriptomics_fdr_threshold %||% 0.05))
    if (is.na(fdr_threshold) || fdr_threshold < 0) fdr_threshold <- 0.05
    
    genes_selected <- transcriptomics_collect_gene_selection()
    if (length(genes_selected) == 0) {
      stop("Select at least one transcriptomics gene before generating the heatmap.", call. = FALSE)
    }
    

    matrices <- list()
    sample_meta_list <- list()
    norm_ids_by_drug <- list()
    your_mods_for_tissue <- list()
    if (identical(source_kind, "your")) {
      mods <- transcriptomics_user_modules()
      mods <- Filter(function(m) {
        isTRUE(m$valid) && nzchar(m$norm_path)
      }, mods)
      selected_module_id <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
      if (nzchar(selected_module_id)) {
        mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
      }
      if (length(mods) == 0) {
        stop("No valid selected module is available for Your data.", call. = FALSE)
      }
      your_mods_for_tissue <- mods
      for (m in mods) {
        norm_entry <- tryCatch(transcriptomics_read_uploaded_norm(m$norm_path), error = function(e) NULL)
        if (is.null(norm_entry) || is.null(norm_entry$mat)) next
        raw_labels <- trimws(as.character(norm_entry$labels %||% character(0)))
        ord <- seq_len(ncol(norm_entry$mat))
        grp_labels <- vapply(ord, function(i) {
          rg <- raw_labels[[i]] %||% "Group"
          m$group_display[[rg]] %||% rg
        }, character(1))
        sample_ids <- paste0(make.names(m$name %||% paste("Module", m$id)), "__", colnames(norm_entry$mat)[ord])
        colnames(norm_entry$mat)[ord] <- sample_ids
        sample_meta_list[[length(sample_meta_list) + 1L]] <- data.frame(
          sample_id = sample_ids,
          group = grp_labels,
          col_split_var = grp_labels,
          stringsAsFactors = FALSE
        )
        matrices[[length(matrices) + 1L]] <- norm_entry$mat[, ord, drop = FALSE]
      }
    } else {
      for (drug_code in matrix_drug_codes) {
        src_tissue <- transcriptomics_storage_tissue(tissue_key, drug_code)
        key <- paste(src_tissue, drug_code, sep = "__")
        norm_entry <- static$norm_map[[key]]
        if (is.null(norm_entry) || is.null(norm_entry$mat)) next
        norm_ids_by_drug[[drug_code]] <- unique(normalize_entrez_id(rownames(norm_entry$mat)))
        raw_labels <- trimws(as.character(norm_entry$labels %||% character(0)))
        ctrl_idx <- which(tolower(raw_labels) == "control")
        treat_idx <- which(tolower(raw_labels) != "control")
        ord <- c(treat_idx, ctrl_idx)
        ord <- ord[ord >= 1 & ord <= ncol(norm_entry$mat)]
        grp_labels <- vapply(seq_along(ord), function(i) {
          transcriptomics_label_for_drug_group(drug_code, is_control = i > length(treat_idx))
        }, character(1))
        sample_ids_raw <- colnames(norm_entry$mat)[ord]
        sample_ids <- vapply(sample_ids_raw, transcriptomics_pretty_sample_name, character(1))
        sample_ids <- make.unique(sample_ids, sep = " #")
        colnames(norm_entry$mat)[ord] <- sample_ids
        sample_meta_list[[length(sample_meta_list) + 1L]] <- data.frame(
          sample_id = sample_ids,
          group = grp_labels,
          col_split_var = grp_labels,
          stringsAsFactors = FALSE
        )
        matrices[[length(matrices) + 1L]] <- norm_entry$mat[, ord, drop = FALSE]
      }
    }
    if (length(matrices) == 0) {
      stop("No normalized transcriptomics matrix is available for current source.", call. = FALSE)
    }

    common_ids <- if (identical(source_kind, "your")) {
      unique(normalize_entrez_id(rownames(matrices[[1]])))
    } else {
      unique(normalize_entrez_id(Reduce(intersect, lapply(matrices, rownames))))
    }
    if (identical(source_kind, "your") && (identical(mode, "pathway") || identical(mode, "manual"))) {
      removed_ids <- setdiff(unique(normalize_entrez_id(genes_selected)), common_ids)
      removed_ids <- removed_ids[nzchar(removed_ids)]
      if (length(removed_ids) > 0) {
        id_to_label <- transcriptomics_gene_choices(removed_ids, species = pathway_species)
        build_gene_label <- function(id) {
          lbl_idx <- match(id, unname(id_to_label))
          lbl <- if (!is.na(lbl_idx)) names(id_to_label)[[lbl_idx]] else ""
          lbl <- trimws(as.character(lbl %||% ""))
          if (nzchar(lbl)) lbl else id
        }
        missing_labels <- sort(unique(vapply(removed_ids, build_gene_label, character(1))))
        missing_labels <- missing_labels[nzchar(missing_labels)]
        if (length(missing_labels) > 0) {
          gene_txt <- paste(missing_labels, collapse = ", ")
          warn_msgs <- transcriptomics_warning_state() %||% character(0)
          warn_msgs <- c(
            warn_msgs,
            if (length(missing_labels) == 1L) {
              paste0(gene_txt, " is not available in the selected module.")
            } else {
              paste0(gene_txt, " are not available in the selected module.")
            }
          )
          transcriptomics_warning_state(unique(warn_msgs[nzchar(warn_msgs)]))
        }
      }
    }
    if (!identical(source_kind, "your") && (identical(mode, "pathway") || identical(mode, "manual")) && length(matrix_drug_codes) > 0) {
      removed_ids <- setdiff(unique(normalize_entrez_id(genes_selected)), common_ids)
      removed_ids <- removed_ids[nzchar(removed_ids)]
      if (length(removed_ids) > 0) {
        id_to_label <- transcriptomics_gene_choices(removed_ids, species = pathway_species)
        build_gene_label <- function(id) {
          lbl_idx <- match(id, unname(id_to_label))
          lbl <- if (!is.na(lbl_idx)) names(id_to_label)[[lbl_idx]] else ""
          lbl <- trimws(as.character(lbl %||% ""))
          if (nzchar(lbl)) lbl else id
        }
        detail_msgs <- character(0)
        miss_map <- list()
        for (gid in removed_ids) {
          missing_drugs <- vapply(matrix_drug_codes, function(dc) {
            ids_dc <- unique(normalize_entrez_id(norm_ids_by_drug[[dc]] %||% character(0)))
            !(gid %in% ids_dc)
          }, logical(1))
          miss_codes <- matrix_drug_codes[missing_drugs]
          if (length(miss_codes) == 0) next
          g_lbl <- build_gene_label(gid)
          miss_key <- paste(miss_codes, collapse = "|")
          miss_map[[miss_key]] <- unique(c(miss_map[[miss_key]] %||% character(0), g_lbl))
        }
        if (length(miss_map) > 0) {
          keys <- names(miss_map)
          max_codes <- length(matrix_drug_codes)
          has_partial_missing <- FALSE
          parse_codes <- function(key) {
            cds <- unlist(strsplit(key, "\\|", fixed = FALSE), use.names = FALSE)
            cds[nzchar(cds)]
          }
          rank_mat <- do.call(rbind, lapply(keys, function(k) {
            cds <- parse_codes(k)
            idx <- match(cds, matrix_drug_codes)
            idx <- c(idx, rep(Inf, max(0L, max_codes - length(idx))))
            idx[seq_len(max_codes)]
          }))
          rank_df <- as.data.frame(rank_mat)
          key_len <- vapply(keys, function(k) length(parse_codes(k)), integer(1))
          is_all_comparisons <- key_len == length(matrix_drug_codes)
          ord <- do.call(order, c(list(is_all_comparisons, key_len), rank_df))
          ordered_keys <- keys[ord]

          for (k in ordered_keys) {
            miss_codes <- parse_codes(k)
            miss_names <- vapply(miss_codes, function(dc) as.character(transcriptomics_drug_names[[dc]] %||% dc), character(1))
            genes_k <- sort(unique(miss_map[[k]] %||% character(0)))
            genes_k <- genes_k[nzchar(genes_k)]
            if (length(genes_k) == 0) next
            gene_txt <- paste(genes_k, collapse = ", ")
            miss_txt <- paste(miss_names, collapse = ", ")
              detail_msgs <- c(
                detail_msgs,
              if (length(miss_codes) == length(matrix_drug_codes)) {
                all_cmp_txt <- if (length(matrix_drug_codes) == 1L) {
                  "the selected comparison"
                } else {
                  paste0("all ", length(matrix_drug_codes), " selected comparisons")
                }
                if (length(genes_k) == 1) {
                  paste0(gene_txt, " is not available in ", all_cmp_txt, ".")
                } else {
                  paste0(gene_txt, " are not available in ", all_cmp_txt, ".")
                }
              } else {
                has_partial_missing <- TRUE
                if (length(genes_k) == 1) {
                  paste0(gene_txt, " is not available in selected comparisons: ", miss_txt, ".")
                } else {
                  paste0(gene_txt, " are not available in selected comparisons: ", miss_txt, ".")
                }
              }
            )
          }
          if (isTRUE(has_partial_missing)) {
            detail_msgs <- c(
              detail_msgs,
              "To visualize these genes, please change the selected comparisons in 'Comparisons to show'."
            )
          }
        }
        if (length(detail_msgs) > 0) {
          warn_msgs <- transcriptomics_warning_state() %||% character(0)
          warn_msgs <- c(warn_msgs, unique(detail_msgs))
          transcriptomics_warning_state(unique(warn_msgs[nzchar(warn_msgs)]))
        }
      }
    }
    common_ids <- genes_selected[genes_selected %in% common_ids]
    if (length(common_ids) == 0) {
      stop("No selected genes passed the current FDR threshold for the chosen tissue.", call. = FALSE)
    }
    pre_scaled_by_drug <- FALSE
    use_default_once <- isTRUE(transcriptomics_heatmap_use_default_settings_once())
    effective_sig_only <- if (use_default_once) FALSE else isTRUE(input$transcriptomics_sig_only %||% FALSE)
    effective_zscore <- if (use_default_once) TRUE else isTRUE(input$transcriptomics_zscore %||% TRUE)
    effective_cluster <- if (use_default_once) TRUE else isTRUE(input$transcriptomics_cluster %||% TRUE)
    effective_show_sample_names <- if (use_default_once) FALSE else isTRUE(input$transcriptomics_show_sample_names %||% FALSE)
    effective_legend_side <- (input$transcriptomics_legend_side %||% "bottom")
    effective_fdr_threshold <- if (use_default_once) 0.05 else fdr_threshold
    apply_zscore <- effective_zscore
    if (!identical(source_kind, "your") && isTRUE(apply_zscore)) {
      mats_scaled <- lapply(matrices, function(m) {
        block <- m[common_ids, , drop = FALSE]
        zs <- t(scale(t(block)))
        zs[!is.finite(zs)] <- 0
        zs
      })
      mat <- do.call(cbind, mats_scaled)
      pre_scaled_by_drug <- TRUE
    } else {
      mat <- do.call(cbind, lapply(matrices, function(m) m[common_ids, , drop = FALSE]))
    }
    sample_meta <- do.call(rbind, sample_meta_list)
    sample_meta <- sample_meta[match(colnames(mat), sample_meta$sample_id), , drop = FALSE]
    sample_meta$group_raw <- sample_meta$group
    raw_group_order <- if (identical(source_kind, "your")) {
      ord <- unique(unlist(lapply(your_mods_for_tissue, function(m) {
        groups <- as.character(m$groups %||% character(0))
        vapply(groups, function(g) as.character(m$group_display[[g]] %||% g), character(1))
      }), use.names = FALSE))
      if (length(ord) == 0) unique(sample_meta$group_raw) else ord
    } else {
      transcriptomics_group_order()
    }
    if (!identical(source_kind, "your") && length(raw_group_order) == 0) raw_group_order <- transcriptomics_default_group_order()
    raw_group_order <- raw_group_order[raw_group_order %in% unique(sample_meta$group_raw)]
    if (length(raw_group_order) == 0) raw_group_order <- unique(sample_meta$group_raw)
    if (identical(source_kind, "your")) {
      sample_meta$group <- sample_meta$group_raw
      display_levels <- raw_group_order
    } else {
      sample_meta$group <- vapply(sample_meta$group_raw, transcriptomics_display_group, character(1))
      display_levels <- vapply(raw_group_order, transcriptomics_display_group, character(1))
    }
    sample_meta$group <- factor(sample_meta$group, levels = display_levels)
    path1_layout <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    path2_layout <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    two_pathway_layout <- identical(mode, "pathway") && nzchar(path1_layout) && nzchar(path2_layout) && !identical(tolower(path1_layout), tolower(path2_layout))
    if (isTRUE(two_pathway_layout)) {
      split_labels <- vapply(seq_along(display_levels), function(i) paste(rep("\u200B", i), collapse = ""), character(1))
      sample_meta$col_split_var <- factor(sample_meta$group, levels = display_levels, labels = split_labels)
    } else {
      sample_meta$col_split_var <- factor(sample_meta$group, levels = display_levels)
    }
    ord_idx <- order(sample_meta$group, seq_len(nrow(sample_meta)))
    sample_meta <- sample_meta[ord_idx, , drop = FALSE]
    mat <- mat[, sample_meta$sample_id, drop = FALSE]

    feature_label_choices <- transcriptomics_gene_choices(common_ids, species = pathway_species)
    feature_labels <- names(feature_label_choices)
    names(feature_labels) <- unname(feature_label_choices)
    feature_labels <- feature_labels[common_ids]
    feature_labels[is.na(feature_labels) | !nzchar(feature_labels)] <- common_ids[is.na(feature_labels) | !nzchar(feature_labels)]

    path1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    path2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    same_pathway <- nzchar(path1) && nzchar(path2) && identical(tolower(path1), tolower(path2))
    subset_info <- list(is_subset = FALSE, superset = "", subset = "")
    if (identical(mode, "pathway") && nzchar(path2) && !same_pathway) {
      subset_info <- transcriptomics_pathway_subset_info(
        path1,
        path2,
        tissue_key = tissue_key,
        apply_sig = if (identical(source_kind, "your")) FALSE else isTRUE(input$transcriptomics_sig_only),
        threshold = effective_fdr_threshold,
        drug_codes = data_drug_codes,
        species = pathway_species
      )
    }
    row_split <- NULL
    title_prefix <- if (identical(source_kind, "your")) {
      mod_name <- trimws(as.character(your_mods_for_tissue[[1]]$name %||% "Selected Module"))
      if (nzchar(mod_name)) mod_name else "Selected Module"
    } else {
      tools::toTitleCase(tolower(tissue_key))
    }
    title_text <- if (identical(mode, "manual")) {
      paste(title_prefix, "- Manual Gene List")
    } else {
      base_path <- if (isTRUE(subset_info$is_subset) && nzchar(subset_info$superset)) subset_info$superset else path1
      paste(title_prefix, "-", base_path)
    }
    if (identical(mode, "pathway") && nzchar(path2) && !same_pathway && !isTRUE(subset_info$is_subset)) {
      cols <- transcriptomics_pathway_cols(pathway_species)
      genes_p1 <- character(0)
      genes_p2 <- character(0)
      for (id_col in cols$id) {
        if (!id_col %in% names(static$pathway_df)) next
        genes_p1 <- c(genes_p1, normalize_entrez_id(static$pathway_df[[id_col]][static$pathway_df$Lipid_pathway %in% path1]))
        genes_p2 <- c(genes_p2, normalize_entrez_id(static$pathway_df[[id_col]][static$pathway_df$Lipid_pathway %in% path2]))
      }
      genes_p1 <- unique(genes_p1[nzchar(genes_p1)])
      genes_p2 <- unique(genes_p2[nzchar(genes_p2)])
      p1_match_n <- sum(common_ids %in% genes_p1)
      p2_match_n <- sum(common_ids %in% genes_p2)
      row_group <- ifelse(
        common_ids %in% intersect(genes_p1, genes_p2), "Mutual genes",
        ifelse(common_ids %in% genes_p1, path1, path2)
      )
      lvl <- c(path1, path2, "Mutual genes")
      lvl <- lvl[lvl %in% unique(row_group)]
      row_split <- factor(row_group, levels = lvl)
      title_text <- paste(title_prefix, "-", path1, "and", path2)
      warn_msgs <- transcriptomics_warning_state() %||% character(0)
      if (p1_match_n == 0) {
        warn_msgs <- c(
          warn_msgs,
          paste0("Pathway 1 ('", path1, "') has 0 matched genes in the selected data after filtering.")
        )
      }
      if (p2_match_n == 0) {
        warn_msgs <- c(
          warn_msgs,
          paste0("Pathway 2 ('", path2, "') has 0 matched genes in the selected data after filtering.")
        )
      }
      if (length(warn_msgs) > 0) transcriptomics_warning_state(unique(warn_msgs[nzchar(warn_msgs)]))
    }

    if (identical(mode, "pathway") && nzchar(path2) && !same_pathway) {
      title_text <- ""
    }

    fdr_list <- list()
    if (identical(source_kind, "your")) {
      cmp_catalog <- transcriptomics_user_comparison_choices()
      catalog_keys <- unname(cmp_catalog)
      selected_raw <- transcriptomics_comparisons_selected()
      if (is.null(selected_raw)) selected_raw <- input$transcriptomics_comparisons
      if (is.null(selected_raw)) {
        selected_keys <- catalog_keys
      } else {
        selected_keys <- as.character(selected_raw %||% character(0))
        selected_keys <- selected_keys[selected_keys %in% catalog_keys]
      }
      mods <- transcriptomics_user_modules()
      mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$dea_path), mods)
      selected_module_id <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
      if (nzchar(selected_module_id)) {
        mods <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods)
      }
      mod_ids <- vapply(mods, function(m) as.character(m$id), character(1))
      names(mods) <- mod_ids
      for (k in selected_keys) {
        m_id <- sub("^m([0-9]+)::[0-9]+$", "\\1", k)
        idx_cmp <- suppressWarnings(as.integer(sub("^m[0-9]+::([0-9]+)$", "\\1", k)))
        m <- mods[[m_id]]
        if (is.null(m) || is.na(idx_cmp)) next
        fdr_entry <- tryCatch(transcriptomics_read_uploaded_dea(m$dea_path), error = function(e) NULL)
        if (is.null(fdr_entry)) next
        pairs <- normalize_comparison_pairs(m$comparisons, m$groups)
        pair <- if (!is.na(idx_cmp) && idx_cmp >= 1 && idx_cmp <= length(pairs)) pairs[[idx_cmp]] else character(0)
        pair_label <- if (length(pair) == 2) {
          paste0(m$group_display[[pair[[1]]]] %||% pair[[1]], " vs ", m$group_display[[pair[[2]]]] %||% pair[[2]])
        } else {
          "Comparison"
        }
        lbl <- pair_label
        if (lbl %in% names(fdr_list)) lbl <- paste0(lbl, " #", idx_cmp)
        fdr_list[[lbl]] <- fdr_entry
      }
    } else {
      cmp_pairs <- transcriptomics_comparison_pairs()
      if (length(cmp_pairs) == 0) cmp_pairs <- transcriptomics_default_comparison_pairs()
      if (length(cmp_pairs) > 0) {
        selected_pair_keys <- transcriptomics_comparisons_selected()
        if (is.null(selected_pair_keys)) selected_pair_keys <- input$transcriptomics_comparisons
        if (is.null(selected_pair_keys)) {
          selected_pair_keys <- vapply(cmp_pairs, function(pair) paste0(pair[[1]], "||", pair[[2]]), character(1))
        } else {
          selected_pair_keys <- as.character(selected_pair_keys %||% character(0))
        }
        for (pair in cmp_pairs) {
          pair_key <- paste0(pair[[1]], "||", pair[[2]])
          if (!pair_key %in% selected_pair_keys) next
          drug_code <- sub("_.*$", "", pair[[1]])
          if (!drug_code %in% sigmark_drug_codes) next
          src_tissue <- transcriptomics_storage_tissue(tissue_key, drug_code)
          key <- paste(src_tissue, drug_code, sep = "__")
          fdr_entry <- static$fdr_map[[key]]
          if (is.null(fdr_entry)) next
          fdr_list[[transcriptomics_comparison_label(pair)]] <- fdr_entry
        }
      }
    }
    if (length(fdr_list) == 0) fdr_list <- NULL
    if (identical(source_kind, "your") && !is.null(fdr_list) && length(fdr_list) > 0) {
      cmp_labels <- names(fdr_list)
      cmp_ids_map <- lapply(fdr_list, function(df) unique(normalize_entrez_id(df$feature_id %||% character(0))))
      label_idx <- stats::setNames(seq_along(cmp_labels), cmp_labels)
      id_to_label <- transcriptomics_gene_choices(common_ids, species = pathway_species)
      to_gene_label <- function(id) {
        idx <- match(id, unname(id_to_label))
        lbl <- if (!is.na(idx)) names(id_to_label)[[idx]] else ""
        lbl <- trimws(as.character(lbl %||% ""))
        if (nzchar(lbl)) lbl else id
      }

      miss_map <- list()
      for (gid in unique(normalize_entrez_id(common_ids))) {
        if (!nzchar(gid)) next
        missing_cmp <- cmp_labels[!vapply(cmp_ids_map, function(ids) gid %in% ids, logical(1))]
        if (length(missing_cmp) == 0) next
        key <- paste(missing_cmp, collapse = "||")
        miss_map[[key]] <- unique(c(miss_map[[key]] %||% character(0), to_gene_label(gid)))
      }

      if (length(miss_map) > 0) {
        parse_lbls <- function(key) {
          lbs <- unlist(strsplit(key, "\\|\\|", perl = TRUE), use.names = FALSE)
          lbs[nzchar(lbs)]
        }
        keys <- names(miss_map)
        key_len <- vapply(keys, function(k) length(parse_lbls(k)), integer(1))
        max_len <- max(1L, length(cmp_labels))
        rank_mat <- do.call(rbind, lapply(keys, function(k) {
          lbs <- parse_lbls(k)
          idx <- as.integer(label_idx[lbs])
          idx <- c(idx, rep(Inf, max(0L, max_len - length(idx))))
          idx[seq_len(max_len)]
        }))
        rank_df <- as.data.frame(rank_mat)
        ord <- do.call(order, c(list(key_len), rank_df))
        ordered_keys <- keys[ord]

        detail_msgs <- character(0)
        has_partial_missing <- FALSE
        for (k in ordered_keys) {
          missing_lbls <- parse_lbls(k)
          genes_k <- sort(unique(miss_map[[k]] %||% character(0)))
          genes_k <- genes_k[nzchar(genes_k)]
          if (length(genes_k) == 0) next
          gene_txt <- paste(genes_k, collapse = ", ")
          if (length(missing_lbls) == length(cmp_labels)) {
            all_cmp_txt <- if (length(cmp_labels) == 1L) {
              "the selected module"
            } else {
              paste0("all ", length(cmp_labels), " selected modules")
            }
            detail_msgs <- c(
              detail_msgs,
              if (length(genes_k) == 1L) {
                paste0(gene_txt, " is not available in ", all_cmp_txt, ".")
              } else {
                paste0(gene_txt, " are not available in ", all_cmp_txt, ".")
              }
            )
          } else {
            has_partial_missing <- TRUE
            miss_txt <- paste(missing_lbls, collapse = ", ")
            detail_msgs <- c(
              detail_msgs,
              if (length(genes_k) == 1L) {
                paste0(gene_txt, " is not available in selected modules: ", miss_txt, ".")
              } else {
                paste0(gene_txt, " are not available in selected modules: ", miss_txt, ".")
              }
            )
          }
        }
        if (isTRUE(has_partial_missing) && length(cmp_labels) > 1L) {
          detail_msgs <- c(
            detail_msgs,
            "To visualize these genes, please change the selected comparisons in 'Comparisons to show'."
          )
        }
        if (length(detail_msgs) > 0) {
          warn_msgs <- transcriptomics_warning_state() %||% character(0)
          warn_msgs <- c(warn_msgs, unique(detail_msgs))
          transcriptomics_warning_state(unique(warn_msgs[nzchar(warn_msgs)]))
        }
      }
    }
    if (isTRUE(effective_sig_only)) {
      sig_feature_ids <- character(0)
      if (identical(source_kind, "your")) {
        mods_all <- transcriptomics_user_modules()
        mods_all <- Filter(function(m) isTRUE(m$valid) && nzchar(m$dea_path), mods_all)
        selected_module_id <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
        if (nzchar(selected_module_id)) {
          mods_all <- Filter(function(m) identical(as.character(m$id), selected_module_id), mods_all)
        }
        for (m in mods_all) {
          fdr_entry <- tryCatch(transcriptomics_read_uploaded_dea(m$dea_path), error = function(e) NULL)
          if (is.null(fdr_entry) || nrow(fdr_entry) == 0) next
          keep <- !is.na(fdr_entry$fdr) & (fdr_entry$fdr <= effective_fdr_threshold)
          sig_feature_ids <- c(sig_feature_ids, as.character(fdr_entry$feature_id[keep]))
        }
      } else {
        sig_feature_ids <- transcriptomics_significant_gene_ids_for_tissue(
          tissue_key = tissue_key,
          threshold = effective_fdr_threshold,
          drug_codes = transcriptomics_drug_order
        )
      }
      sig_feature_ids <- unique(normalize_entrez_id(sig_feature_ids))
      keep_rows <- common_ids %in% sig_feature_ids
      if (!any(keep_rows, na.rm = TRUE)) {
        stop("No selected genes passed the current FDR threshold.", call. = FALSE)
      }
      common_ids <- common_ids[keep_rows]
      mat <- mat[common_ids, , drop = FALSE]
      feature_labels <- feature_labels[common_ids]
      if (!is.null(row_split) && length(row_split) > 0) {
        row_split <- row_split[keep_rows]
      }
    }

    group_levels_chr <- raw_group_order
    if (identical(source_kind, "your")) {
      local_palette <- c("#3B82F6", "#F97316", "#10B981", "#EF4444", "#8B5CF6", "#14B8A6", "#F59E0B", "#EC4899")
      col_vals <- rep_len(local_palette, length(group_levels_chr))
      group_colors <- stats::setNames(col_vals, group_levels_chr)
    } else {
      group_colors <- stats::setNames(
        unname(transcriptomics_group_colors[group_levels_chr]),
        vapply(group_levels_chr, transcriptomics_display_group, character(1))
      )
    }
    low <- input$transcriptomics_hm_col_low %||% "#2166AC"
    mid <- input$transcriptomics_hm_col_mid %||% "#FFFFFF"
    high <- input$transcriptomics_hm_col_high %||% "#B2182B"
    b_low <- suppressWarnings(as.numeric(input$transcriptomics_hm_break_low %||% -2))
    if (is.na(b_low)) b_low <- -2
    b_mid <- suppressWarnings(as.numeric(input$transcriptomics_hm_break_mid %||% 0))
    if (is.na(b_mid)) b_mid <- 0
    b_high <- suppressWarnings(as.numeric(input$transcriptomics_hm_break_high %||% 2))
    if (is.na(b_high)) b_high <- 2
    col_fun <- tryCatch(
      colorRamp2(c(b_low, b_mid, b_high), c(low, mid, high)),
      error = function(e) hm_color_zscore(low = low, mid = mid, high = high)
    )
    fdr_low <- input$transcriptomics_hm_fdr_low %||% "#CAB2D6"
    fdr_mid <- input$transcriptomics_hm_fdr_mid %||% "#FFFFFF"
    fdr_high <- input$transcriptomics_hm_fdr_high %||% "#FDBF6F"
    fdr_col_fun <- tryCatch(
      hm_color_fdr(low = fdr_low, mid = fdr_mid, high = fdr_high),
      error = function(e) hm_color_fdr()
    )
    title_user <- trimws(as.character(input$transcriptomics_heatmap_title %||% ""))
    old_fontface_opt <- options(easylipidvis_label_fontface = "italic")
    old_zscore_width_opt <- options(
      easylipidvis_zscore_legend_width = unit(6, "cm")
    )
    on.exit(options(old_fontface_opt), add = TRUE)
    if (!identical(source_kind, "your")) {
      groups_ncol_opt <- if (effective_legend_side %in% c("right", "left")) 1L else 2L
      old_legend_layout_opt <- options(
        easylipidvis_groups_legend_ncol = groups_ncol_opt,
        easylipidvis_groups_legend_by_row = TRUE
      )
      on.exit(options(old_legend_layout_opt), add = TRUE)
    }
    on.exit(options(old_zscore_width_opt), add = TRUE)
    result <- make_heatmap(
      mat = mat,
      sample_meta = sample_meta,
      group_colors = group_colors,
      feature_labels = feature_labels,
      fdr_data = fdr_list,
      row_split = row_split,
      col_fun = col_fun,
      fdr_col_fun = fdr_col_fun,
      fdr_legend_colors = c(fdr_low, fdr_mid, fdr_high),
      plot_title = if (nzchar(title_user)) title_user else title_text,
      fdr_threshold = effective_fdr_threshold,
      scale_rows = if (isTRUE(pre_scaled_by_drug)) FALSE else isTRUE(effective_zscore),
      cluster_rows = isTRUE(effective_cluster),
      cluster_columns = FALSE,
      show_col_names = isTRUE(effective_show_sample_names),
      pack_legend_direction = if ((effective_legend_side %||% "bottom") %in% c("left", "right")) "vertical" else "horizontal",
      font_sizes = list(
        main_title = suppressWarnings(as.numeric(input$transcriptomics_font_title %||% 15)),
        feature_labels = suppressWarnings(as.numeric(input$transcriptomics_font_gene %||% 10)),
        legend_titles = suppressWarnings(as.numeric(input$transcriptomics_font_legend_title %||% 13)),
        legend_labels = suppressWarnings(as.numeric(input$transcriptomics_font_legend_label %||% 11)),
        sig_marks = suppressWarnings(as.numeric(input$transcriptomics_font_sigmark %||% 10))
      )
    )
    result
  }

  module_template <- function(id, name = "", source = "uploaded") {
    list(
      id = id, name = name, file_name = "", path = "", source = source,
      mSet_result = NULL, raw_groups = character(0),
      group_display_names = character(0),
      stats = NULL, warnings = character(0), valid = FALSE,
      mode_ok = FALSE, missing_file = FALSE, included = TRUE,
      comparison_pairs = list()
    )
  }

  sample_data_dir_for_mode <- function(mode) {
    if (identical(mode, "two-group")) {
      file.path(APP_DATA_DIR, "two_group")
    } else {
      file.path(APP_DATA_DIR, "multiple_group")
    }
  }

  sample_module_stems_for_mode <- function(mode) {
    dir_path <- sample_data_dir_for_mode(mode)
    files <- list.files(dir_path, pattern = SAMPLE_DATA_PATTERN, full.names = FALSE)
    if (length(files) == 0) return(character(0))
    sort(tools::file_path_sans_ext(files))
  }

  pretty_module_name <- function(stem) {
    toProperCase(gsub("_+", " ", stem))
  }

  init_metabo_data <- function(file_path, specimen_name = "specimen") {
    result <- list(mSet = NULL, ok = FALSE, msg = "Unknown error.",
                   n_samples = 0L, n_features = 0L, n_groups = 0L,
                   work_dir = NULL)
    tryCatch({
      source_path <- normalizePath(file_path, winslash = "/", mustWork = TRUE)
      work_dir <- file.path(tempdir(), paste0("mset_", make.names(specimen_name), "_", as.integer(Sys.time()), "_", sample.int(99999, 1)))
      dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
      old_wd <- setwd(work_dir)
      on.exit(setwd(old_wd), add = TRUE)
      file.copy(source_path, file.path(work_dir, "data.csv"), overwrite = TRUE)

      mSet <- InitDataObjects("pktable", "stat", FALSE, default_dpi)
      mSet <- Read.TextData(mSet, "data.csv", "colu", "disc")
      mSet <- SanityCheckData(mSet)
      if (identical(mSet, 0) || identical(mSet, 1)) {
        stop("SanityCheckData failed: Data format is invalid for MetaboAnalystR.", call. = FALSE)
      }

      cls <- as.character(mSet$dataSet$cls %||% character(0))
      meta <- extract_peak_table_metadata(file.path(work_dir, "data.csv"))
      result$mSet <- mSet
      result$ok <- TRUE
      result$n_samples <- max(length(cls), meta$n_samples)
      result$n_features <- meta$n_features
      result$n_groups <- length(unique(cls[nzchar(cls)]))
      result$work_dir <- work_dir
      result$msg <- sprintf("%d samples · %d features · %d groups",
                            result$n_samples, result$n_features, result$n_groups)
    }, error = function(e) {
      result$ok <<- FALSE
      result$msg <<- conditionMessage(e)
    })
    result
  }

  build_module_stats <- function(file_path, mSet_result) {
    raw <- extract_peak_table_matrix(file_path)
    mat <- as.matrix(raw$data)
    cls <- trimws(as.character(raw$cls))
    groups <- unique(cls[!is.na(cls) & nzchar(cls)])
    sample_counts <- table(factor(cls[cls %in% groups], levels = groups))
    missing_count <- sum(is.na(mat))
    total_values <- length(mat)
    missing_pct <- if (total_values > 0) round(100 * missing_count / total_values, 1) else 0
    subclasses <- infer_lipid_subclasses(colnames(mat))
    sample_names <- rownames(mat) %||% character(0)
    is_qc <- tolower(cls) == "qc" | grepl("^qc", sample_names, ignore.case = TRUE)
    is_blank <- tolower(cls) == "blank"
    list(
      total_samples = length(cls),
      sample_counts = sample_counts,
      total_lipid_species = ncol(mat),
      total_lipid_subclasses = length(unique(subclasses[nzchar(subclasses)])),
      missing_values = missing_count,
      missing_pct = missing_pct,
      has_missing = missing_count > 0,
      has_qc = any(is_qc, na.rm = TRUE),
      n_qc = sum(is_qc, na.rm = TRUE),
      has_blank = any(is_blank, na.rm = TRUE),
      n_blank = sum(is_blank, na.rm = TRUE),
      metabo_ok = isTRUE(mSet_result$ok),
      metabo_msg = mSet_result$msg
    )
  }

  validate_module_mode <- function(raw_groups, mode) {
    n <- length(raw_groups)
    if (identical(mode, "two-group") && n != 2L) {
      return(list(ok = FALSE, msg = sprintf("Two-group mode requires exactly 2 groups; this module has %d.", n)))
    }
    if (identical(mode, "multiple-group") && n < 3L) {
      return(list(ok = FALSE, msg = sprintf("Multiple-group mode requires at least 3 groups; this module has %d.", n)))
    }
    list(ok = TRUE, msg = "")
  }

  process_module_file <- function(module, file_path, file_name, module_name = module$name) {
    module$name <- toProperCase(trimws(module_name %||% module$name))
    if (!nzchar(module$name)) module$name <- "Module"
    module$file_name <- file_name
    module$path <- file_path
    module$missing_file <- FALSE

    result <- init_metabo_data(file_path, module$name)
    module$mSet_result <- result

    stats <- tryCatch(build_module_stats(file_path, result), error = function(e) {
      list(total_samples = 0L, sample_counts = integer(0), total_lipid_species = 0L,
           total_lipid_subclasses = 0L, missing_values = 0L, missing_pct = 0,
           has_missing = FALSE, has_qc = FALSE, n_qc = 0L, has_blank = FALSE,
           n_blank = 0L, metabo_ok = FALSE, metabo_msg = conditionMessage(e))
    })
    module$stats <- stats

    raw_groups <- names(stats$sample_counts)
    raw_groups <- raw_groups[!is.na(raw_groups) & nzchar(raw_groups)]
    if (length(raw_groups) == 0 && isTRUE(result$ok) && !is.null(result$mSet$dataSet$cls)) {
      raw_groups <- unique(as.character(result$mSet$dataSet$cls))
      raw_groups <- raw_groups[!is.na(raw_groups) & nzchar(raw_groups)]
    }
    module$raw_groups <- raw_groups
    module$group_display_names <- stats::setNames(raw_groups, raw_groups)
    module$comparison_pairs <- normalize_comparison_pairs(module$comparison_pairs, raw_groups)

    mode_check <- validate_module_mode(raw_groups, analysis_type())
    module$mode_ok <- isTRUE(mode_check$ok)
    module$valid <- isTRUE(result$ok) && module$mode_ok
    warn <- character(0)
    if (!isTRUE(result$ok)) warn <- c(warn, result$msg)
    if (!module$mode_ok) warn <- c(warn, mode_check$msg)
    if (isTRUE(stats$has_missing)) warn <- c(warn, sprintf("Missing values detected: %s (%s%%).", stats$missing_values, stats$missing_pct))
    if (isTRUE(stats$has_blank)) warn <- c(warn, sprintf("Blank samples detected: %s.", stats$n_blank))
    if (isTRUE(stats$has_qc)) warn <- c(warn, sprintf("QC samples detected: %s.", stats$n_qc))
    module$warnings <- warn
    module
  }

  missing_sample_module <- function(id, name, dir_path) {
    module <- module_template(id, name, "sample")
    module$file_name <- paste0(name, ".csv")
    module$missing_file <- TRUE
    module$warnings <- sprintf("Sample file not found in %s.", dir_path)
    module
  }

  load_sample_modules_for_mode <- function(mode) {
    dir_path <- sample_data_dir_for_mode(mode)
    stems <- sample_module_stems_for_mode(mode)
    lapply(seq_along(stems), function(i) {
      stem <- stems[[i]]
      nm <- pretty_module_name(stem)
      id <- paste0("sample_", tolower(gsub("[^A-Za-z0-9]+", "_", stem)), "_", i)
      fp <- file.path(dir_path, paste0(stem, ".csv"))
      if (!file.exists(fp)) return(missing_sample_module(id, nm, dir_path))
      process_module_file(module_template(id, nm, "sample"), fp, basename(fp), nm)
    })
  }

  set_module <- function(id, updater) {
    current <- modules()
    modules(lapply(current, function(module) {
      if (identical(module$id, id)) updater(module) else module
    }))
  }

  module_included <- function(module) {
    !identical(module$included, FALSE)
  }

  comparison_group_priority <- function(group_name) {
    g <- tolower(trimws(as.character(group_name %||% "")))
    if (identical(g, "high dose")) return(1L)
    if (identical(g, "low dose")) return(2L)
    if (identical(g, "control")) return(3L)
    4L
  }

  orient_pair_direction <- function(pair) {
    pair <- as.character(pair %||% character(0))
    if (length(pair) != 2) return(pair)
    p1 <- comparison_group_priority(pair[[1]])
    p2 <- comparison_group_priority(pair[[2]])
    if (p1 <= p2) pair else rev(pair)
  }

  default_comparison_pairs <- function(groups) {
    groups <- as.character(groups %||% character(0))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    if (length(groups) < 2) return(list())
    canon <- tolower(trimws(groups))
    idx_high <- which(canon == "high dose")[1]
    idx_low <- which(canon == "low dose")[1]
    idx_ctrl <- which(canon == "control")[1]

    if (!is.na(idx_high) && !is.na(idx_low) && !is.na(idx_ctrl)) {
      g_high <- groups[[idx_high]]
      g_low <- groups[[idx_low]]
      g_ctrl <- groups[[idx_ctrl]]
      return(list(
        c(g_high, g_ctrl),
        c(g_low, g_ctrl),
        c(g_high, g_low)
      ))
    }

    if (length(groups) == 2L) {
      return(list(orient_pair_direction(groups)))
    }

    combn(groups, 2, simplify = FALSE)
  }

  normalize_comparison_pairs <- function(pairs, groups) {
    groups <- as.character(groups %||% character(0))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    if (length(groups) < 2) return(list())
    defaults <- default_comparison_pairs(groups)
    if (is.null(pairs) || length(pairs) == 0) return(defaults)

    out <- list()
    seen <- character(0)
    add_pair <- function(pair) {
      pair <- as.character(pair %||% character(0))
      if (length(pair) != 2 || any(!pair %in% groups) || identical(pair[[1]], pair[[2]])) return()
      key <- paste(sort(pair), collapse = "||")
      if (key %in% seen) return()
      out[[length(out) + 1L]] <<- pair
      seen <<- c(seen, key)
    }
    lapply(pairs, add_pair)
    for (pair in defaults) add_pair(pair)
    out
  }

  comparison_label <- function(pair) {
    pair <- as.character(pair %||% character(0))
    if (length(pair) != 2) return("")
    paste0(pair[[1]], " vs ", pair[[2]])
  }

  module_display_group <- function(module, group) {
    module$group_display_names[[group]] %||% group
  }

  translate_comparison_pairs <- function(pairs, display_map) {
    if (is.null(pairs) || length(pairs) == 0) return(list())
    lapply(pairs, function(pair) {
      vapply(as.character(pair), function(g) {
        mapped <- display_map[[g]] %||% g
        as.character(mapped)
      }, character(1), USE.NAMES = FALSE)
    })
  }

  module_for_result_entry <- function(result_entry, module_list = NULL) {
    module_list <- module_list %||% isolate(modules())
    found <- Filter(function(m) identical(m$name, result_entry$module), module_list)
    if (length(found) == 0) return(NULL)
    found[[1]]
  }

  comparison_pairs_for_result <- function(result_entry, module_list = NULL) {
    grp <- tryCatch(unique(map_sample_groups(result_entry, module_list = module_list)), error = function(e) character(0))
    grp <- grp[!is.na(grp) & nzchar(grp)]
    grp <- order_groups_for_heatmap(grp, result_entry)
    module <- module_for_result_entry(result_entry, module_list = module_list)
    pairs <- if (is.null(module)) list() else module$comparison_pairs
    normalize_comparison_pairs(pairs, grp)
  }

  can_continue_upload <- reactive({
    uploaded <- Filter(function(module) nzchar(module$path) && module_included(module), modules())
    if (length(uploaded) == 0) return(FALSE)
    all(vapply(uploaded, function(module) isTRUE(module$valid), logical(1)))
  })

  apply_upload_level_edits <- function(module) {
    if (!nzchar(module$path) || !file.exists(module$path)) return(module)

    name_input_id <- paste0("module_name_", module$id)
    edited_name <- trimws(input[[name_input_id]] %||% "")
    final_name <- if (nzchar(edited_name)) toProperCase(edited_name) else module$name

    raw <- extract_peak_table_matrix(module$path)
    mapped_cls <- apply_group_display_labels(raw$cls, module$group_display_names)
    cls_changed <- !identical(as.character(raw$cls), as.character(mapped_cls))
    name_changed <- !identical(final_name, module$name)

    if (!cls_changed) {
      module$name <- final_name
      return(module)
    }

    out_dir <- file.path(tempdir(), paste0("upload_edited_", make.names(final_name), "_", as.integer(Sys.time()), "_", sample.int(99999, 1)))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_path <- file.path(out_dir, paste0(make.names(final_name), "_edited.csv"))
    write_pktable_csv(
      sample_names = rownames(raw$data),
      cls_labels = mapped_cls,
      feature_names = colnames(raw$data),
      mat = t(as.matrix(raw$data)),
      out_path = out_path
    )

    translated_pairs <- translate_comparison_pairs(module$comparison_pairs, module$group_display_names)

    processed <- process_module_file(module, out_path, basename(out_path), final_name)
    processed$comparison_pairs <- normalize_comparison_pairs(translated_pairs, processed$raw_groups)
    processed
  }

  mode_state_payload <- function() {
    list(
      modules = modules(),
      upload_modules_snapshot = upload_modules_snapshot(),
      species_modules_backup = species_modules_backup(),
      analysis_level = analysis_level(),
      min_species_applied = min_species_applied(),
      statistical_settings_snapshot = statistical_settings_snapshot(),
      stat_results = stat_results(),
      stat_settings = stat_settings()
    )
  }

  save_mode_snapshot <- function(mode_name) {
    if (is.null(mode_name) || length(mode_name) != 1L || is.na(mode_name) || !nzchar(mode_name)) {
      return(invisible(NULL))
    }
    if (!mode_name %in% c("two-group", "multiple-group")) return(invisible(NULL))
    snaps <- mode_snapshots()
    snaps[[mode_name]] <- mode_state_payload()
    mode_snapshots(snaps)
  }

  restore_mode_snapshot <- function(mode_name) {
    snaps <- mode_snapshots()
    state <- snaps[[mode_name]]
    if (is.null(state)) {
      modules(list())
      upload_modules_snapshot(list())
      species_modules_backup(list())
      analysis_level(NULL)
      statistical_settings_snapshot(NULL)
      stat_results(list())
      stat_settings(NULL)
      return(invisible(FALSE))
    }
    modules(state$modules %||% list())
    upload_modules_snapshot(state$upload_modules_snapshot %||% list())
    species_modules_backup(state$species_modules_backup %||% list())
    analysis_level(state$analysis_level %||% NULL)
    min_species_applied(suppressWarnings(as.integer(state$min_species_applied %||% 3L)))
    statistical_settings_snapshot(state$statistical_settings_snapshot %||% NULL)
    stat_results(state$stat_results %||% list())
    stat_settings(state$stat_settings %||% NULL)
    invisible(TRUE)
  }

  observeEvent(input$home_btn, {
    cur_mode <- analysis_type()
    save_mode_snapshot(cur_mode)
    current_view("analysis-mode")
    analysis_module(NULL)
    analysis_type(NULL)
    analysis_level(NULL)
    modules(list())
    upload_modules_snapshot(list())
    species_modules_backup(list())
    mode_snapshots(list())
    statistical_settings_snapshot(NULL)
    stat_results(list())
    stat_settings(NULL)
    reset_heatmap_state()
    transcriptomics_reset_state()
  })
  observeEvent(input$toggle_progress, show_progress(!show_progress()))
  observeEvent(current_view(), {
    show_progress(FALSE)
  }, ignoreInit = TRUE)
  observeEvent(input$lipidomics_mode_btn, {
    analysis_module("lipidomics")
    current_view("selection")
  })
  observeEvent(input$transcriptomics_mode_btn, {
    analysis_module("transcriptomics")
    transcriptomics_reset_state()
    current_view("transcriptomics-source")
  })
  observeEvent(input$back_analysis_mode, {
    save_mode_snapshot(analysis_type())
    current_view("analysis-mode")
    analysis_module(NULL)
    analysis_type(NULL)
    analysis_level(NULL)
    modules(list())
    upload_modules_snapshot(list())
    species_modules_backup(list())
    statistical_settings_snapshot(NULL)
    stat_results(list())
    stat_settings(NULL)
    reset_heatmap_state()
    transcriptomics_reset_state()
  })
  observeEvent(input$two_group_btn, {
    analysis_module("lipidomics")
    save_mode_snapshot(analysis_type())
    reset_heatmap_state()
    analysis_type("two-group")
    restore_mode_snapshot("two-group")
    current_view("upload")
  })
  observeEvent(input$multiple_group_btn, {
    analysis_module("lipidomics")
    save_mode_snapshot(analysis_type())
    reset_heatmap_state()
    analysis_type("multiple-group")
    restore_mode_snapshot("multiple-group")
    current_view("upload")
  })
  observeEvent(input$back_selection, {
    save_mode_snapshot(analysis_type())
    current_view("selection")
  })
  observeEvent(input$back_upload, {
    snap <- upload_modules_snapshot()
    if (length(snap) > 0) {
      modules(snap)
    }
    analysis_level(NULL)
    current_view("upload")
  })
  observeEvent(input$back_analysis_level, {
    if (identical(current_view(), "statistical-analysis")) {
      save_statistical_settings_snapshot()
    }
    if (identical(analysis_level(), "subclass")) {
      backup <- species_modules_backup()
      if (length(backup) > 0) {
        modules(backup)
      }
    }
    current_view("analysis-level")
  })
  observeEvent(input$back_stats, {
    current_view("statistical-analysis")
  })
  observeEvent(input$back_analysis_level, {
    heatmap_result(NULL)
  })


  observeEvent(input$tx_user_add_module, {
    nid <- isolate(transcriptomics_user_module_counter()) + 1L
    transcriptomics_user_module_counter(nid)
    transcriptomics_user_modules(c(transcriptomics_user_modules(), list(transcriptomics_user_module_template(nid))))
  })

  observe({
    mods <- transcriptomics_user_modules()
    for (m in mods) {
      local({
        mid <- m$id
        observeEvent(input[[paste0("tx_user_delete_", mid)]], {
          cur <- transcriptomics_user_modules()
          transcriptomics_user_modules(Filter(function(x) !identical(x$id, mid), cur))
          transcriptomics_user_group_editing(transcriptomics_user_group_editing()[!startsWith(transcriptomics_user_group_editing(), paste0(mid, "::"))])
        }, ignoreInit = TRUE)
        observeEvent(input[[paste0("tx_user_name_", mid)]], {
          cur <- transcriptomics_user_modules()
          nm <- trimws(as.character(input[[paste0("tx_user_name_", mid)]] %||% ""))
          transcriptomics_user_modules(lapply(cur, function(x) { if (identical(x$id, mid) && nzchar(nm)) x$name <- nm; x }))
        }, ignoreInit = TRUE)
        observeEvent(input[[paste0("tx_user_species_", mid)]], {
          cur <- transcriptomics_user_modules()
          sp <- as.character(input[[paste0("tx_user_species_", mid)]] %||% "Rat")
          transcriptomics_user_modules(lapply(cur, function(x) { if (identical(x$id, mid)) x$species <- sp; x }))
        }, ignoreInit = TRUE)
        observeEvent(input[[paste0("tx_user_dea_", mid)]], {
          fi <- input[[paste0("tx_user_dea_", mid)]]
          req(fi)
          withProgress(message = "Processing DEA file...", value = 0.1, {
            incProgress(0.45, detail = "Reading upload")
            cur <- transcriptomics_user_modules()
            transcriptomics_user_modules(lapply(cur, function(x) {
              if (!identical(x$id, mid)) return(x)
              x$dea_path <- fi$datapath
              x$dea_name <- fi$name
              x$valid <- nzchar(x$dea_path) && nzchar(x$norm_path) && length(x$groups) >= 2 && length(x$warnings %||% character(0)) == 0
              x
            }))
            incProgress(0.45, detail = "Done")
          })
        }, ignoreInit = TRUE)
        observeEvent(input[[paste0("tx_user_norm_", mid)]], {
          fi <- input[[paste0("tx_user_norm_", mid)]]
          req(fi)
          withProgress(message = "Processing normalized file...", value = 0.1, {
            incProgress(0.35, detail = "Reading CSV")
            raw <- tryCatch(read.csv(fi$datapath, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
            groups <- character(0)
            warnings <- character(0)
            if (is.null(raw) || nrow(raw) < 2 || ncol(raw) < 3) {
              warnings <- c(warnings, "Normalized file format is invalid.")
            } else {
              labels <- trimws(as.character(unlist(raw[1, -1, drop = TRUE], use.names = FALSE)))
              groups <- unique(labels[nzchar(labels)])
            }
            incProgress(0.35, detail = "Validating groups")
            cur <- transcriptomics_user_modules()
            transcriptomics_user_modules(lapply(cur, function(x) {
              if (!identical(x$id, mid)) return(x)
              x$norm_path <- fi$datapath
              x$norm_name <- fi$name
              x$groups <- groups
              if (length(groups) > 0) {
                old_map <- x$group_display %||% stats::setNames(character(0), character(0))
                new_map <- stats::setNames(groups, groups)
                for (g in groups) {
                  old_val <- if (!is.null(names(old_map)) && (g %in% names(old_map))) old_map[[g]] else NULL
                  new_map[[g]] <- old_val %||% g
                }
                x$group_display <- new_map
              }
              x$comparisons <- normalize_comparison_pairs(x$comparisons, groups)
              x$warnings <- warnings
              x$valid <- nzchar(x$dea_path) && nzchar(x$norm_path) && length(x$groups) >= 2 && length(warnings) == 0
              x
            }))
            incProgress(0.25, detail = "Done")
          })
        }, ignoreInit = TRUE)
      })
    }
  })

  observeEvent(input$tx_user_manage_action, {
    info <- input$tx_user_manage_action
    kind <- as.character(info$kind %||% "")
    action <- as.character(info$action %||% "")
    mid <- suppressWarnings(as.integer(info$module %||% NA_integer_))
    if (!nzchar(kind) || !nzchar(action) || is.na(mid)) return()

    cur <- transcriptomics_user_modules()
    idxm <- which(vapply(cur, function(x) identical(x$id, mid), logical(1)))
    if (length(idxm) == 0) return()
    m <- cur[[idxm[1]]]

    if (identical(kind, "group")) {
      g <- as.character(info$group %||% "")
      if (!nzchar(g) || !(g %in% (m$groups %||% character(0)))) return()
      key <- paste0(mid, "::", g)
      if (identical(action, "edit")) {
        transcriptomics_user_group_editing(unique(c(transcriptomics_user_group_editing(), key)))
        return()
      }
      if (identical(action, "save")) {
        val <- trimws(as.character(info$value %||% ""))
        if (!nzchar(val)) return()
        m$group_display[[g]] <- val
        transcriptomics_user_group_editing(setdiff(transcriptomics_user_group_editing(), key))
      }
      if (action %in% c("up", "down")) {
        ord <- as.character(m$groups %||% character(0))
        ig <- match(g, ord)
        if (!is.na(ig)) {
          if (identical(action, "up") && ig > 1) ord[c(ig - 1, ig)] <- ord[c(ig, ig - 1)]
          if (identical(action, "down") && ig < length(ord)) ord[c(ig, ig + 1)] <- ord[c(ig + 1, ig)]
          m$groups <- ord
        }
      }
      cur[[idxm[1]]] <- m
      transcriptomics_user_modules(cur)
      return()
    }

    if (identical(kind, "comparison")) {
      pairs <- normalize_comparison_pairs(m$comparisons, m$groups)
      ii <- suppressWarnings(as.integer(info$index %||% NA_integer_))
      if (is.na(ii) || ii < 1 || ii > length(pairs)) return()
      if (identical(action, "swap")) pairs[[ii]] <- rev(pairs[[ii]])
      if (identical(action, "up") && ii > 1) pairs[c(ii - 1, ii)] <- pairs[c(ii, ii - 1)]
      if (identical(action, "down") && ii < length(pairs)) pairs[c(ii, ii + 1)] <- pairs[c(ii + 1, ii)]
      m$comparisons <- pairs
      cur[[idxm[1]]] <- m
      transcriptomics_user_modules(cur)
      return()
    }
  }, ignoreInit = TRUE)


  observeEvent(input$tx_user_continue, {
    if (!isTRUE(transcriptomics_user_modules_valid())) {
      showNotification("Please upload valid DEA and Normalized data for at least one module.", type = "error")
      return()
    }
    current_view("transcriptomics-config")
  })

  observeEvent(input$transcriptomics_our_data_btn, {
    transcriptomics_data_source("our")
    transcriptomics_mode(NULL)
    transcriptomics_heatmap_result(NULL)
    transcriptomics_warning_state(NULL)
    transcriptomics_initialize_manage_state(force = TRUE)
    current_view("transcriptomics-config")
  })
  observeEvent(input$transcriptomics_your_data_btn, {
    transcriptomics_data_source("your")
    transcriptomics_mode(NULL)
    transcriptomics_heatmap_result(NULL)
    transcriptomics_warning_state(NULL)
    if (length(transcriptomics_user_modules()) == 0) {
      nid <- isolate(transcriptomics_user_module_counter()) + 1L
      transcriptomics_user_module_counter(nid)
      transcriptomics_user_modules(list(transcriptomics_user_module_template(nid, "Module 1")))
    }
    current_view("transcriptomics-upload")
  })
  observeEvent(input$back_transcriptomics_source, {
    save_transcriptomics_form_snapshot()
    transcriptomics_heatmap_result(NULL)
    transcriptomics_restore_on_back(TRUE)
    if (identical(current_view(), "transcriptomics-config") && identical(transcriptomics_data_source() %||% "our", "your")) {
      current_view("transcriptomics-upload")
    } else {
      current_view("transcriptomics-source")
    }
  })
  observeEvent(input$back_transcriptomics_config, {
    save_transcriptomics_form_snapshot()
    transcriptomics_heatmap_result(NULL)
    transcriptomics_restore_on_back(TRUE)
    current_view("transcriptomics-config")
  })
  observeEvent(input$back_transcriptomics_mode_page, {
    save_transcriptomics_form_snapshot()
    transcriptomics_heatmap_result(NULL)
    transcriptomics_restore_on_back(TRUE)
    mode <- transcriptomics_mode() %||% "pathway"
    current_view(if (identical(mode, "manual")) "transcriptomics-manual" else "transcriptomics-pathway")
  })
  observeEvent(input$transcriptomics_pathway_btn, {
    transcriptomics_restore_on_back(FALSE)
    transcriptomics_mode("pathway")
    transcriptomics_heatmap_result(NULL)
    current_view("transcriptomics-pathway")
  })
  observeEvent(input$transcriptomics_manual_btn, {
    transcriptomics_restore_on_back(FALSE)
    transcriptomics_mode("manual")
    transcriptomics_heatmap_result(NULL)
    current_view("transcriptomics-manual")
  })
  observeEvent(input$transcriptomics_continue_heatmap, {
    if (!nzchar(trimws(as.character(input$transcriptomics_pathway1 %||% "")))) {
      showNotification("Select Pathway 1 before continuing.", type = "error")
      return()
    }
    p1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    p2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    if (nzchar(p2) && identical(tolower(p1), tolower(p2))) {
      showNotification("Pathway 1 and Pathway 2 are identical. Please check your selection, if you continue the heatmap will be generated as a single-pathway view.", type = "warning")
    }
    transcriptomics_restore_on_back(FALSE)
    transcriptomics_heatmap_use_default_settings_once(TRUE)
    current_view("transcriptomics-heatmap")
    transcriptomics_heatmap_autogen_pending(TRUE)
  })
  observeEvent(input$transcriptomics_manual_continue_heatmap, {
    transcriptomics_restore_on_back(FALSE)
    transcriptomics_heatmap_use_default_settings_once(TRUE)
    current_view("transcriptomics-heatmap")
    transcriptomics_heatmap_autogen_pending(TRUE)
  })

  observeEvent(list(input$transcriptomics_pathway1, input$transcriptomics_pathway2), {
    transcriptomics_pathway_force_all(TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$transcriptomics_pathway_genes_selection, {
    st <- transcriptomics_pathway_gene_touched()
    if (!isTRUE(st$unified)) {
      st$unified <- TRUE
      transcriptomics_pathway_gene_touched(st)
    }
    transcriptomics_pathway_selected_unified(unique(normalize_entrez_id(input$transcriptomics_pathway_genes_selection %||% character(0))))
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  observeEvent(input$transcriptomics_pathway_genes_selection_p1, {
    st <- transcriptomics_pathway_gene_touched()
    if (!isTRUE(st$p1)) {
      st$p1 <- TRUE
      transcriptomics_pathway_gene_touched(st)
    }
    transcriptomics_pathway_selected_p1(unique(normalize_entrez_id(input$transcriptomics_pathway_genes_selection_p1 %||% character(0))))
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  observeEvent(input$transcriptomics_pathway_genes_selection_p2, {
    st <- transcriptomics_pathway_gene_touched()
    if (!isTRUE(st$p2)) {
      st$p2 <- TRUE
      transcriptomics_pathway_gene_touched(st)
    }
    transcriptomics_pathway_selected_p2(unique(normalize_entrez_id(input$transcriptomics_pathway_genes_selection_p2 %||% character(0))))
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  observeEvent(input$transcriptomics_pathway_genes_selection_mutual, {
    st <- transcriptomics_pathway_gene_touched()
    if (!isTRUE(st$mutual)) {
      st$mutual <- TRUE
      transcriptomics_pathway_gene_touched(st)
    }
    transcriptomics_pathway_selected_mutual(unique(normalize_entrez_id(input$transcriptomics_pathway_genes_selection_mutual %||% character(0))))
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  progress_step_order <- c("analysis-mode", "selection", "upload", "analysis-level", "statistical-analysis", "generate-heatmap")
  transcriptomics_progress_order <- c("analysis-mode", "transcriptomics-source", "transcriptomics-upload", "transcriptomics-type", "transcriptomics-config", "transcriptomics-heatmap")

  transcriptomics_progress_key <- function(view_name) {
    if (identical(view_name, "transcriptomics-config")) return("transcriptomics-type")
    if (view_name %in% c("transcriptomics-pathway", "transcriptomics-manual")) return("transcriptomics-config")
    view_name
  }

  active_progress_order <- function() {
    if (isTRUE(is_transcriptomics_view()) || identical(analysis_module(), "transcriptomics")) {
      if (identical(transcriptomics_data_source() %||% "our", "your")) {
        transcriptomics_progress_order
      } else {
        transcriptomics_progress_order[transcriptomics_progress_order != "transcriptomics-upload"]
      }
    } else {
      progress_step_order
    }
  }

  can_navigate_progress <- function(target) {
    order_vec <- active_progress_order()
    cur_idx <- match(transcriptomics_progress_key(current_view()), order_vec)
    target_idx <- match(target, order_vec)
    !is.na(cur_idx) && !is.na(target_idx) && target_idx <= cur_idx
  }

  navigate_progress_to <- function(target) {
    if (!can_navigate_progress(target)) return(invisible(FALSE))
    cur <- current_view()
    if (identical(target, cur)) return(invisible(TRUE))

    if (isTRUE(is_transcriptomics_view()) || identical(analysis_module(), "transcriptomics")) {
      if (identical(target, "analysis-mode")) {
        current_view("analysis-mode")
        analysis_module(NULL)
        transcriptomics_reset_state()
        return(invisible(TRUE))
      }
      if (identical(target, "transcriptomics-source")) {
        analysis_module("transcriptomics")
        transcriptomics_heatmap_result(NULL)
        current_view("transcriptomics-source")
        return(invisible(TRUE))
      }
      if (identical(target, "transcriptomics-upload")) {
        if (!identical(transcriptomics_data_source() %||% "our", "your")) return(invisible(FALSE))
        analysis_module("transcriptomics")
        transcriptomics_heatmap_result(NULL)
        current_view("transcriptomics-upload")
        return(invisible(TRUE))
      }
      if (identical(target, "transcriptomics-type")) {
        analysis_module("transcriptomics")
        transcriptomics_heatmap_result(NULL)
        current_view("transcriptomics-config")
        return(invisible(TRUE))
      }
      if (identical(target, "transcriptomics-config")) {
        analysis_module("transcriptomics")
        transcriptomics_heatmap_result(NULL)
        mode <- transcriptomics_mode() %||% "pathway"
        current_view(if (identical(mode, "manual")) "transcriptomics-manual" else "transcriptomics-pathway")
        return(invisible(TRUE))
      }
      if (identical(target, "transcriptomics-heatmap")) {
        analysis_module("transcriptomics")
        current_view("transcriptomics-heatmap")
        return(invisible(TRUE))
      }
      return(invisible(FALSE))
    }

    if (identical(target, "analysis-mode")) {
      save_mode_snapshot(analysis_type())
      current_view("analysis-mode")
      return(invisible(TRUE))
    }

    if (identical(target, "selection")) {
      save_mode_snapshot(analysis_type())
      analysis_module("lipidomics")
      current_view("selection")
      return(invisible(TRUE))
    }

    if (target %in% c("upload", "analysis-level")) {
      if (cur %in% c("statistical-analysis", "generate-heatmap")) {
        tryCatch(save_statistical_settings_snapshot(), error = function(e) NULL)
      }
      if (identical(analysis_level(), "subclass")) {
        backup <- species_modules_backup()
        if (length(backup) > 0) modules(backup)
      }
      heatmap_result(NULL)
    }

    if (identical(target, "upload")) {
      snap <- upload_modules_snapshot()
      if (length(snap) > 0) modules(snap)
      analysis_level(NULL)
      current_view("upload")
      return(invisible(TRUE))
    }

    if (identical(target, "analysis-level")) {
      current_view("analysis-level")
      return(invisible(TRUE))
    }

    if (identical(target, "statistical-analysis")) {
      current_view("statistical-analysis")
      return(invisible(TRUE))
    }

    invisible(FALSE)
  }

  observeEvent(input$progress_nav, {
    nav <- input$progress_nav
    target <- as.character(nav$target %||% "")
    if (!nzchar(target)) return()
    navigate_progress_to(target)
  }, ignoreInit = TRUE)

  observeEvent(input$load_sample, {
    req(analysis_type())
    withProgress(message = "Loading our data...", value = 0.05, {
      mode <- analysis_type()
      dir_path <- sample_data_dir_for_mode(mode)
      stems <- sample_module_stems_for_mode(mode)
      total <- max(length(stems), 1L)
      loaded <- vector("list", length(stems))
      for (i in seq_along(stems)) {
        stem <- stems[[i]]
        nm <- pretty_module_name(stem)
        id <- paste0("sample_", tolower(gsub("[^A-Za-z0-9]+", "_", stem)), "_", i)
        fp <- file.path(dir_path, paste0(stem, ".csv"))
        loaded[[i]] <- if (!file.exists(fp)) {
          missing_sample_module(id, nm, dir_path)
        } else {
          process_module_file(module_template(id, nm, "sample"), fp, basename(fp), nm)
        }
        incProgress(0.9 / total, detail = nm)
      }
      modules(loaded)
      species_modules_backup(list())
      incProgress(0.05, detail = "Completed")
    })
  })
  observeEvent(input$add_module, {
    current <- modules()
    next_id <- module_counter() + 1L
    module_counter(next_id)

    existing_names <- vapply(current, function(m) as.character(m$name %||% ""), character(1))
    used_idx <- suppressWarnings(as.integer(sub("^Module\\s+([0-9]+)$", "\\1", existing_names)))
    used_idx <- used_idx[!is.na(used_idx) & used_idx > 0]
    next_label_idx <- if (length(used_idx) == 0) 1L else max(used_idx) + 1L

    modules(c(current, list(module_template(
      paste0("module_", next_id),
      paste("Module", next_label_idx)
    ))))
  })
  observeEvent(input$continue_upload, {
    if (!isTRUE(can_continue_upload())) {
      showNotification("Fix invalid modules before continuing.", type = "error")
      return()
    }
    tryCatch({
      current <- modules()
      uploaded <- Filter(function(module) nzchar(module$path) && module_included(module), current)
      if (length(uploaded) > 0) {
        withProgress(message = "Preparing data for next analysis steps...", value = 0.1, {
          total <- length(uploaded)
          rewritten <- list()
          for (i in seq_along(uploaded)) {
            incProgress(0.8 / max(total, 1), detail = uploaded[[i]]$name)
            rewritten[[i]] <- apply_upload_level_edits(uploaded[[i]])
          }
          names(rewritten) <- vapply(uploaded, function(x) x$id, character(1))
          current <- lapply(current, function(module) {
            rid <- module$id
            if (!is.null(rewritten[[rid]])) rewritten[[rid]] else module
          })
          modules(current)
          incProgress(0.1)
        })
      }
      upload_modules_snapshot(modules())
      current_view("analysis-level")
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error")
    })
  })
  observeEvent(input$species_btn, {
    withProgress(message = "Scanning species data status...", value = 0.05, {
      analysis_level("species")
      current_valid <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), modules())
      total <- max(length(current_valid), 1L)
      for (i in seq_along(current_valid)) {
        module <- current_valid[[i]]
        tryCatch(classify_module_subclasses(module), error = function(e) NULL)
        incProgress(0.85 / total, detail = module$name %||% paste0("Module ", i))
      }
      incProgress(0.1, detail = "Completed")
    })
  })
  observeEvent(input$subclass_btn, {
    withProgress(message = "Scanning subclass data status...", value = 0.05, {
      analysis_level("subclass")
      current_valid <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), modules())
      total <- max(length(current_valid), 1L)
      for (i in seq_along(current_valid)) {
        module <- current_valid[[i]]
        tryCatch(classify_module_subclasses(module), error = function(e) NULL)
        incProgress(0.85 / total, detail = module$name %||% paste0("Module ", i))
      }
      invisible(subclass_status_df())
      incProgress(0.1, detail = "Completed")
    })
  })
  observeEvent(input$continue_species, {
    current <- modules()
    valid <- filter_species_analysis_modules(current)
    if (length(valid) == 0) {
      showNotification("No valid species modules are available for analysis.", type = "error")
      return()
    }
    modules(valid)
    species_modules_backup(list())
    reset_heatmap_state()
    stat_results(list())
    stat_settings(NULL)
    current_view("statistical-analysis")
    showNotification(sprintf("Species analysis input prepared: %d module(s).", length(valid)), type = "message")
  })
  observeEvent(input$continue_subclass, {
    withProgress(message = "Aggregating intensity for subclass analysis...", value = 0.05, {
      tryCatch({
        current_valid <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), modules())
        species_modules_backup(current_valid)
        prepared <- prepare_subclass_analysis_modules(function(i, total, module) {
          incProgress(0.85 / total, detail = module$name %||% paste0("Module ", i))
        })
        if (length(prepared) == 0) {
          showNotification("No valid subclass modules could be prepared.", type = "error")
          return()
        }
        modules(prepared)
        analysis_level("subclass")
        reset_heatmap_state()
        stat_results(list())
        stat_settings(NULL)
        current_view("statistical-analysis")
        incProgress(0.1, detail = "Completed")
        showNotification(sprintf("Subclass analysis input prepared: %d module(s).", length(prepared)), type = "message")
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error")
      })
    })
  })
  observeEvent(input$apply_min_species, {
    v <- suppressWarnings(as.integer(input$min_species %||% 3))
    if (is.na(v) || v < 1L) v <- 1L
    withProgress(message = "Applying subclass threshold...", value = 0.2, {
      min_species_applied(v)
      incProgress(0.5, detail = "Recomputing subclass status")
      if (identical(analysis_level(), "subclass")) {
        invisible(subclass_status_df())
      }
      incProgress(0.3)
    })
    showNotification(paste0("Applied minimum species threshold: ", v), type = "message")
  }, ignoreInit = TRUE)
  observeEvent(input$continue_stats, {
    tryCatch({
      save_statistical_settings_snapshot()
      reset_heatmap_state()
      results <- run_all_statistics()
      showNotification(sprintf("Statistical analysis complete: %d module(s).", length(results)), type = "message")
      heatmap_autogen_pending(TRUE)
      current_view("generate-heatmap")
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error")
    })
  })

  observeEvent(input$conduct_stats, {
    tryCatch({
      save_statistical_settings_snapshot()
      results <- run_all_statistics()
      showNotification(sprintf("Statistical analysis complete: %d module(s).", length(results)), type = "message")
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error")
    })
  })

  sync_heatmap_group_state <- function(sel = NULL, results = NULL, colors = NULL) {
    if (is.null(sel)) sel <- isolate(input$module_show) %||% character(0)
    if (length(sel) == 0) {
      hm_group_order(character(0))
      hm_group_colors(list())
      hm_stack_order(character(0))
      return(invisible(NULL))
    }
    key <- sel[[1]] %||% ""
    results <- results %||% isolate(stat_results())
    entry <- results[[key]]
    if (is.null(entry) || is.null(entry$norm_mat)) return(invisible(NULL))
    grp <- tryCatch(map_sample_groups(entry), error = function(e) character(0))
    grp <- unique(grp[nzchar(grp)])
    if (length(grp) == 0) return(invisible(NULL))
    grp <- order_groups_for_heatmap(grp, entry)
    hm_group_order(grp)
    old_cols <- if (is.null(colors)) isolate(hm_group_colors()) else colors
    palette <- rep(c("#2563eb", "#f59e0b", "#059669", "#dc2626", "#7c3aed", "#0891b2"), length.out = length(grp))
    cols <- stats::setNames(vector("list", length(grp)), grp)
    for (i in seq_along(grp)) {
      g <- grp[[i]]
      cols[[g]] <- old_cols[[g]] %||% palette[[i]]
    }
    hm_group_colors(cols)
    hm_group_controls_registered(character(0))
    invisible(NULL)
  }

  observeEvent(input$module_show, {
    if (isTRUE(heatmap_resetting())) return()
    sync_heatmap_group_state(input$module_show)
  }, ignoreInit = TRUE)

  observe({
    current <- modules()
    known <- registered_inputs()
    for (module in current) {
      id <- module$id
      if (!(id %in% known)) {
        local({
          module_id <- id
          observeEvent(input[[paste0("delete_module_", module_id)]], {
            modules(Filter(function(x) !identical(x$id, module_id), modules()))
          }, ignoreInit = TRUE)
          observeEvent(input[[paste0("toggle_module_included_", module_id)]], {
            set_module(module_id, function(module) {
              module$included <- !module_included(module)
              module
            })
            reset_heatmap_state()
            stat_results(list())
            stat_settings(NULL)
          }, ignoreInit = TRUE)
          observeEvent(input[[paste0("module_file_", module_id)]], {
            file_info <- input[[paste0("module_file_", module_id)]]
            req(file_info)
            module_now <- Filter(function(x) identical(x$id, module_id), modules())
            current_name <- if (length(module_now) > 0 && nzchar(module_now[[1]]$name)) module_now[[1]]$name else ""
            withProgress(message = paste("Checking", file_info$name), value = 0.2, {
              set_module(module_id, function(module) {
                incProgress(0.4, detail = "Running MetaboAnalystR sanity check")
                processed <- process_module_file(module, file_info$datapath, file_info$name, current_name)
                incProgress(0.4, detail = "Extracting groups and statistics")
                processed
              })
            })
          }, ignoreInit = TRUE)
        })
        known <- c(known, id)
      }
    }
    registered_inputs(unique(known))
  })

  observeEvent(input$upload_comparison_action, {
    return(invisible(NULL))
  }, ignoreInit = TRUE)

  observeEvent(input$upload_comparison_save_draft, {
    info <- input$upload_comparison_save_draft
    module_id <- as.character(info$module %||% "")
    if (!nzchar(module_id)) return()
    raw_pairs <- info$pairs
    if (is.null(raw_pairs) || length(raw_pairs) == 0) return()
    draft_pairs <- local({
      if (is.atomic(raw_pairs) && length(raw_pairs) == 2L) {
        return(list(as.character(raw_pairs)))
      }
      if (is.list(raw_pairs) && length(raw_pairs) == 2L &&
          all(vapply(raw_pairs, function(x) is.atomic(x) && length(x) == 1L, logical(1)))) {
        return(list(vapply(raw_pairs, as.character, character(1), USE.NAMES = FALSE)))
      }
      out <- lapply(raw_pairs, function(p) as.character(unlist(p, use.names = FALSE)))
      out[vapply(out, length, integer(1)) >= 2L]
    })
    if (length(draft_pairs) == 0) return()
    set_module(module_id, function(module) {
      module$comparison_pairs <- normalize_comparison_pairs(draft_pairs, module$raw_groups)
      module
    })
    reset_heatmap_state()
    stat_results(list())
    stat_settings(NULL)
  }, ignoreInit = TRUE)

  observeEvent(input$upload_comparison_reorder, {
    reorder_info <- input$upload_comparison_reorder
    module_id <- as.character(reorder_info$module %||% "")
    from <- suppressWarnings(as.integer(reorder_info$from %||% NA_integer_))
    to <- suppressWarnings(as.integer(reorder_info$to %||% NA_integer_))
    if (!nzchar(module_id) || is.na(from) || is.na(to) || identical(from, to)) return()
    set_module(module_id, function(module) {
      pairs <- normalize_comparison_pairs(module$comparison_pairs, module$raw_groups)
      if (from < 1L || from > length(pairs) || to < 1L || to > length(pairs)) return(module)
      moving <- pairs[[from]]
      pairs <- pairs[-from]
      insert_at <- if (from < to) to - 1L else to
      if (insert_at <= 1L) {
        pairs <- c(list(moving), pairs)
      } else if (insert_at > length(pairs)) {
        pairs <- c(pairs, list(moving))
      } else {
        pairs <- c(pairs[seq_len(insert_at - 1L)], list(moving), pairs[insert_at:length(pairs)])
      }
      module$comparison_pairs <- pairs
      module
    })
    reset_heatmap_state()
    stat_results(list())
    stat_settings(NULL)
  }, ignoreInit = TRUE)

  observe({
    current <- modules()
    known <- registered_group_inputs()
    for (module in current) {
      if (length(module$raw_groups) == 0) next
      for (idx in seq_along(module$raw_groups)) {
        key <- paste(module$id, idx, sep = "::")
        if (key %in% known) next
        local({
          module_id <- module$id
          group_idx <- idx
          edit_id <- paste0("edit_group_name_", module_id, "_", group_idx)
          save_id <- paste0("save_group_name_", module_id, "_", group_idx)
          input_id <- paste0("group_name_input_", module_id, "_", group_idx)
          observeEvent(input[[edit_id]], {
            ekey <- paste(module_id, group_idx, sep = "::")
            group_name_editing(unique(c(group_name_editing(), ekey)))
          }, ignoreInit = TRUE)
          observeEvent(input[[save_id]], {
            value <- trimws(input[[input_id]] %||% "")
            if (!nzchar(value)) return()
            set_module(module_id, function(module) {
              raw_group <- module$raw_groups[[group_idx]]
              module$group_display_names[[raw_group]] <- value
              module
            })
            ekey <- paste(module_id, group_idx, sep = "::")
            group_name_editing(setdiff(group_name_editing(), ekey))
          }, ignoreInit = TRUE)
        })
        known <- c(known, key)
      }
    }
    registered_group_inputs(unique(known))
  })

  output$format_button_ui <- renderUI({
    req(!identical(current_view(), "analysis-mode"))
    req(!is.null(analysis_module()))
    downloadButton("download_format", label = tags$span(class = "hide-sm", "Format example"), class = "format-button")
  })

  output$download_format <- downloadHandler(
    filename = function() {
      if (identical(analysis_module(), "transcriptomics")) "lipid_related_pathway_format_example_data.zip" else "lipidomics_format_example_data.csv"
    },
    content = function(file) {
      src <- if (identical(analysis_module(), "transcriptomics")) {
        file.path(APP_DATA_DIR, "lipid_related_pathway_format_example_data.zip")
      } else {
        file.path(APP_DATA_DIR, "lipidomics_format_example_data.csv")
      }
      if (!file.exists(src)) {
        stop("Missing required format example file.", call. = FALSE)
      }
      ok <- file.copy(src, file, overwrite = TRUE)
      if (!isTRUE(ok)) stop("Failed to prepare format example download.")
    }
  )

  transcriptomics_workbook <- "Lipid-Related_Transcriptomics_Data.xlsx"
  output$download_transcriptomics_workbook <- downloadHandler(
    filename = transcriptomics_workbook,
    contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    content = function(file) {
      src <- file.path(APP_DATA_DIR, transcriptomics_workbook)
      if (!file.exists(src)) stop("The built-in transcriptomics workbook is missing.", call. = FALSE)
      if (!file.copy(src, file, overwrite = TRUE)) {
        stop("Failed to prepare the built-in transcriptomics workbook download.", call. = FALSE)
      }
    }
  )

  classify_module_subclasses <- function(module) {
    if (is.null(module$path) || !nzchar(module$path) || !file.exists(module$path)) return(NULL)
    raw <- extract_peak_table_matrix(module$path)
    species_vec <- colnames(raw$data)
    if (length(species_vec) == 0) return(NULL)
    mapping_df <- classify_species_df(species_vec)
    n_total <- nrow(mapping_df)
    n_abbrev_match <- sum(species_vec %in% ALL_LIPID_ABBREVIATIONS)
    is_subclass_data <- (n_abbrev_match / max(n_total, 1)) >= 0.70
    n_known <- sum(mapping_df$Lipid_Class != "Unknown")
    is_species <- !is_subclass_data && (n_known / max(n_total, 1)) >= 0.3
    list(
      module = module$name,
      path = module$path,
      group_display_names = module$group_display_names %||% stats::setNames(character(0), character(0)),
      mapping_df = mapping_df,
      is_species = is_species,
      is_subclass_data = is_subclass_data,
      n_known = n_known,
      n_total = n_total
    )
  }

  apply_group_display_labels <- function(raw_cls, display_map) {
    cls <- as.character(raw_cls %||% character(0))
    if (length(cls) == 0) return(cls)
    if (is.null(display_map) || length(display_map) == 0) return(cls)
    keys <- names(display_map)
    if (is.null(keys) || length(keys) == 0) return(cls)
    out <- cls
    for (k in keys) {
      v <- trimws(as.character(display_map[[k]] %||% ""))
      if (!nzchar(v)) next
      out[cls == k] <- v
    }
    out
  }

  subclass_infos <- reactive({
    Filter(Negate(is.null), lapply(Filter(module_included, modules()), function(module) {
      tryCatch(classify_module_subclasses(module), error = function(e) NULL)
    }))
  })

  aggregated_subclass_module_names <- reactive({
    infos <- subclass_infos()
    nms <- vapply(Filter(function(info) isTRUE(info$is_subclass_data), infos), function(info) {
      info$module %||% ""
    }, character(1))
    nms[nzchar(nms)]
  })

  subclass_status_df <- reactive({
    min_species <- suppressWarnings(as.integer(min_species_applied()))
    if (is.na(min_species) || min_species < 1) min_species <- 1L
    infos <- subclass_infos()
    rows <- lapply(infos, function(info) {
      if (isTRUE(info$is_subclass_data)) {
        return(NULL)
      }
      if (!isTRUE(info$is_species)) {
        return(data.frame(
          Module = info$module,
          Subclass = "Not species format",
          Species_Count = 0L,
          Status = "Excluded",
          stringsAsFactors = FALSE
        ))
      }
      known <- info$mapping_df[info$mapping_df$Lipid_Class != "Unknown", , drop = FALSE]
      if (nrow(known) == 0) return(NULL)
      counts <- sort(table(known$Abbreviation), decreasing = TRUE)
      data.frame(
        Module = info$module,
        Subclass = names(counts),
        Species_Count = as.integer(counts),
        Status = ifelse(as.integer(counts) >= min_species, "Included", "Excluded"),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, Filter(Negate(is.null), rows))
    if (is.null(out)) {
      out <- data.frame(Module = character(), Subclass = character(),
                        Species_Count = integer(), Status = character(),
                        stringsAsFactors = FALSE)
    }
    out
  })

  build_subclass_pktable_for_info <- function(info, min_species) {
    raw <- extract_peak_table_matrix(info$path)
    raw_mat <- as.matrix(raw$data)
    raw_mat[is.na(raw_mat)] <- 0

    mapping <- info$mapping_df
    mapping <- mapping[
      mapping$Lipid_Class != "Unknown" &
        mapping$Species %in% colnames(raw_mat),
      ,
      drop = FALSE
    ]
    if (nrow(mapping) == 0) return(NULL)

    counts <- table(mapping$Abbreviation)
    kept <- names(counts)[counts >= min_species]
    if (length(kept) == 0) return(NULL)

    agg_mat <- do.call(cbind, lapply(kept, function(abbrev) {
      species <- mapping$Species[mapping$Abbreviation == abbrev]
      rowSums(raw_mat[, species, drop = FALSE])
    }))

    if (is.null(dim(agg_mat))) {
      agg_mat <- matrix(agg_mat, ncol = 1)
      colnames(agg_mat) <- kept[1]
      rownames(agg_mat) <- rownames(raw_mat)
    }

    colnames(agg_mat) <- kept
    rownames(agg_mat) <- rownames(raw_mat)

    list(
      module = info$module,
      sample_names = rownames(agg_mat),
      cls_labels = as.character(raw$cls),
      feature_names = colnames(agg_mat),
      mat_feat_x_samp = t(agg_mat)
    )
  }

  aggregated_subclass_pktables <- reactive({
    min_species <- suppressWarnings(as.integer(min_species_applied()))
    if (is.na(min_species) || min_species < 1) min_species <- 1L
    infos <- subclass_infos()
    species_infos <- Filter(function(info) isTRUE(info$is_species), infos)
    if (length(species_infos) == 0) return(list())
    Filter(Negate(is.null), lapply(species_infos, function(info) {
      tryCatch(build_subclass_pktable_for_info(info, min_species), error = function(e) NULL)
    }))
  })

  write_pktable_csv <- function(sample_names, cls_labels, feature_names, mat, out_path) {
    header_row <- c("", sample_names)
    label_row <- c("Label", as.character(cls_labels))
    data_rows <- lapply(seq_along(feature_names), function(i) {
      c(feature_names[i], as.character(mat[i, ]))
    })
    all_rows <- c(list(header_row, label_row), data_rows)
    out <- do.call(rbind, all_rows)
    write.table(
      out,
      out_path,
      sep = ",",
      row.names = FALSE,
      col.names = FALSE,
      quote = TRUE
    )
  }

  write_subclass_pktable_to_temp <- function(pkt) {
    out_dir <- file.path(tempdir(), paste0("subclass_analysis_", as.integer(Sys.time()), "_", sample.int(99999, 1)))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_path <- file.path(out_dir, paste0(make.names(pkt$module), "_subclass_aggregated.csv"))
    write_pktable_csv(
      sample_names = pkt$sample_names,
      cls_labels = pkt$cls_labels,
      feature_names = pkt$feature_names,
      mat = pkt$mat_feat_x_samp,
      out_path = out_path
    )
    out_path
  }

  prepare_subclass_analysis_modules <- function(progress_cb = NULL) {
    min_species <- suppressWarnings(as.integer(min_species_applied()))
    if (is.na(min_species) || min_species < 1) min_species <- 1L

    current <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), modules())
    prepared <- list()
    skipped <- character(0)

    total <- max(length(current), 1L)
    for (i in seq_along(current)) {
      module <- current[[i]]
      if (is.function(progress_cb)) progress_cb(i = i, total = total, module = module)
      info <- tryCatch(classify_module_subclasses(module), error = function(e) NULL)
      if (is.null(info)) {
        skipped <- c(skipped, paste0(module$name, ": could not classify lipid features"))
        next
      }

      if (isTRUE(info$is_subclass_data)) {
        prepared_module <- process_module_file(
          module_template(paste0(module$id, "_subclass"), module$name, "subclass"),
          module$path,
          module$file_name %||% basename(module$path),
          module$name
        )
        prepared_module$comparison_pairs <- normalize_comparison_pairs(module$comparison_pairs, prepared_module$raw_groups)
        prepared[[length(prepared) + 1L]] <- prepared_module
        next
      }

      if (!isTRUE(info$is_species)) {
        skipped <- c(skipped, paste0(module$name, ": not recognized as species or subclass data"))
        next
      }

      pkt <- tryCatch(build_subclass_pktable_for_info(info, min_species), error = function(e) NULL)
      if (is.null(pkt)) {
        skipped <- c(skipped, paste0(module$name, ": no subclass meets the current species threshold"))
        next
      }

      out_path <- write_subclass_pktable_to_temp(pkt)
      new_name <- paste0(module$name, " Subclass")
      prepared_module <- process_module_file(
        module_template(paste0(module$id, "_subclass"), new_name, "subclass"),
        out_path,
        basename(out_path),
        new_name
      )
      prepared_module$comparison_pairs <- normalize_comparison_pairs(module$comparison_pairs, prepared_module$raw_groups)
      prepared[[length(prepared) + 1L]] <- prepared_module
    }

    invalid <- vapply(prepared, function(module) !isTRUE(module$valid), logical(1))
    if (any(invalid)) {
      skipped <- c(skipped, vapply(prepared[invalid], function(module) {
        paste0(module$name, ": ", paste(module$warnings %||% "MetaboAnalystR validation failed", collapse = "; "))
      }, character(1)))
    }

    if (length(skipped) > 0) {
      stop(paste("Subclass analysis requires every module to be prepared. Problems:", paste(skipped, collapse = " | ")), call. = FALSE)
    }

    Filter(function(module) isTRUE(module$valid), prepared)
  }

  filter_species_analysis_modules <- function(current) {
    valid <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), current)
    Filter(function(module) {
      info <- tryCatch(classify_module_subclasses(module), error = function(e) NULL)
      is.null(info) || !isTRUE(info$is_subclass_data)
    }, valid)
  }

  parse_p_threshold <- function(value, default = 0.05) {
    out <- suppressWarnings(as.numeric(value))
    if (is.na(out) || out < 0 || out > 1) default else out
  }

  pick_anova_p_column <- function(sig_mat, use_adjusted = TRUE) {
    cols <- colnames(sig_mat) %||% character(0)
    if (length(cols) == 0) return(NULL)
    if (isTRUE(use_adjusted)) {
      if (!("FDR" %in% cols)) stop("Expected column 'FDR' was not found in ANOVA result.", call. = FALSE)
      return("FDR")
    }
    if (!("p.value" %in% cols)) stop("Expected column 'p.value' was not found in ANOVA result.", call. = FALSE)
    "p.value"
  }

  first_matrix_slot <- function(mSet) {
    for (slot_name in c("norm", "prenorm", "procr")) {
      obj <- mSet$dataSet[[slot_name]]
      if (!is.null(obj) && length(dim(obj)) == 2 && nrow(obj) > 0 && ncol(obj) > 0) {
        return(t(as.matrix(obj)))
      }
    }
    NULL
  }

  mset_for_statistics <- function(module, work_dir) {
    cached <- module$mSet_result$mSet
    cached_dir <- module$mSet_result$work_dir
    if (!is.null(cached) && isTRUE(module$mSet_result$ok) &&
        !is.null(cached_dir) && dir.exists(cached_dir)) {
      cached_files <- list.files(cached_dir, all.files = TRUE, no.. = TRUE, full.names = TRUE)
      file.copy(cached_files, work_dir, overwrite = TRUE, recursive = TRUE)
      return(cached)
    }

    mSet <- InitDataObjects("pktable", "stat", FALSE, default_dpi)
    mSet <- Read.TextData(mSet, "data.csv", "colu", "disc")
    mSet <- SanityCheckData(mSet)
    if (identical(mSet, 0) || identical(mSet, 1)) {
      stop("SanityCheckData failed for module: ", module$name, call. = FALSE)
    }
    mSet
  }

  run_module_statistics <- function(module, settings) {
    work_dir <- file.path(tempdir(), paste0("stat_", make.names(module$name), "_", as.integer(Sys.time()), "_", sample.int(99999, 1)))
    dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
    old_wd <- setwd(work_dir)
    on.exit(setwd(old_wd), add = TRUE)

    file.copy(module$path, file.path(work_dir, "data.csv"), overwrite = TRUE)

    mSet <- mset_for_statistics(module, work_dir)
    mSet <- PerformSanityClosure(mSet)
    mSet <- PreparePrenormData(mSet)
    mSet <- Normalization(
      mSet,
      rowNorm = "NULL",
      transNorm = settings$trans_norm,
      scaleNorm = "NULL",
      ratio = FALSE,
      ratioNum = 20
    )

    cls <- as.character(mSet$dataSet$cls %||% character(0))
    n_groups <- length(unique(cls[!is.na(cls) & nzchar(cls)]))
    norm_mat <- first_matrix_slot(mSet)

    if (identical(settings$analysis_type, "two-group")) {
      tt_method <- settings$two_method
      nonpar <- tt_method %in% c("Mann-Whitney U", "Wilcoxon Signed-Rank")
      paired <- tt_method %in% c("Paired t-test", "Wilcoxon Signed-Rank")
      equal_var <- tt_method == "Student's t-test" || tt_method == "Paired t-test"
      internal_method <- switch(tt_method,
        "Welch's t-test" = "welch",
        "Mann-Whitney U" = "wilcox",
        "Wilcoxon Signed-Rank" = "wilcox",
        "student"
      )
      mSet <- Ttests.Anal(
        mSet,
        nonpar = nonpar,
        threshp = settings$two_p,
        paired = paired,
        equal.var = equal_var,
        pvalType = if (isTRUE(settings$two_adjust)) "fdr" else "raw",
        all_results = FALSE,
        tt.method = internal_method
      )
      sig_mat <- mSet$analSet$tt$sig.mat
      test_used <- "ttest"
    } else {
      nonpar <- identical(settings$anova_method, "Kruskal-Wallis")
      mSet <- tryCatch({
        ANOVA.Anal(mSet, nonpar = nonpar, thresh = 1.0, all_results = FALSE)
      }, error = function(e) {
        if (grepl("\\.qs", conditionMessage(e)) || grepl("Failed to open", conditionMessage(e))) mSet else stop(e)
      })

      sig_mat <- mSet$analSet$aov$sig.mat
      if (!is.null(sig_mat) && nrow(sig_mat) > 0) {
        p_col <- pick_anova_p_column(sig_mat, use_adjusted = isTRUE(settings$anova_adjust))
        keep <- suppressWarnings(as.numeric(sig_mat[, p_col])) < settings$anova_p
        keep[is.na(keep)] <- FALSE
        sig_mat <- sig_mat[keep, , drop = FALSE]
        mSet$analSet$aov$sig.mat <- sig_mat
        mSet$analSet$aov$sig.num <- nrow(sig_mat)

        if (nrow(sig_mat) > 0 && !nonpar) {
          keep_names <- rownames(sig_mat)
          all_names <- names(mSet$analSet$aov$sig.p)
          mSet$analSet$aov$inx.imp <- all_names %in% keep_names
          mSet$analSet$aov$sig.f <- mSet$analSet$aov$sig.f[keep_names]
          mSet$analSet$aov$sig.p <- mSet$analSet$aov$sig.p[keep_names]
          mSet$analSet$aov$sig.fdr <- mSet$analSet$aov$sig.fdr[keep_names]
          if (file.exists("aov_res_imp.qs")) {
            aov_temp <- qs::qread("aov_res_imp.qs")
            qs::qsave(aov_temp[keep_names], "aov_res_imp.qs")
          }
          mSet <- tryCatch({
            MetaboAnalystR:::Calculate.ANOVA.posthoc(
              mSet,
              post.hoc = settings$posthoc_method,
              thresh = settings$posthoc_p
            )
          }, error = function(e) mSet)
          sig_mat <- mSet$analSet$aov$sig.mat
        }
      }
      test_used <- if (nonpar) "kruskal" else "anova"
    }

    list(
      module = module$name,
      source = module$source,
      test = test_used,
      n_groups = n_groups,
      n_sig = if (!is.null(sig_mat)) nrow(sig_mat) else 0L,
      sig_mat = sig_mat,
      norm_mat = norm_mat,
      mSet = mSet
    )
  }

  collect_stat_settings <- function() {
    list(
      analysis_type = analysis_type(),
      analysis_level = analysis_level(),
      log2 = isTRUE(input$log2),
      trans_norm = if (isTRUE(input$log2)) "Log2Norm" else "NULL",
      two_method = input$two_method %||% "Student's t-test",
      two_adjust = isTRUE(input$two_adjust),
      two_p = parse_p_threshold(input$two_p %||% "0.05"),
      anova_method = input$anova_method %||% "One-way ANOVA",
      anova_adjust = isTRUE(input$anova_adjust),
      anova_p = parse_p_threshold(input$anova_p %||% "0.05"),
      posthoc_method = if (identical(input$posthoc_method, "Fisher's LSD")) "fisher" else "tukey",
      posthoc_method_label = input$posthoc_method %||% "Tukey's HSD",
      posthoc_adjust_ui_only = isTRUE(input$posthoc_adjust),
      posthoc_p = parse_p_threshold(input$posthoc_p %||% "0.05")
    )
  }

  default_stat_ui_settings <- function() {
    list(
      log2 = TRUE,
      two_method = "Student's t-test",
      two_adjust = TRUE,
      two_p = "0.05",
      anova_method = "One-way ANOVA",
      anova_adjust = TRUE,
      anova_p = "0.05",
      posthoc_method = "Tukey's HSD",
      posthoc_adjust = TRUE,
      posthoc_p = "0.05"
    )
  }

  collect_stat_ui_settings <- function() {
    defaults <- default_stat_ui_settings()
    list(
      log2 = isTRUE(input$log2 %||% defaults$log2),
      two_method = input$two_method %||% defaults$two_method,
      two_adjust = isTRUE(input$two_adjust %||% defaults$two_adjust),
      two_p = as.character(input$two_p %||% defaults$two_p),
      anova_method = input$anova_method %||% defaults$anova_method,
      anova_adjust = isTRUE(input$anova_adjust %||% defaults$anova_adjust),
      anova_p = as.character(input$anova_p %||% defaults$anova_p),
      posthoc_method = input$posthoc_method %||% defaults$posthoc_method,
      posthoc_adjust = isTRUE(input$posthoc_adjust %||% defaults$posthoc_adjust),
      posthoc_p = as.character(input$posthoc_p %||% defaults$posthoc_p)
    )
  }

  save_statistical_settings_snapshot <- function() {
    statistical_settings_snapshot(collect_stat_ui_settings())
    invisible(statistical_settings_snapshot())
  }

  stat_ui_settings_for_render <- function() {
    snap <- statistical_settings_snapshot()
    defaults <- default_stat_ui_settings()
    if (is.null(snap)) return(defaults)
    utils::modifyList(defaults, snap)
  }

  ensure_current_statistics <- function() {
    current_settings <- collect_stat_settings()
    old_settings <- stat_settings()
    if (length(stat_results()) == 0 || is.null(old_settings) || !identical(old_settings, current_settings)) {
      return(run_all_statistics())
    }
    stat_results()
  }

  run_all_statistics <- function() {
    current <- Filter(function(module) nzchar(module$path) && isTRUE(module$valid) && module_included(module), modules())
    if (length(current) == 0) stop("No valid modules are available for statistical analysis.", call. = FALSE)

    settings <- collect_stat_settings()
    total <- length(current)
    results <- list()

    withProgress(message = "Running statistical analysis...", value = 0.05, {
      for (i in seq_along(current)) {
        module <- current[[i]]
        incProgress(0.85 / max(total, 1), detail = module$name)
        results[[module$name]] <- run_module_statistics(module, settings)
      }
      incProgress(0.1, detail = "Done")
    })

    stat_settings(settings)
    save_statistical_settings_snapshot()
    stat_results(results)
    results
  }

  observeEvent(list(
    input$log2,
    input$two_method, input$two_adjust, input$two_p,
    input$anova_method, input$anova_adjust, input$anova_p,
    input$posthoc_method, input$posthoc_adjust, input$posthoc_p
  ), {
    save_statistical_settings_snapshot()
    reset_heatmap_state()
    stat_results(list())
    stat_settings(NULL)
  }, ignoreInit = TRUE)

  stat_results_table <- function(results = stat_results()) {
    rows <- list()
    for (name in names(results)) {
      sig_mat <- results[[name]]$sig_mat
      if (is.null(sig_mat) || nrow(sig_mat) == 0) next
      df <- as.data.frame(sig_mat, check.names = FALSE)
      df <- cbind(
        Module = name,
        Feature = rownames(sig_mat),
        Test = results[[name]]$test,
        df,
        row.names = NULL
      )
      rows[[length(rows) + 1L]] <- df
    }
    if (length(rows) == 0) {
      return(data.frame(Module = character(), Feature = character(), Test = character()))
    }
    do.call(rbind, rows)
  }

  to_xlsx_sheet_name <- function(x) {
    nm <- gsub("[\\\\/?*\\[\\]:]", "_", as.character(x %||% "Sheet"))
    nm <- trimws(nm)
    if (!nzchar(nm)) nm <- "Sheet"
    substr(nm, 1, 31)
  }

  pktable_as_sheet <- function(pkt) {
    header_row <- c("Sample", as.character(pkt$sample_names))
    label_row <- c("Label", as.character(pkt$cls_labels))
    mat <- as.matrix(pkt$mat_feat_x_samp)
    data_rows <- lapply(seq_len(nrow(mat)), function(i) {
      c(pkt$feature_names[[i]], as.character(mat[i, ]))
    })
    all_rows <- c(list(header_row, label_row), data_rows)
    out <- as.data.frame(do.call(rbind, all_rows), stringsAsFactors = FALSE, check.names = FALSE)
    rownames(out) <- NULL
    out
  }

  output$download_subclass <- downloadHandler(
    filename = function() "aggregated-subclass.xlsx",
    content = function(file) {
      if (!requireNamespace("writexl", quietly = TRUE)) {
        stop("Package 'writexl' is required for Excel export.")
      }
      pkts <- aggregated_subclass_pktables()
      sheets <- list()
      if (length(pkts) == 0) {
        sheets[["Empty"]] <- data.frame(Message = "No subclass aggregated data.", stringsAsFactors = FALSE)
      } else {
        for (pkt in pkts) {
          sheet_name <- to_xlsx_sheet_name(pkt$module)
          if (sheet_name %in% names(sheets)) {
            suffix <- 2L
            base <- substr(sheet_name, 1, 28)
            while (paste0(base, "_", suffix) %in% names(sheets)) suffix <- suffix + 1L
            sheet_name <- paste0(base, "_", suffix)
          }
          sheets[[sheet_name]] <- pktable_as_sheet(pkt)
        }
      }
      writexl::write_xlsx(sheets, path = file)
    }
  )

  output$download_stats_results <- downloadHandler(
    filename = function() {
      settings <- collect_stat_settings()
      to_slug <- function(x) {
        x <- tolower(trimws(as.character(x %||% "")))
        x <- gsub("[^a-z0-9]+", "_", x)
        x <- gsub("^_+|_+$", "", x)
        if (!nzchar(x)) "na" else x
      }
      fmt_thr <- function(x) {
        v <- suppressWarnings(as.numeric(x))
        if (is.na(v)) return("NA")
        sub("\\.?0+$", "", format(v, scientific = FALSE, trim = TRUE))
      }
      if (identical(settings$analysis_type, "two-group")) {
        two_thr_tag <- if (isTRUE(settings$two_adjust)) "adjp" else "p"
        paste0(
          "statistical-analysis-results_",
          to_slug(settings$two_method),
          "_",
          two_thr_tag,
          fmt_thr(settings$two_p),
          ".xlsx"
        )
      } else {
        anova_thr_tag <- if (isTRUE(settings$anova_adjust)) "adjp" else "p"
        posthoc_thr_tag <- if (isTRUE(settings$posthoc_adjust_ui_only)) "adjp" else "p"
        paste0(
          "statistical-analysis-results_",
          to_slug(settings$anova_method),
          "_",
          to_slug(settings$posthoc_method_label),
          "_",
          anova_thr_tag,
          fmt_thr(settings$anova_p),
          "_posthoc_",
          posthoc_thr_tag,
          fmt_thr(settings$posthoc_p),
          ".xlsx"
        )
      }
    },
    content = function(file) {
      if (!requireNamespace("writexl", quietly = TRUE)) {
        stop("Package 'writexl' is required for Excel export.")
      }
      save_statistical_settings_snapshot()
      results <- ensure_current_statistics()
      sheets <- list()
      if (length(results) == 0) {
        sheets[["Empty"]] <- data.frame(Message = "No statistical results.", stringsAsFactors = FALSE)
      } else {
        for (name in names(results)) {
          sig_mat <- results[[name]]$sig_mat
          sheet_name <- to_xlsx_sheet_name(name)
          if (sheet_name %in% names(sheets)) {
            suffix <- 2L
            base <- substr(sheet_name, 1, 28)
            while (paste0(base, "_", suffix) %in% names(sheets)) suffix <- suffix + 1L
            sheet_name <- paste0(base, "_", suffix)
          }
          if (is.null(sig_mat) || nrow(sig_mat) == 0) {
            sheets[[sheet_name]] <- data.frame(
              Module = name,
              Test = results[[name]]$test %||% "",
              Message = "No significant features under current threshold(s).",
              stringsAsFactors = FALSE
            )
          } else {
            df <- as.data.frame(sig_mat, check.names = FALSE)
            df <- cbind(
              Module = name,
              Feature = rownames(sig_mat),
              Test = results[[name]]$test,
              df,
              row.names = NULL
            )
            sheets[[sheet_name]] <- df
          }
        }
      }
      writexl::write_xlsx(sheets, path = file)
    }
  )

  output$download_stats_settings <- downloadHandler(
    filename = function() "statistical-analysis-settings.xlsx",
    content = function(file) {
      if (!requireNamespace("writexl", quietly = TRUE)) {
        stop("Package 'writexl' is required for Excel export.")
      }
      save_statistical_settings_snapshot()
      settings <- collect_stat_settings()
      flatten <- function(x) paste(as.character(x), collapse = ";")
      common_fields <- c("analysis_type", "analysis_level", "log2", "trans_norm")
      two_fields <- c("two_method", "two_adjust", "two_p")
      multi_fields <- c("anova_method", "anova_adjust", "anova_p", "posthoc_method", "posthoc_method_label", "posthoc_adjust", "posthoc_p")

      to_df <- function(fields) {
        fields <- fields[fields %in% names(settings)]
        data.frame(
          field = fields,
          value = vapply(settings[fields], flatten, character(1)),
          stringsAsFactors = FALSE
        )
      }

      sheets <- list(
        TwoGroup = to_df(c(common_fields, two_fields)),
        MultipleGroup = to_df(c(common_fields, multi_fields))
      )
      writexl::write_xlsx(sheets, path = file)
    }
  )

  output$progress_panel <- renderUI({
    req(show_progress())
    steps <- if (identical(analysis_module(), "transcriptomics") || isTRUE(is_transcriptomics_view())) {
      if (identical(transcriptomics_data_source() %||% "our", "your")) {
        c(
          `analysis-mode` = "1. Analysis Mode",
          `transcriptomics-source` = "2. Choose Data Source",
          `transcriptomics-upload` = "3. Upload Data",
          `transcriptomics-type` = "4. Choose Analysis Type",
          `transcriptomics-config` = "5. Configure Analysis",
          `transcriptomics-heatmap` = "6. Generate Heatmap"
        )
      } else {
        c(
          `analysis-mode` = "1. Analysis Mode",
          `transcriptomics-source` = "2. Choose Data Source",
          `transcriptomics-type` = "3. Choose Analysis Type",
          `transcriptomics-config` = "4. Configure Analysis",
          `transcriptomics-heatmap` = "5. Generate Heatmap"
        )
      }
    } else {
      c(
        `analysis-mode` = "1. Analysis Mode",
        selection = "2. Lipidomics Analysis Type",
        upload = "3. Upload Dataset",
        `analysis-level` = "4. Analysis Level",
        `statistical-analysis` = "5. Statistical Analysis",
        `generate-heatmap` = "6. Generate Heatmap"
      )
    }
    tags$div(class = "progress-panel",
      tags$div(class = "progress-panel-title", "Navigator"),
      lapply(names(steps), function(k) {
        enabled <- can_navigate_progress(k)
        cls <- paste(
          "progress-item",
          if (identical(transcriptomics_progress_key(current_view()), k)) "active" else "",
          if (!enabled) "disabled" else ""
        )
        if (enabled) {
          tags$button(
            type = "button",
            class = cls,
            onclick = sprintf(
              "Shiny.setInputValue('progress_nav', {target:'%s', nonce:Math.random()}, {priority:'event'})",
              k
            ),
            steps[[k]]
          )
        } else {
          tags$div(class = cls, steps[[k]])
        }
      })
    )
  })

  transcriptomics_user_module_template <- function(id, name = NULL) {
    list(
      id = id,
      name = name %||% paste("Module", id),
      species = "Rat",
      dea_path = "",
      dea_name = "",
      norm_path = "",
      norm_name = "",
      groups = character(0),
      group_display = stats::setNames(character(0), character(0)),
      comparisons = list(),
      valid = FALSE,
      warnings = character(0)
    )
  }

  transcriptomics_user_modules_valid <- reactive({
    mods <- transcriptomics_user_modules()
    if (length(mods) == 0) return(FALSE)
    all(vapply(mods, function(m) isTRUE(m$valid), logical(1)))
  })

  transcriptomics_upload_page <- function() {
    mods <- transcriptomics_user_modules()
    tags$section(
      class = "page content-page standalone-page",
      actionButton("back_transcriptomics_source", "← Back to Choose Data Source", class = "back-button"),
      tags$div(class = "page-heading",
        tags$h1("Upload Data"),
        tags$p("Upload custom transcriptomics data. Each module requires DEA and Normalized data file."),
        tags$p("Each module can be configured independently as Human, Rat or Others.")
      ),
      tags$div(class = "module-stack",
        if (length(mods) == 0) tags$div(class = "empty-state", "No module yet. Click Add Module."),
        lapply(mods, function(m) {
          dea_id <- paste0("tx_user_dea_", m$id)
          norm_id <- paste0("tx_user_norm_", m$id)
          dea_label <- if (nzchar(m$dea_name %||% "")) paste0("DEA: ", m$dea_name) else "Upload DEA file (.csv)"
          norm_label <- if (nzchar(m$norm_name %||% "")) paste0("Normalized: ", m$norm_name) else "Upload Normalized file (.csv)"
          groups <- as.character(m$groups %||% character(0))
          pairs <- normalize_comparison_pairs(m$comparisons, groups)

          tags$article(class = "module-card",
            tags$div(class = "module-title-row",
              textInput(paste0("tx_user_name_", m$id), NULL, m$name, width = "100%"),
              actionButton(paste0("tx_user_delete_", m$id), "✕", class = "icon-button danger")
            ),
            tags$div(class = "inline-controls",
              tags$label("Species", selectInput(paste0("tx_user_species_", m$id), NULL, c("Rat", "Human", "Others"), selected = m$species, width = "160px"))
            ),
            tags$label(class = "upload-zone", onclick = sprintf("$('#%s').trigger('click');", dea_id), tags$span("⇧"), tags$span(dea_label)),
            tags$div(class = "upload-file", fileInput(dea_id, NULL, accept = c(".csv"))),
            tags$label(class = "upload-zone", onclick = sprintf("$('#%s').trigger('click');", norm_id), tags$span("⇧"), tags$span(norm_label)),
            tags$div(class = "upload-file", fileInput(norm_id, NULL, accept = c(".csv"))),

            tags$details(class = "comparison-collapse",
              tags$summary("Edit groups"),
              tags$div(class = "group-area",
                if (length(groups) == 0) tags$div(class = "empty-state", "Upload normalized file to detect groups.") else
                  lapply(groups, function(g) {
                    key <- paste0(m$id, "::", g)
                    editing <- key %in% transcriptomics_user_group_editing()
                    inp_id <- paste0("tx_user_group_input_", m$id, "__", safe_input_id(g))
                    tags$span(class = "group-chip",
                      tags$span(class = "group-raw-name", g),
                      if (!editing) tags$span(class = "group-display-name", m$group_display[[g]] %||% g) else textInput(inp_id, NULL, m$group_display[[g]] %||% g, width = "170px"),
                      if (!editing) {
                        tags$button(type = "button", class = "icon-button group-edit-button", title = "Edit group name", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'group',action:'edit',module:%s,group:'%s',nonce:Math.random()},{priority:'event'})", m$id, js_string(g)), "✎")
                      } else {
                        tags$button(type = "button", class = "dark-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'group',action:'save',module:%s,group:'%s',value:document.getElementById('%s')?document.getElementById('%s').value:'',nonce:Math.random()},{priority:'event'})", m$id, js_string(g), js_string(inp_id), js_string(inp_id)), "Save")
                      },
                      tags$button(type = "button", class = "icon-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'group',action:'up',module:%s,group:'%s',nonce:Math.random()},{priority:'event'})", m$id, js_string(g)), "↑"),
                      tags$button(type = "button", class = "icon-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'group',action:'down',module:%s,group:'%s',nonce:Math.random()},{priority:'event'})", m$id, js_string(g)), "↓")
                    )
                  })
              )
            ),

            tags$details(class = "comparison-collapse",
              tags$summary("Edit comparisons"),
              tags$div(class = "comparison-area",
                if (length(pairs) == 0) tags$div(class = "empty-state", "No comparisons available yet.") else
                  tags$div(class = "comparison-drop-list",
                    lapply(seq_along(pairs), function(i) {
                      pair <- pairs[[i]]
                      tags$div(class = "comparison-card",
                        tags$span(class = "comparison-drag-handle", as.character(i)),
                        tags$span(class = "comparison-side", m$group_display[[pair[[1]]]] %||% pair[[1]]),
                        tags$span(class = "comparison-vs", "VS"),
                        tags$span(class = "comparison-side", m$group_display[[pair[[2]]]] %||% pair[[2]]),
                        tags$div(class = "comparison-actions",
                          tags$button(type = "button", class = "dark-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'comparison',action:'swap',module:%s,index:%s,nonce:Math.random()},{priority:'event'})", m$id, i), "Swap"),
                          tags$button(type = "button", class = "icon-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'comparison',action:'up',module:%s,index:%s,nonce:Math.random()},{priority:'event'})", m$id, i), "↑"),
                          tags$button(type = "button", class = "icon-button compact-button", onclick = sprintf("Shiny.setInputValue('tx_user_manage_action',{kind:'comparison',action:'down',module:%s,index:%s,nonce:Math.random()},{priority:'event'})", m$id, i), "↓")
                        )
                      )
                    })
                  )
              )
            ),
            if (length(m$warnings) > 0) tags$div(class = "stat-box warning-box", paste(m$warnings, collapse = " | "))
          )
        }),
        actionButton("tx_user_add_module", "＋ Add Module", class = "add-module-button"),
        tags$div(class = "right-actions",
          tags$button(
            id = "tx_user_continue",
            type = "button",
            class = paste("primary-button", if (!isTRUE(transcriptomics_user_modules_valid())) "disabled" else ""),
            onclick = "Shiny.setInputValue('tx_user_continue', Math.random(), {priority:'event'});",
            disabled = if (!isTRUE(transcriptomics_user_modules_valid())) "disabled" else NULL,
            "Continue to Analysis Type"
          )
        )
      )
    )
  }


  transcriptomics_pathway_choices <- function(include_blank = FALSE) {
    paths <- tryCatch(transcriptomics_static_data()$pathway_names, error = function(e) character(0))
    if (isTRUE(include_blank)) {
      c(stats::setNames("", ""), stats::setNames(paths, paths))
    } else {
      stats::setNames(paths, paths)
    }
  }

  analysis_mode_page <- function() {
    tags$section(class = "page page-selection standalone-page",
      tags$div(class = "selection-wrap",
        tags$div(class = "hero-block",
          tags$div(class = "pill", tags$span(class = "spark", "✦"), " Analysis Mode"),
          tags$h1(class = "hero-title", "EasyLipidVis"),
          tags$p(class = "hero-subtitle", "Choose an analysis workflow to begin your lipid data exploration.")
        ),
        tags$div(class = "analysis-grid landing-grid",
          actionButton(
            "lipidomics_mode_btn",
            label = tagList(
              tags$span(class = "analysis-title", "Lipidomics"),
              tags$span(class = "circle-icon landing-icon", tags$img(src = "assets/Landing_lipidomics.png", alt = "Lipidomics", class = "landing-icon-img"))
            ),
            class = "analysis-card blue-card"
          ),
          actionButton(
            "transcriptomics_mode_btn",
            label = tagList(
              tags$span(class = "analysis-title", "Lipid-related Transcriptomics"),
              tags$span(class = "circle-icon landing-icon", tags$img(src = "assets/Landing_transcriptomics.png", alt = "Lipid-related Transcriptomics", class = "landing-icon-img"))
            ),
            class = "analysis-card indigo-card"
          )
        )
      )
    )
  }

  transcriptomics_source_page <- function() {
    tags$section(class = "page page-selection standalone-page",
      tags$div(class = "selection-wrap",
        actionButton("back_analysis_mode", "← Back to Analysis Mode", class = "back-button"),
        tags$div(class = "hero-block",
          tags$div(class = "pill", tags$span(class = "spark", "✦"), " Lipid-related Transcriptomics"),
          tags$h1(class = "hero-title", "Lipid-related Transcriptomics"),
          tags$p(class = "hero-subtitle", "Choose a data source for heatmap visualization of lipid-related pathways.")
        ),
        tags$div(class = "analysis-grid",
          actionButton(
            "transcriptomics_our_data_btn",
            label = tagList(
              tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M4 17h16"/><path d="M7 17V7"/><path d="M12 17V4"/><path d="M17 17v-6"/></svg>')),
              tags$span(class = "analysis-title", "Built-in data"),
              tags$span(class = "analysis-desc", "Use the built-in nephrotoxicity transcriptomics datasets")
            ),
            class = "analysis-card blue-card"
          ),
          actionButton(
            "transcriptomics_your_data_btn",
            label = tagList(
              tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M12 21V9"/><path d="m7 14 5-5 5 5"/><path d="M5 3h14"/></svg>')),
              tags$span(class = "analysis-title", "Your data"),
              tags$span(class = "analysis-desc", "Upload your data for custom transcriptomics analysis")
            ),
            class = "analysis-card indigo-card"
          )
        )
      )
    )
  }

  transcriptomics_config_page <- function() {
    using_upload <- identical(transcriptomics_data_source() %||% "our", "your")
    tags$section(
      class = "page content-page narrow-page standalone-page",
      tags$div(
        class = "transcriptomics-config-actions",
        actionButton(
          "back_transcriptomics_source",
          if (using_upload) "← Back to Upload Data" else "← Back to Choose Data Source",
          class = "back-button"
        ),
        if (!using_upload) {
          downloadButton(
            "download_transcriptomics_workbook",
            label = "Download built-in data",
            class = "primary-button download-button"
          )
        }
      ),
      tags$div(
        class = "page-heading",
        tags$h1("Choose Transcriptomics Analysis Type"),
        tags$p("Select which transcriptomics workflow you want to configure.")
      ),
      tags$div(
        class = "analysis-grid",
          actionButton(
            "transcriptomics_pathway_btn",
            label = tagList(
              tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M6 12h5"/><path d="M13 6h5"/><path d="M13 18h5"/><path d="M11 12a2 2 0 1 1-4 0 2 2 0 0 1 4 0Z"/><path d="M19 6a2 2 0 1 1-4 0 2 2 0 0 1 4 0Z"/><path d="M19 18a2 2 0 1 1-4 0 2 2 0 0 1 4 0Z"/><path d="M11 12c2.4 0 3.2-3.6 4-6"/><path d="M11 12c2.4 0 3.2 3.6 4 6"/></svg>')),
              tags$span(class = "analysis-title", "Lipid-related pathways"),
              tags$span(class = "analysis-desc", "Choose one or two pathways and curate the genes to include")
            ),
            class = "analysis-card blue-card"
          ),
          actionButton(
            "transcriptomics_manual_btn",
            label = tagList(
              tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M4 19h16"/><path d="M8 7h8"/><path d="M8 11h8"/><path d="M8 15h5"/></svg>')),
              tags$span(class = "analysis-title", "Choose genes manually"),
              tags$span(class = "analysis-desc", "Choose one or more genes to include")
            ),
            class = "analysis-card indigo-card"
          )
        )
    )
  }

  transcriptomics_pathway_page <- function() {
    tags$section(
      class = "page content-page narrow-page standalone-page",
      actionButton(
        "back_transcriptomics_config",
        "← Back to Analysis Type",
        class = "back-button"
      ),
      tags$div(
        class = "page-heading",
        tags$h1("Configure Lipid-related Pathways"),
        tags$p("Select one or two pathways and refine the gene list before moving to heatmap generation.")
      ),
      tags$div(
        class = "module-stack",
        tags$div(
          class = "pathway-two-col",
          tags$div(
            class = "config-card",
            tags$h2("Select Pathways"),
            tags$div(style = "display:none;", selectInput("transcriptomics_tissue", "Tissue", c("Kidney", "Liver"), selected = "Kidney")),
            selectizeInput(
              "transcriptomics_pathway1",
              "Pathway 1 (Required)",
              choices = transcriptomics_pathway_choices(FALSE),
              selected = NULL,
              width = "100%",
              options = list(placeholder = "Select a lipid-related pathway")
            ),
            selectizeInput(
              "transcriptomics_pathway2",
              "Pathway 2 (Optional)",
              choices = transcriptomics_pathway_choices(TRUE),
              selected = "",
              width = "100%",
              options = list(placeholder = "Optional second pathway")
            )
          ),
          tags$div(
            class = "config-card",
            uiOutput("transcriptomics_pathway_genes_ui")
          )
        ),
        uiOutput("transcriptomics_pathway_warning_ui"),
        tags$div(
          class = "right-actions",
          actionButton("transcriptomics_continue_heatmap", "Continue to Generate Heatmap", class = "primary-button")
        )
      )
    )
  }

  transcriptomics_manual_page <- function() {
    tags$section(
      class = "page content-page standalone-page",
      actionButton(
        "back_transcriptomics_config",
        "← Back to Analysis Type",
        class = "back-button"
      ),
      tags$div(
        class = "page-heading",
        tags$h1("Configure Manual Gene"),
        tags$p("Build your manual transcriptomics gene list with two options: import from pathway, or type/paste/upload directly.")
      ),
      tags$div(
        class = "module-stack",
        tags$div(
          class = "manual-three-col",
          tags$div(
            class = "config-card",
            tags$h2("Option A: Import from Pathway"),
            tags$p(class = "help-text", "Select one pathway and import its genes into the final list."),
            selectizeInput(
              "transcriptomics_manual_pathway",
              "Pathway",
              choices = transcriptomics_pathway_choices(FALSE),
              selected = NULL,
              width = "100%",
              options = list(placeholder = "Select a pathway to import all its genes")
            ),
            uiOutput("transcriptomics_manual_pathway_genes_ui"),
            actionButton("transcriptomics_manual_add_pathway", "Import selected genes", class = "dark-button full"),
            tags$p(class = "help-text", "Only genes not already represented in the current list will be appended.")
          ),
          tags$div(
            class = "config-card manual-main-card",
            tags$h2("Option B: Type, Paste or Upload"),
            tags$p(class = "help-text", "Type genes, paste a list, or upload a text/CSV file."),
            tags$div(
              class = "manual-file-input",
              fileInput(
                "transcriptomics_manual_file",
                "Upload Gene List (.txt/.csv)",
                multiple = FALSE,
                accept = c("text/csv", "text/comma-separated-values,text/plain", ".csv", ".txt"),
                width = "100%"
              )
            ),
            tags$div(
              class = "manual-add-row",
              tags$div(
                class = "manual-add-input",
                selectizeInput(
                  "transcriptomics_manual_search",
                  "Type Gene (Symbol or Entrez ID)",
                  choices = NULL,
                  multiple = TRUE,
                  width = "100%",
                  options = list(placeholder = "e.g., Acss2 or 311569", create = TRUE, persist = FALSE, maxItems = 1)
                )
              )
            ),
            tags$p(class = "help-text", "This box is for suggestions only. You can type a new gene symbol or Entrez ID and press Enter to add it to the list.")
          ),
          tags$div(
            class = "config-card",
            tags$h2("Final Gene List"),
            tags$p(class = "help-text", "One gene symbol or Entrez ID per line."),
            textAreaInput(
              "transcriptomics_manual_list",
              NULL,
              width = "100%",
              height = "280px",
              placeholder = "One gene symbol or Entrez ID per line",
              resize = "vertical"
            ),
            tags$div(
              class = "right-actions",
              actionButton("transcriptomics_manual_clear", "Clear List", class = "dark-button light")
            )
          )
        ),
        tags$div(
          class = "right-actions",
          actionButton("transcriptomics_manual_continue_heatmap", "Continue to Generate Heatmap", class = "primary-button")
        )
      )
    )
  }

  transcriptomics_heatmap_page <- function() {
    tags$section(
      class = "page content-page heatmap-page standalone-page",
      actionButton("back_transcriptomics_mode_page", "← Back to Configure Analysis", class = "back-button"),
      tags$div(class = "page-heading", tags$h1("Generate Transcriptomics Heatmap")),
      tags$div(
        class = "heatmap-layout",
        tags$aside(
          class = "left-config",
          tags$div(
            class = "heatmap-scroll-settings",
            tags$div(
              class = "config-card",
              tags$h2("1) Layout"),
              if (!identical(transcriptomics_data_source() %||% "our", "your")) {
                selectInput("transcriptomics_heatmap_tissue", "Tissue", c("Kidney", "Liver"), selected = "Kidney")
              } else {
                uiOutput("transcriptomics_heatmap_module_ui")
              },
              checkboxInput("transcriptomics_sig_only", HTML("<strong>Significant genes only</strong>"), FALSE),
              tags$label(
                class = "field-label",
                "FDR threshold",
                numericInput("transcriptomics_fdr_threshold", NULL, 0.05, min = 0, max = 1, step = 0.01, width = "160px")
              ),
              textInput("transcriptomics_heatmap_title", "Heatmap title", value = "", placeholder = "Auto title from selected pathway(s)"),
              checkboxInput("transcriptomics_zscore", HTML("<strong>Z-score scaling</strong>"), TRUE),
              tags$div(class = "help-text", tags$strong("Only uncheck if your data is already scaled.")),
              checkboxInput("transcriptomics_cluster", HTML("<strong>Cluster genes</strong>"), TRUE),
              checkboxInput("transcriptomics_show_sample_names", HTML("<strong>Show sample names</strong>"), FALSE),
              selectInput("transcriptomics_legend_side", HTML("<strong>Legend position</strong>"), c("bottom", "right", "left", "top", "none"), selected = "bottom")
            ),
            tags$div(
              class = "config-card",
              tags$h2("2) Groups and Comparisons"),
              if (!identical(transcriptomics_data_source() %||% "our", "your")) {
                tags$details(
                  class = "comparison-collapse",
                  tags$summary("Edit group names"),
                  tags$div(
                    class = "comparison-area",
                    uiOutput("transcriptomics_group_manage_ui")
                  )
                )
              } else {
                tags$p(class = "help-text", "For Your data, groups and comparisons order/direction are managed in Upload Data.")
              },
              tags$label(class = "field-label", "Comparisons to show"),
              uiOutput("transcriptomics_comparisons_ui")
            ),
            tags$div(
              class = "config-card",
              tags$h2("3) Fonts"),
              tags$div(
                class = "one-col",
                tags$label("Title size", numericInput("transcriptomics_font_title", NULL, 15, min = 6, max = 30)),
                tags$label("Gene labels", numericInput("transcriptomics_font_gene", NULL, 10, min = 5, max = 20)),
                tags$label("Legend title size", numericInput("transcriptomics_font_legend_title", NULL, 13, min = 6, max = 24)),
                tags$label("Legend labels", numericInput("transcriptomics_font_legend_label", NULL, 11, min = 6, max = 20)),
                tags$label("SigMark size", numericInput("transcriptomics_font_sigmark", NULL, 10, min = 4, max = 20))
              )
            ),
            tags$div(
              class = "config-card",
              tags$h2("4) Heatmap Color Ramp"),
              tags$div(
                class = "ramp-grid",
                tags$label("Low", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_col_low", input$transcriptomics_hm_col_low %||% "#2166AC"))),
                tags$label("Mid", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_col_mid", input$transcriptomics_hm_col_mid %||% "#FFFFFF"))),
                tags$label("High", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_col_high", input$transcriptomics_hm_col_high %||% "#B2182B")))
              ),
              tags$div(
                class = "ramp-grid",
                tags$label("Break low", numericInput("transcriptomics_hm_break_low", NULL, -2, step = 0.5)),
                tags$label("Break mid", numericInput("transcriptomics_hm_break_mid", NULL, 0, step = 0.5)),
                tags$label("Break high", numericInput("transcriptomics_hm_break_high", NULL, 2, step = 0.5))
              )
            ),
            tags$div(
              class = "config-card",
              tags$h2("5) FDR Color Ramp"),
              tags$div(
                class = "ramp-grid",
                tags$label("Low", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_fdr_low", input$transcriptomics_hm_fdr_low %||% "#CAB2D6"))),
                tags$label("Mid", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_fdr_mid", input$transcriptomics_hm_fdr_mid %||% "#FFFFFF"))),
                tags$label("High", tags$div(class = "color-pickr-compact", color_pickr_input("transcriptomics_hm_fdr_high", input$transcriptomics_hm_fdr_high %||% "#FDBF6F")))
              )
            ),
          ),
          tags$div(
            class = "config-card",
            tags$h2("6) Export"),
            tags$div(
              class = "heatmap-export-toolbar",
              tags$label(class = "field-label", "DPI"),
              selectInput("transcriptomics_heatmap_dpi", NULL, c("600", "300"), selected = "600", width = "140px")
            ),
            uiOutput("transcriptomics_export_buttons_ui")
          ),
          actionButton("transcriptomics_generate_heatmap", "Generate Heatmap", class = "primary-button full")
        ),
        tags$section(
          class = "preview-card",
          tags$div(
            class = "preview-head",
            tags$h2("Heatmap Preview"),
            tags$div(
              class = "preview-mode-control",
              tags$div(
                class = "preview-mode-inline",
                tags$span(class = "preview-mode-label", "Preview Mode"),
                selectInput(
                  "transcriptomics_preview_mode",
                  NULL,
                  choices = c(
                    "Fit to Panel" = "fit_both",
                    "Fit Width Only" = "fit_width",
                    "Fit Height Only" = "fit_height",
                    "Full Size" = "full_size"
                  ),
                  selected = "fit_both",
                  width = "150px"
                )
              )
            )
          ),
          uiOutput("transcriptomics_preview_panel_ui")
          ,uiOutput("transcriptomics_missing_genes_alert")
        )
      )
    )
  }

  selection_page <- function() {
    tags$section(class = "page page-selection standalone-page",
      tags$div(class = "selection-wrap",
        actionButton("back_analysis_mode", "← Back to Analysis Mode", class = "back-button"),
        tags$div(class = "hero-block",
          tags$div(class = "pill", tags$span(class = "spark", "✦"), " Lipidomics Heatmap Visualizer"),
          tags$h1(class = "hero-title", "EasyLipidVis"),
          tags$p(class = "hero-subtitle", "Streamline analysis, unlock insights, and craft publication-ready visuals.")
        ),
        tags$div(class = "analysis-grid",
          actionButton("two_group_btn", label = tagList(tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M7 7h10"/><path d="M7 17h10"/><path d="M9 5 7 7l2 2"/><path d="m15 15 2 2-2 2"/></svg>')), tags$span(class = "analysis-title", "Two-group Analysis")), class = "analysis-card blue-card"),
          actionButton("multiple_group_btn", label = tagList(tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><circle cx="6" cy="6" r="2"/><circle cx="18" cy="6" r="2"/><circle cx="12" cy="18" r="2"/><path d="M7.5 7.5 11 16"/><path d="m16.5 7.5-3.5 8.5"/><path d="M8 6h8"/></svg>')), tags$span(class = "analysis-title", "Multiple Groups Analysis")), class = "analysis-card indigo-card")
        )
      )
    )
  }

  render_stat_tag <- function(label, value, status = "ok") {
    colors <- switch(status,
      ok = c("#dcfce7", "#166534", "#86efac"),
      warn = c("#fef3c7", "#92400e", "#fcd34d"),
      bad = c("#fee2e2", "#991b1b", "#fca5a5"),
      c("#e0f2fe", "#075985", "#7dd3fc")
    )
    tags$span(
      style = paste0(
        "display:inline-flex;align-items:center;gap:6px;padding:7px 11px;",
        "border-radius:999px;background:", colors[[1]], ";color:", colors[[2]],
        ";border:1px solid ", colors[[3]], ";font-size:13px;font-weight:650;"
      ),
      tags$strong(as.character(value)), if (nzchar(label)) label
    )
  }

  render_module_card <- function(module) {
    upload_id <- paste0("module_file_", module$id)
    name_id <- paste0("module_name_", module$id)
    groups <- module$raw_groups
    stats <- module$stats
    included <- module_included(module)
    upload_label <- if (nzchar(module$file_name)) module$file_name else "Browse to upload data (CSV/TXT/TSV)"
    ordered_groups <- groups
    if (identical(analysis_type(), "two-group") && length(ordered_groups) > 1) {
      display_vals <- vapply(ordered_groups, function(g) {
        tolower(trimws(module$group_display_names[[g]] %||% g))
      }, character(1))
      control_idx <- which(display_vals == "control")
      if (length(control_idx) > 0) {
        ordered_groups <- c(ordered_groups[-control_idx], ordered_groups[control_idx])
      }
    }

    group_inputs <- if (length(ordered_groups) > 0) {
      lapply(seq_along(ordered_groups), function(i) {
        raw_group <- ordered_groups[[i]]
        orig_idx <- match(raw_group, module$raw_groups)
        value <- module$group_display_names[[raw_group]] %||% raw_group
        key <- paste(module$id, orig_idx, sep = "::")
        editing <- key %in% group_name_editing()
        tags$span(class = "group-chip",
          tags$span(class = "group-raw-name", raw_group),
          if (!editing) {
            tags$span(class = "group-display-name", value)
          } else {
            textInput(paste0("group_name_input_", module$id, "_", orig_idx), NULL, value = value, width = "160px")
          },
          if (!editing) {
            actionButton(paste0("edit_group_name_", module$id, "_", orig_idx), "✎", class = "icon-button group-edit-button", title = "Edit group name")
          } else {
            actionButton(paste0("save_group_name_", module$id, "_", orig_idx), "Save", class = "dark-button compact-button")
          }
        )
      })
    } else {
      tags$div(class = "empty-state", "Upload a data file to extract groups for this module.")
    }

    group_count_tags <- NULL
    if (!is.null(stats) && length(stats$sample_counts) > 0) {
      keys <- ordered_groups
      if (length(keys) == 0) keys <- names(stats$sample_counts)
      keys <- keys[keys %in% names(stats$sample_counts)]
      if (length(keys) > 0) {
        group_count_tags <- lapply(keys, function(g) {
          display_name <- module$group_display_names[[g]] %||% g
          render_stat_tag(display_name, as.integer(stats$sample_counts[[g]]), "ok")
        })
      }
    }

    stat_tags <- if (!is.null(stats)) {
      tagList(
        render_stat_tag("Samples", stats$total_samples, "ok"),
        render_stat_tag("Groups", length(groups), if (isTRUE(module$mode_ok)) "ok" else "bad"),
        group_count_tags,
        render_stat_tag("Lipid species", stats$total_lipid_species, "ok"),
        render_stat_tag("Lipid subclasses", stats$total_lipid_subclasses, "ok"),
        render_stat_tag("", paste0(stats$missing_values, " Missing values (", stats$missing_pct, "%)"), if (isTRUE(stats$has_missing)) "bad" else "ok"),
        if (isTRUE(stats$has_blank)) render_stat_tag("Blank", stats$n_blank, "bad"),
        if (isTRUE(stats$has_qc)) render_stat_tag("QC", stats$n_qc, "warn")
      )
    } else if (isTRUE(module$missing_file)) {
      render_stat_tag("Sample data", "Missing file", "warn")
    } else {
      NULL
    }

    saved_pairs <- normalize_comparison_pairs(module$comparison_pairs, groups)
    comparison_pairs <- saved_pairs
    comparison_controls <- if (length(comparison_pairs) > 0) {
      pair_js <- if (length(comparison_pairs) == 0) {
        "[]"
      } else {
        paste0(
          "[",
          paste(vapply(comparison_pairs, function(p) {
            sprintf("['%s','%s']", js_string(p[[1]]), js_string(p[[2]]))
          }, character(1)), collapse = ","),
          "]"
        )
      }
      label_map <- module$group_display_names %||% stats::setNames(character(0), character(0))
      label_keys <- names(label_map)
      label_js <- if (length(label_keys) == 0) {
        "{}"
      } else {
        paste0(
          "{",
          paste(vapply(label_keys, function(k) {
            sprintf("'%s':'%s'", js_string(k), js_string(label_map[[k]] %||% k))
          }, character(1)), collapse = ","),
          "}"
        )
      }
      tags$details(
        class = "comparison-collapse",
        ontoggle = sprintf(
          "window.elvCmpToggle('%s', this.open);",
          js_string(module$id)
        ),
        tags$summary("Edit Comparisons"),
        tags$div(
          class = "comparison-area",
          tags$p(class = "help-text", "Use Swap to change direction (A vs B <-> B vs A). Use ↑/↓ to change comparison order."),
          tags$div(
            class = "right-actions",
            style = "margin-bottom:6px;",
            tags$button(
              type = "button",
              class = "dark-button compact-button",
              onclick = sprintf(
                "window.elvCmpSave('%s');",
                js_string(module$id)
              ),
              "Save"
            )
          ),
          tags$div(
            class = "comparison-drop-list",
            lapply(seq_along(comparison_pairs), function(i) {
              pair <- comparison_pairs[[i]]
              left <- module_display_group(module, pair[[1]])
              right <- module_display_group(module, pair[[2]])
              tags$div(
                class = "comparison-card",
                tags$span(id = sprintf("cmp_no_%s_%s", module$id, i), class = "comparison-drag-handle", as.character(i)),
                tags$span(id = sprintf("cmp_left_%s_%s", module$id, i), class = "comparison-side", left),
                tags$span(class = "comparison-vs", "VS"),
                tags$span(id = sprintf("cmp_right_%s_%s", module$id, i), class = "comparison-side", right),
                tags$div(
                  class = "comparison-actions",
                  tags$button(
                    type = "button",
                    class = "dark-button compact-button",
                    onclick = sprintf(
                      "window.elvCmpSwap('%s', %s);",
                      js_string(module$id),
                      i
                    ),
                    "Swap"
                  ),
                  if (length(comparison_pairs) > 1) {
                    tagList(
                      tags$button(
                        type = "button",
                        class = "icon-button compact-button",
                        onclick = sprintf(
                          "window.elvCmpMove('%s', %s, 'up');",
                          js_string(module$id),
                          i
                        ),
                        "↑"
                      ),
                      tags$button(
                        type = "button",
                        class = "icon-button compact-button",
                        onclick = sprintf(
                          "window.elvCmpMove('%s', %s, 'down');",
                          js_string(module$id),
                          i
                        ),
                        "↓"
                      )
                    )
                  }
                )
              )
            })
          ),
          tags$script(HTML(sprintf("window.elvCmpInit('%s', %s, %s);", js_string(module$id), pair_js, label_js)))
        )
      )
    } else {
      tags$div(class = "empty-state", "Upload a valid module with at least two groups to configure comparisons.")
    }

    tags$article(class = paste("module-card", if (!included) "excluded-module" else ""),
      tags$div(class = "module-title-row",
        textInput(name_id, label = NULL, value = module$name, placeholder = "Name of module"),
        actionButton(paste0("delete_module_", module$id), "✕", class = "icon-button danger")
      ),
      tags$label(class = "upload-zone", onclick = sprintf("$('#%s').trigger('click');", upload_id),
        tags$span("⇧"), tags$span(upload_label)
      ),
      tags$div(class = "upload-file", fileInput(upload_id, NULL, accept = c(".csv", ".txt", ".tsv"))),
      tags$div(class = "group-area",
        tags$div(class = "small-strong", paste("Groups detected:", length(groups))),
        tags$div(class = "chip-row", group_inputs),
        tags$div(class = "chip-row stat-chip-row", stat_tags),
        if (length(module$warnings) > 0) tags$div(class = "stat-box warning-box",
          tags$strong("Warnings: "), paste(module$warnings, collapse = " ")
        ),
        comparison_controls
      ),
      tags$div(
        class = "module-footer",
        actionButton(
          paste0("toggle_module_included_", module$id),
          if (included) "Included" else "Excluded",
          class = paste("include-toggle-button", if (!included) "excluded" else ""),
          title = if (included) "Exclude this module from downstream analysis without deleting it." else "Include this module in downstream analysis."
        )
      )
    )
  }

  upload_page <- function() {
    current_modules <- modules()
    continue_btn <- tags$button(
      id = "continue_upload",
      type = "button",
      class = paste("primary-button", if (!isTRUE(can_continue_upload())) "disabled" else ""),
      onclick = "Shiny.setInputValue('continue_upload', Math.random(), {priority:'event'});",
      "Continue to Analysis"
    )
    if (!isTRUE(can_continue_upload())) {
      continue_btn <- tagAppendAttributes(continue_btn, disabled = "disabled",
        title = "Upload at least one valid module and fix blocking warnings.")
    }

    tags$section(class = "page content-page standalone-page",
      actionButton("back_selection", "← Back to Analysis Selection", class = "back-button"),
      tags$div(class = "page-heading split-heading",
        tags$div(
          tags$h1("Upload Dataset"),
          tags$p("Please ensure your data is lipid-annotated, normalized, and free of missing values before uploading."),
          tags$p("Analysis Type: ", tags$strong(ifelse(identical(analysis_type(), "two-group"), "Two-group Analysis", "Multiple Groups Analysis")))
        ),
        actionButton("load_sample", "✦ Or explore the app using our data", class = "gradient-button")
      ),
      tags$div(class = "module-stack",
        if (length(current_modules) == 0) tags$div(class = "empty-state", "No module uploaded yet. Add a module or explore the app using our data."),
        lapply(current_modules, render_module_card),
        actionButton("add_module", "＋ Add Module", class = "add-module-button"),
        tags$div(class = "right-actions", continue_btn)
      )
    )
  }

  subclass_status_table <- function() {
    status <- subclass_status_df()
    if (nrow(status) == 0) {
      return(tags$div(class = "empty-state", "No lipid species subclasses were detected in the uploaded modules."))
    }
    modules_in_order <- unique(status$Module)
    tags$div(
      class = "subclass-status-stack",
      lapply(modules_in_order, function(mod) {
        mod_df <- status[status$Module == mod, , drop = FALSE]
        tags$div(
          class = "subclass-status-module",
          tags$div(
            class = "subclass-status-title",
            mod
          ),
          tags$table(
            tags$thead(tags$tr(
              tags$th("Subclass"),
              tags$th("Species Count"),
              tags$th("Status")
            )),
            tags$tbody(lapply(seq_len(nrow(mod_df)), function(i) {
              included <- identical(mod_df$Status[[i]], "Included")
              tags$tr(
                tags$td(mod_df$Subclass[[i]]),
                tags$td(mod_df$Species_Count[[i]]),
                tags$td(tags$span(class = paste("status", if (included) "ok" else "no"), mod_df$Status[[i]]))
              )
            }))
          )
        )
      })
    )
  }

  aggregated_module_warning_box <- function(mode = c("species", "subclass")) {
    mode <- match.arg(mode)
    nms <- aggregated_subclass_module_names()
    if (length(nms) == 0) return(NULL)
    msg <- if (identical(mode, "species")) {
      paste0(
        "Already aggregated subclass-level module(s) will be skipped for species analysis: ",
        paste(nms, collapse = ", "), "."
      )
    } else {
      paste0(
        "Already aggregated subclass-level module(s) will be used directly without aggregating again: ",
        paste(nms, collapse = ", "), "."
      )
    }
    tags$div(class = "stat-box warning-box", tags$strong("Warning: "), msg)
  }

  analysis_level_page <- function() {
    selected <- analysis_level()
    subclass_config <- NULL
    species_continue <- NULL

    if (identical(selected, "species")) {
      agg_names <- aggregated_subclass_module_names()
      species_label <- if (length(agg_names) > 0) {
        "Continue with Species Analysis with other modules"
      } else {
        "Continue with Species Analysis"
      }
      species_continue <- tags$div(
        class = "analysis-level-actions",
        aggregated_module_warning_box("species"),
        tags$div(
          class = "right-actions",
          actionButton("continue_species", species_label, class = "primary-button indigo")
        )
      )
    }

    if (identical(selected, "subclass")) {
      min_species <- min_species_applied()
      applied_species <- min_species_applied()
      subclass_config <- tags$div(
        class = "config-card",
        tags$h3("Subclass Inclusion Criteria"),
        tags$label(class = "field-label", "Select minimum lipid species for an eligible subclass to be included"),
        tags$div(
          class = "min-species-controls",
          numericInput("min_species", NULL, value = min_species, min = 1, width = "160px"),
          actionButton("apply_min_species", "Apply", class = "dark-button")
        ),
        tags$p(class = "help-text", paste0("Subclasses with fewer than ", applied_species, " species will be excluded.")),
        tags$p(class = "help-text", "A lipid subclass feature is generated as the sum of the intensities of all species feature within that subclass."),
        aggregated_module_warning_box("subclass"),
        tags$div(
          class = "table-card",
          tags$h4(class = "subclass-table-title", "Subclass Status by Module"),
          subclass_status_table()
        ),
        tags$div(
          class = "right-actions",
          downloadButton("download_subclass", "Aggregated Subclass", class = "success-button"),
          actionButton("continue_subclass", "Continue with Subclass Analysis", class = "primary-button indigo")
        )
      )
    }

    tags$section(
      class = "page content-page standalone-page",
      actionButton("back_upload", "← Back to Upload Dataset", class = "back-button"),
      tags$div(class = "page-heading", tags$h1("Analysis Level")),
      tags$div(
        class = "analysis-grid",
        actionButton(
          "species_btn",
          label = tagList(
            tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><circle cx="6" cy="12" r="2.2"/><circle cx="12" cy="7" r="2.2"/><circle cx="18" cy="12" r="2.2"/><circle cx="12" cy="17" r="2.2"/><path d="M7.8 11L10.2 8.7"/><path d="M13.8 8.7 16.2 11"/><path d="M16.2 13 13.8 15.3"/><path d="M10.2 15.3 7.8 13"/></svg>')),
            tags$span(class = "analysis-title", "Lipid Species"),
            tags$span(class = "analysis-desc", "Detailed analysis at the individual lipid species level")
          ),
          class = paste("analysis-card blue-card", if (identical(selected, "species")) "selected" else "")
        ),
        actionButton(
          "subclass_btn",
          label = tagList(
            tags$span(class = "circle-icon", HTML('<svg viewBox="0 0 24 24"><path d="M4 7.5 12 4l8 3.5L12 11z"/><path d="m4 12 8 3.5 8-3.5"/><path d="m4 16.5 8 3.5 8-3.5"/></svg>')),
            tags$span(class = "analysis-title", "Lipid Subclass"),
            tags$span(class = "analysis-desc", "Grouped analysis at the lipid subclass level")
          ),
          class = paste("analysis-card indigo-card", if (identical(selected, "subclass")) "selected" else "")
        )
      ),
      species_continue,
      subclass_config
    )
  }

  output$two_label <- renderUI(if (isTRUE(input$two_adjust)) "Adjusted P-value threshold" else "P-value threshold")
  output$anova_label <- renderUI(if (isTRUE(input$anova_adjust)) "Adjusted P-value threshold" else "P-value threshold")
  output$posthoc_label <- renderUI(if (isTRUE(input$posthoc_adjust)) "Adjusted P-value threshold" else "P-value threshold")

  statistical_page <- function() {
    s <- stat_ui_settings_for_render()
    tags$section(
      class = "page content-page narrow-page standalone-page",
      actionButton("back_analysis_level", "← Back to Analysis Level", class = "back-button"),
      tags$div(class = "page-heading", tags$h1("Statistical Analysis")),
      tags$div(
        class = "settings-card",
        tags$h2(tags$span(class = "gear", "⚙"), " Settings"),
        checkboxInput("log2", "Perform log2 transformation", isTRUE(s$log2)),
        if (identical(analysis_type(), "two-group")) {
          tags$div(
            class = "method-box",
            tags$div(
              class = "inline-controls",
              tags$label(
                tags$span("Two-group test method"),
                selectInput(
                  "two_method",
                  NULL,
                  c("Student's t-test", "Welch's t-test", "Mann-Whitney U", "Paired t-test", "Wilcoxon Signed-Rank"),
                  selected = s$two_method,
                  width = "300px"
                )
              ),
              shinyWidgets::prettySwitch("two_adjust", "Adjusted P-value", value = isTRUE(s$two_adjust), status = "primary"),
              tags$label(tags$span(uiOutput("two_label")), textInput("two_p", NULL, s$two_p, width = "160px"))
            )
          )
        } else {
          tags$div(
            class = "method-box",
            tags$div(class = "section-label", "ANOVA Analysis"),
            tags$div(
              class = "inline-controls",
              tags$label(
                tags$span("Method"),
                selectInput("anova_method", NULL, c("One-way ANOVA"), selected = s$anova_method, width = "260px")
              ),
              shinyWidgets::prettySwitch("anova_adjust", "Adjusted P-value", value = isTRUE(s$anova_adjust), status = "primary"),
              tags$label(tags$span(uiOutput("anova_label")), textInput("anova_p", NULL, s$anova_p, width = "160px"))
            ),
            tags$div(class = "section-label", "Post-hoc Analysis"),
            tags$div(
              class = "inline-controls",
              tags$label(
                tags$span("Method"),
                selectInput("posthoc_method", NULL, c("Tukey's HSD", "Fisher's LSD"), selected = s$posthoc_method, width = "260px")
              ),
              shinyWidgets::prettySwitch("posthoc_adjust", "Adjusted P-value", value = isTRUE(s$posthoc_adjust), status = "primary"),
              tags$label(tags$span(uiOutput("posthoc_label")), textInput("posthoc_p", NULL, s$posthoc_p, width = "160px"))
            )
          )
        },
        tags$div(
          class = "wrap-actions",
          style = "display:flex;justify-content:flex-start;margin-top:18px;",
          actionButton("conduct_stats", "Conduct Analyses", class = "primary-button indigo")
        )
      ),
      tags$div(
        class = "right-actions wrap-actions",
        downloadButton("download_stats_results", "Results", class = "dark-button"),
        downloadButton("download_stats_settings", "Settings", class = "dark-button light"),
        actionButton("continue_stats", "Continue to Generate Heatmap", class = "primary-button indigo")
      )
    )
  }

  map_sample_groups <- function(result_entry, module_list = NULL) {
    if (is.null(result_entry$norm_mat)) {
      stop("Cannot resolve sample groups without normalized matrix.", call. = FALSE)
    }
    sample_ids <- colnames(result_entry$norm_mat)
    module_list <- module_list %||% isolate(modules())
    module_obj <- Filter(function(m) identical(m$name, result_entry$module), module_list)
    if (length(module_obj) == 0) stop("Cannot resolve module for selected heatmap.", call. = FALSE)
    raw <- extract_peak_table_matrix(module_obj[[1]]$path)
    raw_samples <- rownames(raw$data)
    raw_cls <- as.character(raw$cls)
    idx <- match(sample_ids, raw_samples)
    grp <- raw_cls[idx]
    grp[is.na(grp) | !nzchar(grp)] <- "Unknown"
    grp
  }

  order_groups_for_heatmap <- function(groups, result_entry = NULL) {
    groups <- unique(as.character(groups %||% character(0)))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    if (length(groups) <= 1) return(groups)
    canon <- tolower(trimws(groups))

    if (!is.null(result_entry) && identical(result_entry$test, "ttest")) {
      control_idx <- which(canon == "control")
      if (length(control_idx) > 0) {
        keep <- setdiff(seq_along(groups), control_idx[1])
        return(c(groups[keep], groups[control_idx[1]]))
      }
      return(groups)
    }

    rank_one <- function(x) {
      if (x == "high dose") return(1L)
      if (x == "low dose") return(2L)
      if (x == "control") return(3L)
      4L
    }
    ranks <- vapply(canon, rank_one, integer(1))
    groups[order(ranks, seq_along(groups))]
  }

  build_heatmap_fdr_list <- function(result_entry) {
    feat_order <- rownames(result_entry$norm_mat)
    if (is.null(feat_order) || length(feat_order) == 0) return(NULL)
    sig_mat <- result_entry$sig_mat

    cmp_pairs <- comparison_pairs_for_result(result_entry)
    if (length(cmp_pairs) == 0) return(NULL)
    cmp_names <- vapply(cmp_pairs, comparison_label, character(1))

    if (identical(result_entry$test, "ttest")) {
      comp_name <- cmp_names[[1]] %||% "Group 1 vs Group 2"
      df <- data.frame(feature_id = feat_order, fdr = 1, stringsAsFactors = FALSE)
      if (is.null(sig_mat) || nrow(sig_mat) == 0) return(stats::setNames(list(df), comp_name))
      col_pick <- if (isTRUE(input$two_adjust)) "FDR" else "p.value"
      if (!(col_pick %in% colnames(sig_mat))) return(stats::setNames(list(df), comp_name))
      df$fdr[match(rownames(sig_mat), df$feature_id)] <- as.numeric(sig_mat[, col_pick])
      return(stats::setNames(list(df), comp_name))
    }


    out <- stats::setNames(vector("list", length(cmp_names)), cmp_names)
    for (nm in cmp_names) {
      out[[nm]] <- data.frame(feature_id = feat_order, fdr = 1, stringsAsFactors = FALSE)
    }

    if (is.null(sig_mat) || nrow(sig_mat) == 0) return(out)

    posthoc_idx <- grep("Tukey|Fisher", colnames(sig_mat), ignore.case = TRUE)
    if (length(posthoc_idx) == 0) return(out)
    posthoc_col <- as.character(sig_mat[, posthoc_idx[1]])
    posthoc_col[is.na(posthoc_col)] <- ""

    cmp_token_map <- stats::setNames(lapply(cmp_pairs, function(pair) {
      pair <- trimws(as.character(pair %||% character(0)))
      if (length(pair) != 2 || any(!nzchar(pair))) return(character(0))
      c(
        paste0(pair[[1]], "-", pair[[2]]),
        paste0(pair[[2]], "-", pair[[1]])
      )
    }), cmp_names)

    for (i in seq_len(nrow(sig_mat))) {
      feature_id <- rownames(sig_mat)[i]
      tokens <- trimws(unlist(strsplit(posthoc_col[i], ";", fixed = TRUE)))
      tokens <- tokens[!is.na(tokens) & nzchar(tokens)]
      if (length(tokens) == 0) next
      for (nm in names(out)) {
        candidates <- cmp_token_map[[nm]] %||% character(0)
        if (length(candidates) == 0 || !any(candidates %in% tokens)) next
        ridx <- match(feature_id, out[[nm]]$feature_id)
        if (!is.na(ridx)) out[[nm]]$fdr[ridx] <- 0.001
      }
    }
    out
  }

  subclass_abbrev_choices_for_entry <- function(result_entry) {
    if (is.null(result_entry$norm_mat)) return(c("All subclasses"))
    feat <- rownames(result_entry$norm_mat)
    if (is.null(feat) || length(feat) == 0) return(c("All subclasses"))
    if (is.null(feat) || length(feat) == 0) return(c("All subclasses"))
    if (is.null(feat) || length(feat) == 0) return(c("All subclasses"))
    mapping <- tryCatch(classify_species_df(feat), error = function(e) NULL)
    if (is.null(mapping) || nrow(mapping) == 0) return(c("All subclasses"))
    abb <- unique(mapping$Abbreviation[mapping$Lipid_Class != "Unknown" & !is.na(mapping$Abbreviation) & nzchar(mapping$Abbreviation)])
    abb <- sort(abb)
    c("All subclasses", abb)
  }

  safe_input_id <- function(x) {
    gsub("[^A-Za-z0-9_]", "_", x %||% "")
  }

  js_string <- function(x) {
    gsub("'", "\\\\'", gsub("\\\\", "\\\\\\\\", as.character(x %||% ""), fixed = TRUE), fixed = TRUE)
  }

  heatmap_group_palette <- c("#2563eb", "#f59e0b", "#059669", "#dc2626", "#7c3aed", "#0891b2")

  color_pickr_input <- function(input_id, selected, width = "100%", position = "bottom-middle") {
    shinyWidgets::colorPickr(
      inputId = input_id,
      label = NULL,
      selected = selected,
      theme = "classic",
      update = "change",
      position = position,
      width = width,
      pickr_width = "260px",
      preview = TRUE,
      hue = TRUE,
      opacity = FALSE,
      useAsButton = TRUE,
      interaction = list(
        hex = TRUE,
        rgba = TRUE,
        hsla = FALSE,
        hsva = TRUE,
        cmyk = FALSE,
        input = TRUE,
        clear = FALSE,
        save = FALSE
      )
    )
  }

  resolve_group_colors <- function(groups) {
    groups <- as.character(groups %||% character(0))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    if (length(groups) == 0) return(stats::setNames(character(0), character(0)))
    stored <- hm_group_colors()
    pal <- rep(heatmap_group_palette, length.out = length(groups))
    cols <- vapply(seq_along(groups), function(i) {
      g <- groups[[i]]
      old <- stored[[g]]
      if (!is.null(old) && nzchar(old)) return(old)
      cid <- paste0("hm_group_color__", hm_group_color_token(), "__", safe_input_id(g))
      val <- input[[cid]]
      if (!is.null(val) && nzchar(val)) return(val)
      pal[[i]]
    }, character(1))
    stats::setNames(cols, groups)
  }

  selected_module_keys <- reactive({
    res <- stat_results()
    all_keys <- names(res)
    init_key <- heatmap_init_module()
    if (isTRUE(heatmap_resetting()) && length(init_key) > 0 && init_key[[1]] %in% all_keys) {
      return(init_key[[1]])
    }
    sel <- input$module_show %||% character(0)
    sel <- sel[sel %in% all_keys]
    sel
  })

  selected_group_compatibility <- reactive({
    keys <- selected_module_keys()
    res <- stat_results()
    if (length(keys) == 0) return(list(compatible = TRUE, groups = character(0), key = NULL))
    group_sets <- lapply(keys, function(k) {
      entry <- res[[k]]
      grp <- tryCatch(unique(map_sample_groups(entry)), error = function(e) character(0))
      sort(grp[!is.na(grp) & nzchar(grp)])
    })
    ref <- group_sets[[1]]
    compatible <- length(keys) <= 1 || all(vapply(group_sets, function(x) identical(x, ref), logical(1)))
    list(compatible = compatible, groups = ref, key = keys[[1]])
  })

  heatmap_group_controls_enabled <- reactive({
    info <- selected_group_compatibility()
    isTRUE(info$compatible) && length(info$groups) > 0
  })

  sigmark_state_key <- function(keys) {
    if (length(keys) == 1) keys[[1]] else "__COMMON__"
  }

  output$subclass_show_ui <- renderUI({
    req(identical(analysis_level(), "species"))
    res <- stat_results()
    keys <- selected_module_keys()
    if (length(keys) != 1) {
      if (length(keys) == 0) return(selectInput("subclass_show", NULL, choices = c("All subclasses"), selected = "All subclasses", width = "280px"))
      return(tagList(lapply(keys, function(k) {
        entry <- res[[k]]
        choices <- if (is.null(entry)) c("All subclasses") else subclass_abbrev_choices_for_entry(entry)
        sid <- paste0("subclass_show__", safe_input_id(k))
        tags$div(
          class = "subclass-picker-row",
          tags$label(class = "field-label", k),
          selectInput(sid, NULL, choices = choices, selected = "All subclasses", width = "280px")
        )
      })))
    }
    key <- keys[[1]] %||% ""
    entry <- res[[key]]
    choices <- if (is.null(entry)) c("All subclasses") else subclass_abbrev_choices_for_entry(entry)
    selectInput("subclass_show", NULL, choices = choices, selected = "All subclasses", width = "280px")
  })

  output$heatmap_group_rows <- renderUI({
    if (!isTRUE(heatmap_group_controls_enabled())) {
      return(tags$div(
        class = "empty-state",
        "Modules do not have compatible groups. Group order and colors will use module defaults."
      ))
    }
    groups <- hm_group_order()
    cols <- hm_group_colors()
    color_token <- hm_group_color_token()
    if (length(groups) == 0) return(tags$div(class = "empty-state", "Select module to load groups."))
    tags$div(
      class = "group-area",
      lapply(seq_along(groups), function(i) {
        g <- groups[[i]]
        sid <- safe_input_id(g)
        color_id <- paste0("hm_group_color__", color_token, "__", sid)
        tags$div(
          class = "order-row",
          tags$div(class = "order-index", i),
          tags$b(g),
          tags$button(
            type = "button",
            class = "icon-button compact-button",
            onclick = sprintf(
              "Shiny.setInputValue('hm_group_move', {token:%s, group:'%s', dir:'up', nonce:Math.random()}, {priority:'event'})",
              color_token,
              js_string(g)
            ),
            "↑"
          ),
          tags$button(
            type = "button",
            class = "icon-button compact-button",
            onclick = sprintf(
              "Shiny.setInputValue('hm_group_move', {token:%s, group:'%s', dir:'down', nonce:Math.random()}, {priority:'event'})",
              color_token,
              js_string(g)
            ),
            "↓"
          ),
          tags$div(
            class = "color-pickr-compact",
            color_pickr_input(color_id, cols[[g]] %||% "#94a3b8", width = "46px", position = "left-middle")
          )
        )
      })
    )
  })

  observe({
    groups <- hm_group_order()
    if (length(groups) == 0) return()
    color_token <- hm_group_color_token()
    known <- hm_group_controls_registered()
    for (g in groups) {
      sid <- safe_input_id(g)
      control_key <- paste0(color_token, "__", sid)
      if (control_key %in% known) next
      local({
        group_local <- g
        sid_local <- sid
        token_local <- color_token
        color_id <- paste0("hm_group_color__", token_local, "__", sid_local)
        observeEvent(input[[color_id]], {
          if (!identical(token_local, isolate(hm_group_color_token()))) return()
          val <- input[[color_id]]
          if (is.null(val) || !nzchar(val)) return()
          cols <- hm_group_colors()
          cols[[group_local]] <- val
          hm_group_colors(cols)
        }, ignoreInit = TRUE)
      })
      known <- c(known, control_key)
    }
    hm_group_controls_registered(unique(known))
  })

  observeEvent(input$hm_group_move, {
    move <- input$hm_group_move
    if (is.null(move$token) || !identical(as.integer(move$token), isolate(hm_group_color_token()))) return()
    group <- as.character(move$group %||% "")
    dir <- as.character(move$dir %||% "")
    if (!nzchar(group) || !(dir %in% c("up", "down"))) return()
    ord <- hm_group_order()
    idx <- match(group, ord)
    if (is.na(idx)) return()
    if (identical(dir, "up") && idx > 1) {
      ord[c(idx - 1, idx)] <- ord[c(idx, idx - 1)]
      hm_group_order(ord)
    } else if (identical(dir, "down") && idx < length(ord)) {
      ord[c(idx, idx + 1)] <- ord[c(idx + 1, idx)]
      hm_group_order(ord)
    }
  }, ignoreInit = TRUE)

  comparison_choices_for_entry <- function(result_entry) {
    if (is.null(result_entry)) return(character(0))
    pairs <- comparison_pairs_for_result(result_entry)
    if (length(pairs) == 0) return(character(0))
    vapply(pairs, comparison_label, character(1))
  }

  sigmark_selection_by_module <- reactiveVal(list())
  sigmark_none_selected <- "__NONE_SELECTED__"
  heatmap_resetting <- reactiveVal(FALSE)
  heatmap_force_default_sigmark <- reactiveVal(FALSE)

  sigmark_input_id <- function() {
    paste0("sigmark_show__", hm_sigmark_token())
  }

  heatmap_title_input_id <- function(key) {
    paste0("hm_title__", hm_title_token(), "__", safe_input_id(key))
  }

  reset_heatmap_state <- function(clear_result = TRUE) {
    if (isTRUE(clear_result)) {
      heatmap_result(NULL)
    }
    heatmap_autogen_pending(FALSE)
    hm_group_order(character(0))
    hm_group_colors(list())
    hm_group_controls_registered(character(0))
    hm_stack_order(character(0))
    hm_group_color_token(isolate(hm_group_color_token()) + 1L)
    hm_sigmark_token(isolate(hm_sigmark_token()) + 1L)
    hm_title_token(isolate(hm_title_token()) + 1L)
    sigmark_selection_by_module(list())
    heatmap_init_module(character(0))
    heatmap_force_default_sigmark(FALSE)
    invisible(NULL)
  }

  reset_generate_heatmap_inputs <- function(results = NULL) {
    heatmap_resetting(TRUE)
    hm_group_color_token(isolate(hm_group_color_token()) + 1L)
    hm_sigmark_token(isolate(hm_sigmark_token()) + 1L)
    hm_title_token(isolate(hm_title_token()) + 1L)
    results <- results %||% isolate(stat_results())
    res_names <- names(results)
    init_key <- if (length(res_names) > 0) res_names[[1]] else character(0)
    heatmap_init_module(init_key)
    heatmap_force_default_sigmark(TRUE)

    shinyWidgets::updatePickerInput(
      session,
      "module_show",
      choices = res_names,
      selected = init_key
    )
    updateSelectInput(session, "stack_layout_mode", selected = "auto")
    updateSelectInput(session, "stack_fill_direction", selected = "row")
    updateSelectInput(session, "stack_grid_rows", selected = "1")
    updateNumericInput(session, "stack_space_x", value = 8)
    updateNumericInput(session, "stack_space_y", value = 8)
    updateCheckboxInput(session, "canvas_border", value = TRUE)
    updateCheckboxInput(session, "significant_only", value = FALSE)
    updateCheckboxInput(session, "zscore", value = TRUE)
    updateCheckboxInput(session, "cluster", value = TRUE)
    updateCheckboxInput(session, "sample_names", value = FALSE)
    updateCheckboxInput(session, "space_between_groups", value = TRUE)
    updateNumericInput(session, "hm_break_low", value = -2)
    updateNumericInput(session, "hm_break_mid", value = 0)
    updateNumericInput(session, "hm_break_high", value = 2)
    updateNumericInput(session, "hm_font_title", value = 14)
    updateNumericInput(session, "hm_font_feature", value = 10)
    updateNumericInput(session, "hm_font_legend_label", value = 11)
    updateNumericInput(session, "hm_font_legend_title", value = 13)
    updateNumericInput(session, "hm_font_sigmark", value = 10)
    updateSelectInput(session, "legend_side", selected = "bottom")
    updateSelectInput(session, "heatmap_dpi", selected = "600")

    shinyWidgets::updateColorPickr(session, "hm_col_low", value = "#2166AC")
    shinyWidgets::updateColorPickr(session, "hm_col_mid", value = "#FFFFFF")
    shinyWidgets::updateColorPickr(session, "hm_col_high", value = "#B2182B")
    shinyWidgets::updateColorPickr(session, "hm_fdr_low", value = "#CAB2D6")
    shinyWidgets::updateColorPickr(session, "hm_fdr_mid", value = "#FFFFFF")
    shinyWidgets::updateColorPickr(session, "hm_fdr_high", value = "#FDBF6F")

    if (length(init_key) > 0) {
      sync_heatmap_group_state(init_key, results = results, colors = list())
      entry <- results[[init_key]]
      comps <- comparison_choices_for_entry(entry)
      sigmark_selection_by_module(stats::setNames(list(comps, comps), c(init_key, "__COMMON__")))
    } else {
      sync_heatmap_group_state(character(0), results = results, colors = list())
      sigmark_selection_by_module(list())
      }
    session$onFlushed(function() {
      if (length(init_key) > 0) {
        sigmark_state <- isolate(sigmark_selection_by_module())
        shinyWidgets::updatePickerInput(session, paste0("sigmark_show__", isolate(hm_sigmark_token())), selected = sigmark_state[[init_key]] %||% character(0))
        sync_heatmap_group_state(init_key, results = results, colors = isolate(hm_group_colors()))
      }
      heatmap_resetting(FALSE)
    }, once = TRUE)
    invisible(NULL)
  }

  initialize_heatmap_picker <- function() {
    res <- isolate(stat_results())
    res_names <- names(res)
    if (length(res_names) == 0) return(invisible(NULL))
    reset_generate_heatmap_inputs(results = res)
    invisible(NULL)
  }

  observe({
    if (isTRUE(heatmap_resetting())) return()
    keys <- selected_module_keys()
    if (length(keys) == 0) return()
    if (length(keys) > 1 && !isTRUE(selected_group_compatibility()$compatible)) return()
    state_key <- sigmark_state_key(keys)
    key <- keys[[1]]
    id <- sigmark_input_id()
    sel <- input[[id]]
    st <- sigmark_selection_by_module()
    comps <- comparison_choices_for_entry(stat_results()[[key]])
    if (length(comps) > 0 && length(sel) > 0 && !any(sel %in% comps)) {
      st[[state_key]] <- comps
      sigmark_selection_by_module(st)
      shinyWidgets::updatePickerInput(session, id, choices = comps, selected = comps)
      return()
    }
    st[[state_key]] <- if (is.null(sel) || length(sel) == 0) sigmark_none_selected else comps[comps %in% sel]
    sigmark_selection_by_module(st)
  })

  output$sigmark_show_ui <- renderUI({
    keys <- selected_module_keys()
    if (length(keys) == 0) return(NULL)
    if (length(keys) > 1 && !isTRUE(selected_group_compatibility()$compatible)) {
      return(tags$div(
        class = "empty-state",
        "Modules do not have compatible groups. All comparisons will be shown."
      ))
    }
    state_key <- sigmark_state_key(keys)
    key <- keys[[1]]
    entry <- stat_results()[[key]]
    comps <- comparison_choices_for_entry(entry)
    if (length(comps) == 0) return(tags$div(class = "empty-state", "No SigMark comparison available."))
    st <- sigmark_selection_by_module()
    saved <- st[[state_key]]
    if (identical(saved, sigmark_none_selected)) {
      sel <- character(0)
    } else if (!is.null(saved)) {
      sel <- comps[comps %in% saved]
    } else {
      sel <- comps
    }
    shinyWidgets::pickerInput(
      sigmark_input_id(),
      NULL,
      choices = comps,
      selected = sel,
      multiple = TRUE,
      width = "280px",
      options = list(
        `actions-box` = TRUE,
        `selected-text-format` = "count > 2",
        size = 8
      )
    )
  })

  output$hm_title_ui <- renderUI({
    keys <- resolve_heatmap_keys()
    if (length(keys) == 0) {
      return(tags$div(class = "empty-state", "Select module to edit heatmap title."))
    }
    tags$div(
      class = "group-area",
      lapply(keys, function(k) {
        tags$div(
          class = "subclass-picker-row",
          tags$label(class = "field-label", k),
          textInput(heatmap_title_input_id(k), NULL, value = "", placeholder = paste0("Auto title: ", k), width = "280px")
        )
      })
    )
  })

  resolve_heatmap_keys <- reactive({
    keys <- selected_module_keys()
    ord <- hm_stack_order()
    if (length(ord) > 0) {
      ord <- ord[ord %in% keys]
      keys <- c(ord, setdiff(keys, ord))
    }
    keys
  })

  output$stack_order_rows <- renderUI({
    keys <- resolve_heatmap_keys()
    if (length(keys) <= 1) return(tags$div(class = "empty-state", "Select at least 2 modules to reorder."))
    tags$div(
      class = "group-area",
      lapply(seq_along(keys), function(i) {
        k <- keys[[i]]
        sid <- safe_input_id(k)
        tags$div(
          class = "order-row",
          tags$div(class = "order-index", i),
          tags$b(k),
          tags$button(
            type = "button",
            class = "icon-button compact-button",
            onclick = sprintf(
              "Shiny.setInputValue('hm_stack_move', {key:'%s', dir:'up', nonce:Math.random()}, {priority:'event'})",
              js_string(k)
            ),
            "↑"
          ),
          tags$button(
            type = "button",
            class = "icon-button compact-button",
            onclick = sprintf(
              "Shiny.setInputValue('hm_stack_move', {key:'%s', dir:'down', nonce:Math.random()}, {priority:'event'})",
              js_string(k)
            ),
            "↓"
          )
        )
      })
    )
  })

  output$stack_settings_ui <- renderUI({
    keys <- resolve_heatmap_keys()
    if (length(keys) <= 1) {
      return(tags$div(
        class = "empty-state",
        "Stack settings are available when at least 2 modules are selected."
      ))
    }
    tagList(
      tags$label(class = "field-label", "Layout mode"),
      selectInput("stack_layout_mode", NULL, c("Smart layout" = "auto", "Custom" = "custom"), selected = "auto", width = "280px"),
      tags$label(class = "field-label", "Fill direction"),
      selectInput("stack_fill_direction", NULL, c("Row-first" = "row", "Column-first" = "col"), selected = "row", width = "190px"),
      conditionalPanel(
        condition = "input.stack_layout_mode == 'custom'",
        tags$div(
          class = "one-col",
          tags$label("Grid rows", uiOutput("stack_grid_rows_ui"))
        )
      ),
      tags$div(
        class = "one-col",
        tags$label("Spacing horizontal (px)", numericInput("stack_space_x", NULL, 8, min = 0, max = 80, step = 1)),
        tags$label("Spacing vertical (px)", numericInput("stack_space_y", NULL, 8, min = 0, max = 80, step = 1))
      ),
      checkboxInput("canvas_border", HTML("<strong>Canvas border between heatmaps</strong>"), TRUE),
      tags$label(class = "field-label", "Module order"),
      uiOutput("stack_order_rows")
    )
  })

  output$stack_grid_rows_ui <- renderUI({
    n <- max(1L, length(resolve_heatmap_keys()))
    cur <- suppressWarnings(as.integer(input$stack_grid_rows %||% 1L))
    if (is.na(cur) || cur < 1L) cur <- 1L
    if (cur > n) cur <- n
    selectInput("stack_grid_rows", NULL, choices = as.character(seq_len(n)), selected = as.character(cur))
  })

  observe({
    keys <- resolve_heatmap_keys()
    if (length(keys) == 0) return()
    ord <- hm_stack_order()
    if (length(ord) == 0) {
      hm_stack_order(keys)
      return()
    }
    ord <- ord[ord %in% keys]
    hm_stack_order(c(ord, setdiff(keys, ord)))
  })

  observeEvent(input$hm_stack_move, {
    move <- input$hm_stack_move
    key <- as.character(move$key %||% "")
    dir <- as.character(move$dir %||% "")
    if (!nzchar(key) || !(dir %in% c("up", "down"))) return()
    valid_keys <- selected_module_keys()
    if (!(key %in% valid_keys)) return()
    ord <- hm_stack_order()
    ord <- c(ord[ord %in% valid_keys], setdiff(valid_keys, ord))
    idx <- match(key, ord)
    if (is.na(idx)) return()
    if (identical(dir, "up") && idx > 1) {
      ord[c(idx - 1, idx)] <- ord[c(idx, idx - 1)]
      hm_stack_order(ord)
    } else if (identical(dir, "down") && idx < length(ord)) {
      ord[c(idx, idx + 1)] <- ord[c(idx + 1, idx)]
      hm_stack_order(ord)
    }
  }, ignoreInit = TRUE)

  observeEvent(current_view(), {
    if (!identical(current_view(), "generate-heatmap")) return()
    session$onFlushed(function() initialize_heatmap_picker(), once = TRUE)
  }, ignoreInit = TRUE)

  output$transcriptomics_group_manage_ui <- renderUI({
    transcriptomics_initialize_manage_state()
    ord <- transcriptomics_group_order()
    tags$div(
      class = "group-area",
      lapply(seq_along(ord), function(i) {
        raw_group <- ord[[i]]
        edit_key <- paste0("txg::", raw_group)
        editing <- edit_key %in% transcriptomics_group_name_editing()
        tags$span(
          class = "group-chip",
          tags$span(class = "group-raw-name", raw_group),
          if (!editing) {
            tags$span(class = "group-display-name", transcriptomics_display_group(raw_group))
          } else {
            textInput(paste0("transcriptomics_group_input_", raw_group), NULL, transcriptomics_display_group(raw_group), width = "170px")
          },
          if (!editing) {
            tags$button(
              type = "button",
              class = "icon-button group-edit-button",
              title = "Edit group name",
              onclick = sprintf(
                "Shiny.setInputValue('transcriptomics_manage_action', {kind:'group', action:'edit', group:'%s', nonce:Math.random()}, {priority:'event'})",
                js_string(raw_group)
              ),
              "✎"
            )
          } else {
            tags$button(
              type = "button",
              class = "dark-button compact-button",
              onclick = sprintf(
                "Shiny.setInputValue('transcriptomics_manage_action', {kind:'group', action:'save', group:'%s', value:document.getElementById('transcriptomics_group_input_%s') ? document.getElementById('transcriptomics_group_input_%s').value : '', nonce:Math.random()}, {priority:'event'})",
                js_string(raw_group),
                js_string(raw_group),
                js_string(raw_group)
              ),
              "Save"
            )
          }
        )
      })
    )
  })

  output$transcriptomics_comparison_manage_ui <- renderUI({
    transcriptomics_initialize_manage_state()
    pairs <- transcriptomics_comparison_pairs()
    tags$div(
      class = "comparison-area",
      tags$p(class = "help-text", "Use Swap to change direction (A vs B <-> B vs A). Use ↑/↓ to change the order of the four comparisons."),
      tags$div(
        class = "comparison-drop-list",
        lapply(seq_along(pairs), function(i) {
          pair <- pairs[[i]]
          tags$div(
            class = "comparison-card",
            tags$span(class = "comparison-drag-handle", as.character(i)),
            tags$span(class = "comparison-side", transcriptomics_display_group(pair[[1]])),
            tags$span(class = "comparison-vs", "VS"),
            tags$span(class = "comparison-side", transcriptomics_display_group(pair[[2]])),
            tags$div(
              class = "comparison-actions",
              tags$button(
                type = "button",
                class = "dark-button compact-button",
                onclick = sprintf(
                  "Shiny.setInputValue('transcriptomics_manage_action', {kind:'comparison', action:'swap', index:%s, nonce:Math.random()}, {priority:'event'})",
                  i
                ),
                "Swap"
              ),
              if (i > 1L) tags$button(
                type = "button",
                class = "icon-button compact-button",
                onclick = sprintf(
                  "Shiny.setInputValue('transcriptomics_manage_action', {kind:'comparison', action:'up', index:%s, nonce:Math.random()}, {priority:'event'})",
                  i
                ),
                "↑"
              ),
              if (i < length(pairs)) tags$button(
                type = "button",
                class = "icon-button compact-button",
                onclick = sprintf(
                  "Shiny.setInputValue('transcriptomics_manage_action', {kind:'comparison', action:'down', index:%s, nonce:Math.random()}, {priority:'event'})",
                  i
                ),
                "↓"
              )
            )
          )
        })
      )
    )
  })

  output$transcriptomics_heatmap_module_ui <- renderUI({
    if (!identical(transcriptomics_data_source() %||% "our", "your")) return(NULL)
    mods <- transcriptomics_user_modules()
    mods <- Filter(function(m) isTRUE(m$valid) && nzchar(m$norm_path), mods)
    if (length(mods) == 0) return(tags$div(class = "empty-state", "No valid module available."))
    choices <- stats::setNames(
      vapply(mods, function(m) as.character(m$id), character(1)),
      vapply(mods, function(m) as.character(m$name %||% paste("Module", m$id)), character(1))
    )
    selected <- as.character(transcriptomics_selected_heatmap_module_id() %||% "")
    if (!nzchar(selected) || !selected %in% unname(choices)) selected <- unname(choices)[1]
    tags$div(
      tags$label(class = "field-label", "Module to visualize"),
      selectInput("transcriptomics_heatmap_module", NULL, choices = choices, selected = selected)
    )
  })

  observeEvent(input$transcriptomics_heatmap_module, {
    transcriptomics_comparisons_selected(NULL)
    transcriptomics_comparisons_touched(FALSE)
  }, ignoreInit = TRUE)

  output$transcriptomics_comparisons_ui <- renderUI({
    choices <- transcriptomics_comparison_choices()
    values <- unname(choices)
    saved <- transcriptomics_comparisons_selected()
    touched <- isTRUE(transcriptomics_comparisons_touched())
    if (!is.null(saved) && touched) {
      selected <- intersect(as.character(saved), values)
    } else {
      current <- as.character(input$transcriptomics_comparisons %||% character(0))
      selected <- intersect(current, values)
      if (length(selected) == 0 && is.null(input$transcriptomics_comparisons)) {
        selected <- values
      }
    }
    checkboxGroupInput(
      "transcriptomics_comparisons",
      NULL,
      choices = choices,
      selected = selected
    )
  })

  transcriptomics_live_update_busy <- reactiveVal(FALSE)
  transcriptomics_comparisons_pending <- reactiveVal(character(0))
  transcriptomics_comparisons_change_nonce <- reactiveVal(0L)

  observeEvent(input$transcriptomics_comparisons, {
    new_sel <- sort(as.character(input$transcriptomics_comparisons %||% character(0)))
    old_pending <- sort(as.character(transcriptomics_comparisons_pending() %||% character(0)))
    if (identical(new_sel, old_pending)) return()
    transcriptomics_comparisons_pending(new_sel)
    transcriptomics_comparisons_change_nonce(transcriptomics_comparisons_change_nonce() + 1L)
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  transcriptomics_comparisons_commit_nonce <- debounce(
    reactive(transcriptomics_comparisons_change_nonce()),
    1500
  )

  observeEvent(transcriptomics_comparisons_commit_nonce(), {
    committed <- sort(as.character(transcriptomics_comparisons_pending() %||% character(0)))
    transcriptomics_comparisons_touched(TRUE)
    transcriptomics_comparisons_selected(committed)

    if (!identical(current_view(), "transcriptomics-heatmap")) return()
    if (isTRUE(transcriptomics_live_update_busy())) return()

    transcriptomics_live_update_busy(TRUE)
    on.exit(transcriptomics_live_update_busy(FALSE), add = TRUE)
    transcriptomics_heatmap_use_default_settings_once(FALSE)
    run_transcriptomics_generate_heatmap(show_non_manual_error = TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$transcriptomics_heatmap_tissue, {
    if (!identical(current_view(), "transcriptomics-heatmap")) return()
    if (identical(transcriptomics_data_source() %||% "our", "your")) return()
    if (isTRUE(transcriptomics_live_update_busy())) return()

    transcriptomics_live_update_busy(TRUE)
    on.exit(transcriptomics_live_update_busy(FALSE), add = TRUE)
    transcriptomics_heatmap_use_default_settings_once(FALSE)
    run_transcriptomics_generate_heatmap(show_non_manual_error = TRUE)
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  observeEvent(input$transcriptomics_manage_action, {
    info <- input$transcriptomics_manage_action
    kind <- as.character(info$kind %||% "")
    action <- as.character(info$action %||% "")
    if (!nzchar(kind) || !nzchar(action)) return()

    if (identical(kind, "group")) {
      raw_group <- as.character(info$group %||% "")
      if (!nzchar(raw_group)) return()
      if (identical(action, "edit")) {
        key <- paste0("txg::", raw_group)
        transcriptomics_group_name_editing(unique(c(transcriptomics_group_name_editing(), key)))
        return()
      }
      if (identical(action, "save")) {
        value <- trimws(as.character(info$value %||% ""))
        if (!nzchar(value)) return()
        display_names <- transcriptomics_group_display_names()
        display_names[[raw_group]] <- value
        transcriptomics_group_display_names(display_names)
        key <- paste0("txg::", raw_group)
        transcriptomics_group_name_editing(setdiff(transcriptomics_group_name_editing(), key))
        return()
      }
      if (action %in% c("up", "down")) {
        ord <- transcriptomics_group_order()
        idx <- match(raw_group, ord)
        if (is.na(idx)) return()
        if (identical(action, "up") && idx > 1L) {
          tmp <- ord[[idx - 1L]]
          ord[[idx - 1L]] <- ord[[idx]]
          ord[[idx]] <- tmp
          transcriptomics_group_order(ord)
        }
        if (identical(action, "down") && idx < length(ord)) {
          tmp <- ord[[idx + 1L]]
          ord[[idx + 1L]] <- ord[[idx]]
          ord[[idx]] <- tmp
          transcriptomics_group_order(ord)
        }
        return()
      }
    }

    if (identical(kind, "comparison")) {
      idx <- suppressWarnings(as.integer(info$index %||% NA_integer_))
      if (is.na(idx)) return()
      pairs <- transcriptomics_comparison_pairs()
      if (idx < 1L || idx > length(pairs)) return()
      if (identical(action, "swap")) {
        pairs[[idx]] <- rev(pairs[[idx]])
        transcriptomics_comparison_pairs(pairs)
        return()
      }
      if (identical(action, "up") && idx > 1L) {
        tmp <- pairs[[idx - 1L]]
        pairs[[idx - 1L]] <- pairs[[idx]]
        pairs[[idx]] <- tmp
        transcriptomics_comparison_pairs(pairs)
        return()
      }
      if (identical(action, "down") && idx < length(pairs)) {
        tmp <- pairs[[idx + 1L]]
        pairs[[idx + 1L]] <- pairs[[idx]]
        pairs[[idx]] <- tmp
        transcriptomics_comparison_pairs(pairs)
        return()
      }
    }
  }, ignoreInit = TRUE)

  observe({
    static <- tryCatch(transcriptomics_static_data(), error = function(e) NULL)
    if (is.null(static)) return()
    refresh_transcriptomics_manual_search()
  })

  observe({
    transcriptomics_initialize_manage_state()
    known <- transcriptomics_registered_controls()
    ord <- transcriptomics_group_order()
    pairs <- transcriptomics_comparison_pairs()

    for (raw_group in ord) {
      edit_id <- paste0("transcriptomics_group_edit_", raw_group)
      save_id <- paste0("transcriptomics_group_save_", raw_group)
      up_id <- paste0("transcriptomics_group_up_", raw_group)
      down_id <- paste0("transcriptomics_group_down_", raw_group)
      if (!(edit_id %in% known)) {
        local({
          g <- raw_group
          observeEvent(input[[edit_id]], {
            key <- paste0("txg::", g)
            transcriptomics_group_name_editing(unique(c(transcriptomics_group_name_editing(), key)))
          }, ignoreInit = TRUE)
          observeEvent(input[[save_id]], {
            val <- trimws(input[[paste0("transcriptomics_group_input_", g)]] %||% "")
            if (!nzchar(val)) return()
            display_names <- transcriptomics_group_display_names()
            display_names[[g]] <- val
            transcriptomics_group_display_names(display_names)
            key <- paste0("txg::", g)
            transcriptomics_group_name_editing(setdiff(transcriptomics_group_name_editing(), key))
          }, ignoreInit = TRUE)
          observeEvent(input[[up_id]], {
            cur <- transcriptomics_group_order()
            idx <- match(g, cur)
            if (!is.na(idx) && idx > 1L) {
              tmp <- cur[[idx - 1L]]
              cur[[idx - 1L]] <- cur[[idx]]
              cur[[idx]] <- tmp
              transcriptomics_group_order(cur)
            }
          }, ignoreInit = TRUE)
          observeEvent(input[[down_id]], {
            cur <- transcriptomics_group_order()
            idx <- match(g, cur)
            if (!is.na(idx) && idx < length(cur)) {
              tmp <- cur[[idx + 1L]]
              cur[[idx + 1L]] <- cur[[idx]]
              cur[[idx]] <- tmp
              transcriptomics_group_order(cur)
            }
          }, ignoreInit = TRUE)
        })
        known <- c(known, edit_id, save_id, up_id, down_id)
      }
    }

    for (i in seq_along(pairs)) {
      swap_id <- paste0("transcriptomics_cmp_swap_", i)
      up_id <- paste0("transcriptomics_cmp_up_", i)
      down_id <- paste0("transcriptomics_cmp_down_", i)
      if (!(swap_id %in% known)) {
        local({
          idx <- i
          observeEvent(input[[swap_id]], {
            cur <- transcriptomics_comparison_pairs()
            if (idx <= length(cur)) {
              cur[[idx]] <- rev(cur[[idx]])
              transcriptomics_comparison_pairs(cur)
            }
          }, ignoreInit = TRUE)
          observeEvent(input[[up_id]], {
            cur <- transcriptomics_comparison_pairs()
            if (idx > 1L && idx <= length(cur)) {
              tmp <- cur[[idx - 1L]]
              cur[[idx - 1L]] <- cur[[idx]]
              cur[[idx]] <- tmp
              transcriptomics_comparison_pairs(cur)
            }
          }, ignoreInit = TRUE)
          observeEvent(input[[down_id]], {
            cur <- transcriptomics_comparison_pairs()
            if (idx < length(cur)) {
              tmp <- cur[[idx + 1L]]
              cur[[idx + 1L]] <- cur[[idx]]
              cur[[idx]] <- tmp
              transcriptomics_comparison_pairs(cur)
            }
          }, ignoreInit = TRUE)
        })
        known <- c(known, swap_id, up_id, down_id)
      }
    }
    transcriptomics_registered_controls(unique(known))
  })

  observeEvent(input$transcriptomics_manual_search, {
    new_vals <- as.character(input$transcriptomics_manual_search %||% character(0))
    if (length(new_vals) == 0) return()
    new_vals <- unique(trimws(new_vals))
    new_vals <- new_vals[nzchar(new_vals)]
    existing <- transcriptomics_manual_list_tokens()
    updated <- unique(c(existing, new_vals))
    updateTextAreaInput(session, "transcriptomics_manual_list", value = paste(updated, collapse = "\n"))
    refresh_transcriptomics_manual_search()
  }, ignoreInit = TRUE)

  observeEvent(input$transcriptomics_manual_add_search, {
    new_vals <- as.character(input$transcriptomics_manual_search %||% character(0))
    if (length(new_vals) == 0) {
      showNotification("Type or select at least one gene, then click Add.", type = "message")
      return()
    }
    new_vals <- unique(trimws(new_vals))
    new_vals <- new_vals[nzchar(new_vals)]
    if (length(new_vals) == 0) {
      showNotification("Type or select at least one gene, then click Add.", type = "message")
      return()
    }
    existing <- transcriptomics_manual_list_tokens()
    updated <- unique(c(existing, new_vals))
    updateTextAreaInput(session, "transcriptomics_manual_list", value = paste(updated, collapse = "\n"))
    refresh_transcriptomics_manual_search()
  }, ignoreInit = TRUE)

  observeEvent(input$transcriptomics_manual_file, {
    file_info <- input$transcriptomics_manual_file
    req(file_info)
    lines <- tryCatch(readLines(file_info$datapath, warn = FALSE), error = function(e) character(0))
    if (length(lines) == 0) return()
    tokens <- transcriptomics_manual_list_tokens(paste(lines, collapse = "\n"))
    existing <- transcriptomics_manual_list_tokens()
    updated <- unique(c(existing, tokens))
    updateTextAreaInput(session, "transcriptomics_manual_list", value = paste(updated, collapse = "\n"))
    refresh_transcriptomics_manual_search()
  }, ignoreInit = TRUE)

  output$transcriptomics_manual_pathway_genes_ui <- renderUI({
    pathway_name <- trimws(as.character(input$transcriptomics_manual_pathway %||% ""))
    if (!nzchar(pathway_name)) return(NULL)
    static <- tryCatch(transcriptomics_static_data(), error = function(e) NULL)
    if (is.null(static) || is.null(static$pathway_df)) return(NULL)
    path_df <- static$pathway_df[static$pathway_df$Lipid_pathway %in% pathway_name, , drop = FALSE]
    if (nrow(path_df) == 0) {
      return(tags$div(class = "empty-state", "No genes found for selected pathway."))
    }
    species <- transcriptomics_active_pathway_species()
    cols <- transcriptomics_pathway_cols(species)
    records <- lapply(seq_along(cols$id), function(i) {
      id_col <- cols$id[[i]]
      sym_col <- cols$symbol[[min(i, length(cols$symbol))]]
      if (!id_col %in% names(path_df)) return(NULL)
      ids <- normalize_entrez_id(path_df[[id_col]])
      syms <- if (sym_col %in% names(path_df)) trimws(as.character(path_df[[sym_col]] %||% "")) else rep("", length(ids))
      keep <- nzchar(ids)
      if (!any(keep)) return(NULL)
      data.frame(
        id = ids[keep],
        symbol = syms[keep],
        stringsAsFactors = FALSE
      )
    })
    gene_df <- do.call(rbind, Filter(Negate(is.null), records))
    if (is.null(gene_df) || nrow(gene_df) == 0) {
      return(tags$div(class = "empty-state", "No valid pathway genes to display."))
    }
    vals <- ifelse(nzchar(gene_df$symbol), gene_df$symbol, gene_df$id)
    labels <- ifelse(nzchar(gene_df$symbol), paste0(gene_df$symbol, " (", gene_df$id, ")"), gene_df$id)
    keep <- nzchar(vals) & nzchar(labels)
    vals <- vals[keep]
    labels <- labels[keep]
    if (length(vals) == 0) return(tags$div(class = "empty-state", "No valid pathway genes to display."))
    ord <- order(toupper(labels), vals)
    vals <- vals[ord]
    labels <- labels[ord]
    choices <- stats::setNames(vals, labels)
    tags$div(
      class = "comparison-area",
      tags$label(class = "field-label", "Pathway genes"),
      shinyWidgets::pickerInput(
        "transcriptomics_manual_pathway_genes_selection",
        NULL,
        choices = choices,
        selected = vals,
        multiple = TRUE,
        width = "100%",
        options = list(
          `actions-box` = TRUE,
          `live-search` = TRUE,
          `selected-text-format` = "count > 2",
          size = 8
        )
      ),
      tags$p(class = "help-text", paste0(length(choices), " genes available in this pathway."))
    )
  })

  observeEvent(input$transcriptomics_manual_add_pathway, {
    pathway_name <- trimws(as.character(input$transcriptomics_manual_pathway %||% ""))
    if (!nzchar(pathway_name)) {
      showNotification("Select a pathway first.", type = "warning")
      return()
    }
    selected_genes <- unique(trimws(as.character(input$transcriptomics_manual_pathway_genes_selection %||% character(0))))
    selected_genes <- selected_genes[nzchar(selected_genes)]
    if (length(selected_genes) == 0) {
      showNotification("Select at least one gene from pathway before importing.", type = "warning")
      return()
    }
    static <- transcriptomics_static_data()
    df <- static$pathway_df
    path_df <- df[df$Lipid_pathway %in% pathway_name, , drop = FALSE]
    if (nrow(path_df) == 0) {
      showNotification("No genes found for selected pathway.", type = "warning")
      return()
    }
    species <- transcriptomics_active_pathway_species()
    cols <- transcriptomics_pathway_cols(species)
    records <- lapply(seq_along(cols$id), function(i) {
      id_col <- cols$id[[i]]
      sym_col <- cols$symbol[[min(i, length(cols$symbol))]]
      if (!id_col %in% names(path_df)) return(NULL)
      ids <- normalize_entrez_id(path_df[[id_col]])
      syms <- if (sym_col %in% names(path_df)) trimws(as.character(path_df[[sym_col]] %||% "")) else rep("", length(ids))
      keep <- nzchar(ids)
      if (!any(keep)) return(NULL)
      pick_val <- ifelse(nzchar(syms[keep]), syms[keep], ids[keep])
      data.frame(
        entrez = ids[keep],
        symbol = syms[keep],
        pick_val = pick_val,
        stringsAsFactors = FALSE
      )
    })
    map_df <- do.call(rbind, Filter(Negate(is.null), records))
    if (is.null(map_df) || nrow(map_df) == 0) {
      showNotification("No selected pathway genes were resolved for import.", type = "warning")
      return()
    }
    map_df <- unique(map_df[map_df$pick_val %in% selected_genes, c("entrez", "symbol"), drop = FALSE])
    if (nrow(map_df) == 0) {
      showNotification("No selected pathway genes were resolved for import.", type = "warning")
      return()
    }
    existing_tokens <- transcriptomics_manual_list_tokens()
    existing_entrez <- transcriptomics_manual_token_to_entrez(
      existing_tokens,
      tissue_key = input$transcriptomics_heatmap_tissue %||% "Kidney"
    )
    new_df <- map_df[!(map_df$entrez %in% existing_entrez), , drop = FALSE]
    if (nrow(new_df) == 0) {
      showNotification("All genes from this pathway are already present in the list.", type = "message")
      return()
    }
    additions <- unique(trimws(as.character(new_df$symbol %||% "")))
    additions <- additions[nzchar(additions)]
    if (length(additions) == 0) {
      additions <- unique(normalize_entrez_id(new_df$entrez %||% character(0)))
    }
    additions <- additions[nzchar(additions)]
    if (length(additions) == 0) {
      showNotification("No gene symbols available to add from this pathway.", type = "warning")
      return()
    }
    updated <- unique(c(existing_tokens, additions))
    updateTextAreaInput(session, "transcriptomics_manual_list", value = paste(updated, collapse = "\n"))
    refresh_transcriptomics_manual_search()
    showNotification(paste("Added", length(additions), "genes from pathway."), type = "message")
  }, ignoreInit = TRUE)

  observeEvent(input$transcriptomics_manual_clear, {
    updateTextAreaInput(session, "transcriptomics_manual_list", value = "")
    refresh_transcriptomics_manual_search()
  }, ignoreInit = TRUE)


  transcriptomics_preview_fit_flags <- reactive({
    mode <- input$transcriptomics_preview_mode %||% "fit_both"
    switch(
      mode,
      fit_width = list(fit_w = TRUE, fit_h = FALSE),
      fit_height = list(fit_w = FALSE, fit_h = TRUE),
      full_size = list(fit_w = FALSE, fit_h = FALSE),
      list(fit_w = TRUE, fit_h = TRUE)
    )
  })

  output$transcriptomics_preview_panel_ui <- renderUI({
    flags <- transcriptomics_preview_fit_flags()
    wrap_class <- paste(
      "preview-scroll heatmap-scroll-wrap",
      if (isTRUE(flags$fit_w)) "width-fit" else "width-full",
      if (isTRUE(flags$fit_h)) "height-fit" else "height-full"
    )
    plot_w <- if (isTRUE(flags$fit_w)) "100%" else "auto"
    tags$div(
      class = wrap_class,
      plotOutput("transcriptomics_heatmap_plot", width = plot_w, height = "auto")
    )
  })

  run_transcriptomics_generate_heatmap <- function(show_non_manual_error = TRUE) {
    tryCatch({
      transcriptomics_warning_state(NULL)
      if (identical(transcriptomics_mode() %||% "pathway", "pathway")) {
        path1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
        path2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
        same_pathway <- nzchar(path1) && nzchar(path2) && identical(tolower(path1), tolower(path2))
        if (nzchar(path1) && nzchar(path2) && !same_pathway) {
          tk <- tolower(trimws(as.character(input$transcriptomics_heatmap_tissue %||% "Kidney")))
          thr <- suppressWarnings(as.numeric(input$transcriptomics_fdr_threshold %||% 0.05))
          if (is.na(thr) || thr < 0) thr <- 0.05
          subset_info <- transcriptomics_pathway_subset_info(
            path1,
            path2,
            tissue_key = tk,
            apply_sig = if (identical(transcriptomics_data_source() %||% "our", "your")) FALSE else isTRUE(input$transcriptomics_sig_only),
            threshold = thr,
            drug_codes = transcriptomics_drug_order,
            species = transcriptomics_active_pathway_species()
          )
          if (isTRUE(subset_info$is_subset) && nzchar(subset_info$superset) && nzchar(subset_info$subset)) {
            transcriptomics_warning_state(c(
              paste0(
                "Pathway '", subset_info$subset, "' is fully contained in '", subset_info$superset,
                "'. Heatmap is rendered with the encompassing pathway."
              )
            ))
          }
        }
      }
      result <- build_transcriptomics_heatmap()
      if (identical(transcriptomics_mode() %||% "pathway", "manual")) {
        resolution <- transcriptomics_manual_resolution()
        msgs <- transcriptomics_manual_warning_payload(resolution)
        cur_msgs <- transcriptomics_warning_state() %||% character(0)
        all_msgs <- unique(c(msgs, cur_msgs))
        transcriptomics_warning_state(all_msgs[nzchar(all_msgs)])
        result$missing_manual_tokens <- unique(c(
          resolution$invalid_tokens %||% character(0),
          resolution$missing_norm_tokens %||% character(0)
        ))
      }
      transcriptomics_heatmap_result(result)
    }, error = function(e) {
      transcriptomics_heatmap_result(NULL)
      if (identical(transcriptomics_mode() %||% "pathway", "manual")) {
        resolution <- transcriptomics_manual_resolution()
        msgs <- transcriptomics_manual_warning_payload(resolution)
        cur_msgs <- transcriptomics_warning_state() %||% character(0)
        if (length(msgs) > 0) {
          all_msgs <- unique(c(msgs, cur_msgs, conditionMessage(e)))
          transcriptomics_warning_state(all_msgs[nzchar(all_msgs)])
        } else {
          all_msgs <- unique(c(cur_msgs, conditionMessage(e)))
          transcriptomics_warning_state(all_msgs[nzchar(all_msgs)])
        }
      } else {
        if (isTRUE(show_non_manual_error)) {
          showNotification(conditionMessage(e), type = "error")
        }
      }
    })
    invisible(transcriptomics_heatmap_result())
  }

  observeEvent(input$transcriptomics_generate_heatmap, {
    transcriptomics_heatmap_use_default_settings_once(FALSE)
    run_transcriptomics_generate_heatmap(show_non_manual_error = TRUE)
  })

  observeEvent(input$transcriptomics_legend_side, {
    if (!identical(current_view(), "transcriptomics-heatmap")) return()
    if (is.null(transcriptomics_heatmap_result())) return()
    transcriptomics_heatmap_use_default_settings_once(FALSE)
    run_transcriptomics_generate_heatmap(show_non_manual_error = FALSE)
  }, ignoreInit = TRUE)

  observeEvent(
    list(current_view(), transcriptomics_heatmap_autogen_pending(), input$transcriptomics_legend_side),
    {
      if (!isTRUE(transcriptomics_heatmap_autogen_pending())) return()
      if (!identical(current_view(), "transcriptomics-heatmap")) return()
      if (is.null(input$transcriptomics_legend_side)) return()
      run_transcriptomics_generate_heatmap(show_non_manual_error = TRUE)
      transcriptomics_heatmap_autogen_pending(FALSE)
      transcriptomics_heatmap_use_default_settings_once(FALSE)
    },
    ignoreInit = TRUE
  )

  output$transcriptomics_heatmap_plot <- renderPlot({
    req(transcriptomics_heatmap_result())
    hm_draw(
      transcriptomics_heatmap_result(),
      show_legend = !identical(input$transcriptomics_legend_side %||% "bottom", "none"),
      legend_side = input$transcriptomics_legend_side %||% "bottom",
      padding = unit(c(5,10,5,10), "mm")
    )
  },
  height = function() {
    flags <- transcriptomics_preview_fit_flags()
    if (isTRUE(flags$fit_h)) return(760L)
    hm_calc_height(transcriptomics_heatmap_result(), base_px = 500, px_per_row = 14, min_px = 600)
  },
  width = function() {
    flags <- transcriptomics_preview_fit_flags()
    if (isTRUE(flags$fit_w)) {
      panel_w <- suppressWarnings(as.numeric(session$clientData$output_transcriptomics_heatmap_plot_width))
      if (length(panel_w) == 0 || is.null(panel_w) || !is.finite(panel_w[[1]]) || is.na(panel_w[[1]]) || panel_w[[1]] < 500) return(900L)
      return(as.integer(panel_w[[1]]))
    }
    hm_calc_width(transcriptomics_heatmap_result(), px_per_col = 28, min_px = 800)
  })

  output$transcriptomics_missing_genes_alert <- renderUI({
    msgs <- transcriptomics_warning_state() %||% character(0)
    if (length(msgs) == 0) return(NULL)
    msgs <- unique(msgs[nzchar(msgs)])
    tags$div(
      style = "background-color: #f8d7da; color: #721c24; padding: 15px; border: 1px solid #f5c6cb; border-radius: 5px; margin-top: 20px;",
      tags$h4(icon("exclamation-triangle"), "Warning"),
      lapply(msgs, function(msg) tags$p(style = "font-family: monospace; word-break: break-all; margin-bottom: 8px;", msg))
    )
  })

  output$transcriptomics_pathway_genes_ui <- renderUI({
    req(identical(transcriptomics_mode() %||% "pathway", "pathway"))
    path1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    if (!nzchar(path1)) return(tags$div(class = "empty-state", "Select Pathway 1 to preview pathway genes."))
    path2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    has_second <- nzchar(path2) && !identical(tolower(path2), tolower(path1))
    tissue_key <- tolower(trimws(as.character(input$transcriptomics_tissue %||% "Kidney")))
    threshold <- suppressWarnings(as.numeric(input$transcriptomics_fdr_threshold %||% 0.05))
    if (is.na(threshold) || threshold < 0) threshold <- 0.05
    apply_sig <- FALSE
    species <- transcriptomics_active_pathway_species()
    drug_codes <- transcriptomics_selected_drug_codes()
    if (length(drug_codes) == 0) drug_codes <- transcriptomics_drug_order

    genes1 <- transcriptomics_pathway_gene_ids(
      path1,
      tissue_key = tissue_key,
      apply_sig = apply_sig,
      threshold = threshold,
      drug_codes = drug_codes,
      species = species
    )
    genes <- genes1
    genes2 <- character(0)
    if (has_second) {
      genes2 <- transcriptomics_pathway_gene_ids(
        path2,
        tissue_key = tissue_key,
        apply_sig = apply_sig,
        threshold = threshold,
        drug_codes = drug_codes,
        species = species
      )
      genes <- unique(c(genes, genes2))
    }
    genes <- unique(normalize_entrez_id(genes))
    genes <- genes[nzchar(genes)]
    if (length(genes) == 0) {
      return(tags$div(class = "empty-state", "No pathway genes matched current settings."))
    }
    labels <- transcriptomics_gene_choices(genes, species = species)
    labels1 <- transcriptomics_gene_choices(unique(normalize_entrez_id(genes1)), species = species)
    labels2 <- transcriptomics_gene_choices(unique(normalize_entrez_id(genes2)), species = species)
    mutual_ids <- if (has_second) intersect(unname(labels1), unname(labels2)) else character(0)
    labelsm <- transcriptomics_gene_choices(mutual_ids, species = species)

    key_now <- paste(
      tolower(trimws(path1)),
      tolower(trimws(path2)),
      tolower(trimws(tissue_key)),
      sep = "||"
    )
    key_changed <- !identical(key_now, isolate(transcriptomics_pathway_last_key()))
    force_all <- isTRUE(transcriptomics_pathway_force_all()) || isTRUE(key_changed)
    touched <- transcriptomics_pathway_gene_touched()
    if (isTRUE(key_changed)) {
      touched <- list(unified = FALSE, p1 = FALSE, p2 = FALSE, mutual = FALSE)
      transcriptomics_pathway_gene_touched(touched)
    }
    selected_unified <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_unified()) %||% character(0)))
    selected_unified <- selected_unified[selected_unified %in% unname(labels)]
    if (force_all || !isTRUE(touched$unified) || is.null(isolate(transcriptomics_pathway_selected_unified()))) selected_unified <- unname(labels)

    selected_p1 <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_p1()) %||% character(0)))
    selected_p1 <- selected_p1[selected_p1 %in% unname(labels1)]
    if (force_all || !isTRUE(touched$p1) || is.null(isolate(transcriptomics_pathway_selected_p1()))) selected_p1 <- unname(labels1)

    selected_p2 <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_p2()) %||% character(0)))
    selected_p2 <- selected_p2[selected_p2 %in% unname(labels2)]
    if (force_all || !isTRUE(touched$p2) || is.null(isolate(transcriptomics_pathway_selected_p2()))) selected_p2 <- unname(labels2)
    selected_pm <- unique(normalize_entrez_id(isolate(transcriptomics_pathway_selected_mutual()) %||% character(0)))
    selected_pm <- selected_pm[selected_pm %in% unname(labelsm)]
    if (force_all || !isTRUE(touched$mutual) || is.null(isolate(transcriptomics_pathway_selected_mutual()))) selected_pm <- unname(labelsm)

    out_ui <- tagList(
      tags$h2("Gene List"),
      tags$p(
        class = "help-text",
        "You can adjust the gene list below to visualize only a subset of genes from the selected pathway(s)."
      ),
      if (!has_second) {
        tags$div(
          class = "comparison-area",
          shinyWidgets::pickerInput(
            "transcriptomics_pathway_genes_selection",
            NULL,
            choices = labels,
            selected = selected_unified,
            multiple = TRUE,
            width = "100%",
            options = list(
              `actions-box` = TRUE,
              `live-search` = TRUE,
              `selected-text-format` = "count > 3",
              size = 10
            )
          )
        )
      } else {
        tags$div(
          class = "comparison-area",
          tags$label(class = "field-label", path1),
          shinyWidgets::pickerInput(
            "transcriptomics_pathway_genes_selection_p1",
            NULL,
            choices = labels1,
            selected = selected_p1,
            multiple = TRUE,
            width = "100%",
            options = list(`actions-box` = TRUE, `live-search` = TRUE, `selected-text-format` = "count > 2", size = 8)
          ),
          tags$label(class = "field-label", style = "margin-top:10px;", path2),
          shinyWidgets::pickerInput(
            "transcriptomics_pathway_genes_selection_p2",
            NULL,
            choices = labels2,
            selected = selected_p2,
            multiple = TRUE,
            width = "100%",
            options = list(`actions-box` = TRUE, `live-search` = TRUE, `selected-text-format` = "count > 2", size = 8)
          ),
          if (length(labelsm) > 0) {
            tagList(
              tags$label(class = "field-label", style = "margin-top:10px;", "Mutual genes"),
              shinyWidgets::pickerInput(
                "transcriptomics_pathway_genes_selection_mutual",
                NULL,
                choices = labelsm,
                selected = selected_pm,
                multiple = TRUE,
                width = "100%",
                options = list(`actions-box` = TRUE, `live-search` = TRUE, `selected-text-format` = "count > 2", size = 8)
              )
            )
          }
        )
      }
    )
    if (force_all) transcriptomics_pathway_force_all(FALSE)
    transcriptomics_pathway_last_key(key_now)
    out_ui
  })

  output$transcriptomics_pathway_warning_ui <- renderUI({
    if (!identical(transcriptomics_mode() %||% "pathway", "pathway")) return(NULL)
    p1 <- trimws(as.character(input$transcriptomics_pathway1 %||% ""))
    p2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
    if (!nzchar(p1) || !nzchar(p2) || !identical(tolower(p1), tolower(p2))) return(NULL)
    tags$div(
      class = "stat-box warning-box",
      tags$strong("Warning: "),
      "Pathway 1 and Pathway 2 are identical. Please check your selection, if you continue the heatmap will be generated as a single-pathway view."
    )
  })

  transcriptomics_download_filename <- function(ext) {
    function() {
      p1 <- trimws(as.character(input$transcriptomics_pathway1 %||% "pathway"))
      p2 <- trimws(as.character(input$transcriptomics_pathway2 %||% ""))
      same_pathway <- nzchar(p1) && nzchar(p2) && identical(tolower(p1), tolower(p2))
      base <- if (nzchar(p2) && !same_pathway) paste0(p1, "_", p2) else p1
      base <- gsub("[^A-Za-z0-9]+", "_", base)
      dpi <- input$transcriptomics_heatmap_dpi %||% "300"
      paste0("transcriptomics_heatmap_", base, "_", dpi, "dpi.", ext)
    }
  }

  transcriptomics_download_content <- function(format) {
    function(file) {
      res <- transcriptomics_heatmap_result()
      req(res)
      dpi <- suppressWarnings(as.numeric(input$transcriptomics_heatmap_dpi %||% 300))
      if (is.na(dpi) || dpi <= 0) dpi <- 300
      h <- tryCatch(hm_calc_height(res, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
      w <- tryCatch(hm_calc_width(res, px_per_col = 28, min_px = 800), error = function(e) 800)
      h <- suppressWarnings(as.numeric(h)); if (is.na(h) || h <= 0) h <- 600
      w <- suppressWarnings(as.numeric(w)); if (is.na(w) || w <= 0) w <- 800
      width_in <- w / 100
      height_in <- h / 100
      width_px <- width_in * dpi
      height_px <- height_in * dpi
      max_side_px <- 30000
      max_area_px <- 6e7
      if (is.na(width_px) || is.na(height_px) || width_px <= 0 || height_px <= 0) {
        stop("Invalid export size detected. Please adjust heatmap settings and try again.", call. = FALSE)
      }
      if (width_px > max_side_px || height_px > max_side_px || (width_px * height_px) > max_area_px) {
        stop(
          sprintf(
            "Heatmap is too large to export (%dx%d px). Please lower DPI or reduce displayed genes.",
            as.integer(round(width_px)), as.integer(round(height_px))
          ),
          call. = FALSE
        )
      }
      device_open <- FALSE
      tryCatch({
        if (format == "tiff") grDevices::tiff(file, width = width_px, height = height_px, res = dpi, compression = "lzw")
        else if (format == "pdf") grDevices::pdf(file, width = width_in, height = height_in)
        else if (format == "png") grDevices::png(file, width = width_px, height = height_px, res = dpi)
        else if (format == "jpeg") grDevices::jpeg(file, width = width_px, height = height_px, res = dpi, quality = 100)
        else stop("Unsupported format.", call. = FALSE)
        device_open <- TRUE
        on.exit({
          if (isTRUE(device_open) && grDevices::dev.cur() > 1) grDevices::dev.off()
        }, add = TRUE)
        side <- heatmap_legend_side(input$transcriptomics_legend_side %||% "bottom")
        hm_draw(
          res,
          show_legend = heatmap_show_legend(side),
          legend_side = heatmap_draw_legend_side(side),
          padding = unit(c(5, 10, 5, 10), "mm")
        )
        grDevices::dev.off()
        device_open <- FALSE
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error")
        stop(conditionMessage(e), call. = FALSE)
      })
    }
  }

  output$download_transcriptomics_heatmap_png <- downloadHandler(
    filename = transcriptomics_download_filename("png"),
    content = transcriptomics_download_content("png")
  )
  output$download_transcriptomics_heatmap_jpeg <- downloadHandler(
    filename = transcriptomics_download_filename("jpeg"),
    content = transcriptomics_download_content("jpeg")
  )
  output$download_transcriptomics_heatmap_tiff <- downloadHandler(
    filename = transcriptomics_download_filename("tiff"),
    content = transcriptomics_download_content("tiff")
  )
  output$download_transcriptomics_heatmap_pdf <- downloadHandler(
    filename = transcriptomics_download_filename("pdf"),
    content = transcriptomics_download_content("pdf")
  )

  output$transcriptomics_export_buttons_ui <- renderUI({
    if (is.null(transcriptomics_heatmap_result())) {
      return(tags$div(class = "help-text", "Generate the transcriptomics heatmap to enable export."))
    }
    tags$div(
      class = "export-grid",
      downloadButton("download_transcriptomics_heatmap_tiff", "TIFF", class = "indigo-btn"),
      downloadButton("download_transcriptomics_heatmap_pdf", "PDF", class = "dark-button pdf-btn"),
      downloadButton("download_transcriptomics_heatmap_png", "PNG", class = "blue-btn"),
      downloadButton("download_transcriptomics_heatmap_jpeg", "JPEG", class = "amber-btn")
    )
  })

  preview_fit_flags <- reactive({
    mode <- input$preview_mode %||% "fit_both"
    switch(
      mode,
      fit_width = list(fit_w = TRUE, fit_h = FALSE),
      fit_height = list(fit_w = FALSE, fit_h = TRUE),
      full_size = list(fit_w = FALSE, fit_h = FALSE),
      list(fit_w = TRUE, fit_h = TRUE)
    )
  })

  output$preview_panel_ui <- renderUI({
    flags <- preview_fit_flags()
    wrap_class <- paste(
      "preview-scroll heatmap-scroll-wrap",
      if (isTRUE(flags$fit_w)) "width-fit" else "width-full",
      if (isTRUE(flags$fit_h)) "height-fit" else "height-full"
    )
    plot_w <- if (isTRUE(flags$fit_w)) "100%" else "auto"
    tags$div(
      class = wrap_class,
      plotOutput("heatmap_plot", width = plot_w, height = "auto")
    )
  })

  generate_heatmap_page <- function() {
    res_names <- names(stat_results())
    selected_default <- if (length(res_names) > 0) res_names[[1]] else character(0)
    tags$section(
      class = "page content-page heatmap-page standalone-page",
      actionButton("back_stats", "← Back to Statistical Analysis", class = "back-button"),
      tags$div(class = "page-heading", tags$h1("Generate Heatmap")),
      tags$div(
        class = "heatmap-layout",
        tags$aside(
          class = "left-config",
          tags$div(
            class = "heatmap-scroll-settings",
          tags$div(
            class = "config-card",
            tags$h2("1) Select"),
            tags$label(class = "field-label group-section-label", "Modules to show"),
            shinyWidgets::pickerInput("module_show", NULL, choices = res_names, selected = selected_default, multiple = TRUE, width = "280px",
              options = list(`actions-box` = TRUE, `selected-text-format` = "count > 2", size = 8)),
            if (identical(analysis_level(), "species")) {
              tagList(
                tags$label(class = "field-label group-section-label", "Subclass to show"),
                uiOutput("subclass_show_ui")
              )
            },
            conditionalPanel(
              condition = "input.module_show && input.module_show.length >= 1",
              tags$label(class = "field-label group-section-label", "Comparisons to show"),
              uiOutput("sigmark_show_ui")
            ),
            checkboxInput("significant_only", HTML("<strong>Show significant features only</strong>"), FALSE)
          ),
          tags$div(
            class = "config-card",
            tags$h2("2) Layout & Fonts"),
            tags$label(class = "field-label group-section-label", "Heatmap title"),
            uiOutput("hm_title_ui"),
            checkboxInput("zscore", HTML("<strong>Z-score scaling</strong>"), TRUE),
            tags$div(class = "help-text", tags$strong("Only uncheck if your data is already scaled.")),
            checkboxInput("cluster", HTML("<strong>Feature-based clustering</strong>"), TRUE),
            checkboxInput("sample_names", HTML("<strong>Show sample names</strong>"), FALSE),
            checkboxInput("space_between_groups", HTML("<strong>Space between groups</strong>"), TRUE),
            tags$div(
              class = "one-col",
              tags$label(
                "Title size",
                numericInput("hm_font_title", NULL, 14, min = 6, max = 28)
              )
            ),
            tags$div(
              class = "one-col",
              tags$label(
                "Feature labels",
                numericInput("hm_font_feature", NULL, 10, min = 5, max = 20)
              ),
              tags$label(
                "Legend labels",
                numericInput("hm_font_legend_label", NULL, 11, min = 6, max = 20)
              ),
              tags$label(
                "Legend title size",
                numericInput("hm_font_legend_title", NULL, 13, min = 6, max = 24)
              ),
              tags$label(
                "SigMark size",
                numericInput("hm_font_sigmark", NULL, 10, min = 4, max = 20)
              )
            ),
            tags$div(
              class = "one-col",
              tags$label(
                "Legend position",
                selectInput("legend_side", NULL, c("none", "right", "bottom", "left", "top"), selected = "bottom")
              )
            )
          ),
          tags$div(
            class = "config-card",
            tags$h2("3) Groups Order & Colors"),
            uiOutput("heatmap_group_rows")
          ),
          tags$div(
            class = "config-card",
            tags$h2("4) Heatmap Color Ramp"),
            tags$div(
              class = "ramp-grid",
              tags$label("Low", tags$div(class = "color-pickr-compact", color_pickr_input("hm_col_low", "#2166AC"))),
              tags$label("Mid", tags$div(class = "color-pickr-compact", color_pickr_input("hm_col_mid", "#FFFFFF"))),
              tags$label("High", tags$div(class = "color-pickr-compact", color_pickr_input("hm_col_high", "#B2182B")))
            ),
            tags$div(
              class = "ramp-grid",
              tags$label("Break low", numericInput("hm_break_low", NULL, -2, step = 0.5)),
              tags$label("Break mid", numericInput("hm_break_mid", NULL, 0, step = 0.5)),
              tags$label("Break high", numericInput("hm_break_high", NULL, 2, step = 0.5))
            ),
            tags$div(
              class = "help-text",
              style = "color:#b91c1c;font-weight:600;margin-top:8px;",
              "Caution: Narrowing the scale enhances the contrast but may mask subtle variations."
            ),
            tags$div(
              class = "field-label",
              "FDR Color Ramp"
            ),
            tags$div(
              class = "ramp-grid",
              tags$label("Low", tags$div(class = "color-pickr-compact", color_pickr_input("hm_fdr_low", "#CAB2D6"))),
              tags$label("Mid", tags$div(class = "color-pickr-compact", color_pickr_input("hm_fdr_mid", "#FFFFFF"))),
              tags$label("High", tags$div(class = "color-pickr-compact", color_pickr_input("hm_fdr_high", "#FDBF6F")))
            )
          ),
          tags$div(
            class = "config-card",
            tags$h2("5) Stack Settings"),
            uiOutput("stack_settings_ui")
          ),
          tags$div(
            class = "config-card",
            tags$h2("6) Export"),
            uiOutput("heatmap_export_status_ui"),
            tags$div(
              class = "heatmap-export-toolbar",
              tags$label(class = "field-label", "DPI"),
              selectInput("heatmap_dpi", NULL, c("600", "300"), selected = "600", width = "140px")
            ),
            uiOutput("heatmap_export_buttons_ui"),
            NULL
          ),
          ),
          actionButton("generate_heatmap", "Generate Heatmaps", class = "primary-button full")
        ),
        tags$section(
          class = "preview-card",
          tags$div(
            class = "preview-head",
            tags$h2("Heatmap Preview"),
            tags$div(
              class = "preview-mode-control",
              tags$div(
                class = "preview-mode-inline",
                tags$span(class = "preview-mode-label", "Preview Mode"),
                selectInput(
                  "preview_mode",
                  NULL,
                  choices = c(
                    "Fit to Panel" = "fit_both",
                    "Fit Width Only" = "fit_width",
                    "Fit Height Only" = "fit_height",
                    "Full Size" = "full_size"
                  ),
                  selected = "fit_both",
                  width = "150px"
                )
              )
            )
          ),
          uiOutput("preview_panel_ui")
        )
      )
    )
  }

  build_heatmap_for_module <- function(key, entry) {
    mat <- as.matrix(entry$norm_mat)
    sc_abbrev <- "All subclasses"
    if (identical(analysis_level(), "species")) {
      if (length(selected_module_keys()) != 1) {
        sid <- paste0("subclass_show__", safe_input_id(key))
        sc_abbrev <- input[[sid]] %||% "All subclasses"
      } else {
        sc_abbrev <- input$subclass_show %||% "All subclasses"
      }
      if (!identical(sc_abbrev, "All subclasses")) {
        mapping <- tryCatch(classify_species_df(rownames(mat)), error = function(e) NULL)
        if (!is.null(mapping) && nrow(mapping) > 0) {
          keep_species <- unique(mapping$Species[mapping$Abbreviation == sc_abbrev])
          keep <- rownames(mat) %in% keep_species
          if (!any(keep, na.rm = TRUE)) stop(paste0("No species found for subclass abbreviation: ", sc_abbrev), call. = FALSE)
          mat <- mat[keep, , drop = FALSE]
        }
      }
    }
    if (isTRUE(input$significant_only)) {
      if (is.null(entry$sig_mat) || nrow(entry$sig_mat) == 0) stop("No significant features found for this module with current thresholds.", call. = FALSE)
      keep <- rownames(mat) %in% rownames(entry$sig_mat)
      if (!any(keep, na.rm = TRUE)) stop("No significant features found for this module with current thresholds.", call. = FALSE)
      mat <- mat[keep, , drop = FALSE]
    }
    if (nrow(mat) == 0 || ncol(mat) == 0) stop("Empty matrix after filtering.", call. = FALSE)

    grp <- map_sample_groups(entry)
    grp <- grp[match(colnames(mat), colnames(entry$norm_mat))]
    sample_meta <- data.frame(sample_id = colnames(mat), group = grp, stringsAsFactors = FALSE)
    use_shared_group_controls <- isTRUE(heatmap_group_controls_enabled())
    grp_order <- if (use_shared_group_controls) hm_group_order() else character(0)
    if (length(grp_order) == 0) grp_order <- order_groups_for_heatmap(unique(sample_meta$group), entry)
    grp_order <- c(grp_order[grp_order %in% unique(sample_meta$group)], setdiff(unique(sample_meta$group), grp_order))
    if (length(grp_order) > 0) {
      sample_meta$group <- factor(sample_meta$group, levels = grp_order)
      sample_meta <- sample_meta[order(sample_meta$group, seq_len(nrow(sample_meta))), , drop = FALSE]
      sample_meta$group <- as.character(sample_meta$group)
      mat <- mat[, sample_meta$sample_id, drop = FALSE]
    }
    if (!identical(input$space_between_groups, FALSE) && length(unique(sample_meta$group[!is.na(sample_meta$group)])) >= 2L) {
      sample_meta$col_split_var <- factor(sample_meta$group, levels = grp_order)
    }
    if (use_shared_group_controls) {
      grp_cols <- resolve_group_colors(grp_order)
      hm_group_colors(as.list(grp_cols))
    } else {
      pal <- rep(heatmap_group_palette, length.out = length(grp_order))
      grp_cols <- stats::setNames(pal, grp_order)
    }

    low <- input$hm_col_low %||% "#2166AC"; mid <- input$hm_col_mid %||% "#FFFFFF"; high <- input$hm_col_high %||% "#B2182B"
    b_low <- suppressWarnings(as.numeric(input$hm_break_low %||% -2)); if (is.na(b_low)) b_low <- -2
    b_mid <- suppressWarnings(as.numeric(input$hm_break_mid %||% 0)); if (is.na(b_mid)) b_mid <- 0
    b_high <- suppressWarnings(as.numeric(input$hm_break_high %||% 2)); if (is.na(b_high)) b_high <- 2
    col_fun <- tryCatch(colorRamp2(c(b_low, b_mid, b_high), c(low, mid, high)), error = function(e) hm_color_zscore(low = low, mid = mid, high = high))

    fdr_low <- input$hm_fdr_low %||% "#CAB2D6"; fdr_mid <- input$hm_fdr_mid %||% "#FFFFFF"; fdr_high <- input$hm_fdr_high %||% "#FDBF6F"
    fdr_col_fun <- tryCatch(hm_color_fdr(low = fdr_low, mid = fdr_mid, high = fdr_high), error = function(e) hm_color_fdr())
    fdr_list <- build_heatmap_fdr_list(entry)
    selected_keys <- selected_module_keys()
    can_filter_comparisons <- length(selected_keys) == 1 || (length(selected_keys) > 1 && isTRUE(selected_group_compatibility()$compatible))
    if (isTRUE(can_filter_comparisons) && !is.null(fdr_list)) {
      st <- sigmark_selection_by_module()
      key_sel <- sigmark_state_key(selected_keys)
      keep_cmp <- st[[key_sel]]
      if (identical(keep_cmp, sigmark_none_selected)) {
        keep_cmp <- character(0)
      }
      if (is.null(keep_cmp) || isTRUE(heatmap_resetting()) || isTRUE(heatmap_force_default_sigmark())) {
        keep_cmp <- names(fdr_list)
      } else if (length(keep_cmp) > 0) {
        keep_cmp <- intersect(keep_cmp, names(fdr_list))
        if (length(keep_cmp) == 0) keep_cmp <- names(fdr_list)
      }
      if (length(keep_cmp) == 0) {
        fdr_list <- NULL
      } else {
        keep_cmp <- names(fdr_list)[names(fdr_list) %in% keep_cmp]
        fdr_list <- fdr_list[keep_cmp]
      }
    }

    sc_suffix <- if (identical(sc_abbrev, "All subclasses")) "" else paste0(" — ", sc_abbrev)
    title_auto <- paste0(key, sc_suffix)
    title_user <- trimws(input[[heatmap_title_input_id(key)]] %||% "")
    hm_name_auto <- "Z-score"
    effective_legend_side <- heatmap_legend_side(input$legend_side %||% "bottom")

    hm <- make_heatmap(
      mat = mat,
      sample_meta = sample_meta,
      group_colors = grp_cols,
      feature_labels = rownames(mat),
      heatmap_name = hm_name_auto,
      col_fun = col_fun,
      fdr_data = fdr_list,
      fdr_col_fun = fdr_col_fun,
      fdr_legend_colors = c(fdr_low, fdr_mid, fdr_high),
      fdr_threshold = if (identical(entry$test, "ttest")) parse_p_threshold(input$two_p %||% "0.05") else parse_p_threshold(input$anova_p %||% "0.05"),
      scale_rows = isTRUE(input$zscore),
      cluster_rows = isTRUE(input$cluster),
      cluster_columns = FALSE,
      show_col_names = isTRUE(input$sample_names),
      plot_title = if (nzchar(title_user)) title_user else title_auto,
      pack_legend_direction = if (effective_legend_side %in% c("left", "right")) "vertical" else "horizontal",
      font_sizes = list(
        main_title = suppressWarnings(as.numeric(input$hm_font_title %||% 14)),
        legend_titles = suppressWarnings(as.numeric(input$hm_font_legend_title %||% 13)),
        legend_labels = suppressWarnings(as.numeric(input$hm_font_legend_label %||% 11)),
        feature_labels = suppressWarnings(as.numeric(input$hm_font_feature %||% 10)),
        sig_marks = suppressWarnings(as.numeric(input$hm_font_sigmark %||% 10))
      )
    )
    list(
      hm = hm,
      group_names = sort(unique(as.character(sample_meta$group))),
      key = key
    )
  }

  multi_layout_dims <- function(results, direction = "horizontal", per_line = 3L) {
    n <- length(results)
    if (n <= 0) return(list(rows = 1L, cols = 1L))
    mode <- input$stack_layout_mode %||% "auto"
    if (identical(mode, "custom")) {
      rows <- suppressWarnings(as.integer(input$stack_grid_rows %||% 1L))
      if (is.na(rows) || rows < 1L) rows <- 1L
      rows <- min(rows, n)
      cols <- ceiling(n / rows)
      list(rows = rows, cols = cols)
    } else {
      cols <- ceiling(sqrt(n))
      rows <- ceiling(n / cols)
      list(rows = rows, cols = cols)
    }
  }

  suggest_stack_dims <- reactive({
    n <- length(resolve_heatmap_keys())
    if (n <= 0) return(list(rows = 1L, cols = 1L))
    cols <- ceiling(sqrt(n))
    rows <- ceiling(n / cols)
    list(rows = rows, cols = cols)
  })

  observeEvent(
    list(input$stack_layout_mode, resolve_heatmap_keys()),
    {
      if (!identical(input$stack_layout_mode %||% "auto", "custom")) return()
      s <- suggest_stack_dims()
      n <- max(1L, length(resolve_heatmap_keys()))
      updateSelectInput(session, "stack_grid_rows", selected = as.character(min(s$rows, n)))
    },
    ignoreInit = TRUE
  )

  heatmap_canvas_size <- function(one) {
    h <- tryCatch(hm_calc_height(one$hm, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
    w <- tryCatch(hm_calc_width(one$hm, px_per_col = 28, min_px = 800), error = function(e) 800)
    list(width_px = w, height_px = h)
  }

  heatmap_legend_side <- function(value, default = "bottom") {
    side <- as.character(value %||% default)
    side <- if (length(side) == 0 || is.na(side[[1]]) || !nzchar(side[[1]])) default else side[[1]]
    if (!side %in% c("right", "bottom", "left", "top", "none")) default else side
  }

  heatmap_draw_legend_side <- function(side) {
    if (identical(side, "none")) "bottom" else side
  }

  heatmap_show_legend <- function(side) {
    !identical(side, "none")
  }

  capture_heatmap_canvas <- function(one, legend_side = "bottom") {
    size <- heatmap_canvas_size(one)
    side <- heatmap_legend_side(legend_side)
    grid::grid.grabExpr(
      hm_draw(
        one$hm,
        show_legend = heatmap_show_legend(side),
        legend_side = heatmap_draw_legend_side(side),
        padding = unit(c(5, 10, 5, 10), "mm")
      ),
      wrap = TRUE,
      width = size$width_px / 100,
      height = size$height_px / 100
    )
  }

  draw_multi_heatmaps <- function(results, direction = "horizontal", per_line = 3L, legend_side = "bottom") {
    n <- length(results)
    if (n == 0) return(invisible(NULL))
    dims <- multi_layout_dims(results, direction = direction, per_line = per_line)
    canvases <- lapply(results, capture_heatmap_canvas, legend_side = legend_side)
    spx <- suppressWarnings(as.numeric(input$stack_space_x %||% 0)); if (is.na(spx) || spx < 0) spx <- 0
    spy <- suppressWarnings(as.numeric(input$stack_space_y %||% 0)); if (is.na(spy) || spy < 0) spy <- 0
    gx <- min(0.2, spx / 1000)
    gy <- min(0.2, spy / 1000)
    cell_w <- if (dims$cols <= 1) 1 else (1 - (dims$cols - 1) * gx) / dims$cols
    cell_h <- if (dims$rows <= 1) 1 else (1 - (dims$rows - 1) * gy) / dims$rows
    grid::grid.newpage()
    fill_mode <- input$stack_fill_direction %||% "row"
    idx <- 1L
    if (identical(fill_mode, "col")) {
      for (c in seq_len(dims$cols)) {
        for (r in seq_len(dims$rows)) {
          if (idx > n) break
          g <- canvases[[idx]]
          x_left <- (c - 1) * (cell_w + gx)
          y_top <- 1 - (r - 1) * (cell_h + gy)
          grid::pushViewport(grid::viewport(
            x = grid::unit(x_left, "npc"),
            y = grid::unit(y_top, "npc"),
            width = grid::unit(cell_w, "npc"),
            height = grid::unit(cell_h, "npc"),
            just = c("left", "top"),
            clip = "on"
          ))
          grid::grid.draw(g)
          if (isTRUE(input$canvas_border)) {
            grid::grid.rect(gp = grid::gpar(col = "#000000", fill = NA, lwd = 1))
          }
          grid::popViewport()
          idx <- idx + 1L
        }
      }
    } else {
      for (r in seq_len(dims$rows)) {
        for (c in seq_len(dims$cols)) {
          if (idx > n) break
          g <- canvases[[idx]]
          x_left <- (c - 1) * (cell_w + gx)
          y_top <- 1 - (r - 1) * (cell_h + gy)
          grid::pushViewport(grid::viewport(
            x = grid::unit(x_left, "npc"),
            y = grid::unit(y_top, "npc"),
            width = grid::unit(cell_w, "npc"),
            height = grid::unit(cell_h, "npc"),
            just = c("left", "top"),
            clip = "on"
          ))
          grid::grid.draw(g)
          if (isTRUE(input$canvas_border)) {
            grid::grid.rect(gp = grid::gpar(col = "#000000", fill = NA, lwd = 1))
          }
          grid::popViewport()
          idx <- idx + 1L
        }
      }
    }
    invisible(NULL)
  }

  apply_heatmap_settings <- function(show_error = TRUE) {
    res <- stat_results()
    keys <- resolve_heatmap_keys()
    if (length(keys) == 0) {
      if (isTRUE(show_error)) showNotification("Select at least one module before generating heatmaps.", type = "error")
      return(invisible(FALSE))
    }
    tryCatch({
      hm_list <- list()
      for (k in keys) {
        entry <- res[[k]]
        if (is.null(entry) || is.null(entry$norm_mat)) next
        hm_list[[k]] <- build_heatmap_for_module(k, entry)
      }
      if (length(hm_list) == 0) stop("No valid module heatmap could be generated.", call. = FALSE)

      if (length(hm_list) == 1) {
        heatmap_result(list(type = "single", result = hm_list[[1]]$hm, results = hm_list))
      } else {
        heatmap_result(list(type = "multi", results = hm_list))
      }
      heatmap_force_default_sigmark(FALSE)
      invisible(TRUE)
    }, error = function(e) {
      if (isTRUE(show_error)) showNotification(conditionMessage(e), type = "error")
      invisible(FALSE)
    })
  }

  observeEvent(input$generate_heatmap, {
    apply_heatmap_settings(show_error = TRUE)
  })

  observeEvent(input$legend_side, {
    if (!identical(current_view(), "generate-heatmap")) return()
    if (is.null(heatmap_result())) return()
    if (isTRUE(heatmap_resetting())) return()
    apply_heatmap_settings(show_error = FALSE)
  }, ignoreInit = TRUE)

  observe({
    if (!isTRUE(heatmap_autogen_pending())) return()
    if (!identical(current_view(), "generate-heatmap")) return()
    if (isTRUE(heatmap_resetting())) return()
    if (is.null(input$module_show)) return()
    if (length(resolve_heatmap_keys()) > 1 && is.null(input$stack_layout_mode)) return()
    if (is.null(input$legend_side)) return()
    if (is.null(input$heatmap_dpi)) return()
    ok <- isTRUE(apply_heatmap_settings(show_error = FALSE))
    if (ok) heatmap_autogen_pending(FALSE)
  })

  output$heatmap_plot <- renderPlot({
    req(!is.null(heatmap_result()))
    hr <- heatmap_result()
    side <- heatmap_legend_side(input$legend_side %||% "bottom")
    if (!is.null(hr$type) && identical(hr$type, "multi")) {
      draw_multi_heatmaps(
        results = unname(hr$results),
        direction = "horizontal",
        per_line = 3L,
        legend_side = side
      )
    } else {
      hm_draw(
        hr$result %||% hr,
        show_legend = heatmap_show_legend(side),
        legend_side = heatmap_draw_legend_side(side),
        padding = unit(c(5, 10, 5, 10), "mm")
      )
    }
  },
  height = function() {
    flags <- preview_fit_flags()
    if (isTRUE(flags$fit_h)) return(760L)
    hr <- heatmap_result()
    if (is.null(hr)) return(600L)
    if (!is.null(hr$type) && identical(hr$type, "multi")) {
      hs <- vapply(unname(hr$results), function(x) {
        tryCatch(hm_calc_height(x$hm, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
      }, numeric(1))
      dims <- multi_layout_dims(unname(hr$results), direction = "horizontal", per_line = 3L)
      cell_h <- max(hs, na.rm = TRUE)
      as.integer(max(600, dims$rows * cell_h))
    } else {
      tryCatch(hm_calc_height(hr$result %||% hr, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
    }
  },
  width = function() {
    flags <- preview_fit_flags()
    if (isTRUE(flags$fit_w)) {
      panel_w <- suppressWarnings(as.numeric(session$clientData$output_heatmap_plot_width))
      if (length(panel_w) == 0 || is.null(panel_w) || !is.finite(panel_w[[1]]) || is.na(panel_w[[1]]) || panel_w[[1]] < 500) return(900L)
      return(as.integer(panel_w[[1]]))
    }

    hr <- heatmap_result()
    if (is.null(hr)) return(800L)
    if (!is.null(hr$type) && identical(hr$type, "multi")) {
      ws <- vapply(unname(hr$results), function(x) {
        tryCatch(hm_calc_width(x$hm, px_per_col = 28, min_px = 800), error = function(e) 800)
      }, numeric(1))
      dims <- multi_layout_dims(unname(hr$results), direction = "horizontal", per_line = 3L)
      cell_w <- max(ws, na.rm = TRUE)
      return(as.integer(max(800, dims$cols * cell_w)))
    }
    tryCatch(hm_calc_width(hr$result %||% hr, px_per_col = 28, min_px = 800), error = function(e) 800)
  }
)

  fname_gen <- function(ext) {
    function() {
      keys <- selected_module_keys()
      nm_raw <- if (length(keys) == 1) keys[[1]] else paste0("multi_", length(keys), "_modules")
      nm <- gsub("[^A-Za-z0-9]+", "_", nm_raw)
      dpi <- input$heatmap_dpi %||% "300"
      paste0("heatmap_", nm, "_", dpi, "dpi.", ext)
    }
  }

  content_gen <- function(format) {
    function(file) {
      tryCatch({
        req(heatmap_result())
        hr <- heatmap_result()
        dpi <- suppressWarnings(as.numeric(input$heatmap_dpi %||% 300))
        if (is.na(dpi) || dpi <= 0) dpi <- 300

        if (!is.null(hr$type) && identical(hr$type, "multi")) {
          hs <- vapply(unname(hr$results), function(x) {
            h <- tryCatch(hm_calc_height(x$hm, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
            if (is.character(h) || is.null(h) || is.na(h)) 600 else as.numeric(h)
          }, numeric(1))
          ws <- vapply(unname(hr$results), function(x) {
            w <- tryCatch(hm_calc_width(x$hm, px_per_col = 28, min_px = 800), error = function(e) 800)
            if (is.character(w) || is.null(w) || is.na(w)) 800 else as.numeric(w)
          }, numeric(1))
          dims <- multi_layout_dims(unname(hr$results), direction = "horizontal", per_line = 3L)
          base_h <- dims$rows * max(hs, na.rm = TRUE)
          base_w <- dims$cols * max(ws, na.rm = TRUE)
        } else {
          base_h <- tryCatch(hm_calc_height(hr$result %||% hr, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
          base_w <- tryCatch(hm_calc_width(hr$result %||% hr, px_per_col = 28, min_px = 800), error = function(e) 800)
        }
        base_h <- suppressWarnings(as.numeric(base_h)); if (is.na(base_h) || base_h <= 0) base_h <- 600
        base_w <- suppressWarnings(as.numeric(base_w)); if (is.na(base_w) || base_w <= 0) base_w <- 800
        max_export_px <- 30000
        if (base_h > max_export_px || base_w > max_export_px) {
          stop(
            sprintf(
              "Heatmap is too large to export (%dx%d px). Please lower DPI or reduce the number of displayed features or modules.",
              as.integer(base_w), as.integer(base_h)
            ),
            call. = FALSE
          )
        }

        calc_h_inches <- base_h / 100
        calc_w_inches <- base_w / 100
        w_px <- calc_w_inches * dpi
        h_px <- calc_h_inches * dpi

      max_side_px <- 30000
      max_area_px <- 6e7
      if (is.na(w_px) || is.na(h_px) || w_px <= 0 || h_px <= 0) {
        stop("Invalid export size detected. Please adjust heatmap settings and try again.", call. = FALSE)
      }
      if (w_px > max_side_px || h_px > max_side_px || (w_px * h_px) > max_area_px) {
        stop(
          sprintf(
            "Heatmap is too large to export (%dx%d px). Please lower DPI or reduce displayed features/modules (e.g., Significant only, fewer modules/subclasses, or a denser layout).",
            as.integer(round(w_px)), as.integer(round(h_px))
          ),
          call. = FALSE
        )
      }

        tryCatch({
        if (format == "tiff") tiff(file, width = w_px, height = h_px, res = dpi, compression = "lzw")
        else if (format == "pdf") pdf(file, width = calc_w_inches, height = calc_h_inches)
        else if (format == "png") png(file, width = w_px, height = h_px, res = dpi)
        else if (format == "jpeg") jpeg(file, width = w_px, height = h_px, res = dpi, quality = 100)
        else if (format == "svg") svg(filename = file, width = calc_w_inches, height = calc_h_inches)
        else stop("Unsupported format: ", format, call. = FALSE)
        }, error = function(e) {
          stop(
            paste0(
              "Export device failed (", conditionMessage(e),
              "). Please lower DPI or reduce displayed features/modules."
            ),
            call. = FALSE
          )
        })

        side <- heatmap_legend_side(input$legend_side %||% "bottom")
        if (!is.null(hr$type) && identical(hr$type, "multi")) {
          draw_multi_heatmaps(
            results = unname(hr$results),
            direction = "horizontal",
            per_line = 3L,
            legend_side = side
          )
        } else {
          hm_draw(
            hr$result %||% hr,
            show_legend = heatmap_show_legend(side),
            legend_side = heatmap_draw_legend_side(side),
            padding = unit(c(5, 10, 5, 10), "mm")
          )
        }
        dev.off()
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error")
        stop(conditionMessage(e), call. = FALSE)
      })
    }
  }

  output$download_heatmap_png <- downloadHandler(filename = fname_gen("png"), content = content_gen("png"))
  output$download_heatmap_jpeg <- downloadHandler(filename = fname_gen("jpeg"), content = content_gen("jpeg"))
  output$download_heatmap_tiff <- downloadHandler(filename = fname_gen("tiff"), content = content_gen("tiff"))
  output$download_heatmap_pdf <- downloadHandler(filename = fname_gen("pdf"), content = content_gen("pdf"))

  is_export_size_valid <- reactive({
    hr <- heatmap_result()
    if (is.null(hr)) return(TRUE)
    dpi <- suppressWarnings(as.numeric(input$heatmap_dpi %||% 300))
    if (is.na(dpi) || dpi <= 0) dpi <- 300

    if (!is.null(hr$type) && identical(hr$type, "multi")) {
      hs <- vapply(unname(hr$results), function(x) {
        h <- tryCatch(hm_calc_height(x$hm, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
        if (is.character(h) || is.null(h) || is.na(h)) 600 else as.numeric(h)
      }, numeric(1))
      ws <- vapply(unname(hr$results), function(x) {
        w <- tryCatch(hm_calc_width(x$hm, px_per_col = 28, min_px = 800), error = function(e) 800)
        if (is.character(w) || is.null(w) || is.na(w)) 800 else as.numeric(w)
      }, numeric(1))
      dims <- multi_layout_dims(unname(hr$results), direction = "horizontal", per_line = 3L)
      base_h <- dims$rows * max(hs, na.rm = TRUE)
      base_w <- dims$cols * max(ws, na.rm = TRUE)
    } else {
      base_h <- tryCatch(hm_calc_height(hr$result %||% hr, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
      base_w <- tryCatch(hm_calc_width(hr$result %||% hr, px_per_col = 28, min_px = 800), error = function(e) 800)
    }
    base_h <- suppressWarnings(as.numeric(base_h)); if (is.na(base_h) || base_h <= 0) base_h <- 600
    base_w <- suppressWarnings(as.numeric(base_w)); if (is.na(base_w) || base_w <= 0) base_w <- 800
    w_px <- (base_w / 100) * dpi
    h_px <- (base_h / 100) * dpi
    max_side_px <- 30000
    max_area_px <- 6e7
    !(is.na(w_px) || is.na(h_px) || w_px <= 0 || h_px <= 0 || w_px > max_side_px || h_px > max_side_px || (w_px * h_px) > max_area_px)
  })

  export_size_info <- reactive({
    hr <- heatmap_result()
    if (is.null(hr)) return(NULL)
    dpi <- suppressWarnings(as.numeric(input$heatmap_dpi %||% 300))
    if (is.na(dpi) || dpi <= 0) dpi <- 300

    if (!is.null(hr$type) && identical(hr$type, "multi")) {
      hs <- vapply(unname(hr$results), function(x) {
        h <- tryCatch(hm_calc_height(x$hm, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
        if (is.character(h) || is.null(h) || is.na(h)) 600 else as.numeric(h)
      }, numeric(1))
      ws <- vapply(unname(hr$results), function(x) {
        w <- tryCatch(hm_calc_width(x$hm, px_per_col = 28, min_px = 800), error = function(e) 800)
        if (is.character(w) || is.null(w) || is.na(w)) 800 else as.numeric(w)
      }, numeric(1))
      dims <- multi_layout_dims(unname(hr$results), direction = "horizontal", per_line = 3L)
      base_h <- dims$rows * max(hs, na.rm = TRUE)
      base_w <- dims$cols * max(ws, na.rm = TRUE)
    } else {
      base_h <- tryCatch(hm_calc_height(hr$result %||% hr, base_px = 500, px_per_row = 14, min_px = 600), error = function(e) 600)
      base_w <- tryCatch(hm_calc_width(hr$result %||% hr, px_per_col = 28, min_px = 800), error = function(e) 800)
    }
    base_h <- suppressWarnings(as.numeric(base_h)); if (is.na(base_h) || base_h <= 0) base_h <- 600
    base_w <- suppressWarnings(as.numeric(base_w)); if (is.na(base_w) || base_w <= 0) base_w <- 800
    w_px <- (base_w / 100) * dpi
    h_px <- (base_h / 100) * dpi
    list(w_px = as.integer(round(w_px)), h_px = as.integer(round(h_px)), dpi = as.integer(round(dpi)))
  })

  output$heatmap_export_status_ui <- renderUI({
    info <- export_size_info()
    if (is.null(info) || isTRUE(is_export_size_valid())) return(NULL)
    tags$div(
      class = "help-text",
      sprintf(
        "Export disabled due to large heatmap size (%dx%d px at %d DPI). Please adjust settings to reduce number of features or modules on heatmaps.",
        info$w_px, info$h_px, info$dpi
      )
    )
  })

  output$heatmap_export_buttons_ui <- renderUI({
    if (isTRUE(is_export_size_valid())) {
      tags$div(
        class = "export-grid",
        downloadButton("download_heatmap_tiff", "TIFF", class = "indigo-btn"),
        downloadButton("download_heatmap_pdf", "PDF", class = "dark-button pdf-btn"),
        downloadButton("download_heatmap_png", "PNG", class = "blue-btn"),
        downloadButton("download_heatmap_jpeg", "JPEG", class = "amber-btn")
      )
    } else {
      tags$div(
        class = "export-grid",
        tags$button(type = "button", class = "indigo-btn export-disabled-button", "TIFF"),
        tags$button(type = "button", class = "dark-button pdf-btn export-disabled-button", "PDF"),
        tags$button(type = "button", class = "blue-btn export-disabled-button", "PNG"),
        tags$button(type = "button", class = "amber-btn export-disabled-button", "JPEG")
      )
    }
  })

  output$page_ui <- renderUI({
    switch(current_view(),
      `analysis-mode` = analysis_mode_page(),
      selection = selection_page(),
      `transcriptomics-source` = transcriptomics_source_page(),
      `transcriptomics-upload` = transcriptomics_upload_page(),
      `transcriptomics-config` = transcriptomics_config_page(),
      `transcriptomics-pathway` = transcriptomics_pathway_page(),
      `transcriptomics-manual` = transcriptomics_manual_page(),
      `transcriptomics-heatmap` = transcriptomics_heatmap_page(),
      upload = upload_page(),
      `analysis-level` = analysis_level_page(),
      `statistical-analysis` = statistical_page(),
      `generate-heatmap` = generate_heatmap_page(),
      analysis_mode_page()
    )
  })
}

shinyApp(ui, server)
