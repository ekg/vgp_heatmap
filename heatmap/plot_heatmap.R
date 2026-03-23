#!/usr/bin/env Rscript
# Lower-triangular pairwise genome similarity heatmap
# with species labels along the diagonal and optional phylogeny
#
# Two layout modes:
#   rotate_45 = FALSE : standard lower triangle, labels at 45 degrees
#   rotate_45 = TRUE  : diamond layout, hypotenuse vertical, labels horizontal
#
# Usage: Rscript plot_heatmap.R [output.pdf]

library(ggplot2)
library(dplyr)
library(scales)
library(viridis)
library(grid)
library(ggtext)

# ── SETTINGS ──────────────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)
output_file <- if (length(args) >= 1) args[1] else "vgp_heatmap.pdf"

data_dir <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) "."
)
if (is.na(data_dir) || data_dir == "") data_dir <- "."

# Layout: FALSE = standard lower triangle, TRUE = rotated diamond
rotate_45 <- TRUE

# Color scale transform: "log10", "sqrt", "identity", "log2"
color_transform <- "log10"

# Color palette: "viridis", "magma", "plasma", "inferno", "cividis",
#                or a vector of colors for scale_fill_gradientn
color_palette <- "viridis"

# Quantile clipping for color scale
color_quantile_low  <- 0.01
color_quantile_high <- 0.99

# Show phylogeny?
show_tree <- TRUE

# Label format: {species}, {common}, {vgp}
label_format <- "{common}  {species}  [{vgp}]"

# Subset: NULL for all, or c(start, end) 1-indexed
species_range <- NULL

# PDF dimensions (NULL = auto)
pdf_width  <- 20
pdf_height <- 17

# Font size for diagonal labels (mm)
label_size_mm <- 1.0

# Tree line thickness
tree_linewidth <- 0.3

# ── HELPER ────────────────────────────────────────────────────────────────────

darken_color <- function(hex, factor = 0.4) {
  r <- strtoi(substr(hex, 2, 3), 16)
  g <- strtoi(substr(hex, 4, 5), 16)
  b <- strtoi(substr(hex, 6, 7), 16)
  sprintf("#%02X%02X%02X",
          round(r * (1 - factor)), round(g * (1 - factor)), round(b * (1 - factor)))
}

# ── LOAD DATA ─────────────────────────────────────────────────────────────────

cat("Loading data...\n")

meta <- read.delim(file.path(data_dir, "species_metadata.tsv"),
                   stringsAsFactors = FALSE)
tri  <- read.delim(file.path(data_dir, "lower_tri_matrix.tsv"),
                   stringsAsFactors = FALSE)
tree_raw <- read.delim(file.path(data_dir, "tree_lines.tsv"),
                       stringsAsFactors = FALSE)

N_total <- max(meta$idx) + 1

# ── SUBSET ────────────────────────────────────────────────────────────────────

if (!is.null(species_range)) {
  keep_idx <- seq(species_range[1], species_range[2]) - 1
  meta <- meta %>% filter(idx %in% keep_idx)
  tri  <- tri  %>% filter(row %in% keep_idx & col %in% keep_idx)
  idx_map <- setNames(seq_along(keep_idx) - 1, keep_idx)
  meta$idx <- idx_map[as.character(meta$idx)]
  tri$row  <- idx_map[as.character(tri$row)]
  tri$col  <- idx_map[as.character(tri$col)]
}

n <- nrow(meta)
cat(sprintf("Plotting %d species, %d cells\n", n, nrow(tri)))

# ── BUILD LABELS ──────────────────────────────────────────────────────────────

meta$label <- sapply(seq_len(nrow(meta)), function(i) {
  sp_display <- gsub("_", " ", meta$species[i])
  # Strip Unicode macrons for pdf device compatibility
  sp_display <- chartr("\u0101\u014D\u0113", "aoe", sp_display)
  common <- chartr("\u0101\u014D\u0113", "aoe", meta$common_name[i])
  vgp <- meta$vgp_name[i]
  species_underscore <- meta$species[i]

  # Build HTML label: italic species, (common name), [VGP link]
  parts <- paste0("<i>", sp_display, "</i>")
  if (nchar(common) > 0) {
    parts <- paste0(parts, " (", common, ")")
  }
  if (nchar(vgp) > 0) {
    url <- paste0("https://www.genomeark.org/genomeark-all/", species_underscore, ".html")
    parts <- paste0(parts, " [", vgp, "]")
  }
  parts
})

meta$label_color <- sapply(meta$clade_color, darken_color, factor = 0.35)

# ── COLOR SCALE ───────────────────────────────────────────────────────────────

off_diag <- tri %>% filter(row != col & !is.na(weighted_jaccard) & weighted_jaccard > 0)
vmin <- quantile(off_diag$weighted_jaccard, color_quantile_low,  na.rm = TRUE)
vmax <- quantile(off_diag$weighted_jaccard, color_quantile_high, na.rm = TRUE)

cat(sprintf("Color scale range: %.6f - %.6f (%.0f%% - %.0f%% quantiles)\n",
            vmin, vmax, color_quantile_low * 100, color_quantile_high * 100))

trans_fn <- switch(color_transform,
  "log10"    = scales::log10_trans(),
  "log2"     = scales::log2_trans(),
  "sqrt"     = scales::sqrt_trans(),
  "identity" = scales::identity_trans(),
  scales::identity_trans()
)

# ── PREPARE COMMON DATA ──────────────────────────────────────────────────────

cat("Building plot...\n")

tri_plot <- tri %>%
  mutate(
    fill_val = case_when(
      row == col ~ NA_real_,
      is.na(weighted_jaccard) | weighted_jaccard <= 0 ~ NA_real_,
      weighted_jaccard < vmin ~ vmin,
      weighted_jaccard > vmax ~ vmax,
      TRUE ~ weighted_jaccard
    )
  )

diag_df <- data.frame(
  x = meta$idx, y = meta$idx,
  label = meta$label,
  clade_color = meta$clade_color,
  label_color = meta$label_color,
  stringsAsFactors = FALSE
)

# ── CLADE LABELS ──────────────────────────────────────────────────────────────

# Common names for major clades
clade_common <- c(
  "Mammalia"       = "Mammals",
  "Aves"           = "Birds",
  "Crocodilia"     = "Crocodilians",
  "Testudines"     = "Turtles",
  "Lepidosauria"   = "Lizards & Snakes",
  "Amphibia"       = "Amphibians",
  "Sarcopterygii"  = "Lobe-finned Fish",
  "Actinopterygii" = "Ray-finned Fish",
  "Chondrichthyes" = "Sharks & Rays",
  "Cyclostomata"   = "Lampreys & Hagfish",
  "Tunicata"       = "Tunicates",
  "Cephalochordata"= "Lancelets",
  "Ambulacraria"   = "Echinoderms"
)

# Compute clade ranges and center positions (in species index space)
clade_df <- meta %>%
  group_by(clade, clade_color) %>%
  summarise(idx_min = min(idx), idx_max = max(idx), .groups = "drop") %>%
  mutate(
    idx_mid = (idx_min + idx_max) / 2,
    common = clade_common[clade],
    display = paste0(common, "\n", clade),
    label_color = sapply(clade_color, darken_color, factor = 0.2)
  )

# ── TREE SETUP ────────────────────────────────────────────────────────────────

tree_width_units <- n * 0.15

if (show_tree && nrow(tree_raw) > 0) {
  if (!is.null(species_range)) {
    orig_idx <- seq(species_range[1], species_range[2]) - 1
    y_orig_top <- N_total - 0.5 - min(orig_idx)
    y_orig_bot <- N_total - 0.5 - max(orig_idx)
    tree_df <- tree_raw %>%
      filter(pmin(y1, y2) >= y_orig_bot - 1 & pmax(y1, y2) <= y_orig_top + 1) %>%
      mutate(px1 = -1 - tree_width_units * (1 - x1),
             px2 = -1 - tree_width_units * (1 - x2),
             py1 = y1 - y_orig_bot, py2 = y2 - y_orig_bot)
  } else {
    tree_df <- tree_raw %>%
      mutate(px1 = -1 - tree_width_units * (1 - x1),
             px2 = -1 - tree_width_units * (1 - x2),
             py1 = y1 - 0.5, py2 = y2 - 0.5)
  }
} else {
  tree_df <- NULL
  tree_width_units <- 0
}

# ── FILL SCALE (shared) ──────────────────────────────────────────────────────

fill_scale <- if (is.character(color_palette) && length(color_palette) == 1) {
  scale_fill_viridis_c(
    name = "Weighted\nJaccard",
    option = color_palette,
    trans = trans_fn,
    na.value = "white",
    limits = c(vmin, vmax),
    oob = scales::squish,
    breaks = scales::breaks_log(n = 6),
    labels = function(x) ifelse(x < 0.001, formatC(x, format = "e", digits = 0),
                                formatC(x, format = "f", digits = 3))
  )
} else {
  scale_fill_gradientn(
    name = "Weighted\nJaccard",
    colors = color_palette,
    trans = trans_fn,
    na.value = "white",
    limits = c(vmin, vmax),
    oob = scales::squish
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# STANDARD LAYOUT (lower triangle, labels at 45 degrees)
# ══════════════════════════════════════════════════════════════════════════════

if (!rotate_45) {

  label_overhang <- 80
  x_lo <- if (!is.null(tree_df) && nrow(tree_df) > 0) -1 - tree_width_units - 1 else -1
  x_hi <- n + label_overhang + 40  # extra room for clade labels
  y_lo <- -1
  y_hi <- n + label_overhang * 0.7

  p <- ggplot() +
    geom_tile(data = tri_plot %>% filter(!is.na(fill_val)),
              aes(x = col, y = n - 1 - row, fill = fill_val),
              width = 1, height = 1) +
    geom_tile(data = diag_df, aes(x = x, y = n - 1 - y),
              fill = diag_df$clade_color, color = "white",
              linewidth = 0.15, width = 1, height = 1) +
    geom_richtext(data = diag_df,
              aes(x = x + 0.6, y = n - 1 - y + 0.1, label = label),
              hjust = 0, vjust = 0.5, size = label_size_mm, angle = 45,
              color = diag_df$label_color, family = "sans",
              fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    fill_scale +
    scale_x_continuous(expand = c(0, 0), limits = c(x_lo, x_hi)) +
    scale_y_continuous(expand = c(0, 0), limits = c(y_lo, y_hi)) +
    coord_fixed(clip = "off") +
    theme_void() +
    theme(
      legend.position = c(0.90, 0.10),
      legend.justification = c(0.5, 0),
      legend.key.height = unit(2.5, "cm"),
      legend.key.width  = unit(0.6, "cm"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text  = element_text(size = 7),
      legend.background = element_rect(fill = alpha("white", 0.85),
                                       color = "grey80", linewidth = 0.3),
      plot.margin = margin(10, 10, 10, 10, unit = "mm")
    )

  if (!is.null(tree_df) && nrow(tree_df) > 0) {
    p <- p + geom_segment(data = tree_df,
                          aes(x = px1, y = py1, xend = px2, yend = py2),
                          color = tree_df$color, linewidth = tree_linewidth,
                          lineend = "round")
  }

  # Clade labels: placed further right of species labels, at 45 degrees
  clade_label_x <- n + label_overhang + 10
  p <- p +
    geom_text(data = clade_df,
              aes(x = clade_label_x,
                  y = n - 1 - idx_mid,
                  label = display),
              hjust = 0.5, vjust = 0.5, size = label_size_mm * 3,
              angle = 0,
              color = clade_df$label_color, family = "sans", fontface = "bold",
              lineheight = 0.8)

# ══════════════════════════════════════════════════════════════════════════════
# DIAMOND LAYOUT (rotated 45 CW, hypotenuse vertical, labels horizontal)
# ══════════════════════════════════════════════════════════════════════════════

} else {

  s2 <- 1 / sqrt(2)
  rot_x <- function(x, y) (x + y) * s2
  rot_y <- function(x, y) (-x + y) * s2

  # --- Heatmap: convert tiles to diamond polygons ---
  tile_data <- tri_plot %>%
    filter(!is.na(fill_val)) %>%
    mutate(cx = col, cy = n - 1 - row,
           rx = rot_x(cx, cy), ry = rot_y(cx, cy))

  nr <- nrow(tile_data)
  cat(sprintf("Building %d diamond polygons...\n", nr))

  heatmap_polys <- data.frame(
    id = rep(seq_len(nr), each = 4),
    fill_val = rep(tile_data$fill_val, each = 4),
    px = as.vector(rbind(tile_data$rx + s2, tile_data$rx,
                         tile_data$rx - s2, tile_data$rx)),
    py = as.vector(rbind(tile_data$ry,      tile_data$ry - s2,
                         tile_data$ry,      tile_data$ry + s2))
  )

  # --- Diagonal: diamond polygons with clade colors ---
  diag_rot <- diag_df %>%
    mutate(cx = x, cy = n - 1 - y,
           rx = rot_x(cx, cy), ry = rot_y(cx, cy))

  nd <- nrow(diag_rot)
  diag_polys <- data.frame(
    id = rep(seq_len(nd), each = 4),
    px = as.vector(rbind(diag_rot$rx + s2, diag_rot$rx,
                         diag_rot$rx - s2, diag_rot$rx)),
    py = as.vector(rbind(diag_rot$ry,      diag_rot$ry - s2,
                         diag_rot$ry,      diag_rot$ry + s2)),
    clade_color = rep(diag_rot$clade_color, each = 4)
  )

  # --- Labels: horizontal, to the right of the vertical hypotenuse ---
  label_df <- data.frame(
    lx = diag_rot$rx + 1.0,
    ly = diag_rot$ry,
    label = diag_rot$label,
    label_color = diag_rot$label_color,
    stringsAsFactors = FALSE
  )

  # --- Tree: rotate all coordinates ---
  if (!is.null(tree_df) && nrow(tree_df) > 0) {
    tree_rot <- tree_df %>%
      mutate(rpx1 = rot_x(px1, py1), rpy1 = rot_y(px1, py1),
             rpx2 = rot_x(px2, py2), rpy2 = rot_y(px2, py2))
  } else {
    tree_rot <- NULL
  }

  # --- Plot limits ---
  # Triangle after rotation: left vertex at origin, hypotenuse vertical on right
  diag_x <- (n - 1) * s2  # x-position of the vertical hypotenuse
  x_lo_r <- if (!is.null(tree_rot)) min(tree_rot$rpx1, tree_rot$rpx2) - 1 else -1
  x_hi_r <- diag_x + 170  # room for horizontal labels + clade labels
  y_lo_r <- -(n - 1) * s2 - 2
  y_hi_r <-  (n - 1) * s2 + 15  # extra padding at top to avoid clipping tree/tiles

  # --- PDF size for diamond layout (portrait) ---
  if (is.null(pdf_width)) {
    data_w <- x_hi_r - x_lo_r
    data_h <- y_hi_r - y_lo_r
    scale <- 20 / max(data_w, data_h)
    pdf_width  <- data_w * scale + 1
    pdf_height <- data_h * scale + 1
  }

  cat(sprintf("PDF size: %.1f x %.1f inches\n", pdf_width, pdf_height))

  # --- Assemble plot ---
  p <- ggplot() +
    geom_polygon(data = heatmap_polys,
                 aes(x = px, y = py, group = id, fill = fill_val)) +
    geom_polygon(data = diag_polys,
                 aes(x = px, y = py, group = id),
                 fill = diag_polys$clade_color) +
    geom_richtext(data = label_df,
              aes(x = lx, y = ly, label = label),
              hjust = 0, vjust = 0.5, size = label_size_mm, angle = 0,
              color = label_df$label_color, family = "sans",
              fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    fill_scale +
    scale_x_continuous(expand = c(0, 0), limits = c(x_lo_r, x_hi_r)) +
    scale_y_continuous(expand = c(0, 0), limits = c(y_lo_r, y_hi_r)) +
    coord_fixed(clip = "off") +
    theme_void() +
    theme(
      legend.position = c(0.05, 0.15),
      legend.justification = c(0, 0),
      legend.key.height = unit(2.5, "cm"),
      legend.key.width  = unit(0.6, "cm"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text  = element_text(size = 7),
      legend.background = element_rect(fill = alpha("white", 0.85),
                                       color = "grey80", linewidth = 0.3),
      plot.margin = margin(10, 10, 10, 10, unit = "mm")
    )

  if (!is.null(tree_rot) && nrow(tree_rot) > 0) {
    p <- p + geom_segment(data = tree_rot,
                          aes(x = rpx1, y = rpy1, xend = rpx2, yend = rpy2),
                          color = tree_rot$color, linewidth = tree_linewidth,
                          lineend = "round")
  }

  # Clade labels: horizontal, placed to the right of species labels
  # In diamond coords, diagonal is at x = diag_x. Labels start at diag_x + offset.
  # Clade labels go further right.
  clade_label_x_r <- diag_x + 130
  clade_rot_df <- clade_df %>%
    mutate(
      # y position: center of clade in rotated coords
      # diagonal y = (n-1-2*idx_mid)/sqrt(2)
      cy = (n - 1 - 2 * idx_mid) * s2
    )

  p <- p +
    geom_text(data = clade_rot_df,
              aes(x = clade_label_x_r, y = cy, label = display),
              hjust = 0.5, vjust = 0.5, size = label_size_mm * 3,
              angle = 0,
              color = clade_rot_df$label_color, family = "sans", fontface = "bold",
              lineheight = 0.8)
}

# ── SAVE ──────────────────────────────────────────────────────────────────────

cat(sprintf("Saving %s...\n", output_file))

ggsave(
  output_file, p,
  width = pdf_width, height = pdf_height,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

cat("Done!\n")
