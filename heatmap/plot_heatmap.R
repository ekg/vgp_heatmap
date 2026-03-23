#!/usr/bin/env Rscript
# Lower-triangular pairwise genome similarity heatmap
# with species labels along the diagonal and optional phylogeny
#
# Usage: Rscript plot_heatmap.R [output.pdf]
#
# Configuration is in the SETTINGS block below.

library(ggplot2)
library(dplyr)
library(scales)
library(viridis)
library(grid)

# ── SETTINGS ──────────────────────────────────────────────────────────────────

# Output
args <- commandArgs(trailingOnly = TRUE)
output_file <- if (length(args) >= 1) args[1] else "vgp_heatmap.pdf"

# Data directory (where the TSV files live)
data_dir <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) "."
)
if (is.na(data_dir) || data_dir == "") data_dir <- "."

# Color scale transform for weighted Jaccard similarity.
# Options: "log10", "sqrt", "identity" (linear), "log2"
color_transform <- "log10"

# Color palette: "viridis", "magma", "plasma", "inferno", "cividis",
#                or a vector of colors for scale_fill_gradientn
color_palette <- "viridis"

# Quantile clipping for color scale (avoid extreme outliers dominating)
color_quantile_low  <- 0.01
color_quantile_high <- 0.99

# Show phylogeny on the left margin?
show_tree <- TRUE

# Label format along diagonal: {species}, {common}, {vgp}
label_format <- "{common}  |  {species}  [{vgp}]"

# Subset: set to NULL for all species, or a numeric range like c(1, 100)
species_range <- NULL

# PDF dimensions — set to NULL for auto, or explicit inches
# Keep the ~1.17:1 aspect ratio; A4-ish scale for usable zoom in viewers
pdf_width  <- 14
pdf_height <- 12

# Font size for diagonal labels (in mm, ggplot2 convention for geom_text)
label_size_mm <- 2.0

# Tree line thickness
tree_linewidth <- 0.3

# ── HELPER: darken a hex color ────────────────────────────────────────────────

darken_color <- function(hex, factor = 0.4) {
  # Mix color with black by the given factor (0 = unchanged, 1 = black)
  r <- strtoi(substr(hex, 2, 3), 16)
  g <- strtoi(substr(hex, 4, 5), 16)
  b <- strtoi(substr(hex, 6, 7), 16)
  r <- round(r * (1 - factor))
  g <- round(g * (1 - factor))
  b <- round(b * (1 - factor))
  sprintf("#%02X%02X%02X", r, g, b)
}

# ── LOAD DATA ─────────────────────────────────────────────────────────────────

cat("Loading data...\n")

meta <- read.delim(file.path(data_dir, "species_metadata.tsv"),
                   stringsAsFactors = FALSE)
tri  <- read.delim(file.path(data_dir, "lower_tri_matrix.tsv"),
                   stringsAsFactors = FALSE)
tree_raw <- read.delim(file.path(data_dir, "tree_lines.tsv"),
                       stringsAsFactors = FALSE)

# Total species count (before subsetting) — needed for tree coordinate transform
N_total <- max(meta$idx) + 1

# ── SUBSET ────────────────────────────────────────────────────────────────────

if (!is.null(species_range)) {
  keep_idx <- seq(species_range[1], species_range[2]) - 1  # 0-based
  meta <- meta %>% filter(idx %in% keep_idx)
  tri  <- tri  %>% filter(row %in% keep_idx & col %in% keep_idx)

  # Remap indices to be contiguous
  idx_map <- setNames(seq_along(keep_idx) - 1, keep_idx)
  meta$idx <- idx_map[as.character(meta$idx)]
  tri$row  <- idx_map[as.character(tri$row)]
  tri$col  <- idx_map[as.character(tri$col)]
}

n <- nrow(meta)
cat(sprintf("Plotting %d species, %d cells\n", n, nrow(tri)))

# ── BUILD LABELS ──────────────────────────────────────────────────────────────

meta$label <- sapply(seq_len(nrow(meta)), function(i) {
  s <- label_format
  sp_display <- gsub("_", " ", meta$species[i])
  s <- gsub("\\{species\\}", sp_display, s)
  s <- gsub("\\{common\\}",  meta$common_name[i], s)
  s <- gsub("\\{vgp\\}",     meta$vgp_name[i], s)
  # Clean up empty brackets/parens
  s <- gsub("\\(\\s*\\)", "", s)
  s <- gsub("\\[\\s*\\]", "", s)
  s <- gsub("\\|\\s*$", "", s)
  s <- trimws(gsub("\\s+", " ", s))
  s
})

# Darken clade colors for text readability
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

# ── PLOT ──────────────────────────────────────────────────────────────────────

cat("Building plot...\n")

# Coordinate system:
#   x = column index (0..n-1), left to right
#   y = n-1-row, so species 0 is at TOP-LEFT
# Lower triangle: row > col => bottom-left of diagonal
# Diagonal runs top-left to bottom-right
# Labels at +45deg extend from diagonal UP and RIGHT into the white upper triangle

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
  x = meta$idx,
  y = meta$idx,
  label = meta$label,
  clade_color = meta$clade_color,
  label_color = meta$label_color,
  stringsAsFactors = FALSE
)

# ── TREE SETUP ────────────────────────────────────────────────────────────────

tree_width_units <- n * 0.15

if (show_tree && nrow(tree_raw) > 0) {
  # The tree y-coordinates are in the FULL dataset space: y = N_total - 0.5 - idx
  # We need to convert to our subset space.
  # First, get the original idx range for our subset
  if (!is.null(species_range)) {
    orig_idx <- seq(species_range[1], species_range[2]) - 1
    # In original coords, our y range is:
    #   top species: y_orig = N_total - 0.5 - orig_idx[1]
    #   bottom species: y_orig = N_total - 0.5 - orig_idx[n]
    y_orig_top <- N_total - 0.5 - min(orig_idx)
    y_orig_bot <- N_total - 0.5 - max(orig_idx)

    # Filter tree lines to those within our y range (with margin)
    tree_df <- tree_raw %>%
      filter(
        pmin(y1, y2) >= y_orig_bot - 1 &
        pmax(y1, y2) <= y_orig_top + 1
      ) %>%
      mutate(
        px1 = -1 - tree_width_units * (1 - x1),
        px2 = -1 - tree_width_units * (1 - x2),
        # Transform from original y to our plot y:
        # original y = N_total - 0.5 - orig_idx
        # our plot y = n - 1 - new_idx = n - 1 - (orig_idx - min(orig_idx))
        # So: plot_y = n - 1 - (N_total - 0.5 - orig_y - min(orig_idx))
        #            = n - 1 - N_total + 0.5 + orig_y + min(orig_idx)
        py1 = y1 - y_orig_bot,
        py2 = y2 - y_orig_bot
      )
  } else {
    tree_df <- tree_raw %>%
      mutate(
        px1 = -1 - tree_width_units * (1 - x1),
        px2 = -1 - tree_width_units * (1 - x2),
        py1 = y1 - 0.5,
        py2 = y2 - 0.5
      )
  }
} else {
  tree_df <- NULL
  tree_width_units <- 0
}

# ── PDF SIZE ──────────────────────────────────────────────────────────────────

if (is.null(pdf_width)) {
  # Target a manageable PDF: ~40 inches for 581 species
  cell_in <- max(0.065, 4.0 / n)
  matrix_in <- n * cell_in
  tree_in <- if (show_tree) tree_width_units * cell_in else 0
  # Labels at 45deg overhang: estimate max label ~60 chars, ~1mm each at label_size_mm
  label_overhang_units <- 80  # data units of label overhang
  label_overhang_in <- label_overhang_units * cell_in
  pdf_width  <- tree_in + matrix_in + label_overhang_in + 0.5
  pdf_height <- matrix_in + label_overhang_in * 0.7 + 0.5
}

cat(sprintf("PDF size: %.1f x %.1f inches\n", pdf_width, pdf_height))

# ── ASSEMBLE PLOT ─────────────────────────────────────────────────────────────

# Tight limits: just enough for tree, matrix, and label overhang
label_overhang <- 80  # data-coord units for label text at 45deg
x_lo <- if (!is.null(tree_df) && nrow(tree_df) > 0) -1 - tree_width_units - 1 else -1
x_hi <- n + label_overhang
y_lo <- -1
y_hi <- n + label_overhang * 0.7

p <- ggplot() +

  # 1. Heatmap tiles (lower triangle only)
  geom_tile(
    data = tri_plot %>% filter(!is.na(fill_val)),
    aes(x = col, y = n - 1 - row, fill = fill_val),
    width = 1, height = 1
  ) +

  # 2. Diagonal squares (clade-colored)
  geom_tile(
    data = diag_df,
    aes(x = x, y = n - 1 - y),
    fill = diag_df$clade_color,
    color = "white", linewidth = 0.15,
    width = 1, height = 1
  ) +

  # 3. Species labels at +45 degrees (into upper-right white space)
  geom_text(
    data = diag_df,
    aes(x = x + 0.6, y = n - 1 - y + 0.1, label = label),
    hjust = 0, vjust = 0.5,
    size = label_size_mm,
    angle = 45,
    color = diag_df$label_color,
    family = "sans",
    fontface = "bold"
  ) +

  # 4. Color scale
  {
    if (is.character(color_palette) && length(color_palette) == 1) {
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
  } +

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
    legend.background = element_rect(fill = alpha("white", 0.85), color = "grey80",
                                     linewidth = 0.3),
    plot.margin = margin(10, 10, 10, 10, unit = "mm")
  )

# ── ADD TREE ──────────────────────────────────────────────────────────────────

if (!is.null(tree_df) && nrow(tree_df) > 0) {
  p <- p +
    geom_segment(
      data = tree_df,
      aes(x = px1, y = py1, xend = px2, yend = py2),
      color = tree_df$color,
      linewidth = tree_linewidth,
      lineend = "round"
    )
}

# ── SAVE ──────────────────────────────────────────────────────────────────────

cat(sprintf("Saving %s...\n", output_file))

ggsave(
  output_file, p,
  width = pdf_width, height = pdf_height,
  units = "in",
  device = cairo_pdf,
  limitsize = FALSE
)

cat("Done!\n")
