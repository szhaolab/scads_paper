# fig4_panels.R -- summaries and plot functions for Figure 4, sourced by analysis/figure4.Rmd.
#
# Input: the per-cell table and the heterogeneity results written by 04_export_figure4.R (output/figure4/).
#   fig4_summary()     per cell type and trait: number of cells, number of significant cells (FDR < 0.05), and the mean
#                      and range (95th minus 5th percentile) of the scores of the significant cells; NA where fewer than
#                      20 cells are significant. Adds the FDR of the heterogeneity test.
#   fig4_matrix()      one statistic as a cell type x trait matrix
#   fig4_dendrogram()  trait dendrogram of panel a: complete linkage of the Euclidean distances between the traits'
#                      columns of mean scores; branches are flipped so that the leaves stay as close as the tree allows
#                      to a reference order
#   fig4_heatmap()     panels a and b (viridis colour scale from 0 to `top`, by default the maximum rounded up to a
#                      multiple of 5; grey where NA; optional stars and dendrogram)
#   fig4_bars()        panel c: one bar per cell, height = score of significant cells and 0 otherwise
# Needs ggplot2 and scales only.
suppressPackageStartupMessages({ library(ggplot2) })

MIN_SIG_CELLS <- 20   # a cell type needs at least 20 significant cells for a mean and a range

fig4_summary <- function(cells, het, alpha = 0.05) {
  sig <- !is.na(cells$fdr) & cells$fdr < alpha
  cells$sig_cs <- ifelse(sig, cells$cs, NA_real_)
  g <- split(cells$sig_cs, list(cells$cell_type, cells$trait), drop = TRUE, sep = "|")
  key <- do.call(rbind, strsplit(names(g), "|", fixed = TRUE))
  s <- data.frame(cell_type = key[, 1], trait = key[, 2],
                  n_cells = lengths(g),
                  n_sig   = vapply(g, function(v) sum(!is.na(v)), 0L),
                  mean    = vapply(g, function(v) mean(v, na.rm = TRUE), 0),
                  p5      = vapply(g, function(v) unname(quantile(v, 0.05, na.rm = TRUE)), 0),
                  p95     = vapply(g, function(v) unname(quantile(v, 0.95, na.rm = TRUE)), 0),
                  row.names = NULL, stringsAsFactors = FALSE)
  s$range <- s$p95 - s$p5
  low <- s$n_sig < MIN_SIG_CELLS
  s$mean[low] <- NA; s$range[low] <- NA
  s$het_fdr <- het$fdr[match(paste(s$cell_type, s$trait), paste(het$cell_type, het$trait))]
  s[order(s$trait, s$cell_type), ]
}

fig4_matrix <- function(s, value, traits) {
  m <- tapply(s[[value]], list(s$cell_type, s$trait), identity)
  m[sort(rownames(m)), traits, drop = FALSE]
}

fig4_dendrogram <- function(mean_m, ref_order = colnames(mean_m)) {
  hc <- hclust(dist(t(mean_m)))   # Euclidean distance, complete linkage
  reorder(as.dendrogram(hc), wts = match(colnames(mean_m), ref_order), agglo.FUN = mean)
}

# segments of a dendrogram drawn with rectangular elbows; leaves at x = 1..n in the dendrogram's order
dend_segments <- function(dend) {
  segs <- list(); n <- 0
  walk <- function(d) {
    if (is.leaf(d)) { n <<- n + 1; return(c(x = n, h = 0)) }
    kids <- lapply(d, walk)
    h <- attr(d, "height"); xs <- vapply(kids, `[[`, 0, "x")
    segs[[length(segs) + 1]] <<- data.frame(x = min(xs), xend = max(xs), y = h, yend = h)
    for (k in kids) segs[[length(segs) + 1]] <<- data.frame(x = k[["x"]], xend = k[["x"]], y = k[["h"]], yend = h)
    c(x = mean(range(xs)), h = h)
  }
  walk(dend)
  do.call(rbind, segs)
}

# Heatmap of a cell type x trait matrix in the column order given (panels a and b). `star`: logical matrix of the same
# shape; `dend`: a dendrogram whose leaf order is the column order, drawn above the columns.
fig4_heatmap <- function(m, legend_title, top = ceiling(max(m, na.rm = TRUE) / 5) * 5, star = NULL, dend = NULL,
                         dend_height = 2.6) {
  nr <- nrow(m); nc <- ncol(m)
  d <- data.frame(x = rep(seq_len(nc), each = nr), y = rep(rev(seq_len(nr)), nc), value = as.vector(m))
  # colours run from 0 to `top` (11 viridis colours); the legend runs to the next pretty break and stays at the top
  # colour above `top`
  br <- pretty(c(0, top), n = 3); lim <- max(br)
  cols <- viridisLite::viridis(11); vals <- seq(0, top, length.out = 11)
  if (lim > top) { cols <- c(cols, cols[11]); vals <- c(vals, lim) }
  p <- ggplot(d, aes(x, y)) +
    geom_tile(aes(fill = value), width = 1, height = 1) +
    scale_fill_gradientn(colours = cols, values = vals / lim,
                         limits = c(0, lim), breaks = br,
                         na.value = "grey88", oob = scales::squish, name = legend_title,
                         guide = guide_colourbar(barheight = unit(1.1, "in"), barwidth = unit(4, "mm"),
                                                 ticks.colour = "white", frame.colour = NA)) +
    scale_x_continuous(breaks = seq_len(nc), labels = colnames(m), expand = c(0, 0)) +
    scale_y_continuous(breaks = rev(seq_len(nr)), labels = rownames(m), position = "right", expand = c(0, 0)) +
    coord_fixed(ratio = 0.115 / 0.17, clip = "off") +
    theme_void(base_size = 8) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8, margin = margin(t = 3)),
          axis.text.y.right = element_text(hjust = 0, size = 8, margin = margin(l = 3)),
          legend.title = element_text(face = "bold", size = 10, margin = margin(b = 4)),
          legend.text = element_text(size = 8),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(4, 4, 4, 4))
  if (!is.null(star)) {
    ds <- data.frame(x = rep(seq_len(nc), each = nr), y = rep(rev(seq_len(nr)), nc), star = as.vector(star))
    p <- p + geom_text(data = ds[ds$star %in% TRUE, ], aes(x, y - 0.22), label = "*", colour = "white", size = 8 / .pt)
  }
  if (!is.null(dend)) {
    sg <- dend_segments(dend)
    sc <- dend_height / max(sg$y)   # dendrogram height in row units
    sg$y <- nr + 0.5 + 0.3 + sg$y * sc; sg$yend <- nr + 0.5 + 0.3 + sg$yend * sc
    p <- p + geom_segment(data = sg, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.3,
                          inherit.aes = FALSE)
  }
  p
}

# Panel c. `cells`: per-cell table (cell, cell_type, trait, cs, fdr), traits in the order of the panels. Cells are
# ordered by cell type and, within a cell type, by the asthma score (as in the legend of Fig. 4c).
fig4_bars <- function(cells, traits, order_by = "asthma", alpha = 0.05) {
  cells$sig_cs <- ifelse(!is.na(cells$fdr) & cells$fdr < alpha, cells$cs, NA_real_)
  ob <- cells[cells$trait == order_by, ]
  ord <- as.character(ob$cell[order(ob$cell_type, ob$sig_cs, na.last = TRUE)])
  d <- data.frame(cell = factor(as.character(cells$cell), levels = ord), cell_type = cells$cell_type,
                  trait = factor(as.character(cells$trait), levels = traits),
                  y = ifelse(is.na(cells$sig_cs), 0, cells$sig_cs))
  y_max <- ceiling(max(d$y) / 10) * 10
  ct <- levels(factor(d$cell_type))
  pal <- setNames(scales::hue_pal()(length(ct)), ct)
  lab <- data.frame(trait = factor(traits, levels = traits), cell = ord[max(1L, round(length(ord) * 0.012))],
                    y = max(d$y) * 0.90)
  ggplot(d, aes(cell, y, fill = cell_type)) +
    geom_col(width = 1) +
    geom_point(aes(colour = cell_type), alpha = 0, size = 0) +   # legend keys as dots
    facet_grid(trait ~ .) +
    geom_text(data = lab, aes(x = cell, y = y, label = trait), hjust = 0, vjust = 1, size = 3, inherit.aes = FALSE) +
    scale_fill_manual(values = pal, guide = "none") +
    scale_colour_manual(values = pal, guide = guide_legend(ncol = 1, override.aes = list(alpha = 1, size = 2.6))) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(c(0, 0.02))) +
    scale_x_discrete(expand = expansion(0)) +
    theme_bw(base_size = 9) +
    theme(strip.text = element_blank(), strip.background = element_blank(),
          axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_rect(fill = "grey92", colour = NA),
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.3),
          panel.spacing.y = unit(1.2, "mm"),
          legend.position = "left", legend.title = element_blank(), legend.key = element_blank(),
          legend.text = element_text(size = 7.5), legend.key.height = unit(4.2, "mm"))
}
