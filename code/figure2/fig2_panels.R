# fig2_panels.R -- plotting functions for the panels of Figure 2, used by analysis/figure2.Rmd.
# Input: the per-cell table output/figure2/fig2_cells.rds and the per-run table output/figure2/fig2_runs.tsv
# (06_collect.R). Output: ggplot objects (nothing is written to disk).
#   umap_panel()   UMAP of the simulated cells coloured by the truth, the SCADS score (cells with FDR >= 0.05 in grey,
#                  "NS") or the SCAVENGE TRS, on a white-to-purple ramp. The colour range of the truth and SCADS panels
#                  is at least 5 wide (a narrower range is widened around its middle), so that similar scores look
#                  similar.
#   inset_panel()  truth (y) against the score (x) for all cells of the run shown, with the Spearman r
#   strip_panel()  Spearman r and AUC of the score in the 20 GWAS replicates of the setting (blue) and in the run shown
#                  (orange); AUC: the score as a classifier of the top 5% of cells by the truth
#   score_panel()  a score UMAP with the inset and the strips in its bottom-right corner
#   setting_row()  the three panels of one setting (truth, SCADS, SCAVENGE)
suppressPackageStartupMessages({ library(ggplot2); library(cowplot); library(patchwork) })

purple  <- c("white", "#DCD0FF", "#A884FF", "#6A45B1", "#421766")
blue    <- "#2166AC"; orange <- "#E66101"; grey_nocall <- "#B3B3B3"; grey_ns <- "darkgray"

widen <- function(r, w = 5) if (diff(r) < w) mean(r) + c(-w, w) / 2 else r

ticks3 <- function(lim) {        # three round colour-bar values, between 8% and 85-95% of the bar from its top
  lo <- lim[1]; hi <- lim[2]; top <- hi - 0.08 * (hi - lo)
  for (bot in c(0.85, 0.90, 0.95)) { b <- hi - bot * (hi - lo)
    for (mode in 1:3) for (st in c(5, 2.5, 2, 1.5, 1, 0.5, 0.25, 0.2, 0.1, 0.05)) { if (st < 0.20 * (hi - lo)) next
      u <- c(st, 0.5, st / 2)[mode]; t0 <- ceiling(b / u - 1e-9) * u; t <- round(t0 + (0:2) * st, 4)
      if (t[3] <= top + 1e-9) return(t) } }
  pretty(lim, 3) }

umap_panel <- function(d, value, title, min_range = NULL, ns = FALSE) {
  v   <- d[[value]]; lim <- range(v); if (!is.null(min_range)) lim <- widen(lim, min_range)
  d$col <- if (ns) ifelse(d$scads_fdr < 0.05, v, NA_real_) else v
  p <- ggplot(d, aes(UMAP1, UMAP2)) +
    geom_point(aes(colour = col), size = 0.6, alpha = 0.7, stroke = 0) +
    scale_colour_gradientn(colours = purple, values = scales::rescale(c(0, 0.25, 0.5, 0.75, 1)), limits = lim,
                           breaks = ticks3(lim), labels = as.character, oob = scales::squish, na.value = grey_ns,
                           name = title,
                           guide = guide_colourbar(order = 1, barwidth = unit(2.6, "mm"), barheight = unit(13, "mm"),
                                                   ticks = FALSE, title.position = "top")) +
    theme_minimal(base_size = 8) +
    theme(axis.text = element_blank(), axis.title = element_blank(),
          panel.grid = element_line(colour = "#EBEBEB", linewidth = 0.25), legend.position = "right",
          legend.justification = "top", legend.title = element_text(size = 8),
          legend.text = element_text(size = 7), legend.ticks = element_blank(), legend.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(0, "mm"), legend.key.height = unit(3, "mm"), plot.margin = margin(2, 2, 2, 2))
  if (ns) p <- p + geom_point(data = d[1, ], aes(shape = "NS"), alpha = 0) +
    scale_shape_manual(values = c(NS = 15), name = NULL,
                       guide = guide_legend(order = 2, override.aes = list(alpha = 1, size = 3.2, colour = grey_ns)))
  p
}

inset_panel <- function(score, truth, xlab) {
  r <- cor(score, truth, method = "spearman")
  ggplot(data.frame(score, truth), aes(score, truth)) +
    geom_point(colour = blue, size = 0.12, alpha = 0.6, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = blue, linewidth = 0.3) +
    annotate("text", x = Inf, y = -Inf, hjust = 1, vjust = -0.5, label = sprintf("r = %.2f", r), size = 2.7) +
    labs(x = xlab, y = NULL, title = "Truth") + theme_classic(base_size = 8) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), plot.background = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(linewidth = 0.35, arrow = grid::arrow(length = unit(1.1, "mm"), type = "closed")),
          plot.title = element_text(size = 8, hjust = 0, margin = margin(0, 0, 1, 0)),
          axis.title.x = element_text(size = 8, hjust = 0, margin = margin(1, 0, 0, 0)), plot.margin = margin(1, 3, 1, 1))
}

swarm <- function(v, H = 20) {   # beeswarm offsets in dot diameters; the 0-1 axis is H dot diameters tall
  o <- order(v); xs <- numeric(length(v)); cand <- c(0, -0.5, 0.5, -1, 1, -1.5, 1.5)
  for (i in seq_along(o)) { j <- o[i]; prev <- o[seq_len(i - 1)]
    dmin <- sapply(cand, function(cx) if (!length(prev)) Inf else min(sqrt((cx - xs[prev])^2 + ((v[j] - v[prev]) * H)^2)))
    xs[j] <- if (any(dmin >= 0.8)) cand[which(dmin >= 0.8)[1]] else cand[which.max(dmin)] }
  xs }

strip_column <- function(v, shown, fill, title) {
  d <- data.frame(y = pmax(v, 0), x = swarm(pmax(v, 0)), col = ifelse(shown, orange, fill), shown = shown)
  d <- d[order(d$shown), ]                                   # the run shown is drawn last, on top
  ggplot(d, aes(x, y)) + geom_point(aes(colour = I(col)), size = 0.75, stroke = 0) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "", "1")) +
    coord_cartesian(xlim = c(-2, 2), ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL, title = title) + theme_classic(base_size = 7) +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_blank(),
          axis.line.y = element_line(linewidth = 0.3), axis.ticks.y = element_line(linewidth = 0.3),
          axis.ticks.length.y = unit(0.6, "mm"), axis.text.y = element_text(size = 6, margin = margin(0, 0.5, 0, 0)),
          plot.title = element_text(size = 8, hjust = 0.5, margin = margin(0, 0, 3, 0)),
          plot.background = element_blank(), panel.background = element_blank(), plot.margin = margin(1, 1, 1, 1))
}

strip_panel <- function(runs, method) {        # method: "scads" or "scavenge"
  r <- runs[[paste0(method, "_r")]]; a <- runs[[paste0(method, "_auc")]]
  fill <- if (method == "scads") ifelse(runs$scads_n_sig > 0, blue, grey_nocall) else rep(blue, nrow(runs))
  strip_column(r, runs$shown, fill, "r") | strip_column(a, runs$shown, fill, "AUC")
}

with_legend <- function(u, umap_width) {   # the UMAP in a fixed share of the panel width, its legend to the right
  leg <- cowplot::get_legend(u)
  ggdraw() + draw_plot(u + theme(legend.position = "none"), x = 0, y = 0, width = umap_width, height = 1) +
    draw_grob(leg, x = umap_width + 0.01, y = 0.52, width = 1 - umap_width - 0.01, height = 0.46, hjust = 0, vjust = 0)
}

truth_panel <- function(d) with_legend(umap_panel(d, "truth", "Truth", min_range = 5), umap_width = 0.80)

score_panel <- function(d, runs, method) {
  if (method == "scads") {
    u <- umap_panel(d, "scads_score", "SCADS score", min_range = 5, ns = TRUE); x <- d$scads_score; xl <- "SCADS score"
  } else {
    u <- umap_panel(d, "trs", "TRS"); x <- d$trs; xl <- "TRS"
  }
  with_legend(u, umap_width = 0.74) +
    draw_plot(strip_panel(runs, method), x = 0.825, y = 0.03, width = 0.175, height = 0.41) +
    draw_plot(inset_panel(x, d$truth, xl), x = 0.635, y = 0.0, width = 0.19, height = 0.44)
}

setting_row <- function(cells, runs, s, tags) {
  d <- cells[cells$setting == s, ]; rs <- runs[runs$setting == s, ]
  wrap_plots(truth_panel(d), score_panel(d, rs, "scads"), score_panel(d, rs, "scavenge"), nrow = 1,
             widths = c(0.8, 1, 1)) +
    plot_annotation(tag_levels = list(tags)) & theme(plot.tag = element_text(size = 9, face = "bold"))
}
