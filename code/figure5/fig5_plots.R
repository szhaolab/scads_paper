# fig5_plots.R -- plot definitions for Figure 5 (IBD in CD8+ central memory T cells); sourced by analysis/figure5.Rmd.
#  a  fig5a_main(): every cell on the UMAP; cells with BH FDR < 0.05 coloured by SCADS score (purple ramp from 3 to the
#     maximum, lower scores squished), the others dark grey ("NS"); the pink box marks the window of the inset.
#     fig5a_inset(): the CD8+ CM cells (24_CD8.CM) in the window UMAP1 7 to 15, UMAP2 -2 to 4, coloured over their score range.
#  b  fig5b(): the 24_CD8.CM cells ordered by score: the score (red bars) and the loadings of the topics whose Pearson
#     correlation with the score across these cells has |r| >= 0.22 (topic_cor()), ordered by |r|, in viridis colours.
#  c  fig5c(): DoRothEA regulons at FDR < 0.1; x = fold enrichment (k / n) / (K / N) on an axis that starts at 1 (no
#     enrichment); colour = FDR; size = number of target genes in the regulon; ETS-family TFs in red.
#  d  fig5d_tracks(): accessibility around rs7933433 in nb equal-sized score bins of the CD8+ CM cells (the lower part of d;
#     the PIP track above it is drawn by 07_pip_track.R).
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork); library(viridisLite) })

PURPLE <- c("white", "#DCD0FF", "#A884FF", "#6A45B1", "#421766"); GREY <- "darkgray"
PINK <- "#F2CFEE"                                                  # frame of the inset
WIN <- list(x = c(7, 15), y = c(-2, 4)); CT <- "24_CD8.CM"
ETS_RE <- "^(ETS[0-9]|ETV[0-9]|ELF[0-9]|ELK[0-9]|FLI1|ERG|GABPA|SPI1|SPIB|EHF)$"
in_win <- function(d) d$BioClassification == CT & d$UMAP1 >= WIN$x[1] & d$UMAP1 <= WIN$x[2] &
  d$UMAP2 >= WIN$y[1] & d$UMAP2 <= WIN$y[2]
theme_umap <- function(base = 11) theme_minimal(base_size = base) +
  theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid.minor = element_blank())

## a ---------------------------------------------------------------------------------------------------------------------
fig5a_main <- function(cells, size = 0.2, stroke = 0.5, base = 11, box = TRUE) {
  d <- data.table(UMAP1 = cells$UMAP1, UMAP2 = cells$UMAP2, sig = ifelse(cells$fdr < 0.05, cells$cs, NA_real_))
  p <- ggplot(d, aes(UMAP1, UMAP2, colour = sig)) + geom_point(size = size, stroke = stroke, shape = 19) +
    scale_colour_gradientn(colours = PURPLE, limits = c(3, max(d$sig, na.rm = TRUE)), oob = scales::squish,
                           na.value = GREY, name = "SCADS\nscore") +
    geom_point(data = data.frame(UMAP1 = NA_real_, UMAP2 = NA_real_, k = "NS"), aes(UMAP1, UMAP2, fill = k),
               inherit.aes = FALSE, shape = 22, size = 3, colour = NA, na.rm = TRUE) +     # legend key for NS cells
    scale_fill_manual(values = c(NS = GREY), name = NULL) +
    guides(colour = guide_colourbar(order = 1), fill = guide_legend(order = 2)) + theme_umap(base)
  if (box) p <- p + annotate("rect", xmin = WIN$x[1], xmax = WIN$x[2], ymin = WIN$y[1], ymax = WIN$y[2],
                             fill = NA, colour = PINK, linewidth = 0.6)
  p
}

fig5a_inset <- function(cells, size = 1.5, stroke = 0.5, base = 11) {
  d <- cells[in_win(cells)]
  ggplot(d, aes(UMAP1, UMAP2, colour = cs)) + geom_point(size = size, stroke = stroke, shape = 19) +
    scale_colour_gradientn(colours = PURPLE, limits = range(d$cs), name = "SCADS\nscore") + theme_umap(base)
}

## b ---------------------------------------------------------------------------------------------------------------------
topic_cor <- function(cells, L) {                         # L: loadings of the 24_CD8.CM cells, in their order in `cells`
  s <- cells[BioClassification == CT]$cs
  r <- apply(L, 2, function(l) cor(s, l)); data.table(topic = names(r), r = unname(r))[order(-abs(r))]
}

fig5b <- function(cells, L, topics = topic_cor(cells, L)[abs(r) >= 0.22, topic], base = 11,
                  heights = c(2, rep(1, length(topics))), score_lab = "SCADS\nscore") {
  s <- cells[BioClassification == CT]$cs; o <- order(s)
  d <- data.table(i = seq_along(o), score = s[o], L[o, topics, drop = FALSE])
  col <- viridis(length(topics))
  th <- theme_classic(base_size = base) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 0, margin = margin(r = 6)),
          axis.text.y = element_text(colour = "black"), plot.margin = margin(1, 4, 1, 2))
  bars <- function(v, fill, alpha, lab) ggplot(d, aes(i, .data[[v]])) + geom_col(fill = fill, alpha = alpha, width = 1) +
    scale_x_continuous(expand = c(0, 0)) + labs(x = NULL, y = lab) + th +
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(d[[v]])),
                       breaks = scales::breaks_extended(n = if (v == "score") 4 else 3),
                       labels = scales::label_number(drop0trailing = TRUE))
  pl <- c(list(bars("score", "red", 0.7, score_lab)),
          lapply(seq_along(topics), function(j) bars(topics[j], col[j], 0.8, sub("^k", "Topic ", topics[j]))))
  pl[[length(pl)]] <- pl[[length(pl)]] + theme(axis.line.x = element_line())
  wrap_plots(pl, ncol = 1, heights = heights)
}

## c ---------------------------------------------------------------------------------------------------------------------
# d: enrichment table (05_target_genes_regulons.R) with term, k, GeneRatio ("k/n"), BgRatio ("K/N") and FDR.
fig5c <- function(d, fdr_cut = 0.1, base = 14, size_breaks = c(2, 4, 6, 8), ylab = "TF Regulon") {
  d <- as.data.table(d)[FDR < fdr_cut]
  ratio <- function(x) { p <- tstrsplit(x, "/"); as.numeric(p[[1]]) / as.numeric(p[[2]]) }
  d[, fold := ratio(GeneRatio) / ratio(BgRatio)]
  d[, lab := factor(term, levels = term[order(fold)])]; lv <- levels(d$lab)
  ggplot(d, aes(x = fold, y = lab)) + geom_point(aes(colour = FDR, size = k)) +
    scale_y_discrete(limits = lv) +
    scale_color_gradient(low = "darkred", high = "lightblue", name = "FDR", limits = c(0, fdr_cut)) +
    scale_size_continuous(name = "Overlap Genes", breaks = size_breaks, limits = c(1, 8)) +
    scale_x_continuous(limits = c(1, NA), expand = expansion(mult = c(0.02, 0.05)),
                       breaks = function(l) sort(unique(c(1, setdiff(pretty(l), 0))))) +
    labs(x = "Fold enrichment", y = ylab) + theme_bw(base_size = base) +
    theme(axis.title = element_text(size = base + 1), axis.text = element_text(size = base - 1),
          axis.text.y = element_text(colour = ifelse(grepl(ETS_RE, lv), "#c0392b", "grey10")),
          legend.title = element_text(size = base - 1), legend.text = element_text(size = base - 2))
}

## d ---------------------------------------------------------------------------------------------------------------------
# cells: the CD8+ CM cells (cell, score, lib = reads in peaks); ins: Tn5 insertion sites (cell, pos) within 5 kb of the
# variant; peak: c(start, end) of the peak containing the variant. Cells are split by score rank into nb equal-sized bins.
# Track: insertions within 75 bp of each position (20 bp steps), per 100 bp and per million reads of the bin, on one
# scale; dotted red line = the variant. ATAC (CPM): insertions in the peak per million reads of the bin.
fig5d_tracks <- function(cells, ins, peak, snp_bp = 128194450, W = c(snp_bp - 2000, snp_bp + 2500), nb = 4, base = 7) {
  d <- copy(as.data.table(cells))[, bin := cut(frank(score, ties.method = "first"), nb, labels = FALSE)]
  tl <- d[, .(lib = sum(lib), lo = min(score), hi = max(score)), by = bin][order(bin)]
  i2 <- merge(as.data.table(ins), d[, .(cell, bin)], by = "cell")
  cen <- seq(W[1], W[2], by = 20); bw <- 150
  cov <- rbindlist(lapply(seq_len(nb), function(t) { ps <- i2[bin == t, pos]
    data.table(bin = t, pos = cen, cpm = sapply(cen, function(cc) sum(abs(ps - cc) <= bw / 2)) / tl$lib[t] * 1e6 / (bw / 100)) }))
  pk <- i2[pos >= peak[1] & pos <= peak[2], .N, by = bin]
  tl[, `:=`(peak_cpm = pk$N[match(bin, pk$bin)] / lib * 1e6, lab = sprintf("Bin %d (%.1f–%.1f)", bin, lo, hi))]
  lv <- tl$lab; cov[, lab := factor(tl$lab[bin], levels = lv)]
  ymax <- max(cov$cpm) * 1.05; xr <- W / 1e6; xv <- xr[2] + 0.17 * diff(xr)
  vals <- data.table(lab = factor(lv, levels = lv), x = xv, y = ymax / 2, txt = sprintf("%.0f", tl$peak_cpm))
  head <- data.table(lab = factor(lv[1], levels = lv), x = xv, y = ymax * 1.18, txt = "ATAC (CPM)")
  ggplot(cov, aes(pos / 1e6, cpm)) +
    geom_area(aes(fill = lab), colour = NA) +
    geom_vline(xintercept = snp_bp / 1e6, colour = "#c0392b", linewidth = 0.25, linetype = "12") +
    geom_text(data = vals, aes(x, y, label = txt), size = base / .pt) +
    geom_text(data = head, aes(x, y, label = txt), vjust = 0, size = base / .pt) +
    facet_grid(lab ~ ., switch = "y") +
    scale_fill_manual(values = grDevices::colorRampPalette(c("#C8B5FF", "#A884FF", "#6A45B1", "#421766"))(nb), guide = "none") +
    scale_x_continuous(breaks = c(128.193, 128.194, 128.195, 128.196), labels = c("128.193", "", "128.195", ""), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = xr, ylim = c(0, ymax), clip = "off") +
    labs(x = NULL, y = NULL, title = "SCADS score") +
    theme_classic(base_size = base) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          axis.text.x = element_text(colour = "black", size = base), axis.line.x = element_line(linewidth = 0.35),
          axis.ticks.x = element_line(linewidth = 0.35), strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, hjust = 0, size = base, margin = margin(r = 6)),
          plot.title = element_text(size = base, face = "plain", hjust = 0, margin = margin(b = 2)),
          plot.title.position = "plot", panel.spacing = unit(3, "pt"), plot.margin = margin(4, 48, 3, 3))
}
