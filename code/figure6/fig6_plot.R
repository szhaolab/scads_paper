# Plot functions for Figure 6 (analysis/figure6.Rmd). Each takes the processed tables in output/figure6/ and returns a
# ggplot object. Only ggplot2, data.table and patchwork are needed.
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })

CELLTYPE_COLORS <- c("Best4+ Enterocytes" = "#F8766D", "CyclingTA 1" = "#CD9600", "CyclingTA 2" = "#7CAE00",
                     "Enterocytes" = "#00BE67", "Immature Enterocytes" = "#00BFC4", "Stem" = "#00A9FF",
                     "TA1" = "#C77CFF", "TA2" = "#FF61CC")
PURPLE_RAMP <- c("white", "#DCD0FF", "#A884FF", "#6A45B1", "#421766")
BIN_FILLS   <- c("#A884FF", "#6A45B1", "#421766")
VARIANT_RED <- "#c0392b"

blank_axes <- theme(axis.text = element_blank(), axis.title = element_blank())

# ---- a: cell types on the UMAP with the trajectory backbone (drawn as Monocle 3 plot_cells() does: a black outline
#         layer under the coloured cells, grey28 graph segments, the root vertex as a white circle) -------------------------
plot_fig6a <- function(cells, edges, root, cell_size = 0.35) {
  ggplot(cells, aes(UMAP_1, UMAP_2)) +
    geom_point(colour = "black", size = 1.5 * cell_size, stroke = cell_size / 2) +
    geom_point(aes(colour = CellType), size = cell_size, stroke = cell_size / 2) +
    geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend), colour = "grey28", linewidth = 0.75) +
    geom_point(data = root, shape = 21, fill = "white", colour = "black", size = 3, stroke = 0.7) +
    scale_colour_manual(values = CELLTYPE_COLORS, name = NULL) +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 4))) +
    theme_classic(base_size = 11) + blank_axes +
    theme(legend.position = "top", legend.text = element_text(size = 10), legend.key.height = unit(0.45, "cm"))
}

# ---- b: SCADS score of the significant cells; colour stops at the score quartiles of all subset cells; NS cells grey ----
plot_fig6b <- function(cells, size = 0.6) {
  q <- quantile(cells$scads_score, probs = c(0, 0.25, 0.5, 0.75, 1))
  cells <- copy(cells)[, `:=`(col = ifelse(significant, scads_score, NA_real_), ns = ifelse(significant, "sig", "NS"))]
  ggplot(cells, aes(UMAP_1, UMAP_2, colour = col, shape = ns)) +
    geom_point(alpha = 0.7, size = size) +
    scale_colour_gradientn(colours = PURPLE_RAMP, values = scales::rescale(q), limits = c(q[1], q[5]),
                           na.value = "darkgrey", oob = scales::squish, breaks = c(3, 6, 9, 12),
                           guide = guide_colourbar(order = 1, barheight = unit(4, "cm"))) +
    scale_shape_manual(values = c(NS = 16, sig = 16), breaks = "NS", labels = "NS", name = NULL,
                       guide = guide_legend(order = 2, override.aes = list(colour = "darkgrey", size = 6, shape = 15,
                                                                            alpha = 1))) +
    labs(colour = "SCADS score") +
    theme_minimal(base_size = 11) + blank_axes +
    theme(legend.position = "left")
}

# ---- c, top: PIP of the fine-mapped variants (variants as grey circles, the two highlighted variants as red diamonds),
#      with the protein-coding genes below ------------------------------------------------------------------------------
plot_fig6c_pip <- function(pip, genes, highlight = c("rs1317209", "rs7553638"), xlim = c(20.128, 20.242)) {
  pip <- copy(pip)[, hl := SNP %in% highlight]
  top <- ggplot(pip[order(hl, PIP)], aes(BP / 1e6, PIP)) +
    geom_point(data = function(d) d[d$hl == FALSE, ], shape = 21, fill = "grey75", colour = "black", size = 2.2, stroke = 0.3) +
    geom_point(data = function(d) d[d$hl == TRUE, ], shape = 23, fill = "red", colour = "black", size = 2.6, stroke = 0.3) +
    geom_text(data = function(d) d[d$hl == TRUE, ], aes(label = SNP), hjust = -0.2, size = 4.2) +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    coord_cartesian(xlim = xlim, ylim = c(-0.04, 1.06), expand = FALSE, clip = "off") +
    labs(x = NULL, y = "PIP") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          axis.title.y = element_text(size = 13), axis.text = element_text(colour = "black"),
          plot.margin = margin(12, 5.5, 0, 5.5))
  genes <- genes[gene_end >= xlim[1] * 1e6 & gene_start <= xlim[2] * 1e6]          # genes that reach into the plot
  genes[, `:=`(exon_start = pmax(exon_start, xlim[1] * 1e6), exon_end = pmin(exon_end, xlim[2] * 1e6))]
  gs <- unique(genes[, .(symbol, strand, gene_start = pmax(gene_start, xlim[1] * 1e6),
                         gene_end = pmin(gene_end, xlim[2] * 1e6))])
  gs[, lab := ifelse(strand == "+", paste0(symbol, "→"), paste0("←", symbol))]
  bot <- ggplot() +
    geom_segment(data = gs, aes(x = gene_start / 1e6, xend = gene_end / 1e6, y = 0, yend = 0), colour = "darkblue") +
    geom_rect(data = genes, aes(xmin = exon_start / 1e6, xmax = pmax(exon_end, exon_start + 250) / 1e6,
                                ymin = -0.25, ymax = 0.25), fill = "darkblue", colour = "darkblue", linewidth = 0.2) +
    geom_text(data = gs, aes(x = (gene_start + gene_end) / 2e6, y = 0.65, label = lab), size = 3.2) +
    scale_x_continuous(breaks = seq(20.14, 20.24, 0.02), labels = function(v) sprintf("%.2f", v)) +
    coord_cartesian(xlim = xlim, ylim = c(-0.4, 1), expand = FALSE) +
    labs(x = "Chromosome 1 (Mb)", y = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          axis.text.x = element_text(colour = "black", size = 10), axis.title.x = element_text(size = 12))
  list(top = top, genes = bot)
}

# zoom wedge from the region of the coverage tracks on the PIP axis down to the full width of the tracks
plot_zoom_wedge <- function(window = c(20.13, 20.20), xlim = c(20.128, 20.242), n = 40) {
  yy <- seq(0, 1, length.out = n + 1)
  sl <- rbindlist(lapply(seq_len(n), function(i) {
    xl <- function(y) xlim[1] + (window[1] - xlim[1]) * y; xr <- function(y) xlim[2] + (window[2] - xlim[2]) * y
    data.table(id = i, x = c(xl(yy[i]), xr(yy[i]), xr(yy[i + 1]), xl(yy[i + 1])), y = yy[c(i, i, i + 1, i + 1)],
               shade = (yy[i] + yy[i + 1]) / 2) }))
  ggplot(sl, aes(x, y, group = id, fill = shade)) + geom_polygon(colour = NA) +
    annotate("segment", x = window[1], y = 1, xend = xlim[1], yend = 0, colour = "#1f5f8b", linewidth = 0.4) +
    annotate("segment", x = window[2], y = 1, xend = xlim[2], yend = 0, colour = "#1f5f8b", linewidth = 0.4) +
    scale_fill_gradient(low = "white", high = "#5DADE2", guide = "none") +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
}

# ---- c, bottom: Tn5 insertion coverage in the window, one track per score bin ----------------------------------------
# Tracks: insertions per 100 bp per million reads of the bin (library = the cells' reads in the count matrix), smoothed
# with a `bw` bp window every `step` bp. Numbers next to each variant: insertions in its peak per million reads (CPM).
bin_table <- function(cells) {
  cells[, .(lib = sum(lib), n = .N, lo = min(score), hi = max(score)), by = bin][order(bin)][
    , strip := sprintf("Bin %d\n(%.1f–%.1f)", bin, lo, hi)][]
}
peak_cpm <- function(cells, ins, peaks) {
  tl <- bin_table(cells); i2 <- merge(ins, cells[, .(cell, bin)], by = "cell")
  rbindlist(lapply(seq_len(nrow(peaks)), function(j) {
    n <- i2[pos >= peaks$start[j] & pos <= peaks$end[j], .N, by = bin]
    data.table(snp = peaks$snp[j], bin = tl$bin, cells = tl$n, insertions_in_peak = n$N[match(tl$bin, n$bin)],
               cpm = n$N[match(tl$bin, n$bin)] / tl$lib * 1e6) })) }
plot_fig6c_tracks <- function(cells, ins, peaks, window = c(20130000, 20200000), bw = 300, step = 30, BS = 11) {
  tl <- bin_table(cells); i2 <- merge(ins, cells[, .(cell, bin)], by = "cell")
  cen <- seq(window[1], window[2], by = step)
  cov <- rbindlist(lapply(tl$bin, function(b) { ps <- sort(i2[bin == b, pos])
    n <- findInterval(cen + bw / 2, ps) - findInterval(cen - bw / 2 - 1e-9, ps)
    data.table(bin = b, pos = cen, cpm = n / tl$lib[b] * 1e6 / (bw / 100)) }))
  fct <- function(b) factor(tl$strip[b], levels = tl$strip)
  cov[, strip := fct(bin)]
  ymax <- max(cov$cpm) * 1.25; dx <- diff(window) * 0.004
  pc <- peak_cpm(cells, ins, peaks)[, .(bin, snp, txt = sprintf("%.1f", cpm))]
  pc[, `:=`(x = peaks$bp[match(snp, peaks$snp)] - dx, strip = fct(bin))]
  near_end <- peaks$bp > window[2] - diff(window) * 0.06     # keep a label this close to the right edge inside the plot
  top <- data.table(strip = fct(1L), x = c(peaks$bp + ifelse(near_end, dx / 2, 0), window[1]), txt = c(peaks$snp, "ATAC"),
                    hj = c(ifelse(near_end, 1, 0.5), 1), col = c(rep(VARIANT_RED, nrow(peaks)), "black"),
                    face = c(rep("plain", nrow(peaks)), "bold"), size = c(rep(BS - 2, nrow(peaks)), BS))
  ggplot(cov, aes(pos / 1e6, cpm)) +
    geom_area(aes(fill = strip), colour = NA) +
    geom_vline(data = peaks, aes(xintercept = bp / 1e6), colour = VARIANT_RED, linewidth = 0.3, linetype = "12") +
    geom_text(data = pc, aes(x / 1e6, ymax * 0.95, label = txt), hjust = 1, vjust = 1, size = (BS - 2) / .pt,
              colour = "grey15") +
    geom_text(data = top, aes(x / 1e6, ymax * 1.02, label = txt, hjust = hj, colour = col, fontface = face,
                              size = size / .pt), vjust = 0) +
    scale_colour_identity() + scale_size_identity() +
    facet_grid(strip ~ ., switch = "y") +
    scale_fill_manual(values = BIN_FILLS, guide = "none") +
    scale_x_continuous(breaks = seq(20.14, 20.19, by = 0.01), labels = function(v) sprintf("%.2f", v), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = window / 1e6, ylim = c(0, ymax), clip = "off") +
    labs(x = NULL, y = NULL, title = "SCADS score") +
    theme_classic(base_size = BS) +
    theme(axis.text = element_text(colour = "black", size = BS - 1),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 0, hjust = 0, size = BS - 1, margin = margin(r = 4)),
          panel.spacing = unit(3, "pt"),
          plot.title = element_text(size = BS, face = "bold", hjust = 0, margin = margin(b = BS + 4)),
          plot.title.position = "plot")
}

# ---- d: RNF186 expression in cells with a guide to the element containing rs7553638 vs control cells ------------------
# The violins, points and normalisation are those of sceptre::plot_response_grna_target_pair(): normalised expression
# log(1 + 10^4 x UMI count / total UMIs), a median line, and up to 1,000 jittered points per group and zero/non-zero
# class. The label gives the log2 fold change (by default that of the discovery result; the page passes the value reported in
# the paper) and the P-value bin of the discovery result.
plot_fig6d <- function(d, res, gene = "RNF186", lfc = res$log_2_fold_change) {
  d <- copy(d)[, group := factor(group, levels = c("Treatment", "Control"))]
  set.seed(4)
  d[, zero := expr == 0]
  pts <- d[, .SD[sample(.N, min(.N, 1000))], by = .(group, zero)]
  pbin <- as.character(cut(res$p_value, breaks = c(2, 1, 10^(-seq(2, 10)), 0),
                           labels = c(paste0("P<=10^{", seq(-10, -2), "}"), "P>0.01", "")))
  lab <- sprintf("atop(atop('Response gene: '*bold('%s'), log[2]*' fold change = %.2f'), %s)",
                 gene, lfc, pbin)
  ggplot(d, aes(group, expr, colour = group)) +
    geom_violin(draw_quantiles = 0.5, linewidth = 0.6) +
    geom_jitter(data = pts, alpha = 0.1, size = 0.5) +
    scale_colour_manual(values = c(Treatment = "dodgerblue4", Control = "firebrick4"), guide = "none") +
    scale_y_continuous(expand = c(0, 0.1), limits = c(-0.01, max(d$expr) + 0.9)) +
    annotate("text", x = 1.5, y = max(d$expr) + 0.85, vjust = 1, label = lab, parse = TRUE, size = 3.6) +
    labs(x = NULL, y = "Normalized Expression") +
    theme_classic(base_size = 11) +
    theme(axis.text = element_text(colour = "black", size = 11))
}

# ---- e, f: the organoid scRNA-seq UMAP, by cell type and by RNF186 expression -------------------------------------------
ORGANOID_COLORS <- c("Colonocytes 1" = "#f2ad1d", "Colonocytes 2" = "#a6782b", "Colonocytes 3" = "#f9dea4",
                     "Cycling 1" = "#009f87", "Cycling 2" = "#025447", "Cycling 3" = "#b3dfda",
                     "Stem 1" = "#e64c34", "Stem 2" = "#b82f26", "Transit Amplifying" = "grey70",
                     "Goblet" = "#16415d", "Tuft" = "#9e6fb0", "Enteroendocrine" = "#d34799")
plot_fig6e <- function(cells, size = 0.5) {
  ggplot(cells[order(cell_type)], aes(UMAP_1, UMAP_2, colour = cell_type)) +
    geom_point(size = size) +
    scale_colour_manual(values = ORGANOID_COLORS, breaks = names(ORGANOID_COLORS), name = NULL) +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 3))) +
    theme_classic(base_size = 11) + blank_axes +
    theme(axis.ticks = element_blank(), legend.position = "top", legend.text = element_text(size = 9),
          legend.key.height = unit(0.4, "cm"))
}
# Expression is shown as in Seurat's FeaturePlot with a 100-colour palette: the value is cut into 100 bins, so the scale
# runs from 1 (lowest) to 100 (highest expression among these cells).
plot_fig6f <- function(cells, gene = "RNF186", size = 0.5) {
  cells <- copy(cells)[, bin := as.integer(cut(get(gene), 100))][order(bin)]
  ggplot(cells, aes(UMAP_1, UMAP_2, colour = bin)) +
    geom_point(size = size) +
    scale_colour_gradientn(colours = c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00", "#F21A00"), limits = c(1, 100),
                           breaks = c(25, 50, 75, 100), name = NULL,
                           guide = guide_colourbar(barwidth = unit(0.35, "cm"), barheight = unit(3, "cm"))) +
    labs(title = gene, x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
    theme_classic(base_size = 11) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
}
