#!/usr/bin/env Rscript
# Figure 6, step 3: the differentiation trajectory of panel a (Monocle 3 on the published UMAP of the epithelial subset).
#
# Cells: the epithelial subset of step 2 with fewer than 50,000 reads (peaks detected in at least 5 cells). The principal
# graph is learned on the Hickey et al. UMAP: cluster_cells(reduction_method = "UMAP"), learn_graph(use_partition = FALSE),
# and order_cells() rooted at the Stem cells gives the pseudotime. For display, the graph is pruned to the backbone of the
# enterocyte lineage: the shortest paths through 17 principal-graph vertices picked along it, from the root vertex Y_155
# in the stem cells to the mature enterocytes. Only the drawn graph is pruned; the pseudotime is that of the full graph.
#
# Reads:  <count_matrix.rds>  colon epithelium peak-by-cell count matrix (column names sample#barcode)
#         <subset_cells>      step 2 output (Cell_ID, UMAP_1, UMAP_2, CellType)
# Writes: <out_dir>/fig6a_cells.tsv.gz      Cell_ID, CellType, UMAP_1, UMAP_2, pseudotime
#         <out_dir>/fig6a_trajectory.tsv    backbone edges (x, y, xend, yend in UMAP coordinates)
#         <out_dir>/fig6a_root.tsv          the root vertex (UMAP_1, UMAP_2)
#
# Usage:  Rscript 03_trajectory.R <count_matrix.rds> <fig6b_cells.tsv.gz> <out_dir>
# Requires monocle3 (run with monocle3 1.4.26, igraph 2.1.4, R 4.5.1).
suppressPackageStartupMessages({ library(monocle3); library(Matrix); library(igraph) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript 03_trajectory.R <count_matrix.rds> <fig6b_cells.tsv.gz> <out_dir>")
out_dir <- args[3]; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

md  <- read.delim(gzfile(args[2]), stringsAsFactors = FALSE)
cm  <- readRDS(args[1]); colnames(cm) <- sub("#", "_", colnames(cm))
cm  <- cm[, colnames(cm) %in% md$Cell_ID]
cm  <- cm[Matrix::rowSums(cm > 0) >= 5, ]                       # peaks detected in at least 5 cells
n_reads <- Matrix::colSums(cm)
keep <- names(n_reads)[n_reads < 50000]
cat(sprintf("subset cells %d; with < 50,000 reads %d\n", nrow(md), length(keep)))
md  <- md[match(keep, md$Cell_ID), ]; rownames(md) <- md$Cell_ID
umap <- as.matrix(md[, c("UMAP_1", "UMAP_2")])

# the trajectory uses only the UMAP, so the cell_data_set carries one summary row instead of the peak matrix
cds <- new_cell_data_set(Matrix(matrix(n_reads[keep], nrow = 1, dimnames = list("reads", keep)), sparse = TRUE),
                         cell_metadata = md, gene_metadata = data.frame(gene_short_name = "reads", row.names = "reads"))
reducedDims(cds)[["UMAP"]] <- umap
cds  <- cluster_cells(cds, reduction_method = "UMAP")
cds  <- learn_graph(cds, use_partition = FALSE)
stem <- md$Cell_ID[md$CellType == "Stem"]
cds  <- order_cells(cds, reduction_method = "UMAP", root_cells = stem)
pt   <- pseudotime(cds)
cat(sprintf("stem root cells %d; pseudotime range %.2f-%.2f\n", length(stem), min(pt), max(pt)))

# backbone of the enterocyte lineage through the hand-picked vertices (root first)
g <- as_undirected(principal_graph(cds)[["UMAP"]])
anchors <- paste0("Y_", c(155, 92, 122, 22, 264, 274, 258, 61, 207, 106, 270, 240, 231, 169, 282, 3, 186))
stopifnot(all(anchors %in% V(g)$name))
path <- anchors[1]
for (i in seq_len(length(anchors) - 1))
  path <- c(path, V(g)[shortest_paths(g, from = anchors[i], to = anchors[i + 1])$vpath[[1]]]$name[-1])
el <- as_edgelist(g)
on_path <- paste(el[, 1], el[, 2]) %in% paste(head(path, -1), path[-1]) | paste(el[, 2], el[, 1]) %in% paste(head(path, -1), path[-1])
xy <- t(principal_graph_aux(cds)[["UMAP"]]$dp_mst)
edges <- data.frame(x = xy[el[on_path, 1], 1], y = xy[el[on_path, 1], 2], xend = xy[el[on_path, 2], 1], yend = xy[el[on_path, 2], 2])
cat(sprintf("principal graph: %d vertices, %d edges; backbone %d vertices, %d edges\n",
            vcount(g), ecount(g), length(unique(path)), nrow(edges)))

cells <- data.frame(Cell_ID = names(pt), CellType = md[names(pt), "CellType"], UMAP_1 = umap[names(pt), 1],
                    UMAP_2 = umap[names(pt), 2], pseudotime = round(as.numeric(pt), 4))
write.table(cells, gzfile(file.path(out_dir, "fig6a_cells.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(signif(edges, 6), file.path(out_dir, "fig6a_trajectory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(vertex = anchors[1], UMAP_1 = xy[anchors[1], 1], UMAP_2 = xy[anchors[1], 2]),
            file.path(out_dir, "fig6a_root.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
