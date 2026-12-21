# scads_paper

This repository contains the code and processed results for the main figures of the SCADS (Single Cell ATAC-seq Disease Score) paper.

Website: https://szhaolab.github.io/scads_paper/

SCADS R package: https://github.com/szhaolab/scads (version 0.9.1 was used for the paper)

## Layout

- `analysis/figureN.Rmd` — one page per main figure (Figures 2–6): inputs, the SCADS run and the code that draws the panels (for Figure 6, panels a-c). The rendered pages are in `docs/`.
- `code/figureN/` — the scripts behind each figure, with a `README.md` giving the order of steps.
- `output/figureN/` — the processed results the pages read.
- `code/` (top level) — the Snakemake pipeline for the simulations.
- `archive/original_submission/` — the analysis pages of the first submission, kept for reference; they are not part of the website.

## Citation

Liyang Yu, Luke T Deary, Qiaoxue Liu, Qirui Zhang, Siming Zhao. Connecting polygenic disease risk to cell states and regulatory programs through single-cell chromatin accessibility. *bioRxiv* 2026.04.27.721080; doi: https://doi.org/10.64898/2026.04.27.721080
