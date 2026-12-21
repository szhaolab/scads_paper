# scads_paper

This repository contains the code and processed results for the main figures of the SCADS (Single Cell ATAC-seq Disease Score) paper.

Website: https://szhaolab.github.io/scads_paper/

SCADS R package: https://github.com/szhaolab/scads (version 0.9.1 was used for the paper)

## Layout

- `analysis/figureN.Rmd` — one page per main figure (Figures 2–6): inputs, the SCADS run and the code that draws each panel. The rendered pages are in `docs/`.
- `code/figureN/` — the scripts behind each figure, with a `README.md` giving the order of steps.
- `output/figureN/` — the processed results the pages read.
- `code/` (top level) — the Snakemake pipeline for the simulations.
- `archive/original_submission/` — the analysis pages of the first submission, kept for reference; they are not part of the website.
