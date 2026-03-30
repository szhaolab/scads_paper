# Simulation Code

This directory contains a Snakemake pipeline for simulating data to test the SCADS method.

## Pipeline overview

1. **Simulate scATAC-seq data** (`simulate_scATAC.R`): Generate a synthetic count matrix using a topic model (fastTopics/Poisson NMF), with peaks lifted over to hg38 coordinates.
2. **Simulate GWAS phenotype** (`simulate_phenotype.R`, `simulate_phenotype_helper.R`): Simulate a quantitative trait with specified heritability and causal architecture using genotype data.
3. **Run GWAS** (PLINK2): Run per-chromosome GWAS to obtain summary statistics.
4. **Preprocess summary statistics** (`postprocess_gwas.R`, `preprocess_sumstats.R`): Merge, clean, and liftover GWAS results for SCADS input.

## Usage

```bash
# Edit example_config.yaml with your file paths
snakemake --configfile example_config.yaml -j <num_cores>
```

## Files

| File | Description |
|------|-------------|
| `Snakefile` | Snakemake workflow |
| `example_config.yaml` | Example configuration (edit paths before running) |
| `simulate_scATAC.R` | Simulate scATAC-seq count matrix |
| `simulate_phenotype.R` | Simulate GWAS phenotype |
| `simulate_phenotype_helper.R` | Helper functions for phenotype simulation |
| `postprocess_gwas.R` | Merge per-chromosome GWAS results |
| `preprocess_sumstats.R` | Clean and liftover summary statistics |

## Dependencies

- R (>= 4.0) with packages: `fastTopics`, `SummarizedExperiment`, `rtracklayer`, `gtools`, `Matrix`, `data.table`, `tidyverse`, `vroom`
- [PLINK2](https://www.cog-genomics.org/plink/2.0/)
- [Snakemake](https://snakemake.readthedocs.io/)
- [liftOver](https://genome.ucsc.edu/cgi-bin/hgLiftOver) (UCSC command-line tool)
