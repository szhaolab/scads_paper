# GWAS simulation scripts (Figure 2)

The scripts called by `../01_gwas_replicate.sh` to simulate the phenotypes and GWAS of the Figure 2 settings and their 20 replicates:

| Script | Step |
|---|---|
| `simulate_Y.R` (+ `simulate_Y_helper.R`, `stats_func.R`) | simulate the phenotype of 45,000 UK Biobank individuals from the causal topic annotation (Settings 1 and 2) |
| `simulate_Y_rds.R` (+ `simulate_Y_helper_rds.R`) | the same, reading the two-topic annotation of Setting 3 from an `.rds` |
| `gen_plink_input_phenotypes.R` | write the phenotypes in PLINK format |
| `preprocess_z_snp.R` | merge the per-chromosome PLINK2 results |
| `preprocess_ss_scads.R`, `preprocess_ss_scads2.R` | format the summary statistics for SCADS (with liftOver between hg19 and hg38) |

`myHomeDir` (`/path/to/lab/`) and the R library path at the top of each script must be set for your system. The helper scripts are sourced from this folder. The simulation of the phenotype uses the `expand_annotation()` helper of the lab's cauconR package (see `code/simulate_phenotype.R`).
