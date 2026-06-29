# Gut microbiota-metabolite axis across the cardiovascular-kidney-metabolic (CKM) continuum

Code, intermediate result tables and figures for a six-layer computational framework that
integrates population-scale Mendelian randomization (MR) and summary-data-based MR (SMR) with
disease-cohort 16S dysbiosis to map the gut microbiota-metabolite-gene-outcome axis across the
cardiovascular-kidney-metabolic (CKM) continuum.

This repository is provided for reproducibility and accompanies the manuscript submitted to
*Gut Microbes* (Article Collection: Computational and Systems Biology Approaches to Modelling
Gut Microbiota). All inputs are public summary statistics and public 16S datasets; no individual-level
or private data are included.

## Layers
- **L0** disease-cohort dysbiosis (public 16S case/control; DADA2 + ALDEx2/CLR + PICRUSt2)
- **L1** gut taxon -> serum metabolite MR
- **L2** metabolite -> CKM outcome MR
- **L4** metabolite -> tissue gene SMR (+HEIDI)
- **L3** gene -> outcome SMR (+HEIDI), FDR-anchored
- **Integration** end-to-end chains + L0/L1 triangulation

## Layout
- `02_code/` analysis scripts (early single-metabolite MR + `mr_multilayer/` 304-metabolite pipeline,
  `gutmb_med/` SLURM submission scripts, `l0_analysis.py` 16S/ALDEx2, `process_cohort_dada2.R`).
- `03_results/` intermediate result tables (MR/SMR outputs, instruments, integration chains).
- `04_figures/` pipeline figures.
- `manuscript_assets/supplementary_tables/` result tables used in the manuscript.
- `manuscript_assets/figures/` main and supplementary manuscript figures.

## Data sources (public)
MiBioGen (microbiome GWAS); Chen et al. 2023 (serum metabolome GWAS); CKDGen; FinnGen R12;
consortium GWAS for CHD/HF/stroke/AF/T2D; GTEx; nephQTL2; deCODE plasma proteomics;
NCBI SRA BioProjects PRJNA1106213, PRJNA1302436, PRJNA1367528, PRJNA984626, PRJNA734855.

## Software
two-sample MR; SMR/HEIDI; DADA2 (SILVA v138.1); ALDEx2; PICRUSt2. Heavy compute (SMR, DADA2)
was run on a SLURM cluster; `*.sbatch` scripts document the job configuration.

## License
Code released under the MIT License (see `LICENSE`). Result tables/figures are released under
CC-BY-4.0. If you reuse the underlying public datasets, please cite their original sources.
