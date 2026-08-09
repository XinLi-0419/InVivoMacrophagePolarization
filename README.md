# mMo analysis code

This repository contains scRNA-seq sample processing and downstream scRNA-seq
and Xenium analyses for the mMo study. Downstream modules begin with annotated
single-cell objects and spatial cell tables and produce analytical results for
differential expression, functional enrichment, macrophage states, RNA velocity,
trajectory analysis, SCENIC regulons, spatial composition, cellular
neighborhoods, nearest-cell distances, and condition-specific expression.

## Code organization

| Script | Analysis |
|---|---|
| `R/00_helpers.R` | portable paths and shared statistical functions |
| `R/01_scrna_sample_processing.R` | quality filtering, leverage-score sketching, and RPCA integration |
| `R/02_scrna_differential_enrichment.R` | differential expression, GO/GSEA, PCA, and expression-space distances |
| `R/03_scrna_macrophage_states.R` | M1/M2 specificity, cytokine summaries, pathway scores, and metabolic-score correlation |
| `python/01_velocity.py` | scVelo stochastic velocity and velocity pseudotime |
| `R/04_trajectory_branch_analysis.R` | branch-associated genes and GO enrichment |
| `R/05_scenic_prepare.R` | branch-aware expression matrices for SCENIC |
| `python/02_scenic.py` | GRNBoost2, motif pruning, ranked regulon targets, and AUCell |
| `R/06_scenic_summary.R` | branch regulon statistics and consensus ranks |
| `R/07_xenium_spatial_statistics.R` | composition, cellular neighborhoods, and nearest-cell distances |
| `R/08_xenium_expression_programs.R` | replicate-aware condition-specific recMacs expression |
| `R/10_generate_figures.R` | single entry point for deposited summary figures |
| `R/99_session_info.R` | R and Python runtime/package versions |
| `python/99_record_environment.py` | validates and records the Python environment |

## Inputs

Large data files are provided separately. Required relative paths, file
formats, and metadata columns are documented in
[`data/README.md`](data/README.md).

The analysis-ready base tables underlying the reported results are provided in
the manuscript Supplementary Tables. Large raw and annotated objects are
distributed through the study data repository cited in the manuscript; insert
its DOI or accession here before public release.

## Running the analysis

Run the scripts from the repository root in the order below. A module may also
be run independently after its required inputs and preceding results are
available.

To reconstruct the unannotated integrated and sketched Seurat objects from the
BPCells matrices, run:

```bash
Rscript R/01_scrna_sample_processing.R
```

The downstream analysis starts from the separately distributed annotated
objects:

```bash
Rscript R/02_scrna_differential_enrichment.R
Rscript R/03_scrna_macrophage_states.R
python python/01_velocity.py
Rscript R/04_trajectory_branch_analysis.R
Rscript R/05_scenic_prepare.R
python python/02_scenic.py
Rscript R/06_scenic_summary.R
Rscript R/07_xenium_spatial_statistics.R
Rscript R/08_xenium_expression_programs.R
Rscript R/10_generate_figures.R
Rscript R/99_session_info.R
```

Inputs are read from `data/` and outputs are written to `results/`. The
environment variables `MMO_REPO_ROOT`, `MMO_DATA_DIR`, and `MMO_RESULTS_DIR`
can override these locations. Scripts report missing files or packages and do
not install dependencies automatically.

The declared reproduction environment uses Python 3.9.7; exact Python
dependencies are specified in `environment.yml` and `requirements.txt`. R
dependencies are declared in each module. The included `R_sessionInfo.txt`,
`R_package_versions.csv`, and `Python_environment.txt` were generated after
validation of the declared reproduction environment. They document that tested
reproduction environment, not necessarily the historical environment in which
every exploratory analysis was first performed. Re-run `R/99_session_info.R`
only from the activated `mmo-analysis` environment; it validates Python and all
required packages before replacing the reports.

Cell-level trajectory and regulon statistics are used for descriptive ranking
and visualization, not as biological-replicate inference. Claims about in vivo
M1–M4 markers should be supported by replicate-aware analyses or described as
cell-level exploratory results.
