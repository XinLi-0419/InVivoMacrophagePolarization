# Supplementary software | In vivo recruited macrophage polarization

**In vivo recruited macrophage polarization into M1–M4 programs across four immune environments**  
Xin Li, Soubhik Ghosh, Fred W. Kolling and Claudia V. Jakubzick

The study analysis scripts, demonstration dataset, expected
outputs and installation instructions are available at
https://github.com/XinLi-0419/InVivoMacrophagePolarization.

## Run the example

1. Download or clone this repository. Open a terminal in the directory containing this README,
   the `R` directory and the `demo` directory.
2. Use R 4.5.2 and dplyr 1.2.0 to match the tested configuration. If dplyr is
   missing, install it in R with `install.packages("dplyr", repos="https://cloud.r-project.org")`.
   To request the tested version specifically, install `remotes` and run
   `remotes::install_version("dplyr", version="1.2.0", repos="https://cloud.r-project.org")`
   in a separate R library.
3. In the terminal, run the following command.

```sh
Rscript --vanilla demo/run_demo.R
```

The scripts require no separate installation. With R and dplyr available, allow
less than a minute to extract the archive and start the example. With R already
installed, allow roughly 1–5 minutes to install dplyr and its dependencies from
binaries on a typical desktop. This is an estimate. Source builds can take longer.

The example ran in about 0.4 seconds on an Apple silicon Mac with macOS 26.2,
R 4.5.2 and dplyr 1.2.0. Allow a few seconds on a typical desktop. It uses
a standard CPU and requires no GPU, specialized hardware or Python installation.

## What to expect

The final message reads `Demo passed. 4 concordant genes, 2 enrichment candidates. Output in demo/output`.
The script checks the gene order, selected fold changes and the enrichment list.
Compare the two files in `demo/output/` with the copies in `demo/expected/`.
Small differences in the last decimal places may occur across platforms.

| Output | Expected result |
| --- | --- |
| `paired_genes.csv` | GeneA, GeneB, GeneE and GeneF in descending score order. GeneA has a combined log2 fold change of 1.3. |
| `enrichment_genes.txt` | GeneA and GeneE, one per line. |

The example calls `CombineDEG` in `R/00_helpers.R` with the same Stouffer
option used in `R/02_scrna_differential_enrichment.R`. It pairs genes by name,
keeps changes with the same direction in both tables, combines the signed
scores and weights log2 fold changes by the negative log10 of the adjusted
P values. The ranking score is the absolute combined log2 fold change times
the negative log10 of the combined P value.

GeneC changes in opposite directions. GeneD and GeneG each appear in only one
input. These three genes drop out before ranking. To select candidates for
enrichment, both adjusted P values must be below 0.05 and both log2 fold
changes must exceed 0.25. GeneB decreases and GeneF falls below the fold
change threshold in one input. The example ends at gene selection. The full
analysis uses a study-specific gene background for enrichment.

## Use your own paired results

Prepare two comma-separated files using the headers in `demo/input/`.
Each row must have a unique gene identifier (`gene`), a numeric adjusted P value
(`p_val_adj`, from zero up to but excluding one for this example) and a finite
`avg_log2FC`. Use consistent identifiers and the same contrast direction.
Pass the controlled file, disease file and a new output directory in that order.

```sh
Rscript --vanilla demo/run_demo.R controlled.csv disease.csv my_results
```

The example checks its simulated reference results only when invoked without
arguments. The command with your own files writes the same two output formats.

## Reproduce the study analyses

The complete script list and command order are in [WORKFLOW.md](WORKFLOW.md).
[The data guide](data/README.md) gives the required filenames, directory layout,
sample names and metadata. Run all commands from the directory containing this README.

**Environment.** The recorded environment used macOS 26.2 on arm64, R 4.5.2
and Python 3.9.7. See `R_package_versions.csv` for direct R dependencies,
`R_sessionInfo.txt` for the R session and loaded libraries, `requirements.txt`
for the Python analysis packages and `Python_environment.txt` for exact versions.
These records describe the environment prepared for reproduction. Only the R
example above was timed and checked for this archive. The full datasets and
SCENIC databases require more memory and storage than the example. No scripts
require a dedicated GPU.

**R setup.** For the full workflow, start a separate R 4.5.2 library with
Bioconductor 3.22. The following commands install the required packages. Compare
the versions installed with the supplied records, as package repositories change.
For BPCells source builds, install the HDF5 development library, pkg-config and
a C++ toolchain first. R needs Cairo support for the PDF figures.

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes", "data.table", "dplyr", "ggplot2",
                   "igraph", "Matrix", "msigdbr", "purrr", "RANN", "R.utils",
                   "Seurat", "tibble"))
BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)
BiocManager::install(c("AnnotationDbi", "fgsea", "GO.db", "org.Mm.eg.db",
                       "pcaExplorer", "topGO", "UCell"), ask = FALSE, update = FALSE)
remotes::install_github("bnprks/BPCells/r", ref = "v0.3.1", upgrade = "never")
```

**Python setup.** With Conda installed, use the supplied environment definition.
The last command below verifies the declared Python versions and updates the
environment reports in the working copy. Retain the original environment reports for comparison.

```sh
conda env create -f environment.yml
conda activate mmo-analysis
Rscript --vanilla R/99_session_info.R
```

For planning, allow one to several hours for a fresh full environment installation,
depending on operating system, network speed and source compilation. This is
an estimate and excludes data downloads and analysis time.

**Data and execution.** The study accessions are GSE343126 (scRNA-seq) and
GSE343132 (Xenium). During peer review, use the access details in the manuscript.
This repository excludes the large study datasets and third-party reference databases.
The simulated CSVs serve only the example. Full analyses require the corresponding
processed objects, annotations and reference files listed in the data guide.

1. Place the inputs in `data/` as specified in the data guide. The optional R
   processing step 01 produces unannotated objects. Modules 02 and 03 require
   the annotated objects and filtered differential-expression tables.
2. For velocity, run Python module 01 on the spliced and unspliced matrices.
   For branch analysis, use R module 04 with the annotated trajectory object.
   For regulons, run R module 05, Python module 02 and then R module 06.
3. Run R module 07 for spatial composition, neighborhoods and distances, and
   R module 08 for condition-specific expression. Module 10 draws selected
   summary plots from existing results. Outputs appear in `results/` by default.

For a different dataset, adapt the sample IDs, cell labels, contrasts and gene
sets to the study design. The full modules use the labels specified in the data
guide. Running the small example does not reproduce all manuscript figures.

## Source and terms of use

This archive adds the simulated example, its expected outputs and these instructions.
The authors have not specified a separate software license for the study scripts.
Third-party packages retain their respective licenses.
