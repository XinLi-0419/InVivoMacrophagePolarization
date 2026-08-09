# Required data

Place processed objects, matrices, and reference databases under `data/` using
the following structure:

```text
data/
  scrna/
    sample_metadata.csv
    raw/
      <Directory>_<Name>/
  processed/
    scrna/
      mmo_full_annotated.rds
      mmo_sketch_annotated.rds
      control_condition_degs_filtered.rds
      disease_condition_degs_filtered.rds
      m1_m2_signature_genes.rds
      pathway_gene_sets.rds
    trajectory/
      trajectory_object.rds
    velocity/
      scvelo_obs.csv
      scvelo_var.csv
      scvelo_spliced.mtx
      scvelo_unspliced.mtx
    xenium/
      analysis_cells.csv.gz
  scenic/
    reference/
      mm_mgi_tfs.txt
      motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
      mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
      mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
  xenium/
    raw/<sample>/cell_feature_matrix/
      matrix.mtx.gz
      features.tsv.gz
      barcodes.tsv.gz
```

Analysis-ready base tables are supplied in the manuscript Supplementary Tables.
Large inputs are distributed through the study data repository cited in the
manuscript and are not tracked in Git. Add the repository DOI or accession to
the main README before release.

## scRNA-seq sample processing

`R/00_scrna_sample_processing.R` reconstructs the unannotated integrated and
sketched Seurat objects from BPCells count-matrix directories and
`sample_metadata.csv`. Each matrix directory is named `<Directory>_<Name>`.
The metadata table contains `Directory`, `Name`, and the prespecified
sample-specific QC columns `nCount_RNA_max`, `nFeature_RNA_min`,
`nFeature_RNA_max`, and `percent_mt_max`. Keeping the thresholds with their
sample identifiers avoids relying on the order of unnamed numeric vectors.
Outputs are written to `results/scrna/processing/`.

Cell-type annotation is not repeated in this repository. Downstream modules
use the separately distributed, analysis-ready annotated objects listed below.

## scRNA-seq inputs

- `mmo_full_annotated.rds` contains the RNA assay and the `orig.condition` and
  `Cell.Types.full` metadata fields.
- `mmo_sketch_annotated.rds` contains the sketch assay and the
  `orig.condition` and `Cell.Types` metadata fields.
- Cell-type fields and DEG-list names use `ncMo`, `infMo`, `cMo`, `recMacs`,
  `CD206lo IMs`, `CD206hi IMs`, `moMac1`, `moMac2`, and `AMs`.
- The two filtered DEG files are nested lists named `CT1`–`CT4` or
  `DT1`–`DT4`, then by cell type. Marker tables contain `gene`, `p_val_adj`,
  and `avg_log2FC`.
- `m1_m2_signature_genes.rds` is a named character vector with
  `M1.Markers` and `M2.Markers` groups.
- `pathway_gene_sets.rds` is an ordered list containing the 14 pathway names
  validated in `R/02_scrna_macrophage_states.R`.

## Trajectory, velocity, and SCENIC inputs

- `trajectory_object.rds` contains `TrajectoryCellType`, `BranchDest`,
  `pt_to_CD206lo`, `pt_to_CD206hi`, and `orig.ident` metadata fields.
  `TrajectoryCellType` uses `recMacs`, `CD206lo IMs`, and `CD206hi IMs`.
- Velocity `obs` and `var` tables correspond to the rows and columns of the
  spliced and unspliced Matrix Market files.
- The TF list, motif annotations, and ranking databases are the reference
  files used for SCENIC inference. `python/02_scenic.py` generates the
  TF–target adjacency table with GRNBoost2 and writes ranked target weights.

## Xenium inputs

`analysis_cells.csv.gz` contains one row per cell with:

- `cell`, `sample_name`, `condition`, `x`, and `y`
- `Cell.Subtypes` and `Clean.Cell.Types`; macrophage subtypes use `recMacs`,
  `CD206lo IMs`, `CD206hi IMs`, and `AMs`
- `Analysis.Zone` and `Inflammation.Zone`

Eight samples are expected: `T1_1`, `T1_2`, `T2_1`, `T2_2`, `T3_1`, `T3_2`,
`T4_1`, and `T4_2`.
