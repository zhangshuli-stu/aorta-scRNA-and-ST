# Spatial transcriptomics analysis

This folder holds the code for the two spatial datasets of the aorta atlas:

| Dataset | Platform | Units analysed |
| --- | --- | --- |
| GEO GSE352523 | 10x Visium | 21,514 spots, 11 sections, 10 donors (healthy control, sporadic TAA, Marfan TAA) |
| GEO GSE241870 | Vizgen MERSCOPE, 140-gene panel | 66,821 segmented cells, 5 sections (2 control, 3 TAA) |

Only code is included here. Raw data come from GEO. Intermediate objects and figures are not included.

## Folders, in run order

### 1. `scripts/`: preprocessing and clustering of each dataset
- `prepare_counts.py` loads the published counts and registered coordinates and writes one count matrix (`counts_csc.h5`) per dataset.
- `cluster_cohort.R` performs normalisation, PCA and clustering.
- `annotate_objects.R` adds the cluster annotations in `annotations.tsv` (lineage, program, confidence and marker evidence) to the Seurat objects.
- `report_clusters.py` compares the expression-derived clusters with the existing atlas mapping.

### 2. `paper_cluster_audit/` and `paper_cluster_audit_v2/scripts/`: reproduction of the published clustering, then the figures
- `paper_cluster_audit/`: rebuilds the authors' filtered MERSCOPE matrix, audits the Visium cutoff and compares sensitivity branches.
- `visium_rpca_integrated.R`: Visium integration across sections (Seurat RPCA) and the RPCA clusters (R00–R10).
- `merscope_smc_subcluster.R` and `merscope_smc_finalise.R`: MERSCOPE SMC subclustering.
- `fig_theme.R`: shared figure style (fonts, palettes, scale bar, `save_fig`).
- `fig1_lineages_r5.R`, `fig1c_*.R` and `figS1_panels_nolegend.R`: MERSCOPE figures (Fig. 1, Fig. S1).
  - The `_r2` to `_r4` files are earlier revisions, kept for the record.
- `fig4_section_panels.R`, `fig5_visium_cell_types.R` and `make_figures.R`: Visium and combined figures.

### 3. `atlas_spatial_validation_v1/scripts/`: mapping the scRNA-seq atlas onto both spatial datasets with RCTD
RCTD comes from spacexr 2.2.1. The atlas object itself is not changed.

| Script | Step |
| --- | --- |
| `00_inventory_atlas.R` | Atlas label tables |
| `01_build_rctd_reference.R` | Donor-balanced RCTD references, at most 3,000 cells per label. L1 is lineage, L2 is subtype. |
| `01b_build_rctd_reference_celltype.R` | Reference at the atlas's 13 main cell types (`celltype` column), the "CT" level |
| `02_run_rctd_v3.R` | RCTD on Visium (full mode) or MERSCOPE (doublet mode, thresholds lowered for the 140-gene panel). An optional `k/K` argument runs one of K random, donor-stratified parts. |
| `02b_merge_parts.R` | Joins the parts of a split run |
| `03_summarise_validation.R` | Agreement with the de novo clusters, and media vs adventitia enrichment per donor |
| `04_subtype_markers.R` | Subtype marker checks |
| `05_figures_L1.R` | Lineage-level validation figures |
| `06_figures_celltype_maps.R` | Atlas main cell types mapped onto every Visium and MERSCOPE section. Add `merged` to show VSMC and "VSMC and Mesenchymal" as one class. |
| `07_legends_celltype.R` | Stand-alone cell-type legends |
| `run_rctd_scheduler_v3.sh` | Runs the RCTD jobs on a shared server with a CPU budget: at most 8 CPUs per job, one BLAS thread per R process |

Earlier versions (`02_run_rctd.R`, `02_run_rctd_v2.R`, `install_and_run_rctd*.sh`, `run_rctd_scheduler.sh`, `run_rctd_scheduler_v2.sh`) are kept for the record.

## Notes
- Scripts take the project root and an output folder as arguments. Several also contain absolute paths from the analysis server, so adjust paths before rerunning.
- Some reference cells (GSE222318) carry non-integer, batch-corrected counts. RCTD needs integers, so these are rounded, and the number of affected cells is written next to each RCTD run.
- Main R packages: Seurat 5, spacexr 2.2.1, data.table, Matrix, rhdf5, ggplot2, patchwork, ggrastr.
