# Spatial transcriptomics analysis

This folder holds the code for the two spatial datasets of the aorta atlas:

| Dataset | Platform | Units analysed |
| --- | --- | --- |
| GEO GSE352523 | 10x Visium | 21,514 spots, 11 sections, 10 donors (healthy control, sporadic TAA, Marfan TAA) |
| GEO GSE241870 | Vizgen MERSCOPE, 140-gene panel | 66,821 segmented cells, 5 sections (2 control, 3 TAA) |

Only the scripts behind the final figures are included. Raw data come from GEO. Intermediate objects and figures are not included.

## Folders, in run order

### 1. `scripts/`: preprocessing and clustering of each dataset
| Script | Step |
| --- | --- |
| `prepare_counts.py` | Loads the published counts and registered coordinates and writes one count matrix (`counts_csc.h5`) per dataset |
| `cluster_cohort.R` | Normalisation, PCA and clustering |
| `annotate_objects.R` | Adds the cluster annotations in `annotations.tsv` (lineage, program, confidence and marker evidence) to the Seurat objects |
| `report_clusters.py` | Compares the expression-derived clusters with the existing atlas mapping |

### 2. `paper_cluster_audit/`: reproduction of the published clustering
| Script | Step |
| --- | --- |
| `prepare_paper_input.py` | Rebuilds the authors' filtered MERSCOPE matrix and audits the Visium cutoff |
| `paper_style.R` | Author-style clustering branches. The Visium RPCA branch is the input of `visium_rpca_integrated.R`. |
| `compare_paper.py` | Compares the sensitivity branches and checks the original marker counts |

### 3. `paper_cluster_audit_v2/scripts/`: final clustering and figures
| Script | Output |
| --- | --- |
| `fig_theme.R` | Shared figure style (fonts, palettes, scale bar, `save_fig`), used by every figure script, including step 4 |
| `visium_rpca_integrated.R` | Visium integration across sections (Seurat RPCA) and the RPCA clusters R00–R10 |
| `merscope_smc_subcluster.R`, `merscope_smc_finalise.R` | MERSCOPE SMC subclustering and the final SMC subtype call |
| `fig1_lineages_r5.R` | Fig. 1 (MERSCOPE lineages) and Fig. S1 (all MERSCOPE sections). Run with the argument `transitional`. |
| `figS1_panels_nolegend.R` | Fig. S1 single-section panels without legends, plus one shared legend |
| `fig1c_vertical_v2.R` | Fig. 1c marker dot plot, vertical layout |
| `make_figures.R` | Fig. 2–4 and Fig. S2–S4. Its Fig. 1 and Fig. S1 are replaced by `fig1_lineages_r5.R`. |
| `fig4_section_panels.R` | Fig. 4a, one Visium section per file |
| `fig5_visium_cell_types.R` | Fig. 5 (Visium cell types) |

### 4. `atlas_spatial_validation_v1/scripts/`: the scRNA-seq atlas mapped onto every section
Each section is coloured by the atlas's 13 main cell types (the `celltype` column of the atlas). The mapping uses RCTD from spacexr 2.2.1, and the atlas object itself is not changed.

| Script | Step |
| --- | --- |
| `01b_build_rctd_reference_celltype.R` | Donor-balanced RCTD reference, at most 3,000 cells per cell type |
| `02_run_rctd_v3.R` | RCTD with level `CT`. Visium uses full mode; MERSCOPE uses doublet mode, with thresholds lowered for the 140-gene panel. |
| `06_figures_celltype_maps.R` | Cell-type maps (details below). Add the argument `merged` to show VSMC and "VSMC and Mesenchymal" as one class. |
| `07_legends_celltype.R` | Stand-alone one-column cell-type legends |

Maps drawn by `06_figures_celltype_maps.R`:
- one file per section;
- a MERSCOPE overview with all sections in one row at a common scale;
- a Visium overview, also split into HC + sTAA and MFS.

Colours: Visium spots take the colour of the cell type with the largest weight. MERSCOPE cells take the colour of their RCTD first type, and rejected cells are drawn grey.

Example:
```
Rscript atlas_spatial_validation_v1/scripts/01b_build_rctd_reference_celltype.R <aorta root> <asv1>/reference
Rscript atlas_spatial_validation_v1/scripts/02_run_rctd_v3.R <spatial_aorta root> <asv1> visium CT 8
Rscript atlas_spatial_validation_v1/scripts/02_run_rctd_v3.R <spatial_aorta root> <asv1> merscope CT 8
Rscript atlas_spatial_validation_v1/scripts/06_figures_celltype_maps.R <spatial_aorta root> <asv1> [merged]
Rscript atlas_spatial_validation_v1/scripts/07_legends_celltype.R <spatial_aorta root> <asv1>
```

## Notes
- Scripts take the project root and an output folder as arguments. Several also contain absolute paths from the analysis server, so adjust them before rerunning.
- Some reference cells (GSE222318) carry non-integer, batch-corrected counts. RCTD needs integers, so these are rounded, and the number of affected cells is written next to each RCTD run.
- Install spacexr 2.2.1 before step 4. On the shared server, each RCTD job ran with 8 workers and one BLAS thread per R process.
- Main R packages: Seurat 5, spacexr 2.2.1, data.table, Matrix, rhdf5, ggplot2, patchwork, ggrastr.
