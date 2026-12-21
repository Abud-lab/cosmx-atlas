# cosmx-atlas

**Spatially resolved niches link granulocyte-associated inflammation to epithelial
dedifferentiation and poor outcome in colorectal cancer**
(Pattison, Engel et al., *Cancer Research*, revised December 2026)

This repository holds the analysis code for the CRC CosMx spatial atlas: 846,469
cells across 15 treatment-naive late-stage primary colorectal cancers and 8
donor-matched normal tissues (9 CosMx slides, 352 FOVs), validated in 10x Xenium
sections, the Pelka et al. scRNA-seq atlas, the Chen et al. immunotherapy cohort,
TCGA colorectal cancer, GSE39582 and GSE50760.

Analysis logic is unchanged from the runs behind the paper. The earlier
version of this code, as released with the bioRxiv preprint, is kept on the
`biorxiv` branch.

---

## Quick start

1. Open R with the working directory set to **this folder** (the one containing
   `config.R`).
2. Edit **`config.R`** so the paths point at your data and reference files. It is
   the only file that holds paths.
3. Source the scripts top to bottom (e.g. in RStudio), in numbered order. Each
   begins with `if (!exists("PROJECT_ROOT")) source("config.R")` and then
   `setwd(PROJECT_ROOT)`, so start each one from this folder. No script takes
   command-line arguments; per-run choices are variables near the top.

Heavy steps (01, 05a, 08) write intermediate `.qs` / `.rds` objects that later
steps read back in, so the pipeline can be run stage by stage. Every script ends
by writing its `sessionInfo()` to `session_info/`.

---

## Pipeline

```
cosmx-atlas/
├── config.R                          # all paths
├── R/functions.R, functions_xenium.R # shared helpers
├── 01_cosmx_processing/
│   ├── 01a_process_cosmx_v1.R        # V1 panel (slides 1-5): QC, SingleR, niches
│   ├── 01b_process_cosmx_v2.R        # V2 panel (slides 6-9)
│   ├── 01c_cell_type_composition_all_slides.R   # Fig 1B, 1D
│   ├── 01d_niche_composition_no_qcn.R           # Fig 3B, 3D
│   └── 01e_probe_comparison.R                   # Table S16 (run before 01a)
├── 02_cosmx_qc/
│   ├── 02a_fov_silhouette_scores.R
│   ├── 02b_sample_slide_silhouette_scores.R     # sample exclusion (Methods)
│   ├── 02c_overall_slide_view.R
│   └── 02d_fov_placement_figure.R               # Supp Fig S2
├── 03_cosmx_differential_expression/
│   ├── 03a_tumour_vs_normal_pseudobulk.R        # Table S3
│   └── 03b_niche_level_pseudobulk.R             # Fig 4A-C, Table S7
├── 04_reference_signatures/
│   └── 04a_generate_fetal_stem_gene_sig.R       # Fig 2, Tables S5, S6
├── 05_mmr_atlas/                     # Pelka et al. scRNA-seq (GSE178341)
│   ├── 05a_tumour_vs_normal_and_qc.R            # Table S4
│   ├── 05d_granulocyte_high_vs_low_numeric.R    # Fig 6C-E, Table S10
│   ├── 05f_la_high_vs_low_numeric.R             # Fig 5B, 5C, Table S9
│   ├── 05h_lowlevel_celltype_markers.R          # cell-type abundance sets
│   └── 05b, 05c, 05e, 05g_la_spline             # not in the final paper (private repo only)
├── 06_epithelial_tumour_normal_split/           # not in this paper (private repo only)
├── 07_cosmx_vs_mmr_comparison/                  # not in the final paper (private repo only)
├── 08_xenium_validation/
│   ├── 08a_xenium_filtering_single_slide.R      # per-slide QC + annotation
│   ├── 08b_xenium_niche_banksy_harmony.R        # Fig 3E, 3F, Supp Fig S4
│   ├── 08c_xenium_niche_pseudobulk.R            # Table S8
│   ├── 08d_xenium_validation_figures.R          # Fig 6B
│   └── 08e_mmr_atlas_niche_mapped_pseudobulk.R  # not in the final paper (private repo only)
├── 09_immunotherapy_response/        # Chen et al. (GSE236581)
│   ├── 09a_chen_response_da.R                   # Table S11
│   └── 09b_chen_response_sccomp_plot.R          # Fig 7A
├── 10_shiny_app/                     # interactive web resource
├── 11_data_submission/               # GEO GSE303070
├── 12_tcga_validation/
│   ├── 12a_tcga_download_prepare.R
│   ├── 12b_tcga_signatures_survival.R           # Fig 6H, 7B-E, Table S12
│   └── 12c_signature_overlap.R                  # supporting check (private repo only)
├── 13_liver_met_validation/
│   └── 13a_gse50760_signature_progression.R     # Supp Fig S6, Tables S13-S15
├── 14_gse39582_validation/
│   └── 14a_gse39582_signatures_survival.R       # Supp Fig S5
├── 14_cross_atlas/cross_atals_plot.R            # not in the final paper (private repo only)
└── 15_TCGA_all/TCGA_all_sigs.R                  # not in the final paper (private repo only)
```

Every script opens with a header (purpose, inputs, outputs and a `FIGURES` line
giving the final figure and table numbers).

---

## Figure and table map (final Cancer Research numbering)

Image panels (CosMx FOV renderings, immunofluorescence, H&E) are not drawn by a
script; `gene_fov_finder()` in `03b` was used to pick FOVs with the genes of
interest. Figures were finished in Adobe Illustrator.

### Main figures

| Panel | Content | Script (output) |
|-------|---------|-----------------|
| 1A | Study workflow | BioRender (not code) |
| 1B | Cell-type composition, all samples passing QC | `01c` (`Figure_1_composition_all_slides.pdf`) |
| 1C | FOV images, 73N / 73T, with IF | image panel |
| 1D | sccomp tumor vs normal cell-type abundance | `01c` (`Figure_1_sccomp_all_slides.pdf`) |
| 2A | CosMx V1 epithelial tumor vs normal volcano | `04a` (`Figure2A_cosmx_volcano.pdf`; DE from `03a`) |
| 2B | Pelka scRNA-seq epithelial volcano | `04a` (`Figure2B_scrnaseq_volcano.pdf`; DE from `05a`) |
| 2C | log2 FC correlation (r = 0.49; significant genes r = 0.89) | `04a` (`Figure2C_logFC_correlation.pdf`, `Figure2C_correlation_stats.csv`) |
| 2D | Regenerative / CBC stem gene dot plot | `04a` (`Figure2D_regenerative_cbc_stem.pdf`) |
| 2E | GSEA bars (stem / fetal / hallmark) | `04a` (`Figure2E_gsea_bars.pdf`) |
| 2F | Per-sample fetal vs adult enterocyte ssGSEA | `04a` (`Figure2F_reversion.pdf`) |
| 3A | Cell-type composition of each niche | `01a` (panel a of `Niche_overview.pdf`) |
| 3B | Niche composition per sample (QCN excluded) | `01d` (`Figure_3B_niche_composition_no_qcn.pdf`) |
| 3C | FOV images, 142N FOV4 / 118T FOV8 | image panel |
| 3D | sccomp tumor vs normal niche abundance | `01d` (`Figure_3D_niche_sccomp_no_qcn.pdf`) |
| 3E | Xenium niche composition | `08b` (`plots/niche_makeup_named.pdf`) |
| 3F | Xenium niche maps, P1 / P2 / P5 | `08b` (`plots/Niches_plotted.pdf`) |
| 4A-C | LA niche CD4+ T-cell volcano; dot plots across niches and Pelka CD4 subsets | `03b` (`Figure_4A-C_LA_CD4_T_cells.pdf`) |
| 4D | FOV images, 73T FOV39 | image panel |
| 5A | FOV 73T FOV37 with mIF | image panel |
| 5B | GSEA with increasing cTNI02 (continuous model) | `05f` (`Plots/GSEA barplot.pdf`) |
| 5C | Key genes vs cTNI02 (epithelial, endothelial, B cells) | `05f` (per-gene plots) |
| 5D | IF of HEVs | image panel |
| 6A | 118T granulocyte region with H&E | image panel |
| 6B | Xenium P2 granulocyte-infiltrated region | `08d` (`plots/Granulo_niches.pdf`, `plots/Granulo_genes.pdf`) |
| 6C | GSEA with increasing granulocyte infiltration (epithelium, fibroblasts) | `05d` (`Plots/Faceted_GSEA_Epi_Top_Fibro_Bottom.pdf`) |
| 6D | Fibroblast volcano | `05d` (`Plots/Volcano.pdf`) |
| 6E | CXCL14, FAP, MMP3 in fibroblasts vs granulocyte share | `05d` (per-gene plots, `Plots/<gene>_vs_log2_granulo_Fibro.pdf`) |
| 6F | IF of FAP | image panel |
| 6G | GREM1 / MMP3 in Xenium fibroblasts | made outside code: Xenium Explorer (10x Genomics) view of sample P2, cell groups from the `for_XE/` cell-type files written by `08b` |
| 6H | TCGA granulocyte response vs fetal / stem scores | `12b` (panels f, g of `TCGA_summary_PFI.pdf`) |
| 7A | Chen et al. sccomp, responders vs non-responders | `09b` (sccomp fit from `09a`) |
| 7B | TCGA adjusted Cox forest | `12b` (panel a of `TCGA_summary_PFI.pdf`) |
| 7C | TCGA stem / fetal Cox forest | `12b` (panel c) |
| 7D | Kaplan-Meier, granulocyte response | `12b` (panel e) |
| 7E | Kaplan-Meier, naive CD4+ T-cell response | `12b` (panel d) |
| 8 | Proposed model | BioRender (not code) |

### Supplementary figures

| Figure | Content | Script (output) |
|--------|---------|-----------------|
| S1 | H&E scans of the CosMx slides | imaging (not code) |
| S2 | Placement of the 352 FOVs | `02d` (`Supp_Figure_FOV_placement.pdf`) |
| S3 | Marker genes for the cell-type annotations | `01a` (`Supp_Figure_S3_cell_type_markers.pdf`) |
| S4 | Xenium niche identification: A workflow, B UMAPs, C maps | A diagram (not code); B `08b` (`plots/harmony_umap_niches.pdf`); C `08b` (`plots/Niches_plotted.pdf`) |
| S5 | GSE39582 survival: A forest, B stem / fetal, C, D correlations | `14a` (panels a, c, f, g of `GSE39582_summary_RFS.pdf`) |
| S6 | GSE50760 signature scores and genes | `13a` (`GSE50760_signature_cowplot.pdf`) |

### Supplementary tables

| Table | Content | Script (output) |
|-------|---------|-----------------|
| S1 | Sample and clinical information, with FOVs | `01a` (`Tables/Table S1. Sample information.csv`, `Tables/Slide-FOV sample metadata.csv`); clinical fields curated by hand |
| S2 | V1 cell-type marker genes | `01a` (`Tables/V1 cell type markers.csv`) |
| S3 | V1 CosMx tumor vs normal DE | `03a` (`Compiled_toptables_significant_genes.csv`) |
| S4 | Pelka tumor vs normal DE | `05a` (`Compiled_toptables_significant_genes.csv`) |
| S5 | Fetal and stem-cell DE genes (+ GMT) | `04a` (`Foetal_stem_gene_set_membership.csv`, `Stem_fetal_gene_sigs.gmt`) |
| S6 | CosMx and Pelka stem / fetal and hallmark FGSEA | `04a` (`Figure2E_gsea_source_data.csv`) |
| S7 | CosMx V1 niche DE | `03b` (`Compiled_toptables_significant_genes.csv`) |
| S8 | Xenium niche DE | `08c` (`Compiled_toptables_significant_genes.csv`) |
| S9 | Pelka DE with increasing cTNI02 | `05f` (`Compiled_toptables_significant_genes.csv`) |
| S10 | Pelka DE with increasing granulocytes | `05d` (`Compiled_toptables_significant_genes.csv`) |
| S11 | Chen et al. age-adjusted sccomp | `09a` (`sccomp_table_response.csv`) |
| S12 | TCGA Cox (PFS) | `12b` (`Tables/TCGA_summary_PFI_all_panels.csv`; panels a, b, c also as separate CSVs); panel column relabelled by hand |
| S13 | GSE50760 signature progression | `13a` (`GSE50760_progression_stats.csv`) |
| S14 | GSE50760 signature FGSEA | `13a` (`gsea/atlas/Compiled_atlas_gene_sets_fgsea.csv`) |
| S15 | GSE50760 DE, both contrasts | `13a` (`GSE50760_combined_DE_toptable.csv`) |
| S16 | CosMx V1-V2 probe comparison | `01e` (`Tables/Table S16. CosMx V1-V2 probe comparison.csv`) |

### Scripts not in the final paper

Kept in the lab's private development repository as the record of analyses
that were superseded or belong to other work, and left out of the public
release (no script in the paper reads their outputs):

- `05b` (MMRd vs MMRp), `05c` and `05e` (dichotomised granulocyte and cTNI02
  models, superseded by the continuous models `05d` and `05f`), `05g_la_spline.R`
  (spline sensitivity check of `05f`).
- `06a`-`06d` (inferCNV within-tumor decomposition; continued in a separate
  paper).
- `07a` (side-by-side volcanoes; Fig 2A-C come from `04a`).
- `08e` (Xenium niche labels mapped onto the Pelka atlas).
- `12c` (gene sharing between signatures, a supporting check).
- `14_cross_atlas/cross_atals_plot.R`, `15_TCGA_all/TCGA_all_sigs.R`.

Output names starting `QC_` are quality-control pages and `Draft_` pages are
earlier layouts; neither appears in the paper.

### Known issues

- `08d` repeats sections of `08b`, `08c` and `08e` (re-saving their outputs to
  the same paths) before its own figure code. Run `08b` and `08c` first, as
  numbered; the repeated sections write the same files again.

---

## Data sources

| Dataset | Accession / location |
|---------|----------------------|
| CosMx SMI (this study) | GEO **GSE303070** |
| Pelka et al. scRNA-seq | GEO **GSE178341** -> `REF_MMR_ATLAS` |
| Gut Cell Atlas | https://www.gutcellatlas.org/ -> `REF_GUT_ATLAS` |
| 10x Xenium CRC (Oliveira et al.; P1, P2, P5) | 10x Genomics datasets -> `XENIUM_DIR` |
| Chen et al. immunotherapy response | GEO **GSE236581** |
| TCGA COAD / READ (endpoints from the TCGA Pan-Cancer CDR) | GDC via TCGAbiolinks |
| GSE39582 (colon cancer microarray) | GEO **GSE39582** |
| GSE50760 (normal, primary, liver metastasis) | GEO **GSE50760** |
| Interactive app | https://abud-apps.abud-lab-spatial.cloud.edu.au/shiny/cosmxos/ |

---

## Software environment

R 4.4. Core packages: Seurat 5, SingleR, harmony, Banksy, SpatialExperiment,
limma / edgeR / Glimma (pseudobulk DE, camera), fgsea, GSVA (ssGSEA), sccomp,
survival / survminer, CMScaller, TCGAbiolinks, GEOquery, ComplexHeatmap,
ggplot2, ggrastr, cowplot, tidyverse, qs. Exact versions for each run are in
`session_info/`.
