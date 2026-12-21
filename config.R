# =============================================================================
# config.R  --  Single source of truth for all file paths
# =============================================================================
# A spatial atlas of colorectal cancer (CosMx / Xenium / MMR atlas)
#
# HOW THIS WORKS
#   Every numbered script sources this file at the top:
#       if (!exists("PROJECT_ROOT")) source("config.R")
#   so it expects R's working directory to be the repository root
#   (the folder that contains this file) when the script starts.
#   The scripts then call setwd(PROJECT_ROOT) to switch to the data
#   directory, against which all "./..." relative paths resolve.
#
#   To move this analysis to a new machine you should ONLY need to edit
#   the paths in this file -- nothing inside the numbered scripts.
#
#   Paths are grouped into two tiers:
#     TIER 1  (fully wired) -- every script reads these from the variables
#             below. Change them here and the whole pipeline follows.
#     TIER 2  (resources)   -- external reference folders and files
#             (MSigDB, custom GMTs, Xenium, Shiny cache). Since 2026-12-21
#             every numbered script reads these from the variables below too;
#             no script holds a server path of its own.
# =============================================================================

# ---- TIER 1 : core roots ----------------------------------------------------

# Repository root = the folder containing this config.R and the numbered dirs.
# Run each script with the working directory set to this folder, e.g.
#   setwd("/homevol/apattison/Code/Spatial/Paper code V4/cosmx-atlas")
REPO_ROOT <- getwd()

# Shared R helper functions (sourced by nearly every script).
CODE_ROOT <- REPO_ROOT

# Data project root. All per-script "./Results_paper/...", "./Intermediate/...",
# "./raw/..." paths resolve relative to this directory.
# (Originally /oldvol/apattison/Data/Spatial and /homevol/apattison/Data/Spatial
#  -- two names for the same volume on the original machine.)
PROJECT_ROOT <- "/oldvol/apattison/Data/Spatial"

# ---- TIER 1 : reference single-cell objects ---------------------------------

# Pelka et al. MMR atlas (GSE178341), log-normalised + annotated .qs
# (Originally referenced as /pvol/andrew/reference, /oldvol/.../Reference and
#  /homevol/.../Reference -- unified here.)
REF_MMR_ATLAS <- "/pvol/andrew/reference/GSE178341_lognorm_annotated.qs"

# MMR atlas epithelial cells, re-clustered + annotated (written by 05a, read by 06)
REF_MMR_EPI   <- "/pvol/andrew/reference/GSE178341_Epi_clustered_annotated.qs"

# Gut Cell Atlas Seurat object (foetal/adult reference for gene signatures)
REF_GUT_ATLAS <- "/pvol/andrew/reference/Gut_Atlas_Seurat.qs"

# ---- TIER 2 : external resource folders --------------------------------------

# MSigDB GMTs + custom gene sets used by GSEA (04a, 05*, 08c)
MSIGDB_DIR    <- "/pvol/andrew/reference/msigdb/msigdb_v2023.1.Hs_GMTs/"
CUSTOM_GMT_DIR<- "/oldvol/apattison/Data/RNA-Seq/Horace/multi-species/analysis/human/custom_gene_sets/"

# Published stem / foetal / regenerative gene sets (one table; read by 04a,
# 05a, 05c, 05d, 05f). The file name's spelling is the file's own.
PUBLISHED_GENE_SETS <- "/pvol/andrew/reference/msigdb/Publsihed gene sets.csv"

# 10x Xenium project tree (raw + processed Banksy outputs) used by 08*
XENIUM_DIR    <- "/pvol/andrew/projects/spatial/TenX_CRC_paper/Xenium/"

# Per-cell-type average count references for Xenium SingleR annotation (08a)
XENIUM_REF_DIR<- "/homevol/apattison/Code/Spatial/Comparing_methods/data/Xenium/Reference/"

# Per-slide Xenium inputs for 08a. Scripts are run INTERACTIVELY, so 08a reads
# the slide from here (set SLIDE at the top of 08a) rather than command-line args.
# slide_path is built as file.path(XENIUM_DIR, slide_name).
XENIUM_SLIDES <- data.frame(
  slide_name     = c("Sample_P1", "Sample_P2", "Sample_P5"),
  clustering_pcs = c(10, 10, 10),
  stringsAsFactors = FALSE
)

# Where 08a writes per-slide processed objects (read by 08b).
XENIUM_PROCESSED_DIR <- paste0(XENIUM_DIR, "output/processed/")

# Combined P1/P2/P5 BANKSY + Harmony outputs (written by 08b, read by 08c-08e).
XENIUM_COMBINED_DIR <- paste0(XENIUM_PROCESSED_DIR, "combined_banksy_test1/")

# CellPhoneDB reference inputs (only if running ligand-receptor steps)
CPDB_DIR      <- "/pvol/andrew/reference/cpdb/v4.1.0/"

# Shiny app data caches (10_shiny_app)
SHINY_CACHE_DIR <- "/pvol/shiny_data/"

# Shiny app static assets: slide PDFs ("pics") and per-slide composite IF images.
SHINY_ASSET_DIR     <- "/oldvol/shiny/"
SHINY_COMPOSITE_DIR <- paste0(SHINY_ASSET_DIR, "composite/")

# =============================================================================
message("cosmx-atlas config loaded. PROJECT_ROOT = ", PROJECT_ROOT)
