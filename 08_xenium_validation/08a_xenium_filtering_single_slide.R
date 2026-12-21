# =============================================================================
# 08_xenium_validation/08a_xenium_filtering_single_slide.R
# Stage: 08 Xenium validation -- per-slide QC + annotation
# -----------------------------------------------------------------------------
# PURPOSE : Command-line per-slide Xenium loader/QC (robust-Z MAD on counts/features, >20 counts) and SingleR annotation vs MMR atlas. Run once per slide (P1/P2/P5).
# INPUTS  : XENIUM_DIR slide folders; XENIUM_REF_DIR cell-count references
# OUTPUTS : Filtered_annotated_seurat_object_MMR.qs per slide
# FIGURES : None directly. Per-slide QC and SingleR annotation (run once per slide);
#           inputs for 08b-08d (Figs 3E-F, 6B, 6G; Supp Fig S4; Table S8).
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(tidyverse)   # 2.0.0
library(Seurat)   # 5.1.0
library(future)   # 1.34.0
library(qs)   # 0.26.3
library(SingleR)   # 2.6.0
library(harmony)   # 1.2.1
library(scider)   # 1.5.6
library(SpatialExperiment)   # 1.14.0
library(FNN)   # 1.1.4

# ---- Slide selection (run interactively) ------------------------------------
# This script processes ONE slide per run. Paths come from config.R; just set
# SLIDE below to one of XENIUM_SLIDES$slide_name and run the script top-to-bottom.
SLIDE <- "Sample_P1"   # "Sample_P1" | "Sample_P2" | "Sample_P5"

stopifnot(SLIDE %in% XENIUM_SLIDES$slide_name)
slide_name     <- SLIDE
slide_path     <- file.path(XENIUM_DIR, slide_name)          # holds cell_feature_matrix/, cells.csv.gz, ...
clustering_pcs <- XENIUM_SLIDES$clustering_pcs[XENIUM_SLIDES$slide_name == SLIDE]
outdir         <- XENIUM_PROCESSED_DIR

outdir_full <- paste0(outdir, "/", slide_name, "/")

# Sanity-check the input exists before LoadXenium (empty list.files() == wrong path).
if (!dir.exists(slide_path) || length(list.files(slide_path)) == 0)
  stop("slide_path is empty or missing: ", slide_path,
       " -- check XENIUM_DIR in config.R and that cell_feature_matrix/ is unpacked ",
       "(tar -xzf cell_feature_matrix.tar.gz).")

# Make the output and plots directory
system(paste0("mkdir -p ", outdir_full,  "plots"))

cell_types <- c("Epi", "Plasma", "Fibro", "Peri", "Macro", "Granulo", "TCD4", "SmoothMuscle", "Endo",
                "B", "DC", "ILC", "Schwann", "Mast", "Mono", "TCD8", "NK", "TZBTB16", "Tgd","QC_fail")

colors <- c("#DEA0FD", "green", "#f99379", "yellowgreen","#654522" ,"#dcd300", "#fdbf6f", "#b2df8a" ,"#CC79A7","#cab2d6",
            "#6a3d9a", "#1f78b4", "#85660D", "#2b3d26","#D55E00", "#a6cee3","darkblue","lightpink", "#1C7F93",
            "grey")

cell_type_colors <- setNames(colors, cell_types)


# Set ggplot2 themes for the paper
blank_theme <- theme_bw(base_size = 7)+
  theme(panel.grid=element_blank(),
        strip.background = element_blank(),
        plot.title = element_text(size=7))

plan("multisession", workers = 10)
options(future.globals.maxSize = 12000 * 1024^2)

# Grab the data from 10x
# curl -O https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_outs.zip

# tar -xvf cell_feature_matrix.tar.gz
# Load the Xenium data
xenium.obj <- LoadXenium(slide_path, fov = "fov")
# Remove cells with 0 counts
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)

# Calculate the MAD values for counts features
# Do this for each individual sample
md <- xenium.obj@meta.data%>%
  rownames_to_column("Barcode")%>%
  mutate(m = median(nFeature_Xenium))%>%
  mutate(s = mad(nFeature_Xenium))%>%
  mutate(robzscore_nFeature_Xenium = abs((nFeature_Xenium - m) / (s)))%>%
  mutate(m = median(nCount_Xenium))%>%
  mutate(s = mad(nCount_Xenium))%>%
  mutate(robzscore_nCount_Xenium = abs((nCount_Xenium - m) / (s)))%>%
  ungroup()%>%
  data.frame()

# Reset the rownames
rownames(md) <- md$Barcode
xenium.obj@meta.data <- md

min_QC_robz <- 3

vln1 <- VlnPlot(xenium.obj, features = c("nCount_Xenium", "robzscore_nFeature_Xenium", "robzscore_nCount_Xenium"), 
                pt.size = -1)

print(paste0("Number of cells with count > 0 = ", ncol(xenium.obj)))

ggsave(filename = paste0(outdir_full, "plots/Pre-filtering violin.pdf"),vln1, width = 10, height = 7)

# Subset down based on robust Z score cutoffs for each sample
xenium.obj <- subset(xenium.obj, subset = robzscore_nFeature_Xenium < min_QC_robz & robzscore_nCount_Xenium < min_QC_robz & nCount_Xenium > 20)

print(paste0("Number of cells that passed filtering = ", ncol(xenium.obj)))

vln2 <-VlnPlot(xenium.obj, features = c("nCount_Xenium", "robzscore_nFeature_Xenium", "robzscore_nCount_Xenium"), pt.size = -1)

ggsave(filename = paste0(outdir_full, "plots/Post-filtering violin.pdf"),vln2, width = 10, height = 7)

# Just got back to 1 worker for this analysis
# seems to work much better
plan("multisession", workers = 1)
# Log normalise
xenium.obj <- NormalizeData(xenium.obj)
xenium.obj <- FindVariableFeatures(xenium.obj, selection.method = "vst")

# Identify the 20 most highly variable genes
t20 <- head(VariableFeatures(xenium.obj), 20) 

t20

# Scale data and run PCA
xenium.obj <- ScaleData(xenium.obj)
xenium.obj <- RunPCA(xenium.obj, features = VariableFeatures(object = xenium.obj))

print(xenium.obj[["pca"]], dims = 1:5, nfeatures = 5)

# Save the elbow plot 
eb <- ElbowPlot(xenium.obj,ndims = 30)+
  geom_vline(xintercept = 10, colour="blue", linetype = "longdash")
ggsave(filename = paste0(outdir_full, "plots/Gene expression PCA elbow plot.pdf"),eb , width = 7, height = 5)

# Find neighbour cells (in PCA space, not real space)
xenium.obj <- FindNeighbors(xenium.obj, dims = 1:clustering_pcs)

# Run with default cluster params
xenium.obj <- FindClusters(xenium.obj)

# Run UMAP
xenium.obj <- RunUMAP(xenium.obj, dims = 1:clustering_pcs)

# Plot the seurat clusters
clusters_plot <- DimPlot(xenium.obj,label = T)+ NoLegend()

ggsave(filename = paste0(outdir_full, "plots/Seurat clusters.pdf"),
       clusters_plot , width =12, height = 10)

# Load up references
avg_expr_MMR <- qread(paste0(XENIUM_REF_DIR, "MMR_atlas_lowlevel_cell_counts.qs"))
avg_expr_MMR_mid <- qread(paste0(XENIUM_REF_DIR, "MMR_atlas_midlevel_cell_counts.qs"))
avg_expr_gut <- qread(paste0(XENIUM_REF_DIR, "Gut_cell_atlas_lowlevel_cell_counts.qs"))
avg_expr_gut_mid <- qread(paste0(XENIUM_REF_DIR, "Gut_cell_atlas_midlevel_cell_counts.qs"))

# Add on the annotations for the MMR atlas
predictions <- SingleR(test=xenium.obj@assays$Xenium$counts, 
                       ref=avg_expr_MMR, labels=colnames(avg_expr_MMR),
                       aggr.ref = F, num.threads = 10)

xenium.obj$MMR_atlas_lowlevel_pred <- predictions$labels 

predictions <- SingleR(test=xenium.obj@assays$Xenium$counts, 
                       ref=avg_expr_MMR_mid, labels=colnames(avg_expr_MMR_mid),
                       aggr.ref = F, num.threads = 10)

xenium.obj$MMR_atlas_midlevel_pred <- predictions$labels 

# Add on the annotations for the gut cell atlas lowlevel
predictions_gut <-  SingleR(test=xenium.obj@assays$Xenium$counts, 
                            ref=avg_expr_gut, labels=colnames(avg_expr_gut),
                            aggr.ref = F, num.threads = 10)

xenium.obj$Pred_gut_atlas <- predictions_gut$labels 

# Add on the annotations for the gut cell atlas high level
predictions_gut_midlevel <- SingleR(test=xenium.obj@assays$Xenium$counts, 
                                    ref=avg_expr_gut_mid, labels=colnames(avg_expr_gut_mid),
                                    aggr.ref = F, num.threads = 10)

xenium.obj$Pred_gut_midlevel <- predictions_gut_midlevel$labels 

MMR_p1 <- DimPlot(xenium.obj, group.by = "MMR_atlas_midlevel_pred", label = T, cols = cell_type_colors)
MMR_p2 <- DimPlot(xenium.obj, group.by = "MMR_atlas_lowlevel_pred", label = T)+ NoLegend()
# I think the gut cell atlas has worked the best here
gut_p1 <- DimPlot(xenium.obj, group.by = "Pred_gut_atlas", label = T)+ NoLegend()
gut_p2 <- DimPlot(xenium.obj, group.by = "Pred_gut_midlevel", label = T)+ NoLegend()

ggsave(filename = paste0(outdir_full, "plots/MMR_atlas_midlevel_pred clusters.pdf"),
       MMR_p1 , width =12, height = 10)

ggsave(filename = paste0(outdir_full, "plots/MMR_atlas_lowlevel_pred clusters.pdf"),
       MMR_p2 , width =12, height = 10)

ggsave(filename = paste0(outdir_full, "plots/Pred_gut_atlas clusters.pdf"),
       gut_p1 , width =12, height = 10)

ggsave(filename = paste0(outdir_full, "plots/Pred_gut_midlevel clusters.pdf"),
       gut_p2 , width =12, height = 10)

# Markers of each cluster
marks <- FindAllMarkers(xenium.obj)

write_csv(marks, paste0(outdir_full, "seurat cluster markers.csv"))

# Plot some key marker genes of CRC
colon_marks <- FeaturePlot(xenium.obj, features = c("PIGR", "LGR5", "OLFM4", "TGFBI", "MMP3", "REG1A", "REG3A", "BEST4", "MMP3"))
# Plot some other cell type markers
ct_marks <- FeaturePlot(xenium.obj, features = c("CD8A", "CD3E", "SPP1", "C1QA", "CD79A", "MZB1"))

ggsave(filename = paste0(outdir_full, "plots/Colon markers UMAP.pdf"),
       colon_marks , width =20, height = 15)

ggsave(filename = paste0(outdir_full, "plots/General markers UMAP.pdf"),
       ct_marks , width =10, height = 10)

cell_type_summary <- table(xenium.obj$Pred_gut_atlas, xenium.obj$Pred_gut_midlevel)%>%
  data.frame()

colnames(cell_type_summary) <- c("Cell type lowlevel", "Cell type highlevel", "Total cells")

write_csv(cell_type_summary, paste0(outdir_full, "Cell type counts.csv"))

plot <- ImageDimPlot(xenium.obj,fov = "fov", group.by = "Pred_gut_atlas", 
                     size = 0.3, cols = "polychrome",
                     dark.background = T, boundaries = "segmentation",border.size = 0.1,
                     molecules = c("PIGR", "LGR5", "OLFM4", "TGFBI", "MMP3", "REG1A", "REG3A"), 
                     nmols = 20000) + 
  ggtitle("Cell type")

ggsave(filename = paste0(outdir_full, "/plots/Gut_cell_atlas_cell_types.png"),plot = plot, 
       width = 1000,height = 1000, units = "mm")


plot <- ImageDimPlot(xenium.obj,fov = "fov", group.by = "Pred_gut_midlevel", 
                     size = 0.3, cols = "polychrome",
                     dark.background = T, boundaries = "segmentation",border.size = 0.1,
                     molecules = c("PIGR", "LGR5"), 
                     nmols = 20000) + 
  ggtitle("Cell type midlevel")

ggsave(filename = paste0(outdir_full, "/plots/Gut_cell_atlas_cell_types_midlevel.png"),plot = plot, 
       width = 1000,height = 1000, units = "mm")

plot <- ImageDimPlot(xenium.obj,fov = "fov", group.by = "MMR_atlas_midlevel_pred", 
                     size = 0.3, cols = "polychrome",
                     dark.background = T, boundaries = "segmentation",border.size = 0.1,
                     molecules = c("PIGR", "LGR5", "OLFM4", "TGFBI", "MMP3", "REG1A", "REG3A"), 
                     nmols = 20000) + 
  ggtitle("Cell type")

ggsave(filename = paste0(outdir_full, "/plots/MMR_atlas_midlevel_cell_types.png"),plot = plot, 
       width = 1000,height = 1000, units = "mm")


plot <- ImageDimPlot(xenium.obj,fov = "fov", group.by = "MMR_atlas_lowlevel_pred", 
                     size = 0.3, cols = "polychrome",
                     dark.background = T, boundaries = "segmentation",border.size = 0.1,
                     molecules = c("PIGR", "LGR5"), 
                     nmols = 20000) + 
  ggtitle("Cell type midlevel")

ggsave(filename = paste0(outdir_full, "/plots/MMR_atlas_lowlevel_cell_types.png"),plot = plot, 
       width = 1000,height = 1000, units = "mm")


# A function to get the niche counts out of the Seurat objects
grab_nichecounts <- function(xenium_object, k_param, cell_types, fov ="fov"){
  
  # Steal from the Seurat BuildNicheAssay function to get nearest neighbours
  
  coords <- GetTissueCoordinates(xenium_object[[fov]], which = "centroids")
  cells <- coords$cell
  rownames(coords) <- cells
  coords <- as.matrix(coords[, c("x", "y")])
  neighbors <- FindNeighbors(coords, k.param = k_param)
  ct.mtx <- matrix(data = 0, nrow = length(cells), ncol = length(unlist(unique(xenium_object[[cell_types]]))))
  rownames(ct.mtx) <- cells
  colnames(ct.mtx) <- unique(unlist(xenium_object[[cell_types]]))
  cts <- xenium_object[[cell_types]]
  for (i in 1:length(cells)) {
    ct <- as.character(cts[cells[[i]], ])
    ct.mtx[cells[[i]], ct] <- 1
  }
  niche_counts <- as.matrix(neighbors$nn %*% ct.mtx)%>%t()
  niche_counts[1:5,1:5]
  
  return(niche_counts)
  
}


p1_nichecounts_detailed <- grab_nichecounts(xenium.obj, 50,cell_types = "MMR_atlas_lowlevel_pred", fov = "fov")


# Save the annotated object
qsave(p1_nichecounts_detailed, paste0(outdir_full, "Nichecounts_MMR.qs"))
qsave(xenium.obj, paste0(outdir_full, "Filtered_annotated_seurat_object_MMR.qs"))



# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()
