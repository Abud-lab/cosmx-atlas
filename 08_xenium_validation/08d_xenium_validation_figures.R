# =============================================================================
# 08_xenium_validation/08d_xenium_validation_figures.R
# Stage: 08 Xenium validation -- figure assembly
# -----------------------------------------------------------------------------
# PURPOSE : Assemble Xenium validation figures: granulocyte-infiltrated necrotic region, and tumour/normal marker gene expression (KRT23, MYC, MKI67, TGFBI, REG family, PIGR/CA4/ITLN1).
# INPUTS  : combined Xenium niche object; DE tables from 08c
# OUTPUTS : Xenium validation figure panels
# FIGURES : Fig 6B (plots/Granulo_niches.pdf, Granulo_genes.pdf). Fig 6G (GREM1,
#           MMP3 in fibroblasts) was made in Xenium Explorer from the 08b
#           for_XE/ cell groups, not by this code. NOTE: lines ~120-830
#           and ~1290-1820 repeat 08b, 08c and 08e and re-save their outputs;
#           see README (Known issues).
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(tidyverse)   # 2.0.0
library(Seurat)   # 5.1.0
library(qs)   # 0.26.3
library(SingleR)   # 2.6.0
library(harmony)   # 1.2.1
library(scider)   # 1.5.6
library(SpatialExperiment)   # 1.14.0
library(FNN)   # 1.1.4
library(factoextra)   # 1.0.7
library(Banksy)   # 1.0.0
library(data.table)   # 1.15.4
library(SummarizedExperiment)   # 1.34.0
library(SpatialExperiment)   # 1.14.0
library(scater)   # 1.32.1
library(cowplot)   # 1.1.3
library(limma)   # 3.60.4
library(edgeR)   # 4.2.1
library(Glimma)   # 2.14.0
library(parallel)   # 4.4.0
library(GSA)   # 1.03.3
library(ggrastr)   # 1.0.2

# Set options for plot rasterisation
options(ggrastr.default.dpi=600)

blank_theme <- theme_bw(base_size = 6)+
  theme(panel.grid=element_blank(),
        strip.background = element_blank(),
        legend.title = element_text(size = 6),
        legend.text  = element_text(size = 4.5),
        legend.key.size = unit(2, "mm"),     
        legend.key.width = unit(2, "mm"),
        legend.spacing.y = unit(0.5, "mm"),    
        legend.spacing.x = unit(0.5, "mm"))

# Identify niches and annotate them with their common cellular makeup
palette_30 <- c(
  "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
  "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
  "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
  "#ff9896", "#31a354", "#756bb1", "#636363", "#e6550d",
  "#3182bd", "#98df8a", "#c5b0d5", "#c49c94", "#f7b6d2",
  "#c7c7c7", "#dbdb8d", "#9edae5", "#6b6ecf", "#e7ba52"
)

nichecols <- palette_30[1:10]

niche_names <- c(paste0("N", 1:10))

names(nichecols) <- niche_names

sample_cols <- c(
  "P1" = "#E69F00",  # orange
  "P2" = "#56B4E9",  # sky blue
  "P5" = "#009E73"   # bluish green
)

# Colour pallete for later
pal <- palette_30
names(pal) <- as.character(1:length(pal))

# Real niche names (determined on a previous code pass)
real_names <- c("N1" = "LA", 
                "N2" ="Normal_crypts", 
                "N3" ="Stroma_1", 
                "N4" ="Tumour_1", 
                "N5" ="Tumour_2",
                "N6" ="Stroma_2",
                "N7" ="Tumour_3",
                "N8" ="Tumour_4",
                "N9" = "SMC_rich",
                "N10" = "Pericyte_rich",
                "N11" = "Tumour_edge",
                "N12" = "Granulocyte_rich",
                "N13" = "Crypt_top",
                "N14" =  "Stroma_immune_1",
                "N15" = "Stroma_immune_2",
                "N16" = "Normal_adjacent",
                "N17" = "P2_specific_1",
                "N18" = "P2_specific_2",
                "N19" = "P2_specific_3")

real_names_df <- data.frame("Niche_named"= real_names)%>%
  rownames_to_column("Niche")

# Colours for named niches
pal_niches <- palette_30
names(pal_niches) <- real_names_df$Niche_named

# Set colours for cell type
cell_types <- c("Epi", "Plasma", "Fibro", "Peri", "Macro", "Granulo", "TCD4", "SmoothMuscle", "Endo",
                "B", "DC", "ILC", "Schwann", "Mast", "Mono", "TCD8", "NK", "TZBTB16", "Tgd","QC_fail")

colors <- c("#DEA0FD", "green", "#f99379", "#9ACD32","#654522" ,"#dcd300", "#fdbf6f", "#b2df8a" ,"#CC79A7","#cab2d6",
            "#6a3d9a", "#1f78b4", "#85660D", "#2b3d26","#D55E00", "#a6cee3","darkblue","lightpink", "#1C7F93",
            "grey")

cell_type_colors <- setNames(colors, cell_types)

outdir <- XENIUM_COMBINED_DIR

system(paste0("mkdir -p ", outdir,  "plots"))
system(paste0("mkdir -p ", outdir,  "pseudobulk"))

# Read the processed seurat objects
slides <- c(paste0(XENIUM_PROCESSED_DIR, "Sample_P1/Filtered_annotated_seurat_object_MMR.qs"),
            paste0(XENIUM_PROCESSED_DIR, "Sample_P2/Filtered_annotated_seurat_object_MMR.qs"),
            paste0(XENIUM_PROCESSED_DIR, "Sample_P5/Filtered_annotated_seurat_object_MMR.qs"))

spelist <- list()
for(i in 1:length(slides)){
  
  slide <- slides[i]
  
  slide_obj <- qread(slide)
  
  slide_name <- gsub("/Filtered_.*", "", slide)
  slide_name <- gsub("Sample_", "", basename(slide_name))
  
  slide_obj$sample <- slide_name
  
  print(slide_name)
  
  # Get the gene x counts matrix
  gcm <- slide_obj@assays$Xenium$counts
  
  colnames(gcm) <- paste0(slide_name, "_", colnames(gcm))
  
  # Set the boudary to centroids to get an XY per cell
  DefaultBoundary(slide_obj[["fov"]]) <- "centroids"
  
  # Get the XY coords
  fov_coords <- GetTissueCoordinates(slide_obj[["fov"]])
  
  fov_coords$cell <- paste0(slide_name, "_", fov_coords$cell)
  
  #' Orient spatial coordinates
  xx <- fov_coords$x
  yy <- fov_coords$y
  fov_coords$X <- max(yy) - yy
  fov_coords$Y <- max(xx) - xx
  
  locs <- as.matrix(fov_coords[, c("X", "Y")])
  
  md <- slide_obj@meta.data
  md$Barcode <- paste0(slide_name, "_", md$Barcode)
  rownames(md) <- md$Barcode
  
  # Make a spatial experiment object
  spe <- SpatialExperiment(assays =list(counts = gcm), sample_id = slide_name,
                           spatialCoords = locs,
                           colData = md
  )
  
  spelist[[i]] <- spe
  
  # For quick testing
  #spelist[[i]] <- spe[,1:1000]
  
}

spe <- do.call(cbind, spelist)

#' Stagger spatial coordinates
locs <- spatialCoords(spe)
locs <- cbind(locs, sample_id = factor(spe$sample_id))
locs_dt <- data.table(locs)
colnames(locs_dt) <- c("sdimx", "sdimy", "group")
locs_dt[, sdimx := sdimx - min(sdimx), by = group]
global_max <- max(locs_dt$sdimx) * 1.5
locs_dt[, sdimx := sdimx + group * global_max]
locs <- as.matrix(locs_dt[, 1:2])
rownames(locs) <- colnames(spe)
spatialCoords(spe) <- locs

#' Get HVGs (will use all for Xenium)
seu <- as.Seurat(spe, data = NULL)
# This step is probably redundant as all features will be used
seu <- FindVariableFeatures(seu, nfeatures = 2000)

#' Normalize data
scale_factor <- median(colSums(assay(spe, "counts")))
scale_factor
seu <- NormalizeData(seu, scale.factor = scale_factor, normalization.method = "RC")

#' Add data to SpatialExperiment and subset to HVGs
aname <- "normcounts"

identical(colnames(spe), colnames(seu))

assay(spe, aname) <- GetAssayData(seu)
spe <- spe[VariableFeatures(seu),]

# Compute BANKSY neighborhood matrices
compute_agf <- TRUE
use_agf <- TRUE
# Starting lambda for neighborhoods
lambda <- 0.8
# Don't know about these ones for Xenium
k_geom <- 18
npcs <- 50

spe <- computeBanksy(spe, assay_name = aname, compute_agf = compute_agf, k_geom = k_geom)

# Run PCA on the BANKSY matrix
spe <- runBanksyPCA(spe, use_agf = use_agf, lambda = lambda, npcs = npcs, seed = 42)

# Use harmony to combine the PCA embeddings
set.seed(42)
harmony_embedding <- HarmonyMatrix(
  data_mat = reducedDim(spe, "PCA_M1_lam0.8"),
  meta_data = colData(spe),
  vars_use = c("sample_id"),
  do_pca = FALSE,
  max.iter.harmony = 20,
  verbose = FALSE
)

# Add on harmony banksy
reducedDim(spe, "Harmony_BANKSY") <- harmony_embedding

# Double UMAP
# Raw
spe <- runBanksyUMAP(spe, use_agf = TRUE, lambda = lambda, npcs = npcs)
# Corrected
spe <- runBanksyUMAP(spe, dimred = "Harmony_BANKSY")

spe <- clusterBanksy(spe, dimred = "Harmony_BANKSY", resolution = 0.55, seed = 42)
spe <- connectClusters(spe, map_to = "clust_Harmony_BANKSY_k50_res0.55")

qsave(spe, paste0(outdir, "processed_banksy_harmony.qs"))

#spe <- qread(paste0(outdir, "processed_banksy_harmony.qs"))

sample_names <- unique(spe$sample_id)

pre_harmony <- plotReducedDim(spe, "UMAP_M1_lam0.8", 
                 rasterise =T,
                 point_size = 0.01,
                 point_alpha = 0.5,
                 color_by = "sample_id") +
  scale_colour_manual(values = sample_cols)+
  blank_theme+
  theme(aspect.ratio = 1)+
  labs(x = "Banksy UMAP lambda = 0.8 1", y = "Banksy UMAP lambda = 0.8 2", colour = "Sample")
  
post_harmony <- plotReducedDim(spe, "UMAP_Harmony_BANKSY", 
                 rasterise =T,
                 point_size = 0.01,
                 point_alpha = 0.5,
                 color_by = "sample_id") +
  scale_colour_manual(values = sample_cols)+
  blank_theme+
  theme(aspect.ratio = 1)+
  labs(x = "Banksy/Harmony UMAP 1", y = "Banksy/Harmony UMAP 2", colour = "Sample")

post_harmony_celltype <- plotReducedDim(spe, "UMAP_Harmony_BANKSY", 
                 rasterise =T,
                 point_size = 0.01,
                 point_alpha = 0.5,
                 color_by = "MMR_atlas_midlevel_pred") +
    scale_colour_manual(values = cell_type_colors)+
  blank_theme+
  theme(aspect.ratio = 1)+
  labs(x = "Banksy/Harmony UMAP 1", y = "Banksy/Harmony UMAP 2", colour = "Cell\ntype")


post_harmony_niches <- plotReducedDim(spe, "UMAP_Harmony_BANKSY", 
                 rasterise =T,
                 point_size = 0.01,
                 point_alpha = 0.5,
                 color_by = "clust_Harmony_BANKSY_k50_res0.55")+
    scale_colour_manual(values = pal)+
  blank_theme+
  theme(aspect.ratio = 1)+
  labs(x = "Banksy/Harmony UMAP 1", y = "Banksy/Harmony UMAP 2", colour = "Niche")

combined <- cowplot::plot_grid(
  pre_harmony,
  post_harmony,
  post_harmony_celltype,
  post_harmony_niches,
  ncol = 2,
  labels = c("i", "ii","iii", "iv"), 
  label_size = 6,
  align = "hv",
  axis = "tblr"
)

# Save the plot
ggsave(plot = combined, paste0(outdir,  "plots/harmony_umap_niches.pdf"), width = 120, 
       height = 90, units = "mm", useDingbats = F)

# Outdir to save annots for XE
system(paste0("mkdir -p ", outdir, "/for_XE/"))

# Get the nams of each cluster
cnm <- clusterNames(spe)
spatial_cells<- lapply(sample_names, function(snm) {
  x <- spe[, spe$sample_id == snm]
  
  df <- cbind.data.frame(MMR_atlas_midlevel_pred=colData(x)[["MMR_atlas_midlevel_pred"]], spatialCoords(x))
  
  # Save the cell types for xenium explorer
  ct_save <- df %>%
    rownames_to_column("Barcode")%>%
    mutate(Barcode = gsub("P1_|P2_|P5_", "", Barcode))%>%
    select(cell_id = Barcode, group =MMR_atlas_midlevel_pred)%>%
    write_csv(paste0(outdir, "/for_XE/", snm, "_celltypes_named.csv"))
  
  ggplot(df, aes(x=sdimy, y=sdimx, col=MMR_atlas_midlevel_pred)) +
    geom_point_rast(size = 0.1,raster.dpi = 600,stroke = 0) + 
    scale_colour_manual(values = cell_type_colors)+
    blank_theme +
    #labs(title = "MMR_atlas_midlevel_pred") +
    theme(legend.position = "none",
          axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.title.y=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank())+
    coord_equal()+
    scale_x_reverse()
})

spatial_plots <- lapply(sample_names, function(snm) {
  x <- spe[, spe$sample_id == snm]
  ari <- aricode::ARI(x$clust_Harmony_BANKSY_k50_res0.55, colData(x)[, cnm])
  
  df <- cbind.data.frame(niche=colData(x)[[cnm]], spatialCoords(x))
  ggplot(df, aes(x=sdimy, y=sdimx, col=niche)) +
    geom_point_rast(size = 0.1,raster.dpi = 600, stroke = 0) + 
    scale_color_manual(values = pal) +
    blank_theme +
    theme(legend.position = "none",
          axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.title.y=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank())+
    #labs(title = sprintf("Sample %s - ARI: %s", snm, round(ari, 3))) +
    coord_equal()+
    scale_x_reverse()
})

# p1 <- plot_grid(plotlist =list(spatial_cells[[1]], spatial_plots[[1]]), ncol = 1, byrow = TRUE, align = "hv")
# p2 <- plot_grid(plotlist =list(spatial_cells[[2]], spatial_plots[[2]]), ncol = 1, byrow = TRUE, align = "hv")
# p5 <- plot_grid(plotlist =list(spatial_cells[[3]], spatial_plots[[3]]), ncol = 1, byrow = TRUE, align = "hv")

# ggsave(plot = p1, paste0(outdir,  "plots/p1_banksy_clusters.png"), width = 600, 
#        height = 290, units = "mm", dpi = 300)
# 
# ggsave(plot = p2, paste0(outdir,  "plots/p2_banksy_clusters.png"), width = 600, 
#        height = 290, units = "mm", dpi = 300)
# 
# ggsave(plot = p5, paste0(outdir,  "plots/p5_banksy_clusters.png"), width = 600, 
#        height = 290, units = "mm", dpi = 300)
# 
# ggsave(plot = p1, paste0(outdir,  "plots/p1_banksy_clusters.pdf"), width = 600, 
#        height = 290, units = "mm")
# 
# ggsave(plot = p2, paste0(outdir,  "plots/p2_banksy_clusters.pdf"), width = 600, 
#        height = 290, units = "mm")
# 
# ggsave(plot = p5, paste0(outdir,  "plots/p5_banksy_clusters.pdf"), width = 600, 
#        height = 290, units = "mm")

# Rerun the slide level plotting with named niches
spatial_plots_named <- lapply(sample_names, function(snm) {
  x <- spe[, spe$sample_id == snm]
  ari <- aricode::ARI(x$clust_Harmony_BANKSY_k50_res0.55, colData(x)[, cnm])
  
  df <- cbind.data.frame(niche=colData(x)[[cnm]], spatialCoords(x))%>%
    rownames_to_column("Barcode")%>%
    mutate(Niche = paste0("N", niche))%>%
    left_join(real_names_df)
  
  # Save the cell types for xenium explorer
  ct_save <- df %>%
    mutate(Barcode = gsub("P1_|P2_|P5_", "", Barcode))%>%
    select(cell_id = Barcode, group =Niche_named)%>%
    write_csv(paste0(outdir, "/for_XE/", snm, "_niches_named.csv"))
  
  ggplot(df, aes(x=sdimy, y=sdimx, col=Niche_named)) +
    geom_point_rast(size = 0.1,raster.dpi = 600,stroke = 0) + 
    scale_color_manual(values = pal_niches) +
    blank_theme +
    theme(legend.position = "none",
          axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.title.y=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.y=element_blank())+
    #labs(title = sprintf("Sample %s - ARI: %s", snm, round(ari, 3))) +
    coord_equal()+
    scale_x_reverse()
})

plots_all <- plot_grid(plotlist =list(spatial_cells[[1]], 
                                      spatial_plots_named[[1]],
                                      spatial_cells[[2]], 
                                      spatial_plots_named[[2]],
                                      spatial_cells[[3]], 
                                      spatial_plots_named[[3]]), 
                       ncol = 3, byrow = F, align = "hv")

ggsave(plot = plots_all, paste0(outdir,  "plots/Niches_plotted.pdf"), width = 180, 
       height = 135, units = "mm")

# Niches look pretty good, some tumour-specific ones, but that might be real
# Visualise and name the niches
niche_makeup <- colData(spe)%>%
  data.frame()%>%
  mutate(Niche = paste0("N", clust_Harmony_BANKSY_k50_res0.55))%>%
  group_by(Niche, sample) %>%
  mutate(Total = n()) %>%
  group_by(MMR_atlas_midlevel_pred, Niche, sample, Total,clust_Harmony_BANKSY_k50_res0.55) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Niche_pct = Count / Total * 100) %>%
  arrange(as.numeric(clust_Harmony_BANKSY_k50_res0.55)) %>%
  left_join(real_names_df)%>%
  mutate(Niche_named = paste0(Niche_named, " (", Niche, ")"))%>%
  mutate(Niche_named = gsub("_", " ", Niche_named))%>%
  mutate(Niche = factor(Niche, levels = unique(Niche)))%>%
  mutate(Niche_named = factor(Niche_named, levels = unique(Niche_named)))%>%
  write_csv(paste0(outdir, "Sample_celltype_niche_proportions.csv"))

niche_makeup_plot_named <- ggplot(data = niche_makeup, aes(x = Niche_named, y = Niche_pct, fill = MMR_atlas_midlevel_pred))+
  geom_bar(stat = "identity")+
  facet_wrap(~sample, ncol = 1)+
  labs(x = "Niche", y = "Celltype % of niche", fill = "Cell type")+
  blank_theme+
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "bottom"
  )+
  guides(fill = guide_legend(nrow = 4)) +
  scale_fill_manual(values = cell_type_colors)

niche_makeup_plot_named

ggsave(filename = paste0(outdir, "/plots/", "niche_makeup_named.pdf"),plot = niche_makeup_plot_named, 
       width = 60,height = 90, units = "mm")

niche_makeup_boxplot <- ggplot(data = niche_makeup, aes(x = Niche, y = Niche_pct, fill = MMR_atlas_midlevel_pred))+
  geom_boxplot()+
  geom_jitter(aes(colour = MMR_atlas_midlevel_pred), size = 0.1)+
  facet_wrap(~MMR_atlas_midlevel_pred, scales = "free")+
  labs(x = "Niche", y = "Celltype % of niche", fill = "Cell type")+
  blank_theme+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  scale_fill_manual(values = cell_type_colors)+
  scale_colour_manual(values = cell_type_colors)+
  guides(colour = "none")

niche_makeup_boxplot

ggsave(filename = paste0(outdir, "/plots/", "niche_makeup_boxplot.pdf"),plot = niche_makeup_boxplot, 
       width = 270,height = 150, units = "mm")

#length(rownames(spe))

# Name the niches
unique(niche_makeup$Niche)

niche_df <-  data.frame(Niche = unique(niche_makeup$Niche))

niche_df$real_names <- real_names

# Convert back to seurat for 
seu <- as.Seurat(spe, data = NULL)

md_niche <- seu@meta.data%>%
  mutate(Niche = paste0("N", clust_Harmony_BANKSY_k50_res0.55))%>%
  left_join(niche_df)

seu$Niche <- md_niche$Niche
seu$Niche_named <- md_niche$real_names
seu$Niche_Cell <- paste0(seu$Niche_named,"_", seu$MMR_atlas_midlevel_pred,"_", seu$sample)

# Filter down to cell types present at a decent rate in a niche
niche_cell_table <- table(seu$Niche_Cell)%>%
  data.frame()%>%
  filter(Freq > 20)

seu <- seu[,seu$Niche_Cell %in% niche_cell_table$Var1]

# Pseudobulk the niches
avg_expr <- AggregateExpression (seu, group.by = c("Niche_named", "MMR_atlas_midlevel_pred", "sample"), return.seurat=TRUE)
niche_counts <- avg_expr@assays$originalexp$counts

niche_counts[1:5,1:5]

# Output directory for this analysis
pseudobulk_dir <-  paste0(outdir, "pseudobulk/output/")

system(paste0("mkdir -p ", pseudobulk_dir, "/plots/"))

# Get the cellular makeup of each niche to possibly include in the DE model
sc_md_nichecomp <- seu@meta.data%>%
  mutate(Slide_Niche_Cell = paste0(sample,"_",Niche_named, "_", MMR_atlas_midlevel_pred))%>%
  mutate(pb_sample_comp = paste0(sample, "_", Niche_named))

# Rows are the PB sample, cols are the cell type composition
comp_mat <- sc_md_nichecomp %>%
  group_by(pb_sample_comp, MMR_atlas_midlevel_pred) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  pivot_wider(names_from = MMR_atlas_midlevel_pred, values_from = n_cells, values_fill = 0) %>%
  column_to_rownames("pb_sample_comp")

# Convert to fractions
comp_frac <- sweep(as.matrix(comp_mat), 1, rowSums(as.matrix(comp_mat)), FUN = "/")
# if some rows sum to 0 (shouldn't), handle:
comp_frac[is.na(comp_frac)] <- 0

# Use PCA on the fractions to capture main variation in composition
pc <- prcomp(comp_frac, center = TRUE, scale. = FALSE)

# Variance explained (per PC)
var_explained <- pc$sdev^2 / sum(pc$sdev^2) * 100
var_explained

# Quick plot
plot(var_explained, type = "b", xlab = "PC", ylab = "% variance explained")

# Take the first PC as it seems to explain most of the variance
n_comp_pcs <- 3
comp_pcs <- as.data.frame(pc$x[, 1:n_comp_pcs, drop = FALSE])
colnames(comp_pcs) <- paste0("CompPC", 1:n_comp_pcs)
comp_pcs$pb_sample_comp <- rownames(comp_frac)

# Set up the annotation and keep tumour only
bulk_anno <- data.frame(Slide_Niche_Cell = colnames(niche_counts))%>%
  separate(Slide_Niche_Cell, into = c("Niche","Cell", "Slide"),sep = "_",remove = F)%>%
  mutate(Niche = gsub("-", "_",Niche ))%>%
  mutate(Cell = gsub("-", "_",Cell ))%>%
  mutate(Niche_Cell = paste0(Niche, "_", Cell))%>%
  mutate(pb_sample_comp =  paste0(Slide,"_", Niche))%>%
  # Add composition PCs
  left_join(comp_pcs)%>%
  mutate(Niche = factor(Niche, levels= niche_df$real_names))%>%
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

#bulk_anno <- read_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

xenium_combined <- niche_counts[,bulk_anno$Slide_Niche_Cell]

qsave(xenium_combined, paste0(pseudobulk_dir, "Raw_psedubulk_Xenium.qs"))
#xenium_combined <- qread(paste0(pseudobulk_dir, "Raw_psedubulk_Xenium.qs"))

# Make a DGElist
rnaseq <- DGEList(xenium_combined)

# Sanity check
identical(colnames(rnaseq), bulk_anno$Slide_Niche_Cell)

# Doing it this way over corrects
design <- model.matrix(~0 + Niche_Cell + Slide, data = bulk_anno)

is.fullrank(design)

# Neaten up design row and colnames
colnames(design) <- gsub("Niche_Cell", "", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

hist(as.matrix(xenium_combined), breaks = 100000, xlim = c(0,200))

keep <- filterByExpr(rnaseq, design = design, min.count = 10)
table(keep)
rownames(rnaseq)[keep == F]
#hist(combined["KRT1",], breaks = 100)
#rnaseq <- rnaseq[keep,, keep.lib.sizes=FALSE]

rnaseq <- calcNormFactors(rnaseq, method = "TMMwsp")

# Save the counts as a reference for single cell
cpm <- cpm(rnaseq, log =T)
qsave(cpm, paste0(pseudobulk_dir, "Pseudobulk_log2_CPMs.qs"))

# Do a glimma MDS of batch removed counts
system(paste0("mkdir -p ", pseudobulk_dir, "/plots/"))
system(paste0("mkdir -p ", pseudobulk_dir,"glimma/mds/")) 

# Save and MDS plot per cell type
for(celltype in unique(bulk_anno$Cell)){
  
  print(celltype)
  
  mds_save <- paste0(paste0(pseudobulk_dir,"glimma/mds/", celltype, "_MDS.html"))
  
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype)
  
  rseq_filt <- cpm[,bulk_filt$Slide_Niche_Cell]
  
  if(length(bulk_filt$Slide_Niche_Cell) <3){
    next
  }
  
  htmlwidgets::saveWidget(glimmaMDS(rseq_filt, groups = bulk_filt,
                                    labels = bulk_filt$Niche_Cell), mds_save)
}

# Flat voom mean-variance
v <- voomWithQualityWeights(rnaseq, design = design, plot = T)

fit <- lmFit(v , design)

qsave(v, paste0(pseudobulk_dir, "voom_object.rds"))
qsave(fit, paste0(pseudobulk_dir, "fit_object.rds"))

# fit <- qread(paste0(pseudobulk_dir, "fit_object.rds"))
# v <-  qread(paste0(pseudobulk_dir, "voom_object.rds"))

# Automate a contrast matrix
# Compare each niche to all other niches
niches <- unique(bulk_anno$Niche)

colnames(design)

contrast_lines <- character()
i2 <- 0
for(i in 1:length(unique(bulk_anno$Cell))){
  
  cell_type <- unique(bulk_anno$Cell)[i]
  
  # Look over all the contrasts assuming the first is the baseline
  for(i3 in 1:length(niches)){
    
    contrast_1 <- niches[i3]
    contrast_2 <- niches[niches != contrast_1]
    contrast_2 <- paste0(contrast_2, "_", cell_type)
    contrast_1 <- paste0(contrast_1, "_", cell_type)
    
    # Make sure the contrast/cell combo is present
    contrast_2 <- contrast_2[contrast_2 %in% colnames(design)]
    
    if(contrast_1 %in% colnames(design) & (length(contrast_2) > 0)){
      
      i2 <- i2+1
      
      clen <- length(contrast_2)
      # Make a combined contrast2 (all conditions/length)
      contrast_2 <- paste0(contrast_2, collapse = "+")
      contrast_2 <- paste0("(",contrast_2, ")/",clen)
      
      # Test condition - baseline
      contrast_line <- paste0(contrast_1, "-", contrast_2)
      
      print(contrast_line)
      
      contrast_lines[i2] <- c(contrast_line)
      
    }
    
  }
  
}

cont.matrix <- eval(as.call(c(as.symbol("makeContrasts"),as.list
                              (contrast_lines),levels=list(design))))

colnames(cont.matrix) <- gsub("-.*", "", colnames(cont.matrix))

cont.matrix2 <- makeContrasts(
  # ==== Epithelial contrasts ====
  Stroma_1_vs_Tumour24_Epi = Stroma_1_Epi - (Tumour_2_Epi + Tumour_4_Epi)/2,
  Tumour_1_vs_Tumour24_Epi = Tumour_1_Epi - (Tumour_2_Epi + Tumour_4_Epi)/2,
  StromaImmune_vs_Tumour24_Epi = ((Stroma_immune_1_Epi + Stroma_immune_2_Epi)/2) - ((Tumour_2_Epi + Tumour_4_Epi)/2),
  FibroImmune_vs_Tumour24_Epi = LA_Epi - ((Tumour_2_Epi + Tumour_4_Epi)/2),
  
  # ==== Macrophage contrasts ====
  Stroma_1_vs_Tumour24_Macro = Stroma_1_Macro - (Tumour_2_Macro + Tumour_4_Macro)/2,
  Tumour_1_vs_Tumour24_Macro = Tumour_1_Macro - (Tumour_2_Macro + Tumour_4_Macro)/2,
  StromaImmune_vs_Tumour24_Macro = ((Stroma_immune_1_Macro + Stroma_immune_2_Macro)/2) - ((Tumour_2_Macro + Tumour_4_Macro)/2),
  FibroImmune_vs_Tumour24_Macro = LA_Macro - ((Tumour_2_Macro + Tumour_4_Macro)/2),
  
  # ==== Fibroblast contrasts ====
  Stroma_1_vs_Tumour24_Fibro = Stroma_1_Fibro - (Tumour_2_Fibro + Tumour_4_Fibro)/2,
  Tumour_1_vs_Tumour24_Fibro = Tumour_1_Fibro - (Tumour_2_Fibro + Tumour_4_Fibro)/2,
  StromaImmune_vs_Tumour24_Fibro = ((Stroma_immune_1_Fibro + Stroma_immune_2_Fibro)/2) - ((Tumour_2_Fibro + Tumour_4_Fibro)/2),
  FibroImmune_vs_Tumour24_Fibro = LA_Fibro - ((Tumour_2_Fibro + Tumour_4_Fibro)/2),
  
  levels = design
)

# Compare tumour to normal epithelial cells 
cont.matrix3 <- makeContrasts(
  

  
  levels = design
)

cont.matrix <- cbind(cont.matrix, cont.matrix2)

hist(colSums(cont.matrix), xlim = c(-1,1))

fit.cont <- contrasts.fit(fit, cont.matrix)
fit.cont <- eBayes(fit.cont)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(pseudobulk_dir, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig")%>%
  filter(`Number of genes` >0)%>%
  group_by(Contrast)%>%
  mutate(Total_genes = sum(`Number of genes`))%>%
  ungroup()%>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1))%>%
  arrange(-Total_genes)%>%
  mutate(Contrast = gsub("_", " ", Contrast))%>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

ggplot(data = plot_summary[1:50,], aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`))+
  geom_bar(stat = "identity")+
  blank_theme

ggsave(filename =  paste0(pseudobulk_dir, "/plots/Niche_DE_genes.pdf"), width = 15, height = 10)

# Make the output directory
system(paste0("mkdir -p ", pseudobulk_dir, "/toptables/"))
#system(paste0("rm ", pseudobulk_dir, "/toptables/*.csv"))

# Make a vector of all contrast types to remove

VOL <- paste0(pseudobulk_dir, "glimma/volcano/")
MA <- paste0(pseudobulk_dir, "glimma/MA/")
system(paste0("mkdir -p ", VOL))
system(paste0("mkdir -p ", MA))

# Get all the toptables
tt_list <- list()
for(i in 1:length(colnames(cont.matrix))){
  
  contrast <- colnames(cont.matrix)[i]
  
  output <- paste0(pseudobulk_dir, "toptables/", contrast, ".csv")
  
  toptable <- topTable(fit.cont,coef=contrast,sort.by="p",number = Inf)%>%
    rownames_to_column("SYMBOL")%>%
    mutate(contrast = contrast)%>%
    write_csv(output)
  
  tt_list[[i]] <- toptable
  
  # Skip glimma if no significant genes
  if(sum(toptable$adj.P.Val < 0.05) == 0){
    
    next()
    
  }
  
  # Get the celltype in
  celltype_plot <- gsub(".*_", "",contrast)
  
  # Get just the cells of the selected celltype
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype_plot)
  
  cpm_filt <- cpm[,bulk_filt$Slide_Niche_Cell]
  
  MA_fac <- factor(bulk_filt$Niche_Cell, levels = unique(bulk_filt$Niche_Cell))
  
  vol_save <- paste0(pseudobulk_dir, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast, main = contrast,
                                        counts = cpm_filt, transform.counts = "none",
                                        groups = MA_fac), vol_save)
  
  MA_save <- paste0(pseudobulk_dir, "glimma/MA/",contrast,"_", "glimma_MA.html")
  htmlwidgets::saveWidget(glimmaMA(x = fit.cont, coef = contrast,main = contrast,
                                   counts = cpm_filt,transform.counts = "none",
                                   groups = MA_fac), MA_save)
  
}

# Drop the glimma files
system(paste0("rm -r ",pseudobulk_dir, "/glimma/*/*_files"))

# Compile toptables and save the significant results
toptables_signif <- bind_rows(tt_list)%>%
  filter(!grepl("_vs_", contrast))%>%
  filter(adj.P.Val < 0.05)%>%
  mutate(Cell_type = gsub(".*_", "", contrast))%>%
  mutate(Niche = gsub("_[^_]*$", "", contrast))%>%
  group_by(SYMBOL, Niche)%>%
  mutate(Niche_DE = n())%>%
  ungroup()%>%
  group_by(SYMBOL)%>%
  mutate(Total_DE = n())%>%
  ungroup()%>%
  arrange(adj.P.Val)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

toptables_signif <- read_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

toptables_signif <- toptables_signif%>%
  filter(!grepl("_vs_", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

toptables_signif_ruobing <- toptables_signif%>%
  filter(grepl("_vs_", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes_ruobing.csv"))

# Remove the slide level batch effect from the niches
design2 <- model.matrix(~0 + Niche_Cell , data = bulk_anno)

cpm_donor_batch_removed <- removeBatchEffect(cpm, design = design2, batch = bulk_anno$Slide)

plot_celltype_expression (cpm_donor_batch_removed, "TGFBI", bulk_anno, 
                          paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "GNA11", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "IGFBP7", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Mono")

plot_celltype_expression (cpm_donor_batch_removed, "IL1B", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Mono")

plot_celltype_expression (cpm_donor_batch_removed, "IL1B", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Granulo")


plot_celltype_expression (cpm_donor_batch_removed, "CXCL12", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Fibro")

plot_celltype_expression (cpm_donor_batch_removed, "CXCL12", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Macro")

plot_celltype_expression (2^cpm_donor_batch_removed, "KRT23", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Epi")

plot_celltype_expression (2^cpm_donor_batch_removed, "CCR7", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "B")

plot_celltype_expression (2^cpm_donor_batch_removed, "CCL19", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = T,
                          celltype = "Fibro")

plot_celltype_expression (cpm_donor_batch_removed, "REG3A", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "REG1A", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "CA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "IL7R", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "TCD4")

plot_celltype_expression (cpm_donor_batch_removed, "SELL", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "TCD4")

plot_celltype_expression (cpm_donor_batch_removed, "CA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Epi")

plot_celltype_expression (cpm_donor_batch_removed, "TGFBI", bulk_anno, paste0(pseudobulk_dir,"plots/"), 
                          axes = F,
                          celltype = "Peri")

plot_gene_celltype (cpm, "CCR7", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)

plot_gene_celltype (cpm, "TGFBI", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "REG3A", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CD3E", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "ASCL2", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "KRT23", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "GPX2", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "REG3A", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLCA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "THBS4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "DES", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "SPIB", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLCA1", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "REG4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLU", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "PIGR", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "IL1RN", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "BMP4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)


# Generate the specific plots for LA and Granulocyte_rich

# List of samples to loop through (preserving your order)
s_names <- c("P1", "P2", "P5")

# --- Row 1: LA Niche ---
plots_r1 <- lapply(s_names, function(snm) {
  plot_named_niche_highlight(
    spe_object = spe[, spe$sample_id == snm], 
    target_niche_name = "LA", 
    mapping_df = real_names_df, 
    palette = pal_niches 
  )
})

# --- Row 2: T & B Cells ---
lymphocytes <- c("B", "Plasma", "TCD4", "TCD8", "Tgd", "TZBTB16", "NK") 
plots_r2 <- lapply(s_names, function(snm) {
  plot_celltype_subset_highlight(spe[, spe$sample_id == snm], lymphocytes, palette = cell_type_colors)
})

# --- Row 3: CD4 Density ---
plots_r3 <- lapply(s_names, function(snm) {
  plot_celltype_density(spe[, spe$sample_id == snm], "TCD4", viridis_option = "magma")
})

# --- Row 4: SELL ---
plots_r4 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "SELL")
})

# --- Row 5: CCR7 ---
plots_r5 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "CCR7")
})

# --- Row 6: CCL19 ---
plots_r6 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "CCL19")
})

# Niche Legend
leg_pal_1 <- c(pal_niches["LA"], "Other" = "grey90")
legend_r1 <- get_tiny_legend("discrete", palette = leg_pal_1, names = names(leg_pal_1), legend_title = "Niche")

# Cell Type Legend
leg_pal_2 <- c(cell_type_colors[lymphocytes], "Other" = "grey90")
legend_r2 <- get_tiny_legend("discrete", palette = leg_pal_2, names = names(leg_pal_2), legend_title = "Cell Type")

# Density Legend
legend_r3 <- get_tiny_legend("density", legend_title = "CD4 Density")

# Gene Expression Legend (Updated Title)
legend_r45 <- get_tiny_legend("continuous", legend_title = "Normalised\nexpression")

# --- 3. Build Blocks (Assuming plot lists plots_r1 to plots_r5 exist) ---
block1 <- assemble_row_final(plots_r1, legend_r1, "LA Niche")
block2 <- assemble_row_final(plots_r2, legend_r2, "T & B Cells")
block3 <- assemble_row_final(plots_r3, legend_r3, "CD4 Density")
block4 <- assemble_row_final(plots_r4, NULL, "SELL", is_gene = TRUE)
block5 <- assemble_row_final(plots_r5, NULL, "CCR7", is_gene = TRUE)
block6 <- assemble_row_final(plots_r6, legend_r45, "CCL19", is_gene = TRUE)

# Save a figure describing the niche
niche_figure <- plot_grid(
  block1, block2,
  ncol = 1,
  rel_heights = c(1, 1, 1, 1, 1)
)

ggsave(paste0(outdir, "plots/LA_niches.pdf"), 
       niche_figure, width = 180, height = 140, units = "mm", useDingbats = FALSE)

# LA niche gene expression figure
LA_expression <- plot_grid(
  block1, block4, block5,block6,
  ncol = 1,
  rel_heights = c(1, 1, 1, 1, 1)
)

ggsave(paste0(outdir, "plots/LA_genes.pdf"), 
       LA_expression, width = 180, height = 240, units = "mm", useDingbats = FALSE)

# Make some similar plots for the granulo rich niche
plots_r1 <- lapply(s_names, function(snm) {
  plot_named_niche_highlight(
    spe_object = spe[, spe$sample_id == snm], 
    target_niche_name = "Granulocyte_rich", 
    mapping_df = real_names_df, 
    palette = pal_niches 
  )
})

# --- Row 2: T & B Cells ---
granulo_associated <- c("Granulo","Mono", "Macro") 
plots_r2 <- lapply(s_names, function(snm) {
  plot_celltype_subset_highlight(spe[, spe$sample_id == snm], granulo_associated, 
                                 palette = cell_type_colors)
})

# --- Row 3: CD4 Density ---
plots_r3 <- lapply(s_names, function(snm) {
  plot_celltype_density(spe[, spe$sample_id == snm], "Granulo", viridis_option = "magma")
})

# Niche Legend
leg_pal_1 <- c(pal_niches["Granulo"], "Other" = "grey90")
legend_r1 <- get_tiny_legend("discrete", palette = leg_pal_1, names = names(leg_pal_1), legend_title = "Niche")

# Cell Type Legend
leg_pal_2 <- c(cell_type_colors[granulo_associated], "Other" = "grey90")
legend_r2 <- get_tiny_legend("discrete", palette = leg_pal_2, names = names(leg_pal_2), legend_title = "Cell Type")

# Density Legend
legend_r3 <- get_tiny_legend("density", legend_title = "Granulocyte density")

# --- 3. Build Blocks (Assuming plot lists plots_r1 to plots_r5 exist) ---
block1 <- assemble_row_final(plots_r1, legend_r1, "Granulocyte niche")
block2 <- assemble_row_final(plots_r2, legend_r2, "Phagocytes")
block3 <- assemble_row_final(plots_r3, legend_r3, "Granulocyte density")

# Save a figure describing the niche
granulo_figure <- plot_grid(
  block1, block2,block3,
  ncol = 1,
  rel_heights = c(1, 1, 1)
)

ggsave(paste0(outdir, "plots/Granulo_niches.pdf"), 
       granulo_figure, width = 180, height = 180, units = "mm", useDingbats = FALSE)

plots_r4 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "IL1B")
})

plots_r5 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "REG3A")
})

plots_r6 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "SOD3")
})

plots_r7 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "REG1A")
})

block4 <- assemble_row_final(plots_r4, NULL, "IL1B", is_gene = TRUE)
block5 <- assemble_row_final(plots_r5, NULL, "REG3A", is_gene = TRUE)
block6 <- assemble_row_final(plots_r6, NULL, "SOD3", is_gene = TRUE)
block7 <- assemble_row_final(plots_r7, legend_r45, "REG1A", is_gene = TRUE)

# LA niche gene expression figure
granulo_expression <- plot_grid(
  block1,block4, block5, block6,block7,
  ncol = 1
)

ggsave(paste0(outdir, "plots/Granulo_genes.pdf"), 
       granulo_expression, width = 180, height = 240, units = "mm", useDingbats = FALSE)

# Make a plot of normal-associated genes
plots_r1 <- lapply(s_names, function(snm) {
  plot_named_niche_highlight(
    spe_object = spe[, spe$sample_id == snm], 
    target_niche_name = c("Normal_crypts", "Crypt_top", "Normal_adjacent"), 
    mapping_df = real_names_df, 
    palette = pal_niches 
  )
})

leg_pal_1 <- c(pal_niches[c("Normal_crypts", "Crypt_top", "Normal_adjacent")], "Other" = "grey90")
legend_r1 <- get_tiny_legend("discrete", palette = leg_pal_1, names = names(leg_pal_1), legend_title = "Niche")


plots_r4 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "PIGR")
})

plots_r5 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "CA4")
})

plots_r6 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "ITLN1")
})

plots_r7 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "REG4")
})

block1 <- assemble_row_final(plots_r1, legend_r1, "Normal-like")
block4 <- assemble_row_final(plots_r4, NULL, "PIGR", is_gene = TRUE)
block5 <- assemble_row_final(plots_r5, NULL, "CA4", is_gene = TRUE)
block6 <- assemble_row_final(plots_r6, NULL, "ITLN1", is_gene = TRUE)
block7 <- assemble_row_final(plots_r7, legend_r45, "REG4", is_gene = TRUE)

# LA niche gene expression figure
normal_expression <- plot_grid(
  block1,block4, block5, block6,block7,
  ncol = 1
)

ggsave(paste0(outdir, "plots/Normal_genes.pdf"), 
       normal_expression, width = 180, height = 240, units = "mm", useDingbats = FALSE)

# Make a plot of tumour-associated genes
plots_r1 <- lapply(s_names, function(snm) {
  plot_named_niche_highlight(
    spe_object = spe[, spe$sample_id == snm], 
    target_niche_name = c("Tumour_1", "Tumour_2", "Tumour_3", "Tumour_4","Tumour_edge", "Stroma_1", "Pericyte_rich"), 
    mapping_df = real_names_df, 
    palette = pal_niches 
  )
})

leg_pal_1 <- c(pal_niches[c("Tumour_1", "Tumour_2", "Tumour_3", "Tumour_4","Tumour_edge", "Stroma_1", "Pericyte_rich")], "Other" = "grey90")
legend_r1 <- get_tiny_legend("discrete", palette = leg_pal_1, names = names(leg_pal_1), legend_title = "Niche")

plots_r4 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "KRT23")
})

plots_r5 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "MYC")
})

plots_r6 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "MKI67")
})

plots_r7 <- lapply(s_names, function(snm) {
  plot_gene_sample_local(spe[, spe$sample_id == snm], "TGFBI")
})

block1 <- assemble_row_final(plots_r1, legend_r1, "Tumour")
block4 <- assemble_row_final(plots_r4, NULL, "KRT23", is_gene = TRUE)
block5 <- assemble_row_final(plots_r5, NULL, "MYC", is_gene = TRUE)
block6 <- assemble_row_final(plots_r6, NULL, "MKI67", is_gene = TRUE)
block7 <- assemble_row_final(plots_r7, legend_r45, "TGFBI", is_gene = TRUE)

# Tumour gene expression figure
tumour_expression <- plot_grid(
  block1,block4, block5, block6,block7,
  ncol = 1, align = "hv"
)

ggsave(paste0(outdir, "plots/Tumour_genes.pdf"), 
       tumour_expression, width = 180, height = 240, units = "mm", useDingbats = FALSE)

# Looks like about 2 is the cutoff for not expressed
# toptables_signif_with_ref <- bind_rows(tt_list)%>%
#   arrange(adj.P.Val)%>%
#   mutate(Cell_type = gsub(".*_", "", contrast))%>%
#   left_join(mmr_atlas_ref_CPMs)%>%
#   #filter(Tum > 2)%>%
#   group_by(SYMBOL)%>%
#   mutate(Gene_DE_N_times = n())%>%
#   ungroup()

# Gene set collections
gsea_gmt_dir <- MSIGDB_DIR
collections <- list.files(gsea_gmt_dir, full.names = T,pattern = "*.symbols.gmt")
# Keep only some collections
keep <- c(31, 20, 27, 14)
#keep <- c(31)
collections <- collections[keep]
# Add on my fetal signature and Horace's collections
collections <- c(collections,file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt"),
                 paste0(CUSTOM_GMT_DIR, "HC_Select Hs.Signalling_Geneset_combined_2024.Hs.gmt"),
                 paste0(CUSTOM_GMT_DIR, "HC_Select_Hs.CellType_Geneset_combined_2024.Hs.gmt"),
                 paste0(CUSTOM_GMT_DIR, "HC_Select_Hs.Oncogenic_Geneset_combined_2024.Hs.gmt"))

# Make a directory
system(paste0("mkdir -p ", pseudobulk_dir,"gsea/camera/"))
system(paste0("mkdir -p ", pseudobulk_dir,"gsea/fry/"))

gs_all <- list()
# Make a single gene set from all collections
for(collection in collections){
  
  gene_set <- quiet(GSA.read.gmt(collection))
  gene_set_formatted <- gene_set$genesets
  gene_set_formatted <- lapply(gene_set_formatted, function(x) x[nzchar(x)])
  names(gene_set_formatted) <- gene_set$geneset.names
  names(gene_set_formatted) <- iconv(names(gene_set_formatted), to = "UTF-8", sub = "")
  gs_all <- c(gs_all,gene_set_formatted)
}

# Dop thoise the horace took from the msigdb
gs_all <- gs_all[!duplicated(names(gs_all))]

length(gs_all)

# Do GSEA for each contrast for gene sets of interest
mclapply(X = colnames(cont.matrix),run_GSEA, gs_all, rnaseq, v, design, 
         cont.matrix, pseudobulk_dir = pseudobulk_dir, mc.cores = 15)

# Compile the camera results
all_camera <- list.files(paste0(pseudobulk_dir,"gsea/camera/"), full.names = T)

clist <- list()
for(i in 1:length(all_camera)){
  
  contrast <- gsub("\\.csv", "", basename(all_camera[i]))
  
  tt <- read_csv(all_camera[i], col_types = cols(.default = "c"))%>%
    mutate(contrast = contrast)%>%
    select(-Contrast)
  
  clist[[i]] <- tt
  
}

# Compile genesets and save the significant results
camera_compiled <- bind_rows(clist)%>%
  mutate(FDR = as.numeric(FDR))%>%
  arrange(FDR)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))

# Save some gene sets to to plot/to use as DE in other datasets
# Compile the camera results
all_fry <- list.files(paste0(pseudobulk_dir,"gsea/fry/"), full.names = T)

clist <- list()
for(i in 1:length(all_fry)){
  
  contrast <- gsub("\\.csv", "", basename(all_fry[i]))
  
  tt <- read_csv(all_fry[i], col_types = cols(.default = "c"))%>%
    mutate(contrast = contrast)%>%
    select(-Contrast)
  
  clist[[i]] <- tt
  
}

# Compile toptables and save the significant results
fry_compiled <- bind_rows(clist)%>%
  mutate(FDR = as.numeric(FDR))%>%
  arrange(FDR)%>%
  filter(NGenes >1)%>%
  mutate(celltype = gsub(".*_", "", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_fry.csv"))

indexed <- ids2indices(gene.sets = gs_all, identifiers = rownames(rnaseq$counts), remove.empty=TRUE)

# GSVA scores for the geneset
barcodeplot(fit.cont$t[,"Crypt_top_Epi"],
            index=indexed$Stem_down,
            labels = c("Down","Up"),
            main="Stem vs enterocyte down", 
            xlab = "Limma t statistic (crypt top epithelial cells)")

# GSVA scores for the geneset
barcodeplot(fit.cont$t[,"Granulocyte_rich_Epi"],
            index=indexed$Stem_down,
            labels = c("Down","Up"),
            main="Stem vs enterocyte down", 
            xlab = "Limma t statistic (granulocyte-rich epithelial cells)")

t_df <- fit.cont$t[,"Granulocyte_rich_Epi"]%>%
  data.frame()

# Read the MMR atlas and work out if these genes are actually expressed in these cells in scRNA-Seq---

# Push the MMR annotated cells to another dir
pseudobulk_dir_MMR <- paste0(XENIUM_COMBINED_DIR, "MMR_pseudobulk/")

system(paste0("mkdir -p ", pseudobulk_dir_MMR))

mmr_atlas$Sample_type <- gsub(".*_", "", mmr_atlas$Sample_name)
mmr_atlas$Sample_type <- gsub("TA|TB", "T", mmr_atlas$Sample_type)

# The raw Xenium data to label niches
xenium_combined <- qread(paste0(XENIUM_COMBINED_DIR, "pseudobulk/output/Raw_psedubulk_Xenium.qs"))

xenium_combined[1:5,1:5]

p1 <- xenium_combined[,grepl("_P1$", colnames(xenium_combined))]
p2 <- xenium_combined[,grepl("_P2$", colnames(xenium_combined))]
p5 <- xenium_combined[,grepl("_P5$", colnames(xenium_combined))]

xenium_list <- list(p1, p2, p5)

# Get niche and celltype labels from the xenium
labels_p1 <- gsub("_P.$", "", colnames(p1))
labels_p2 <- gsub("_P.$", "", colnames(p2))
labels_p5 <- gsub("_P.$", "", colnames(p5))

label_list <- list(labels_p1, labels_p2, labels_p5)

# Run singleR
predictions_mmr <- SingleR(test=mmr_atlas@assays$RNA$counts, 
                           ref=xenium_list, labels=label_list,
                           aggr.ref = T, num.threads = 10)

table(predictions_mmr$labels) 

# Check the 'winning' reference for each cell.
table(predictions_mmr$reference) 

# Filter down to cell types present at a decent rate in a niche
niche_cell_table_MMR <- table(predictions_mmr$labels)%>%
  data.frame()

# Add them to the MMR atlas
mmr_atlas$Niche_celltype_pred <- predictions_mmr$labels 

mmr_atlas$Niche_celltype_pred_ct <- gsub(".*_", "", mmr_atlas$Niche_celltype_pred)

mmr_atlas$Niche <- gsub("_.*", "", mmr_atlas$Niche_celltype_pred)

total_correct_CT <- sum(mmr_atlas$Niche_celltype_pred_ct  == mmr_atlas$clMidwayPr)
total <- dim(mmr_atlas)[2]

# 84% correct celltype annotation. Use study celltype though
total_correct_CT/total

combined_niches_mmr <- mmr_atlas@meta.data%>%
  group_by(Sample_name, Niche) %>%
  mutate(Total = n()) %>%
  group_by(Sample_name, clMidwayPr, Niche, Total) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Niche_pct = Count / Total * 100) %>%
  arrange(Niche)%>%
  mutate(Sample_niche = paste0(Sample_name, Niche))%>%
  mutate(Sample_niche = factor(Sample_niche, levels = unique(Sample_niche)))%>%
  write_csv(paste0(pseudobulk_dir_MMR,"combined_niches_MMR.csv"))

ggplot(data = combined_niches_mmr, aes(x = Sample_niche, y = Niche_pct, fill = clMidwayPr))+
  facet_wrap(~Niche, scales = "free")+
  geom_bar(stat = "identity")+
  labs(x = "Niche", y = "Sample % of niche", fill = "Cell type")+
  blank_theme+
  scale_fill_manual(values = cell_type_colors)+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

# Get the sample proportions
combined_niches_mmr_sc <- mmr_atlas@meta.data%>%
  group_by(Sample_name) %>%
  mutate(Total = n()) %>%
  group_by(Sample_name, Niche, Total, Sample_type) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Niche_pct = Count / Total * 100) %>%
  arrange(Niche)%>%
  mutate(Sample_niche = paste0(Sample_name, Niche))%>%
  mutate(Sample_niche = factor(Sample_niche, levels = unique(Sample_niche)))%>%
  write_csv(paste0(pseudobulk_dir_MMR, "combined_niches_MMR_sample_comp.csv"))

ggplot(data = combined_niches_mmr_sc, aes(x = Sample_name, y = Niche_pct, fill = Niche))+
  facet_wrap(~Sample_type, scales = "free")+
  geom_bar(stat = "identity")+
  labs(x = "Niche", y = "Sample % of niche", fill = "Cell type")+
  blank_theme+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

t_vs_n_mmr <- ggplot(data = combined_niches_mmr_sc, aes(x = Niche, y = Niche_pct, fill = Sample_type))+
  geom_boxplot(outliers =F, alpha = 0.5)+
  geom_jitter(size = 0.1, aes(colour = Sample_type), 
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75))+
  labs(x = "Niche", y = "Sample % of niche", fill = "Sample type")+
  blank_theme+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  scale_fill_manual(values = c("N" = "blue", "T" = "orange"))+
  scale_colour_manual(values = c("N" = "blue", "T" = "orange"))

t_vs_n_mmr

ggsave(plot = t_vs_n_mmr, paste0(pseudobulk_dir_MMR, "T vs N niche proportions.pdf"), width = 100, 
       height = 70, units = "mm")

# Already filtered
VlnPlot(mmr_atlas, features = c("robzscore_nCount_RNA", "robzscore_nFeature_RNA"), pt.size = -1)

mmr_atlas_pseudobulk <- AggregateExpression (mmr_atlas, group.by = c("Sample_name", "clMidwayPr", "Niche", "Sample_type"), return.seurat=TRUE)
niche_counts_mmr <- mmr_atlas_pseudobulk@assays$RNA$counts

keep <- mmr_atlas@meta.data%>%
  mutate(Sample_name = gsub("_", "-", Sample_name))%>%
  mutate(col = paste0(Sample_name, "_",clMidwayPr, "_",Niche, "_",Sample_type))%>%
  group_by(col)%>%
  summarise(Count = n())%>%
  ungroup()%>%
  filter(Count > 20)

# Make sure it all lines up
sum(keep$col%in% colnames(niche_counts_mmr)) == nrow(keep)

# Drop low cell count groups
niche_counts_mmr <- niche_counts_mmr[,colnames(niche_counts_mmr) %in%keep$col]
niche_counts_mmr[1:20,1:20]

# Set up the annotation and keep tumour only
bulk_anno <- data.frame(Sample_Niche_Cell = colnames(niche_counts_mmr))%>%
  separate(Sample_Niche_Cell, into = c("Sample", "Cell", "Niche", "Sample_type"),sep = "_",remove = F)%>%
  mutate(Niche = gsub("-", "_",Niche ))%>%
  mutate(Cell = gsub("-", "_",Cell ))%>%
  mutate(pb_sample_comp =  paste0(Sample,"_", Niche))%>%
  mutate(Niche_Cell = paste0(Niche, "_", Cell))%>%
  mutate(Niche_Sampletype = paste0(Niche, "_", Sample_type))%>%
  mutate(Niche_Cell_Type = paste0(Niche, "_", Cell, "_", Sample_type))%>%
  mutate(Niche = factor(Niche, levels = unique(Niche)))%>%
  mutate(Donor = gsub("-.*", "", Sample))

# Check alignment before starting
identical(colnames(niche_counts_mmr), bulk_anno$Sample_Niche_Cell)

# Make a DGElist
rnaseq <- DGEList(niche_counts_mmr)

design <- model.matrix(~0 + Niche_Cell_Type + Donor, data = bulk_anno)

# Neaten up design row and colnames
colnames(design) <- gsub("Niche_Cell_Type", "", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

sums <- rowSums(niche_counts_mmr >10)

hist(sums, xlim = c(0,100), breaks = 1000)

keep <- sums >5

#keep <- filterByExpr(rnaseq, design = design, min.count = 10)
table(keep)
#hist(combined["KRT1",], breaks = 100)
rnaseq <- rnaseq[keep,, keep.lib.sizes=FALSE]

dim(rnaseq)

rnaseq <- calcNormFactors(rnaseq, method = "TMMwsp")

# Save the counts as a reference for single cell
cpm <- cpm(rnaseq, log =T)
qsave(cpm, paste0(pseudobulk_dir_MMR, "Pseudobulk_log2_CPMs.qs"))

# Do a glimma MDS of batch removed counts
system(paste0("mkdir -p ", pseudobulk_dir_MMR,"glimma/mds/")) 

# Save and MDS plot per cell type
for(celltype in unique(bulk_anno$Cell)){
  
  print(celltype)
  
  mds_save <- paste0(paste0(pseudobulk_dir_MMR,"glimma/mds/", celltype, "_MDS.html"))
  
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype)
  
  rseq_filt <- cpm[,bulk_filt$Sample_Niche_Cell]
  
  if(length(bulk_filt$Sample_Niche_Cell) <3){
    next
  }
  
  htmlwidgets::saveWidget(glimmaMDS(rseq_filt, groups = bulk_filt,
                                    labels = bulk_filt$Niche_Cell), mds_save)
}

# Flat voom mean-variance
v <- voom(rnaseq, design = design, plot = T)
fit <- lmFit(v , design)

qsave(v, paste0(pseudobulk_dir_MMR, "voom_object.rds"))
qsave(fit, paste0(pseudobulk_dir_MMR, "fit_object.rds"))

#fit <- readRDS(paste0(pseudobulk_dir_MMR, "fit_object.rds"))

# Automate a contrast matrix
# Compare each niche to all other niches
niches <- unique(bulk_anno$Niche)

colnames(design)

contrast_lines <- character()
i2 <- 0
for(i in 1:length(unique(bulk_anno$Cell))){
  
  cell_type <- unique(bulk_anno$Cell)[i]
  
  # Look over all the contrasts assuming the first is the baseline
  for(i3 in 1:length(niches)){
    
    contrast_1 <- niches[i3]
    contrast_2 <- niches[niches != contrast_1]
    contrast_2 <- paste0(contrast_2, "_", cell_type, "_T")
    contrast_1 <- paste0(contrast_1, "_", cell_type, "_T")
    
    
    # Make sure the contrast/cell combo is present
    contrast_2 <- contrast_2[contrast_2 %in% colnames(design)]
    
    if(contrast_1 %in% colnames(design) & (length(contrast_2) > 0)){
      
      i2 <- i2+1
      
      clen <- length(contrast_2)
      # Make a combined contrast2 (all conditions/length)
      contrast_2 <- paste0(contrast_2, collapse = "+")
      contrast_2 <- paste0("(",contrast_2, ")/",clen)
      
      # Test condition - baseline
      contrast_line <- paste0(contrast_1, "-", contrast_2)
      
      print(contrast_line)
      
      contrast_lines[i2] <- c(contrast_line)
      
    }
    
  }
  
}

cont.matrix <- eval(as.call(c(as.symbol("makeContrasts"),as.list
                              (contrast_lines),levels=list(design))))

colnames(cont.matrix) <- gsub("-.*", "", colnames(cont.matrix))

hist(colSums(cont.matrix), xlim = c(-1,1))

fit.cont <- contrasts.fit(fit, cont.matrix)
fit.cont <- eBayes(fit.cont)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(pseudobulk_dir_MMR, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig")%>%
  filter(`Number of genes` >0)%>%
  group_by(Contrast)%>%
  mutate(Total_genes = sum(`Number of genes`))%>%
  ungroup()%>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1))%>%
  arrange(-Total_genes)%>%
  mutate(Contrast = gsub("_", " ", Contrast))%>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

ggplot(data = plot_summary[1:50,], aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`))+
  geom_bar(stat = "identity")+
  blank_theme

ggsave(filename =  paste0(pseudobulk_dir_MMR, "/plots/Niche_DE_genes.pdf"), width = 15, height = 10)

# Make the output directory
system(paste0("mkdir -p ", pseudobulk_dir_MMR, "/toptables/"))
#system(paste0("rm ", pseudobulk_dir_MMR, "/toptables/*.csv"))

# Make a vector of all contrast types to remove

VOL <- paste0(pseudobulk_dir_MMR, "glimma/volcano/")
MA <- paste0(pseudobulk_dir_MMR, "glimma/MA/")
system(paste0("mkdir -p ", VOL))
system(paste0("mkdir -p ", MA))

length(colnames(cont.matrix))

# Get all the toptables
tt_list <- list()
for(i in 1:length(colnames(cont.matrix))){
  
  contrast <- colnames(cont.matrix)[i]
  
  output <- paste0(pseudobulk_dir_MMR, "toptables/", contrast, ".csv")
  
  toptable <- topTable(fit.cont,coef=contrast,sort.by="p",number = Inf)%>%
    rownames_to_column("SYMBOL")%>%
    mutate(contrast = contrast)%>%
    write_csv(output)
  
  tt_list[[i]] <- toptable
  
  next()
  
  # Skip glimma if no significant genes
  if(sum(toptable$adj.P.Val < 0.05) == 0){
    
    next()
    
  }
  
  # Get the celltype in
  celltype_plot <- gsub("_T$", "",contrast)
  celltype_plot <- gsub(".*_", "",celltype_plot)
  
  # Get just the cells of the selected celltype
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype_plot)
  
  cpm_filt <- cpm[,bulk_filt$Sample_Niche_Cell]
  
  MA_fac <- factor(bulk_filt$Niche_Cell, levels = unique(bulk_filt$Niche_Cell))
  
  vol_save <- paste0(pseudobulk_dir_MMR, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast, main = contrast,
                                        counts = cpm_filt, transform.counts = "none",
                                        groups = MA_fac), vol_save)
  
  MA_save <- paste0(pseudobulk_dir_MMR, "glimma/MA/",contrast,"_", "glimma_MA.html")
  htmlwidgets::saveWidget(glimmaMA(x = fit.cont, coef = contrast,main = contrast,
                                   counts = cpm_filt,transform.counts = "none",
                                   groups = MA_fac), MA_save)
  
}

# Drop the glimma files
system(paste0("rm -r ",pseudobulk_dir_MMR, "/glimma/*/*_files"))

# Compare niche DE from Xenium
xen_de <- read_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))%>%
  dplyr::select(SYMBOL, logFC_Xen = logFC, adj.P.Val_Xen = adj.P.Val, Cell_type,Niche)

# Compile toptables and save the significant results
toptables_signif <- bind_rows(tt_list)%>%
  filter(adj.P.Val < 0.05)%>%
  mutate(Cell_type = gsub("_T$", "", contrast))%>%
  mutate(Niche = gsub("_[^_]*$", "", Cell_type))%>%
  mutate(Cell_type = gsub(".*_", "", Cell_type))%>%
  group_by(SYMBOL, Niche)%>%
  mutate(Niche_DE = n())%>%
  ungroup()%>%
  group_by(SYMBOL)%>%
  mutate(Total_DE = n())%>%
  ungroup()%>%
  arrange(adj.P.Val)%>%
  left_join(xen_de)%>%
  write_csv(paste0(pseudobulk_dir_MMR, "Compiled_toptables_significant_genes.csv"))


# Run GSEA on the data
# Make a directory
system(paste0("mkdir -p ", pseudobulk_dir_MMR,"gsea/camera/"))

# Loop over gene sets and run GSEA for each contrast
for(collection in collections){
  print(collection)
  
  mclapply(X = colnames(cont.matrix),run_GSEA, collection, rnaseq, v, design, 
           cont.matrix, pseudobulk_dir = pseudobulk_dir_MMR, mc.cores = 10)
  
}

# Save some gene sets to to plot/to use as DE in other datasets
# Compile the camera results
all_camera <- list.files(paste0(pseudobulk_dir,"gsea/camera/"), full.names = T)

clist <- list()
for(i in 1:length(all_camera)){
  
  contrast <- gsub("\\.csv", "", basename(all_camera[i]))
  
  tt <- read_csv(all_camera[i], col_types = cols(.default = "c"))%>%
    mutate(contrast = contrast)%>%
    select(-Contrast)
  
  clist[[i]] <- tt
  
}

# Compile toptables and save the significant results
camera_compiled <- bind_rows(clist)%>%
  mutate(FDR = as.numeric(FDR))%>%
  arrange(FDR)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))

# Try tumour vs normal niches
# get all column names
cn <- colnames(design)

# find all the "_T" columns that also have a "_N" partner
t_cols <- cn[grepl("_T$", cn)]
n_cols <- sub("_T$", "_N", t_cols)   # partner names

# only keep those where the _N column actually exists
idx <- n_cols %in% cn
t_cols <- t_cols[idx]
n_cols <- n_cols[idx]

# build contrast expressions like "X_T - X_N"
contrasts <- paste(t_cols, "-", n_cols)

# make the contrast matrix
contrast.matrix <- makeContrasts(contrasts = contrasts, levels = design)

colnames(contrast.matrix) <- sub("_T$", "", t_cols)  # nicer column names

#contrast.matrix <- contrast.matrix[,colSums(contrast.matrix) == 0]

sum(colSums(contrast.matrix) == 0) == ncol(contrast.matrix)

fit.cont <- contrasts.fit(fit, contrast.matrix)
fit.cont <- eBayes(fit.cont)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(pseudobulk_dir_MMR, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig")%>%
  filter(`Number of genes` >0)%>%
  group_by(Contrast)%>%
  mutate(Total_genes = sum(`Number of genes`))%>%
  ungroup()%>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1))%>%
  arrange(-Total_genes)%>%
  mutate(Contrast = gsub("_", " ", Contrast))%>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

ggplot(data = plot_summary, aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`))+
  geom_bar(stat = "identity")+
  blank_theme

ggsave(filename =  paste0(pseudobulk_dir_MMR, "/plots/Niche_T_vs_N_DE_genes.pdf"), width = 15, height = 10)

length(colnames(cont.matrix))

# Get all the toptables
tt_list <- list()
for(i in 1:length(colnames(contrast.matrix))){
  
  contrast <- colnames(contrast.matrix)[i]
  
  output <- paste0(pseudobulk_dir_MMR, "toptables/", contrast, ".csv")
  
  toptable <- topTable(fit.cont,coef=contrast,sort.by="p",number = Inf)%>%
    rownames_to_column("SYMBOL")%>%
    mutate(contrast = contrast)%>%
    write_csv(output)
  
  tt_list[[i]] <- toptable
  
  next()
  
  # Skip glimma if no significant genes
  if(sum(toptable$adj.P.Val < 0.05) == 0){
    
    next()
    
  }
  
  # Get the celltype in
  celltype_plot <- gsub("_T$", "",contrast)
  celltype_plot <- gsub(".*_", "",celltype_plot)
  
  # Get just the cells of the selected celltype
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype_plot)
  
  cpm_filt <- cpm[,bulk_filt$Sample_Niche_Cell]
  
  MA_fac <- factor(bulk_filt$Niche_Cell, levels = unique(bulk_filt$Niche_Cell))
  
  vol_save <- paste0(pseudobulk_dir_MMR, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast, main = contrast,
                                        counts = cpm_filt, transform.counts = "none",
                                        groups = MA_fac), vol_save)
  
  MA_save <- paste0(pseudobulk_dir_MMR, "glimma/MA/",contrast,"_", "glimma_MA.html")
  htmlwidgets::saveWidget(glimmaMA(x = fit.cont, coef = contrast,main = contrast,
                                   counts = cpm_filt,transform.counts = "none",
                                   groups = MA_fac), MA_save)
  
}

# Drop the glimma files
system(paste0("rm -r ",pseudobulk_dir_MMR, "/glimma/*/*_files"))

# Compile toptables and save the significant results
toptables_signif_T_vs_N <- bind_rows(tt_list)%>%
  filter(adj.P.Val < 0.05)%>%
  mutate(Cell_type = gsub("_T$", "", contrast))%>%
  mutate(Cell_type = gsub(".*_", "", Cell_type))%>%
  mutate(Niche = gsub("_.*", "", contrast))%>%
  group_by(SYMBOL, Niche)%>%
  mutate(Niche_DE = n())%>%
  ungroup()%>%
  group_by(SYMBOL)%>%
  mutate(Total_DE = n())%>%
  ungroup()%>%
  arrange(adj.P.Val)%>%
  write_csv(paste0(pseudobulk_dir_MMR, "Compiled_toptables_significant_genes_T_vs_N.csv"))


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()
