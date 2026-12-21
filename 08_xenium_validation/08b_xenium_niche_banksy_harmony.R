# =============================================================================
# 08_xenium_validation/08b_xenium_niche_banksy_harmony.R
# Stage: 08 Xenium validation -- Banksy/Harmony niches
# -----------------------------------------------------------------------------
# PURPOSE : Combine annotated Xenium slides; Banksy (lambda=0.8, k=18) niche-mode matrix; PCA + Harmony (P1/P2/P5) + graph clustering (res 0.55) -> 19 niches; annotate by composition/location.
# INPUTS  : Filtered_annotated_seurat_object_MMR.qs (P1/P2/P5)
# OUTPUTS : combined niche annotations (combined_niches.csv); niche UMAP/slide plots
# FIGURES : Fig 3E (plots/niche_makeup_named.pdf), Fig 3F (plots/Niches_plotted.pdf);
#           Supp Fig S4B (plots/harmony_umap_niches.pdf), S4C (Niches_plotted). S4A is a
#           workflow diagram (not code).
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


# Function to run GSEA for a contrast
run_GSEA <- function(contrast , collection, rnaseq, v, design, cont.matrix, pseudobulk_dir){
  
  collection_name <- gsub(".Hs.symbols.gmt|.gmt","", basename(collection))
  
  gene_set <- quiet(GSA.read.gmt(collection))
  gene_set_formatted <- gene_set$genesets
  names(gene_set_formatted) <- gene_set$geneset.names
  indexed <- ids2indices(gene.sets = gene_set_formatted, identifiers = rownames(rnaseq$counts), remove.empty=TRUE)
  
  camera_result <- camera(y = v ,index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`,"NGenes" , "Direction", "PValue", "FDR")%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast= contrast)
  
  fry_result <- fry(y = v ,index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`,"NGenes" , "Direction", "PValue", "FDR")%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast= contrast)
  
  # Make a directory
  system(paste0("mkdir -p ", pseudobulk_dir,"gsea/camera/"))
  system(paste0("mkdir -p ", pseudobulk_dir,"gsea/fry/"))
  
  write_csv(camera_result, paste0(pseudobulk_dir,"gsea/camera/",collection_name, "_", contrast,".csv"))
  write_csv(fry_result, paste0(pseudobulk_dir,"gsea/fry/",collection_name, "_", contrast,".csv"))
  
}


# Plot the expression of a gene in all celltypes
plot_gene_celltype <- function(cpm, gene, bulk_anno, outdir, axes = T){
  
  # Make a plot of a single gene
  single_gene <- cpm[gene,]%>%
    data.frame(check.rows = F)%>%
    rownames_to_column("Slide_Niche_Cell")%>%
    dplyr::rename(CPM = 2)%>%
    left_join(bulk_anno)%>%
    group_by(Niche_Cell)%>%
    mutate(median_cpm = median(CPM))%>%
    ungroup()%>%
    arrange(-median_cpm)%>%
    mutate(Cell = factor(Cell, levels = unique(Cell)))
  
  plt <- ggplot(data = single_gene, aes(x = Cell, y = CPM))+ 
    geom_jitter(width = 0.1, height = 0, aes(colour = Cell, shape = Slide), size = 1)+
    facet_wrap(~Niche, scales = "free_y")+
    guides(colour ="none")+
    blank_theme+
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
    labs(x = "Cell type", y = expression('Mean log'[2]*' CPM'), fill = "Sample")+
    stat_summary(fun = "median", fun.min = "median", fun.max= "median", linewidth= 0.3, geom = "crossbar")+
    scale_colour_manual(values = cell_type_colors)+
    ggtitle(gene)+
    theme(plot.title = element_text(face = "italic"))+
    coord_flip()
  
  ggsave(paste0(outdir, gene, " cell type expression.pdf"), width = 9, height = 5)
  
  if(axes == F){
    plt <- plt+labs(x = NULL, y = NULL)
  }
  
  print(plt)
  
}


# Define a function to shut up some other functions
quiet <- function(x) {
  sink(tempfile())
  on.exit(sink())
  invisible(force(x))
}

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

# Set colours for cell type
cell_types <- c("Epi", "Plasma", "Fibro", "Peri", "Macro", "Granulo", "TCD4", "SmoothMuscle", "Endo",
                "B", "DC", "ILC", "Schwann", "Mast", "Mono", "TCD8", "NK", "TZBTB16", "Tgd","QC_fail")

colors <- c("#DEA0FD", "green", "#f99379", "yellowgreen","#654522" ,"#dcd300", "#fdbf6f", "#b2df8a" ,"#CC79A7","#cab2d6",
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

pal <- palette_30
names(pal) <- as.character(1:length(pal))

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

# Niche identification ends here. 08c loads the saved BANKSY/Harmony object
# (processed_banksy_harmony.qs, written above) and runs the pseudobulk DE.

# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()
