get_tiny_legend <- function(plot_type, 
                            palette = NULL, 
                            names = NULL, 
                            legend_title = "") {
  
  require(ggplot2)
  require(cowplot)
  
  # Define theme for very small legends (Paper ready)
  tiny_theme <- theme_bw() + 
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.margin = margin(0,0,0,0),
      legend.spacing.x = unit(1, "mm"),
      
      # Tiny keys
      legend.key.size = unit(2.5, "mm"),      
      legend.key.height = unit(2.5, "mm"),    
      legend.key.width = unit(2.5, "mm"),     
      
      # Tiny text
      legend.text = element_text(size=5), 
      legend.title = element_text(size=6, face="bold"),
      
      # Clean background
      panel.border = element_blank(), 
      axis.line = element_blank(),
      panel.grid = element_blank()
    )
  
  if (plot_type == "discrete") {
    if(!is.null(palette)) { palette <- palette[!is.na(palette)]; names <- names(palette) }
    df <- data.frame(names = factor(names, levels = names), x=1, y=1)
    
    p <- ggplot(df, aes(x=x, y=y, color=names)) +
      geom_point(size=1.5) + # Small dots in the legend
      scale_color_manual(values = palette, name = legend_title) +
      tiny_theme +
      guides(color = guide_legend(override.aes = list(size = 2), nrow=1)) # Force 1 row
    
  } else if (plot_type == "continuous") {
    df <- data.frame(val = 1:10, x=1, y=1)
    p <- ggplot(df, aes(x=x, y=y, color=val)) +
      geom_point() +
      scale_color_viridis_c(option = "magma", direction = -1, 
                            name = legend_title, na.value="grey90") +
      tiny_theme +
      # Make the gradient bar thin and not too wide
      theme(legend.key.width = unit(8, "mm"), legend.key.height = unit(2, "mm"))
    
  } else if (plot_type == "density") {
    df <- data.frame(val = 1:10, x=1, y=1)
    p <- ggplot(df, aes(x=x, y=y, fill=val)) +
      geom_tile() + 
      scale_fill_viridis_c(option = "magma", direction = -1, name = legend_title) +
      tiny_theme +
      theme(legend.key.width = unit(8, "mm"), legend.key.height = unit(2, "mm"))
  }
  
  # Extract the legend
  gtable <- ggplot_gtable(ggplot_build(p))
  guide_indices <- which(sapply(gtable$grobs, function(x) x$name) == "guide-box")
  if(length(guide_indices) > 0) return(gtable$grobs[[guide_indices[1]]])
  return(NULL)
}

plot_celltype_density <- function(spe_object, 
                                  target_cell = "TCD4", 
                                  cell_col = "MMR_atlas_midlevel_pred",
                                  viridis_option = "magma") {
  
  # 1. Get all coordinates (for the grey background)
  all_coords <- as.data.frame(spatialCoords(spe_object))
  
  # 2. Get coordinates ONLY for the target cell type
  target_coords <- all_coords[colData(spe_object)[[cell_col]] == target_cell, ]
  
  ggplot() +
    # Layer 1: Grey background of ALL cells (helps define the tissue shape)
    geom_point_rast(data = all_coords, aes(x = sdimy, y = sdimx), 
                    color = "grey90", size = 0.05, raster.dpi = 300, stroke = 0) +
    
    # Layer 2: Density Heatmap of Target Cells
    # geom = "polygon" creates the filled heatmap look
    stat_density_2d(data = target_coords, 
                    aes(x = sdimy, y = sdimx, fill = after_stat(level)), 
                    geom = "polygon", contour = TRUE, bins = 10, alpha = 0.8) +
    
    scale_fill_viridis_c(option = viridis_option, direction = -1) +
    blank_theme +
    coord_equal() +
    scale_x_reverse() +
    labs(title = NULL, x = NULL, y = NULL) +
    theme(
      legend.position = "none",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank()
    )
}


plot_gene_sample_local <- function(spe_object, 
                                   gene_name, 
                                   assay_name = "normcounts", 
                                   pt_size = 0.1, 
                                   viridis_option = "magma") {
  
  df <- as.data.frame(spatialCoords(spe_object))
  
  # Extract expression
  if(gene_name %in% rownames(spe_object)){
    expr <- assay(spe_object, assay_name)[gene_name, ]
  } else {
    expr <- rep(0, nrow(df))
  }
  
  # MODIFICATION: Set 0 values to NA so they become "Grey" (Background)
  # This matches your "Keep them grey" request
  df$Expression <- ifelse(expr == 0, NA, expr)
  
  # Sort so high expression is on top of low expression
  df <- df %>% arrange(!is.na(Expression), Expression)
  
  ggplot(df, aes(x = sdimy, y = sdimx, color = Expression)) +
    geom_point_rast(size = pt_size, raster.dpi = 600, stroke = 0) +
    # Local scaling (no limits) + Grey background for 0s
    scale_color_viridis_c(option = viridis_option, direction = -1, na.value = "grey90") + 
    blank_theme +
    coord_equal() +
    scale_x_reverse() +
    labs(title = NULL, x = NULL, y = NULL) +
    theme(
      legend.position = "none", 
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank()
    )
}

plot_celltype_subset_highlight <- function(spe_object, 
                                           target_cells, # Vector of cell types to show
                                           cell_col = "MMR_atlas_midlevel_pred",
                                           palette = cell_type_colors,
                                           pt_size = 0.1) {
  
  df <- as.data.frame(spatialCoords(spe_object))
  df$cell_type <- colData(spe_object)[[cell_col]]
  
  # Logic: If cell is in target list, keep name. Else "Other"
  df <- df %>%
    mutate(Highlight_Group = ifelse(cell_type %in% target_cells, cell_type, "Other")) %>%
    # SORTING: "Other" (FALSE) first, Targets (TRUE) last/top
    arrange(Highlight_Group == "Other")
  
  # Prepare Palette: Keep original colors for targets, grey for other
  target_palette <- palette[target_cells]
  plot_palette <- c(target_palette, "Other" = "grey90")
  
  ggplot(df, aes(x = sdimy, y = sdimx, color = Highlight_Group)) +
    geom_point_rast(size = pt_size, raster.dpi = 600, stroke = 0) +
    scale_color_manual(values = plot_palette) +
    blank_theme +
    coord_equal() +
    scale_x_reverse() +
    labs(title = NULL, x = NULL, y = NULL) +
    theme(
      legend.position = "none",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank()
    )
}

# Define the Highlighting Function for Named Niches
plot_named_niche_highlight <- function(spe_object, 
                                       target_niche_name, 
                                       mapping_df = real_names_df, 
                                       niche_col = "clust_Harmony_BANKSY_k50_res0.55",
                                       sample_col = "sample_id",
                                       palette = pal_niches,
                                       pt_size = 0.1) {
  
  # Extract basic data
  df <- as.data.frame(spatialCoords(spe_object))
  df$sample <- colData(spe_object)[[sample_col]]
  df$numeric_niche <- colData(spe_object)[[niche_col]]
  
  # Join with the real names (N1 -> LA, etc.)
  # We construct the "N+number" key to match your mapping_df
  df <- df %>%
    mutate(Niche_Key = paste0("N", numeric_niche)) %>%
    left_join(mapping_df, by = c("Niche_Key" = "Niche"))
  
  # Create Highlight Logic
  # If the named niche matches our target, keep the name. Otherwise "Other"
  df <- df %>%
    mutate(Highlight_Group = replace(Niche_named,! Niche_named %in% target_niche_name, "Other"))
  
  # CRITICAL STEP: Sorting
  # We must plot "Other" (grey) first, so the Highlighted niche sits on TOP.
  
  df <- df %>%
    arrange(Highlight_Group == "Other") # TRUE (Other) comes first, FALSE (Target) comes last (on top)
  
  # Prepare Colors
  # Get the specific color for this niche from your palette
  target_color <- palette[target_niche_name]
  
  # Create a mini palette just for this plot
  plot_palette <- c(target_color, "grey90")
  names(plot_palette) <- c(target_niche_name, "Other")
  
  # Plotting
  p <- ggplot(df, aes(x = sdimy, y = sdimx, color = Highlight_Group)) +
    geom_point_rast(size = pt_size, raster.dpi = 600, stroke = 0) +
    scale_color_manual(values = plot_palette) +
    blank_theme +
    coord_equal() +
    scale_x_reverse() +
    labs(title = paste0(target_niche_name, " Niche"), x = NULL, y = NULL) +
    theme(
      legend.position = "none", # Remove legend to keep it clean like your previous plots
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 8)
    )
  
  return(p)
}


plot_spatial_gene <- function(spe_object, gene_name, assay_name = "normcounts", 
                              pt_size = 0.1, viridis_option = "magma", title = NULL) {
  
  # 1. Check if gene exists
  if (!gene_name %in% rownames(spe_object)) {
    stop(paste("Gene", gene_name, "not found in the object."))
  }
  
  # 2. Extract expression data and coordinates
  coords <- as.data.frame(spatialCoords(spe_object))
  expression_vals <- assay(spe_object, assay_name)[gene_name, ]
  
  plot_data <- cbind(coords, 
                     Expression = expression_vals, 
                     Sample = colData(spe_object)$sample_id)
  
  # IMPORTANT: Order data so high expression plots ON TOP of low expression
  plot_data <- plot_data %>% 
    arrange(Expression)
  
  # Set default title if not provided
  if (is.null(title)) {
    title <- paste0(gene_name, " Expression")
  }
  
  # 3. Plot
  p <- ggplot(plot_data, aes(x = sdimy, y = sdimx, color = Expression)) +
    geom_point_rast(size = pt_size, raster.dpi = 600, stroke = 0) +
    scale_color_viridis_c(option = viridis_option, direction = -1, name = "Log2\nCPM") + 
    blank_theme +
    coord_equal() +
    scale_x_reverse() + # Matching your existing orientation
    labs(title = title, x = NULL, y = NULL) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(face = "italic", hjust = 0.5)
    )
  
  return(p)
}

plot_gene_and_niche <- function(spe_object, gene_name, 
                                selected_niches = NULL, # Vector of niche names/numbers to highlight
                                assay_name = "normcounts", 
                                pt_size = 0.1, 
                                viridis_option = "magma",
                                niche_color_palette = pal, # Your defined 'pal' for niches
                                niche_column = "clust_Harmony_BANKSY_k50_res0.55", # Your niche column
                                outdir_plots = outdir) { # Your plots output directory
  
  # Generate gene expression plot
  gene_plot <- plot_spatial_gene(
    spe_object = spe_object, 
    gene_name = gene_name, 
    assay_name = assay_name, 
    pt_size = pt_size, 
    viridis_option = viridis_option,
    title = paste0(gene_name, " Expression")
  )
  
  # Prepare data for niche plot
  niche_plot_data <- as.data.frame(spatialCoords(spe_object))
  niche_plot_data$Niche <- colData(spe_object)[[niche_column]]
  niche_plot_data$Sample <- colData(spe_object)$sample_id
  
  # If specific niches are selected, create a new column for highlighting
  if (!is.null(selected_niches)) {
    # Ensure selected_niches are in character format for comparison
    selected_niches_char <- as.character(selected_niches)
    
    niche_plot_data <- niche_plot_data %>%
      mutate(Highlight = ifelse(Niche %in% selected_niches_char, as.character(Niche), "Other"))
    
    # Order to plot highlighted niches on top
    niche_plot_data <- niche_plot_data %>%
      arrange(Highlight == "Other") # "Other" (FALSE) will be plotted first
    
    # Create custom palette for highlighting
    highlight_colors <- niche_color_palette[names(niche_color_palette) %in% selected_niches_char]
    other_color <- "grey80" # Color for non-highlighted niches
    
    # Ensure 'Other' is in the names for the scale
    if (!"Other" %in% names(highlight_colors)) {
      highlight_colors <- c(highlight_colors, "Other" = other_color)
    }
    
    # Ensure levels are correct for consistent plotting
    niche_plot_data$Highlight <- factor(niche_plot_data$Highlight, 
                                        levels = c(selected_niches_char, "Other"))
    color_aes_var <- sym("Highlight") # Plot by Highlight
    color_scale <- scale_colour_manual(values = highlight_colors, name = "Niche")
    title_niche <- paste0("Niches (", paste(selected_niches, collapse = ", "), " highlighted)")
    
  } else {
    # No specific niches selected, plot all niches normally
    niche_plot_data <- niche_plot_data %>% arrange(Niche) # Order for consistent plotting
    color_aes_var <- sym("Niche") # Plot by Niche
    color_scale <- scale_colour_manual(values = niche_color_palette, name = "Niche")
    title_niche <- "All Niches"
  }
  
  # Create niche plot
  niche_plot <- ggplot(niche_plot_data, aes(x = sdimy, y = sdimx, color = !!color_aes_var)) +
    geom_point_rast(size = pt_size, raster.dpi = 600, stroke = 0) +
    color_scale +
    blank_theme +
    coord_equal() +
    scale_x_reverse() + # Matching your existing orientation
    labs(title = title_niche, x = NULL, y = NULL) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )
  
  # Combine plots using cowplot
  combined_plot <- cowplot::plot_grid(
    gene_plot, 
    niche_plot, 
    ncol = 2, 
    align = "h", 
    axis = "tblr"
  )
  
  # Define filename
  gene_safe_name <- gsub("[^A-Za-z0-9_]", "", gene_name) # Sanitize gene name
  filename <- paste0(gene_safe_name, "_spatial_niches")
  if (!is.null(selected_niches)) {
    filename <- paste0(filename, "_highlight_", paste(selected_niches, collapse = "_"))
  }
  filename <- paste0(outdir_plots, "plots/", filename, ".pdf")
  
  # Save the plot
  ggsave(plot = combined_plot, filename = filename, 
         width = 10, height = 5, units = "in", useDingbats = FALSE)
  
  print(combined_plot)
  return(combined_plot)
}

# Function to run GSEA for a contrast
run_GSEA <- function(contrast , gene_set_formatted, rnaseq, v, design, cont.matrix, pseudobulk_dir){
  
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
  
  write_csv(camera_result, paste0(pseudobulk_dir,"gsea/camera/",contrast,".csv"))
  write_csv(fry_result, paste0(pseudobulk_dir,"gsea/fry/",contrast,".csv"))
  
  return()
  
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

# Plot the expression of a gene in all celltypes
plot_celltype_expression <- function(cpm, gene, bulk_anno, outdir, axes = T, celltype = "Epi"){
  
  # Build single_gene dataframe
  single_gene <- cpm[gene, ] %>%
    data.frame(check.rows = FALSE) %>%
    rownames_to_column("Slide_Niche_Cell") %>%
    dplyr::rename(CPM = 2) %>%
    left_join(bulk_anno) %>%
    filter(Cell == celltype) %>%
    group_by(Niche_Cell) %>%
    mutate(median_cpm = median(CPM)) %>%
    ungroup() %>%
    arrange(-median_cpm) %>%
    mutate(Niche = gsub("_", " ", Niche))%>%
    mutate(Niche = factor(Niche, levels = unique(Niche)))
  
  # Summary for barplot
  single_gene_sum <- single_gene %>%
    group_by(Niche, Cell) %>%   # keep Cell for bar colour
    summarise(
      mean_cpm = mean(CPM),
      sd_cpm   = sd(CPM),
      .groups = "drop"
    )
  
  # Plot: bars coloured by Cell, title includes celltype
  plt <- ggplot() +
    # Bars (coloured by cell type)
    geom_col(
      data = single_gene_sum,
      aes(x = Niche, y = mean_cpm, fill = Cell),
      colour = "grey40",
      width = 0.7
    ) +
    # SD error bars
    geom_errorbar(
      data = single_gene_sum,
      aes(x = Niche, ymin = mean_cpm - sd_cpm, ymax = mean_cpm + sd_cpm),
      width = 0.2
    ) +
    # Jitter points (keep colour)
    geom_jitter(
      data = single_gene,
      aes(x = Niche, y = CPM, colour = Cell, shape = Slide),
      width = 0.1,
      height = 0,
      size = 1.2,
      alpha = 0.85
    ) +
    scale_fill_manual(values = cell_type_colors) +
    scale_colour_manual(values = "black") +
    
    # remove legends (title will show the cell type instead)
    guides(fill = "none", colour = "none") +
    
    blank_theme +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    ) +
    labs(
      x = "Niche",
      y = expression('Mean log'[2] * ' CPM')
    ) +
    ggtitle(paste0(gene, " in ", celltype)) +
    theme(plot.title = element_text(face = "italic"))
  
  
  ggsave(paste0(outdir, gene, " niche expression.pdf"), width = 9, height = 5)
  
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

# --- 2. Assemble Function (Retains Italics) ---
assemble_row_final <- function(plot_list, legend_obj, label_text, is_gene = FALSE) {
  p_row <- plot_grid(plotlist = plot_list, ncol = 3, align = "h")
  p_combined <- plot_grid(p_row, legend_obj, ncol = 1, rel_heights = c(1, 0.15))
  
  # Italicize genes, Bold others
  font_face <- if(is_gene) "italic" else "bold"
  
  label_draw <- ggdraw() + 
    draw_label(label_text, fontface = font_face, size = 9, x = 0.05, hjust = 0, angle = 90)
  
  plot_grid(label_draw, p_combined, ncol = 2, rel_widths = c(0.05, 1))
}
