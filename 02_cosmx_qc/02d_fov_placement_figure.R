# =============================================================================
# 02_cosmx_qc/02d_fov_placement_figure.R
# Stage: 02 CosMx QC -- FOV placement on each slide (one page)
# -----------------------------------------------------------------------------
# PURPOSE : Draw the position of every CosMx FOV on each of the nine slides:
#           each FOV is a square filled with its sample's color and labeled
#           with its number, each tissue region is labeled once with its
#           sample, and each slide has a 1 mm scale bar. Each row of slides is
#           scaled to fill the page width. Replaces the per-slide plots of 02c
#           for the paper. FOV numbers per sample are also written to a table
#           for Supplementary Table S1.
# INPUTS  : Results_paper/Tables/All cells metadata.csv (written upstream)
# OUTPUTS : Results_paper/Plots/Supp_Figure_FOV_placement.pdf
#           Results_paper/Tables/FOVs_per_sample.csv
# FIGURES : Supplementary Fig. S2
# -----------------------------------------------------------------------------

if (!exists("PROJECT_ROOT")) source("config.R")

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggrepel)
  library(cowplot)
})

source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)
system(paste0("mkdir -p ", "./Results_paper/Plots"))

# CosMx global coordinates are in pixels. 0.12028 um per pixel is the value in
# the V2 metadata (Area.um2 / Area). The V1 metadata does not record it, so the
# same value is assumed for slides 1-5; slides 4-5 have the same FOV size in
# pixels as V2, slides 1-3 a 5% larger one
UM_PER_PX <- 0.12028

md <- fread("./Results_paper/Tables/All cells metadata.csv",
            select = c("Slide", "Sample", "fov", "CenterX_global_px",
                       "CenterY_global_px")) %>%
  as_tibble() %>%
  mutate(x = as.numeric(CenterX_global_px) * UM_PER_PX / 1000,
         y = as.numeric(CenterY_global_px) * UM_PER_PX / 1000)

# Slide order and titles from functions.R, US spelling to match the paper
slide_info <- slide_alias %>%
  mutate(title = str_replace(slide_names_long, "Tumour", "Tumor"))

# Orientation as in the original per-slide plots (02c): slide 1 has y reversed,
# slide 2 has y reversed and the axes swapped, the rest are drawn as exported
md <- md %>%
  mutate(X = case_when(Slide == "Tumour_B" ~ -y, TRUE ~ x),
         Y = case_when(Slide == "Tumour_A" ~ -y,
                       Slide == "Tumour_B" ~ x,
                       TRUE ~ y)) %>%
  group_by(Slide) %>%
  mutate(X = X - min(X), Y = Y - min(Y)) %>%
  ungroup()

pt <- ggplot2::.pt

# FOV squares from the extent of their cells
fov_box_all <- md %>%
  group_by(Slide, Sample, fov) %>%
  summarise(xmin = min(X), xmax = max(X), ymin = min(Y), ymax = max(Y), .groups = "drop") %>%
  mutate(X = (xmin + xmax) / 2, Y = (ymin + ymax) / 2)

# Sample colors (Okabe-Ito), assigned per slide; control tissue in grey
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#B8A200")
darken <- function(col, f = 0.6) { m <- col2rgb(col) * f; rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255) }

PAD <- 0.9   # mm of slide space around the FOVs of each panel
plot_slide <- function(slide, H){

  b <- fov_box_all %>% filter(Slide == slide)
  title <- slide_info$title[slide_info$Slide == slide]
  samples <- setdiff(unique(b$Sample[order(-b$Y, b$X)]), "NC")
  cols <- setNames(c(okabe[seq_along(samples)], "#999999"), c(samples, "NC"))
  b <- b %>% mutate(fill = cols[Sample], line = darken(cols[Sample]))

  # One label per tissue region of a sample (FOVs of the same sample within
  # 2.5 mm, about one TMA core and its neighbor), placed above the region
  region_lab <- list()
  for(s in unique(b$Sample)){
    sf <- b %>% filter(Sample == s)
    grp <- if(nrow(sf) > 1) cutree(hclust(dist(sf[, c("X", "Y")]), method = "single"), h = 2.5) else 1
    region_lab[[s]] <- sf %>% mutate(region = grp) %>% group_by(Sample, region) %>%
      summarise(X = mean(X), Y = max(ymax) + 0.35, .groups = "drop")
  }
  # The control tissue is labeled QCN, as in Fig. 3B
  region_lab <- bind_rows(region_lab) %>% mutate(label = ifelse(Sample == "NC", "QCN", Sample), col = darken(cols[Sample], 0.75))
  # Tile centres and corners act as obstacles (empty labels) so sample names
  # stay off the FOVs
  obstacles <- bind_rows(b %>% transmute(X, Y), b %>% transmute(X = xmin, Y = ymin), b %>% transmute(X = xmin, Y = ymax),
                         b %>% transmute(X = xmax, Y = ymin), b %>% transmute(X = xmax, Y = ymax))
  repel_df <- bind_rows(obstacles %>% mutate(label = "", col = "black"),
                        region_lab %>% dplyr::select(X, Y, label, col))

  xl <- range(c(b$xmin, b$xmax)) + c(-PAD, PAD)
  yl <- c(min(b$ymin) - PAD - 0.6, min(b$ymin) - PAD - 0.6 + H)
  bar <- tibble(x = xl[1] + 0.1, xend = xl[1] + 1.1, y = yl[1] + 0.35)

  ggplot(b) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill), colour = I(line)),
              alpha = 0.35, linewidth = 0.25) +
    geom_text(aes(x = X, y = Y, label = fov), size = 4.6 / pt, family = "Helvetica") +
    geom_text_repel(data = repel_df, aes(x = X, y = Y, label = label, colour = I(col)), size = 5.5 / pt,
                    fontface = "bold", family = "Helvetica", box.padding = 0.12, point.size = 3,
                    min.segment.length = 0.35, segment.size = 0.2, max.overlaps = Inf, force = 3,
                    max.time = 5, max.iter = 50000, seed = 42) +
    geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.4) +
    annotate("text", x = xl[1] + 0.6, y = yl[1] + 0.35, label = "1 mm", vjust = 1.6, size = 5 / pt, family = "Helvetica") +
    coord_fixed(xlim = xl, ylim = yl, expand = FALSE, clip = "off") +
    labs(title = title) +
    theme_void(base_family = "Helvetica") +
    theme(plot.title = element_text(size = 7, hjust = 0, margin = margin(b = 2)),
          plot.margin = margin(2, 3, 4, 3))
}

# Layout: each row is scaled to fill the page width, so all three slides of a
# row share one scale; panel heights within a row are equal
spans <- fov_box_all %>% group_by(Slide) %>%
  summarise(w = max(xmax) - min(xmin) + 2 * PAD, h = max(ymax) - min(ymin) + 2 * PAD + 1.2) %>%
  left_join(slide_info %>% dplyr::select(Slide, slide_names), by = "Slide") %>%
  mutate(row = ceiling(as.numeric(slide_names) / 3)) %>% arrange(as.numeric(slide_names))
PAGE_W <- 180
rows <- list(); row_mm <- c()
for(r in 1:3){
  sp <- spans %>% filter(row == r)
  H <- max(sp$h)
  scale_r <- (PAGE_W - 3 * 6) / sum(sp$w)          # mm on the page per mm of slide
  row_mm[r] <- H * scale_r + 7                       # plus title and margins
  rows[[r]] <- plot_grid(plotlist = lapply(sp$Slide, plot_slide, H = H), nrow = 1,
                         rel_widths = sp$w + 6 / scale_r)
  cat("Row", r, "scale", round(scale_r, 2), "mm/mm; height", round(row_mm[r]), "mm\n")
}
grid9 <- plot_grid(plotlist = rows, ncol = 1, rel_heights = row_mm)
PAGE_H <- sum(row_mm) + 4

ggsave(plot = grid9, filename = "./Results_paper/Plots/Supp_Figure_FOV_placement.pdf",
       width = PAGE_W, height = PAGE_H, units = "mm", device = "pdf")
cat("Page", PAGE_W, "x", round(PAGE_H), "mm\n")

# FOV numbers per sample and slide, for Supplementary Table S1
runs_text <- function(v){
  v <- sort(unique(v)); grp <- cumsum(c(1, diff(v) != 1))
  paste(tapply(v, grp, function(r) if(length(r) > 1) paste0(min(r), "-", max(r)) else as.character(r)), collapse = ", ")
}
fov_table <- md %>%
  distinct(Slide, Sample, fov) %>%
  left_join(slide_info %>% dplyr::select(Slide, slide_names), by = "Slide") %>%
  group_by(Sample, slide_names) %>%
  summarise(fovs = runs_text(fov), n = n(), .groups = "drop") %>%
  arrange(Sample, as.numeric(slide_names)) %>%
  group_by(Sample) %>%
  summarise(`CosMx FOVs (slide: FOV numbers)` = paste0("Slide ", slide_names, ": ", fovs, collapse = "; "),
            `Number of FOVs` = sum(n), .groups = "drop")
write_csv(fov_table, "./Results_paper/Tables/FOVs_per_sample.csv")
cat("Total FOVs:", sum(fov_table$`Number of FOVs`), "\n")

system(paste0("mkdir -p ", file.path(CODE_ROOT, "session_info")))
writeLines(capture.output(sessionInfo()),
           file.path(CODE_ROOT, "session_info", "02d_fov_placement_figure_sessionInfo.txt"))
