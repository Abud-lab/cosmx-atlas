# =============================================================================
# 01_cosmx_processing/01c_cell_type_composition_all_slides.R
# Stage: 01 CosMx processing -- cell-type composition over all nine slides
# -----------------------------------------------------------------------------
# PURPOSE : Cell-type composition of every sample that passed QC, from both
#           panel versions (V1 slides 1-5, V2 slides 6-9), and the tumor vs
#           normal composition test (sccomp, sample as the unit). Replaces the
#           V1-only composition and sccomp panels of 01a for Figure 1. Cell
#           types are the SingleR mid-level labels used everywhere else.
# INPUTS  : Results_paper/Tables/All cells metadata.csv (written by 01a; cells
#           that passed QC have Quality == "High", the same cells the niche
#           analysis uses)
# OUTPUTS : Results_paper/Plots/Figure_1_composition_all_slides.pdf
#           Results_paper/Plots/Figure_1_sccomp_all_slides.pdf
#           Results_paper/Tables/Cell_type_composition_all_slides.csv
#           Results_paper/Tables/Cell_type_sccomp_all_slides.csv
# FIGURES : Figure 1B (composition), Figure 1D (sccomp)
# -----------------------------------------------------------------------------

if (!exists("PROJECT_ROOT")) source("config.R")

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(sccomp)
  library(cowplot)
})

source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)
system(paste0("mkdir -p ", "./Results_paper/Plots"))

# Display names for the mid-level labels, as in the earlier Figure 1 panels
cell_type_names <- c(Epi = "Epithelial Cell", Plasma = "Plasma Cell", Fibro = "Fibroblast",
                     Peri = "Pericyte", Macro = "Macrophage", Granulo = "Granulocyte",
                     TCD4 = "CD4+ T Cell", SmoothMuscle = "Smooth muscle", Endo = "Endothelial Cell",
                     B = "B Cell", DC = "Dendritic Cell", ILC = "Innate Lymphoid", Schwann = "Schwann Cell",
                     Mast = "Mast Cell", Mono = "Monocyte", TCD8 = "CD8+ T Cell", NK = "Natural Killer",
                     TZBTB16 = "ZBTB16+ T cell", Tgd = "Gamma Delta T Cell")
type_cols <- setNames(cell_type_colors[names(cell_type_names)], cell_type_names)

# Names shown on the figures (sentence case, as in the text). The labels above
# stay the analysis labels, so the fitted model is unchanged. The Figure 1B key
# also gives each abbreviation used on later figures, where it differs from the
# start of the name
display_names <- c("Epithelial Cell" = "Epithelial cell", "Plasma Cell" = "Plasma cell", "Fibroblast" = "Fibroblast",
                   "Pericyte" = "Pericyte", "Macrophage" = "Macrophage", "Granulocyte" = "Granulocyte",
                   "CD4+ T Cell" = "CD4+ T cell", "Smooth muscle" = "Smooth muscle cell", "Endothelial Cell" = "Endothelial cell",
                   "B Cell" = "B cell", "Dendritic Cell" = "Dendritic cell", "Innate Lymphoid" = "Innate lymphoid cell",
                   "Schwann Cell" = "Schwann cell", "Mast Cell" = "Mast cell", "Monocyte" = "Monocyte",
                   "CD8+ T Cell" = "CD8+ T cell", "Natural Killer" = "NK cell", "ZBTB16+ T cell" = "ZBTB16+ T cell",
                   "Gamma Delta T Cell" = "Gamma-delta T cell")
abbrev <- c(Epi = "Epi", Plasma = "", Fibro = "Fibro", Peri = "Peri", Macro = "Macro", Granulo = "Granulo",
            TCD4 = "TCD4", SmoothMuscle = "SMC", Endo = "Endo", B = "", DC = "DC", ILC = "ILC", Schwann = "",
            Mast = "", Mono = "Mono", TCD8 = "TCD8", NK = "", TZBTB16 = "TZBTB16", Tgd = "Tgd")
key_labels <- setNames(paste0(display_names[cell_type_names], ifelse(abbrev[names(cell_type_names)] == "", "",
                                                                       paste0(" (", abbrev[names(cell_type_names)], ")"))),
                       cell_type_names)

# Cells that passed QC, all slides. The control tissue (sample "NC", QCN) is
# left out: it is not a patient sample
md <- fread("./Results_paper/Tables/All cells metadata.csv",
            select = c("Slide", "Sample", "Sample_type", "Manual_toplevel_pred", "Quality")) %>%
  as_tibble() %>%
  filter(Quality == "High", Sample != "NC") %>%
  mutate(Cell_type = cell_type_names[Manual_toplevel_pred],
         Group = ifelse(Sample_type == "T", "Tumor", "Normal"))
stopifnot(!any(is.na(md$Cell_type)))

# ---- Composition per sample ---------------------------------------------------
comp <- md %>%
  group_by(Group, Sample, Cell_type) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(Total_cells = sum(Count), Percent = Count / Total_cells * 100) %>%
  ungroup()
write_csv(comp, "./Results_paper/Tables/Cell_type_composition_all_slides.csv")

# Cell types stacked by overall abundance; samples in ascending numerical order
# of the sample name (7N, 64N, ... 280T)
type_order <- comp %>% group_by(Cell_type) %>% summarise(n = sum(Count)) %>% arrange(-n) %>% pull(Cell_type)
sample_order <- comp %>% distinct(Sample) %>%
  mutate(Sample_number = as.numeric(gsub("[^0-9]", "", Sample))) %>%
  arrange(Sample_number, Sample) %>% pull(Sample)
comp <- comp %>%
  mutate(Cell_type = factor(Cell_type, levels = type_order),
         Sample = factor(Sample, levels = sample_order),
         Group = factor(Group, levels = c("Normal", "Tumor")))

composition_plot <- ggplot(comp, aes(x = Sample, y = Percent, fill = Cell_type)) +
  geom_col(width = 0.85) +
  facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = type_cols, labels = key_labels) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Percent of total cells", fill = "Cell type") +
  blank_theme +
  theme(text = element_text(family = "Helvetica"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
        axis.text.y = element_text(size = 6),
        strip.text = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.key.size = unit(2.6, "mm")) +
  guides(fill = guide_legend(ncol = 2))

ggsave(plot = composition_plot, filename = "./Results_paper/Plots/Figure_1_composition_all_slides.pdf",
       width = 170, height = 58, units = "mm", device = "pdf")

# ---- Tumor vs normal composition (sccomp) ------------------------------------
# Same model as the V1 test it replaces and as the niche test (Figure 3D):
# ~ group, sample as the unit, outliers removed. Those were run with
# sccomp_glm(), which sccomp 2.x replaced with estimate + remove_outliers.
# HMC, as sccomp_glm() used (the 2.x default, pathfinder, is approximate)
test_cells <- md %>%
  mutate(group = factor(ifelse(Group == "Tumor", "T", "N"), levels = c("N", "T")))
cat("Samples in the test:\n"); print(test_cells %>% distinct(Sample, group) %>% count(group))

sc_result <- test_cells |>
  sccomp_estimate(
    formula_composition = ~ group,
    sample = "Sample",
    cell_group = "Cell_type",
    bimodal_mean_variability_association = TRUE,
    inference_method = "hmc",
    cores = 10,
    mcmc_seed = 42
  ) |>
  sccomp_remove_outliers(inference_method = "hmc", cores = 10, mcmc_seed = 42)

sc_tested <- sccomp_test(sc_result)
saveRDS(sc_tested, "./Intermediate/Cell_type_sccomp_all_slides.rds")

write_csv(sc_tested %>% dplyr::select(-any_of(c("count_data"))) %>%
            dplyr::select(where(~ !is.list(.x))),
          "./Results_paper/Tables/Cell_type_sccomp_all_slides.csv")
print(sc_tested %>% filter(parameter == "groupT") %>%
        dplyr::select(Cell_type, c_effect, c_lower, c_upper, c_FDR) %>% arrange(c_FDR), n = 30)

# Boxes: sccomp's posterior predictive check (blue) and observed proportions.
# sccomp_boxplot() colours boxes by its own rule, so they are refilled here by
# the statistic the text and legend use (c_FDR < 0.05 for tumor vs normal),
# on the tumor box only
sig_types <- sc_tested %>% filter(parameter == "groupT", c_FDR < 0.05) %>% pull(Cell_type)
sccomp_plot <- sc_tested |>
  sccomp_boxplot(factor = "group")
sccomp_plot$layers[[2]]$data <- sccomp_plot$layers[[2]]$data %>%
  mutate(Significant = ifelse(Cell_type %in% sig_types & group == "T", "FDR < 0.05", "Not significant"))
sccomp_plot$layers[[2]]$mapping$fill <- quote(Significant)
# sccomp's y axis is not linear, so evenly spaced ticks crowd at one end:
# take round values and keep those at least a quarter of the axis apart
# (largest first), at most three per panel
y_scale <- sccomp_plot$scales$get_scales("y")
y_trans <- y_scale$trans
y_scale$breaks <- function(l) {
  cand <- c(0.7, 0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0)
  cand <- cand[cand >= l[1] & cand <= l[2]]
  t <- y_trans$transform(cand); span <- diff(y_trans$transform(l))
  keep <- numeric(0)
  for (i in seq_along(cand)) {
    if (length(keep) == 0 || (length(keep) < 3 && all(abs(t[i] - y_trans$transform(keep)) >= 0.25 * span))) keep <- c(keep, cand[i])
  }
  sort(keep)
}

sccomp_plot <- sccomp_plot +
  facet_wrap(~ Cell_type, scales = "free_y", ncol = 5,
             labeller = as_labeller(function(x) str_wrap(display_names[x], width = 12))) +
  scale_fill_manual(values = c("FDR < 0.05" = "#E8776B", "Not significant" = "white"),
                    breaks = "FDR < 0.05", name = NULL) +
  guides(shape = "none", colour = "none") +
  blank_theme +
  labs(title = NULL, x = NULL, y = "Cell-group proportion") +
  theme(text = element_text(family = "Helvetica"),
        axis.text = element_text(size = 5),
        strip.text = element_text(size = 5.5),
        strip.clip = "off",
        legend.text = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"),
        legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0))

set.seed(42)   # points are jittered when drawn
ggsave(plot = sccomp_plot, filename = "./Results_paper/Plots/Figure_1_sccomp_all_slides.pdf",
       width = 89, height = 90, units = "mm", device = "pdf")

system(paste0("mkdir -p ", file.path(CODE_ROOT, "session_info")))
writeLines(capture.output(sessionInfo()),
           file.path(CODE_ROOT, "session_info", "01c_cell_type_composition_all_slides_sessionInfo.txt"))
