# =============================================================================
# 01_cosmx_processing/01d_niche_composition_no_qcn.R
# Stage: 01 CosMx processing -- niche composition per sample and tumor vs
#        normal niche test, without the QCN control tissue
# -----------------------------------------------------------------------------
# PURPOSE : Redraws Figure 3B (niche composition of every sample, as drawn by
#           01a) and reruns Figure 3D (sccomp, tumor vs normal niche
#           proportions) with the normal colon control tissue (sample "NC",
#           QCN) left out: QCN is a slide-level QC control, not a patient
#           sample, and 01a counted it as a normal in the test. Figure 3B shows
#           only cells that passed QC, as Figure 1B does (01a drew every cell of
#           all 23 samples, failed QC included). Niche names
#           are the ones used in the text (hyphenated; TLS shown as LA).
# INPUTS  : Results_paper/Tables/All cells metadata.csv (written by 01a)
# OUTPUTS : Results_paper/Plots/Figure_3B_niche_composition_no_qcn.pdf
#           Results_paper/Plots/Figure_3D_niche_sccomp_no_qcn.pdf
#           Results_paper/Tables/Niche_sccomp_no_qcn.csv
#           Intermediate/Niche_sccomp_no_qcn.rds
# FIGURES : Figure 3B, Figure 3D
# -----------------------------------------------------------------------------

if (!exists("PROJECT_ROOT")) source("config.R")

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(sccomp)
})

source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)
system(paste0("mkdir -p ", "./Results_paper/Plots"))

# Niche names as in the text; colours from nichecols in functions.R
niche_names <- c("Epithelial mass" = "Epithelial mass", "Granulocyte rich" = "Granulocyte-rich",
                 "Macrophage rich" = "Macrophage-rich", "Normal like" = "Normal-like 1",
                 "Normal like 2" = "Normal-like 2", "QC_fail" = "QC fail",
                 "SMC epithelial rich" = "SMC epithelial-rich", "Stroma" = "Stroma",
                 "TLS" = "LA", "Vasculature" = "Vasculature")
niche_cols <- setNames(nichecols[names(niche_names)], niche_names)

md <- fread("./Results_paper/Tables/All cells metadata.csv",
            select = c("Sample", "Sample_type", "niches", "Quality")) %>%
  as_tibble() %>%
  filter(Sample != "NC") %>%
  mutate(Niche = factor(niche_names[niches], levels = niche_names),
         Group = factor(ifelse(Sample_type == "T", "Tumor", "Normal"), levels = c("Normal", "Tumor")))
stopifnot(!any(is.na(md$Niche)))

# ---- Figure 3B: niche composition per sample ----------------------------------
# Cells that passed QC (the 17 samples of Figure 1B and the test below);
# samples in ascending numerical order of the sample name within normal and
# tumor (7N, 64N, ... 280T), as in Figure 1B
niche_tab <- md %>%
  filter(Quality == "High") %>%
  count(Group, Sample, Niche, name = "Count") %>%
  group_by(Sample) %>%
  mutate(Niche_pct = Count / sum(Count) * 100) %>%
  ungroup()
sample_order <- niche_tab %>% distinct(Sample) %>%
  mutate(Sample_number = as.numeric(gsub("[^0-9]", "", Sample))) %>%
  arrange(Sample_number, Sample) %>% pull(Sample)
niche_tab <- niche_tab %>% mutate(Sample = factor(Sample, levels = sample_order))

composition_plot <- ggplot(niche_tab, aes(x = Sample, y = Niche_pct, fill = Niche)) +
  geom_col() +
  facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = niche_cols) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Sample", y = "Niche %", fill = "Niche") +
  blank_theme +
  theme(text = element_text(family = "Helvetica"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
        axis.text.y = element_text(size = 6),
        strip.text = element_blank(),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.key.size = unit(2.4, "mm"))

ggsave(plot = composition_plot, filename = "./Results_paper/Plots/Figure_3B_niche_composition_no_qcn.pdf",
       width = 88, height = 60, units = "mm", device = "pdf")

# ---- Figure 3D: tumor vs normal niche proportions (sccomp) -------------------
# Cells that passed QC (the cells the niches were called on), sample as the
# unit; same model and settings as the cell-type test (01c): ~ group, outliers
# removed, HMC
test_cells <- md %>%
  filter(Quality == "High") %>%
  mutate(group = factor(ifelse(Group == "Tumor", "T", "N"), levels = c("N", "T")),
         Niche = as.character(Niche))
cat("Samples in the test:\n"); print(test_cells %>% distinct(Sample, group) %>% count(group))

sc_result <- test_cells |>
  sccomp_estimate(
    formula_composition = ~ group,
    sample = "Sample",
    cell_group = "Niche",
    bimodal_mean_variability_association = TRUE,
    inference_method = "hmc",
    cores = 10,
    mcmc_seed = 42
  ) |>
  sccomp_remove_outliers(inference_method = "hmc", cores = 10, mcmc_seed = 42)

sc_tested <- sccomp_test(sc_result)
saveRDS(sc_tested, "./Intermediate/Niche_sccomp_no_qcn.rds")
write_csv(sc_tested %>% dplyr::select(where(~ !is.list(.x))), "./Results_paper/Tables/Niche_sccomp_no_qcn.csv")
print(sc_tested %>% filter(parameter == "groupT") %>%
        dplyr::select(Niche, c_effect, c_lower, c_upper, c_pH0, c_FDR, c_rhat) %>% arrange(c_FDR))

# Box plot as for Figure 1D: sccomp's posterior predictive check (blue) and
# observed proportions; the tumor box is red where c_FDR < 0.05
sig_niches <- sc_tested %>% filter(parameter == "groupT", c_FDR < 0.05) %>% pull(Niche)
sccomp_plot <- sc_tested |>
  sccomp_boxplot(factor = "group")
sccomp_plot$layers[[2]]$data <- sccomp_plot$layers[[2]]$data %>%
  mutate(Significant = ifelse(Niche %in% sig_niches & group == "T", "FDR < 0.05", "Not significant"),
         Niche = factor(Niche, levels = setdiff(niche_names, "QC fail")))
sccomp_plot$layers[[2]]$mapping$fill <- quote(Significant)
for (i in c(1, 3)) sccomp_plot$layers[[i]]$data <- sccomp_plot$layers[[i]]$data %>%
  mutate(Niche = factor(Niche, levels = setdiff(niche_names, "QC fail")))
# Round, well-separated y ticks on sccomp's transformed axis (as 01c)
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
  facet_wrap(~ Niche, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("FDR < 0.05" = "#E8776B", "Not significant" = "white"),
                    breaks = "FDR < 0.05", name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), breaks = "TRUE", labels = "Outlier", name = NULL) +
  guides(colour = "none") +
  blank_theme +
  labs(title = NULL, x = NULL, y = "Niche proportion") +
  theme(text = element_text(family = "Helvetica"),
        axis.text = element_text(size = 5),
        strip.text = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"),
        legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0))

set.seed(42)   # points are jittered when drawn
ggsave(plot = sccomp_plot, filename = "./Results_paper/Plots/Figure_3D_niche_sccomp_no_qcn.pdf",
       width = 88, height = 74, units = "mm", device = "pdf")

system(paste0("mkdir -p ", file.path(CODE_ROOT, "session_info")))
writeLines(capture.output(sessionInfo()),
           file.path(CODE_ROOT, "session_info", "01d_niche_composition_no_qcn_sessionInfo.txt"))
