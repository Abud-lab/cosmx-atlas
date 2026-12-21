# =============================================================================
# 12_tcga_validation/12b_tcga_signatures_survival.R
# Stage 12 - TCGA validation: do the spatial-atlas signatures predict survival
#            in an independent bulk cohort (TCGA colorectal cancer, COAD + READ)?
# -----------------------------------------------------------------------------
# PAPER (final Cancer Research numbering; the letters below are the code's
# own panel letters in TCGA_summary_PFI.pdf, assembled in Illustrator):
#   Fig 7B = a; Fig 7C = c; Fig 7D = e; Fig 7E = d; Fig 6H = f, g.
#   Panel b (fully adjusted) is not drawn in the paper; it is the sensitivity
#   model in Table S12. Table S12 = TCGA_summary_PFI_all_panels.csv (panel
#   column a/b/c relabelled by hand). OS outputs are not used.
#
# This script produces ONLY the 180 mm summary figure (Figure 7) and the tables
# behind its two forest panels. Everything not shown on that figure (the primary-
# test tables, robustness checks, all-signature forest, per-signature KM loop and
# low-level cell-type forest) has been removed.
#
# SUMMARY FIGURE PANELS (TCGA_summary_<ENDPOINT>.pdf)
#   a  adjusted forest ................ summary signatures, clinical covariates
#   b  fully-adjusted forest .......... + CMS + mRNAsi + purity (sensitivity)
#   c  stem / foetal programmes ...... published + curated sets, by class;
#                                       a separate analysis with its own BH-FDR
#   d  Kaplan-Meier .................. TLS response (epithelial)
#   e  Kaplan-Meier .................. granulocyte response (epithelial)
#   f  scatter ....................... granulocyte vs foetal reversion
#   g  scatter ....................... granulocyte vs stem reversion
#   + TCGA_summary_<E>_a_adjusted.csv and TCGA_summary_<E>_b_fully_adjusted.csv
#     (the tables behind panels a and b), and TCGA_summary_<E>_c_stem_foetal.csv
#     (panel c). Table names share the figure's stem so they sort beside it.
#   + TCGA_summary_<E>_all_panels.csv: the three above bound into one table,
#     keyed by a `panel` column. BH is applied per panel, so the FDR column is
#     named fdr_within_panel and n_tests_in_panel carries the family size.
#
# TESTING PHILOSOPHY
#   BH-FDR shown on panels a/b is computed across the signatures displayed on that
#   panel (each panel independently).
#
# STRUCTURE
#   A. config + libraries
#   B. helper functions
#   C. constants (covariate sets, displayed signatures, plot labels)
#   D. load data + build + score signatures (endpoint-invariant; done once)
#   E. ENDPOINT loop: build the six panels -> assemble + save the figure
#
# INPUTS
#   <tcga_dir>/TCGA_CRC_expr_clin.qs ... expression + clinical (built by 12a)
#   atlas limma DE toptables ........... granulocyte + TLS building blocks
#   Stem_fetal_gene_sigs.gmt ........... foetal / stem gene sets
#   Publsihed gene sets.csv ............ published stem/foetal reference sets
#   mmc1.xlsx (Malta 2018) ............. mRNAsi stemness index (panel b)
#   tcga_purity.tsv .................... ABSOLUTE tumour purity (panel b)
# =============================================================================

# ----------------------------------------------------------------------------
# A. CONFIG + LIBRARIES
# ----------------------------------------------------------------------------
if (!exists("PROJECT_ROOT")) source("config.R")
library(tidyverse)   # 2.0.0
library(qs)          # 0.26.3
library(GSVA)        # 1.52.3   ssGSEA / GSVA scoring
library(survival)    # 3.5-8    Cox models, Kaplan-Meier
library(GSA)         # 1.03.3   GMT reader
library(cowplot)     # 1.1.3    multi-panel figure assembly
library(CMScaller)   # 2.0.1    consensus molecular subtype (CMS) calls (panel b)
source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)

# Seed the script. CMScaller() classifies by nearest-template prediction with
# permutation testing and is stochastic, so without this the CMS calls -- and
# therefore the hazard ratios, p-values and FDRs in the CMS-adjusted panel --
# move between runs.
set.seed(42)

# ---- run configuration (the only knobs) -------------------------------------
tcga_dir     <- "./Results_paper/analyses/TCGA_validation/"
for (d in c("Tables", "Plots")) dir.create(paste0(tcga_dir, d), recursive = TRUE, showWarnings = FALSE)
ENDPOINTS    <- c("PFI", "OS")   # survival endpoints to plot; looped over below
SCORE_METHOD <- "ssgsea"         # "ssgsea" (standard) or "gsva"

# =============================================================================
# B. HELPER FUNCTIONS
#    The Cox / plotting helpers operate on the current endpoint's global `sdf`
#    (rebuilt each pass of the ENDPOINT loop) and on the constants in block C.
# =============================================================================

# --- score_sets(): score gene sets across all samples with the chosen method.
#     kcdf = "Gaussian" for GSVA because logCPM is continuous / log-transformed.
score_sets <- function(mat, sets) {
  if (SCORE_METHOD == "ssgsea") {
    param <- ssgseaParam(mat, sets)
  } else if (SCORE_METHOD == "gsva") {
    param <- gsvaParam(mat, sets, kcdf = "Gaussian")
  } else {
    stop("SCORE_METHOD must be 'ssgsea' or 'gsva'")
  }
  gsva(param)
}

# --- sig_from_tt(): pull up- or down-regulated genes (FDR < 0.05) from a limma
#     toptable; direction is the sign of the t-statistic.
sig_from_tt <- function(file, direction = c("up", "down"), fdr = 0.05, symbol_col = "SYMBOL") {
  direction <- match.arg(direction)
  tt <- read_csv(file, show_col_types = FALSE)
  tt <- filter(tt, adj.P.Val < fdr)
  if (direction == "up") {
    tt <- filter(tt, t > 0)      # up-regulated   = positive t
  } else {
    tt <- filter(tt, t < 0)      # down-regulated = negative t
  }
  tt[[symbol_col]]
}

# --- clean_gene_column(): tidy one column of the published-gene-set table
#     (drop NA / blanks, trim whitespace, de-duplicate).
clean_gene_column <- function(x) {
  x <- x[!is.na(x) & x != ""]
  x <- trimws(x)
  unique(x)
}

# --- run_cox(): fit ONE signature (z-scored) under one covariate set and return
#     the hazard ratio, 95% CI and p for the score term (HR is per SD).
run_cox <- function(s, covars, model_label) {
  d <- sdf                                     # work on a local copy
  # Restrict to the rows the model will actually fit BEFORE scaling. coxph drops
  # incomplete cases, so scaling over the full cohort first leaves the fitted SD
  # != 1 and "HR per SD" is only approximate -- which bites in the fully adjusted
  # model, where mRNAsi and purity are missing for some patients.
  vars <- intersect(all.vars(as.formula(paste0("~ ", covars))), colnames(d))
  d <- d[stats::complete.cases(d[, c(s, "time", "event", vars), drop = FALSE]), ,
         drop = FALSE]
  d$score <- as.numeric(scale(d[[s]]))         # z-score -> HR per SD
  form <- as.formula(paste0("Surv(time, event) ~ score + ", covars))
  cox  <- coxph(form, data = d)
  ci   <- summary(cox)$conf.int["score", ]
  tibble(signature = s, model = model_label,
         HR = ci["exp(coef)"], lo = ci["lower .95"], hi = ci["upper .95"],
         p  = summary(cox)$coefficients["score", "Pr(>|z|)"],
         n  = cox$n, nevent = cox$nevent)
}

# --- format_table(): shared formatting for every panel table. Swaps the code
#     name for the figure's display label (keeping the code name as
#     signature_id), flattens the facet class (its embedded newline would become
#     a line break inside a CSV cell) and rounds the estimates.
#     Each panel is its own BH family, which the combined table would otherwise
#     hide, so that is carried in the columns rather than only in a legend:
#     `panel` names the figure panel, `fdr_within_panel` says what the correction
#     ranges over, and `n_tests_in_panel` gives the family size. A reader sorting
#     the combined file by FDR can see the three families are separate.
format_table <- function(res, class_map, panel) {
  res %>%
    mutate(panel = panel,
           signature_id = signature,
           signature = unname(recode(signature, !!!nice_labels)),
           class = str_replace_all(unname(class_map[signature_id]), "\n", " "),
           across(c(HR, lo, hi), ~ round(.x, 3)),
           across(c(p, fdr), ~ signif(.x, 3))) %>%
    dplyr::rename(fdr_within_panel = fdr) %>%
    mutate(n_tests_in_panel = dplyr::n()) %>%
    relocate(panel, signature, class, model, HR, lo, hi, p,
             fdr_within_panel, n_tests_in_panel, n, nevent, signature_id)
}

# --- summary_forest(): forest plot of the summary signatures (panels a/b) under
#     a covariate set; BH-FDR shown on the plot is computed across just these
#     displayed signatures. Also writes the underlying table, named to match the
#     figure: TCGA_summary_<ENDPOINT>_<tag>.csv, where tag carries the panel letter.
#     The formatted table is attached to the returned plot as attr(p, "table"),
#     so the loop can bind the panels into one combined table without refitting.
# level_order: pass the levels from the first panel so both forests use one row
# order and the second can drop its y-axis labels. show_y = FALSE strips them.
summary_forest <- function(covars, title, tag, level_order = NULL, show_y = TRUE) {
  res <- map_dfr(summary_vars, run_cox, covars = covars,
                 model_label = str_remove(tag, "^[a-z]_"))
  res <- mutate(res, fdr = p.adjust(p, "BH"))
  tbl <- format_table(res, summary_class, panel = substr(tag, 1, 1))
  write_csv(tbl, paste0(tcga_dir, "Tables/TCGA_summary_", ENDPOINT, "_", tag, ".csv"))
  res <- res %>%
    mutate(label = str_wrap(recode(signature, !!!nice_labels), 24),
           class = factor(unname(summary_class[signature]), levels = SUMMARY_CLASS_LEVELS),
           label = if (is.null(level_order)) fct_reorder(label, HR)
           else factor(label, levels = level_order))
  p <- ggplot(res, aes(HR, label)) +
    facet_grid(class ~ ., scales = "free_y", space = "free_y") +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, fatten = 2, colour = "grey20") +
    geom_text(aes(x = hi, label = paste0("FDR ", signif(fdr, 2))),
              hjust = -0.1, size = 1.6, colour = "grey30") +
    scale_x_log10(breaks = c(0.75, 1, 1.5), minor_breaks = NULL,
                  expand = expansion(mult = c(0.05, 0.85))) +
    labs(x = paste0("HR per SD (", ENDPOINT, ")"), y = NULL,
         title = str_wrap(title, 24),
         subtitle = "TCGA CRC") +
    blank_theme +
    theme(strip.background = element_rect(fill = "grey95", colour = "black"),
          strip.text.y = element_text(angle = 0, face = "bold", size = 5.5))
  if (!show_y) {
    # Extra left margin: without the y-axis labels the title starts at the panel
    # edge and runs into the cowplot panel letter.
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                   plot.margin = margin(2, 2, 2, 10))
  } else {
    # Strips are shown once, on the right-hand panel only.
    p <- p + theme(strip.background = element_blank(), strip.text.y = element_blank())
  }
  attr(p, "table") <- tbl   # picked up by the combined table below
  p
}

# --- km_ggplot(): tertile Kaplan-Meier curve for one signature (panels d/e). KM
#     is the one place we use a blue/red palette.
km_ggplot <- function(s, title) {
  cuts <- quantile(sdf[[s]], c(0, 1/3, 2/3, 1), na.rm = TRUE)
  d  <- mutate(sdf, grp = cut(.data[[s]], cuts, labels = c("Low", "Mid", "High"),
                              include.lowest = TRUE))
  sf <- survfit(Surv(time, event) ~ grp, data = d)
  sd_test <- survdiff(Surv(time, event) ~ grp, data = d)
  # lower.tail = FALSE keeps precision when separation is strong (1 - pchisq()
  # underflows to 0); df comes from the fit rather than being hardcoded, so a
  # collapsed tertile cannot silently mis-test.
  pv <- pchisq(sd_test$chisq, df = length(sd_test$n) - 1, lower.tail = FALSE)
  # step-function coordinates, forcing every stratum to start at (0, 1)
  kd <- tibble(time = sf$time, surv = sf$surv,
               strata = sub("grp=", "", rep(names(sf$strata), sf$strata)))
  kd <- bind_rows(tibble(time = 0, surv = 1, strata = c("Low", "Mid", "High")), kd) %>%
    mutate(strata = factor(strata, levels = c("Low", "Mid", "High"))) %>%
    arrange(strata, time)
  ggplot(kd, aes(time, surv, colour = strata)) +
    geom_step(linewidth = 0.5) +
    scale_colour_manual(values = c(Low = "#4575b4", Mid = "grey60", High = "#d73027")) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = paste0(ENDPOINT, " time (months)"), y = "Survival probability", colour = NULL,
         title = title, subtitle = paste0("log-rank p = ", signif(pv, 2))) +
    blank_theme +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1), legend.key.size = unit(3, "mm"))
}

# --- corr_scatter(): scatter of the epithelial granulocyte response against one
#     of the Gut Cell Atlas reversion indices, annotated with the Pearson r
#     (panels f/g). Both axes are up-minus-down composites, z(up) - z(down),
#     which the axis labels state.
corr_scatter <- function(yvar, ylab) {
  r <- round(cor(sdf$Granulocyte_inflammation, sdf[[yvar]], use = "complete.obs"), 2)
  ggplot(sdf, aes(Granulocyte_inflammation, .data[[yvar]])) +
    geom_point(size = 0.5, alpha = 0.5, colour = "grey40") +
    geom_smooth(method = "lm", se = TRUE, colour = "#e08214", fill = "#e0821455", linewidth = 0.6) +
    labs(x = str_wrap("Epithelial response to granulocyte, up-down", 30) %>%
           paste0("\nssGSEA index, z(up) - z(down)"),
         y = paste0(str_wrap(ylab, 26), "\nssGSEA index, z(up) - z(down)"),
         title = str_wrap(paste0("Granulocyte response vs ", ylab), 30),
         subtitle = paste0("Pearson r = ", r)) +
    blank_theme + theme(aspect.ratio = 1)
}

# =============================================================================
# C. CONSTANTS: covariate sets, displayed signatures, plot labels
# =============================================================================
covars_adj       <- "age + sex + stage_grp + location + MSI_grp"                          # panel a
framework_covars <- "age + sex + stage_grp + location + MSI_grp + CMS + mRNAsi + purity"  # panel b

# Signatures shown in the forest panels (a/b)
# Grouped as in Figure 2: the four Gut Cell Atlas signatures, the Pelka
# cell-type marker sets, then the two epithelial response indices. The combined
# up-minus-down reversion indices (Fetal_reversion, Stem_reversion) are no longer
# displayed -- the four signatures are shown directly instead. They are still
# computed, since the KM and scatter panels use the granulocyte and TLS response
# indices.
# Newline before the bracket so the facet strips wrap onto two short lines
# instead of one long one, which was eating panel width.
SUMMARY_CLASS_LEVELS <- c("Epithelial response", "Cell type\n(Pelka)")

# Panel c is a separate analysis over the stem/foetal programmes, with its own
# multiple-testing correction. The four derived signatures are shown there, so
# they are left out here and the BH correction in a/b runs across these six only.
summary_vars <- c("Granulocyte_inflammation", "TLS_reversion",
                  "Neutrophil_markers", "CD4_markers",
                  make.names("cE09 (Best4)"), make.names("cE07 (Goblet/Enterocyte)"))

summary_class <- c(
  Neutrophil_markers = "Cell type\n(Pelka)",   CD4_markers = "Cell type\n(Pelka)",
  Granulocyte_inflammation = "Epithelial response",
  TLS_reversion            = "Epithelial response")
summary_class[make.names("cE07 (Goblet/Enterocyte)")] <- "Cell type\n(Pelka)"
summary_class[make.names("cE09 (Best4)")]             <- "Cell type\n(Pelka)"

# Stem / foetal programmes shown in panel c, grouped by class.
# The "_down" halves are adult / differentiated counterparts, not foetal or CBC
# programmes, so they get their own class -- colouring Fetal_down as foetal and
# Stem_down as stem worked against the point the panel is making.
stem_sets  <- c("Moorman_Fetal", "Mzoughi_OnF", "Fetal_up",                 # foetal / oncofoetal
                "Vasquez_RSC", "Regenerative_stem",                         # revival / regenerative
                "CBC_stem", "Stem_up",                                      # canonical CBC / LGR5
                "Fetal_down", "Stem_down")                                  # adult / differentiated
stem_class <- c(Moorman_Fetal = "Fetal / oncofetal", Mzoughi_OnF = "Fetal / oncofetal",
                Fetal_up = "Fetal / oncofetal",
                Vasquez_RSC = "Revival / regenerative", Regenerative_stem = "Revival / regenerative",
                CBC_stem = "Adult / LGR5 stem", Stem_up = "Adult / LGR5 stem",
                Fetal_down = "Adult / differentiated", Stem_down = "Adult / differentiated")
stem_pal   <- c("Fetal / oncofetal" = "#e08214", "Revival / regenerative" = "#8073ac",
                "Adult / LGR5 stem" = "grey45", "Adult / differentiated" = "#35978f")

# Reader-friendly display names (code name -> label used on the plots)
nice_labels <- c(
  Granulocyte_inflammation      = "Epithelial response to granulocyte, up-down",
  Granulocyte_inflammation_up   = "Epithelial response to granulocyte, up",
  Granulocyte_inflammation_down = "Epithelial response to granulocyte, down",
  TLS_sig_epi_up                = "Epithelial response to TLS, up",
  TLS_sig_epi_down              = "Epithelial response to TLS, down",
  Fetal_reversion          = "Fetal enterocyte, up-down",
  Stem_reversion           = "Adult intestinal stem cell, up-down",
  TLS_reversion            = "Epithelial response to TLS, up-down",
  # Named as in Figure 2
  Fetal_up                 = "Fetal enterocyte",
  Fetal_down               = "Adult enterocyte",
  Stem_up                  = "Adult intestinal stem cell",
  Stem_down                = "Adult enterocyte differentiation",
  Neutrophil_markers       = "cM10 (Granulocyte)",         # Pelka name
  CD4_markers              = "cTNI02 (CD4+ IL7R+SELL+)",   # Pelka name
  Moorman_Fetal            = "Fetal (Moorman)",
  Mzoughi_OnF              = "Oncofetal (Mzoughi)",
  Vasquez_RSC              = "Revival SC (Vasquez)",
  Regenerative_stem        = "Regenerative stem",
  CBC_stem                 = "CBC / LGR5 stem")
# Pelka low-level cell types shown in the forest panels (safe names as keys)
nice_labels[make.names("cE07 (Goblet/Enterocyte)")] <- "cE07 (Goblet/Enterocyte)"
nice_labels[make.names("cE09 (Best4)")]             <- "cE09 (Best4)"

# =============================================================================
# D. LOAD DATA + BUILD + SCORE SIGNATURES  (endpoint-invariant; done once)
# =============================================================================
dat    <- qread(paste0(tcga_dir, "TCGA_CRC_expr_clin.qs"))
logCPM <- dat$logCPM   # genes x patients, log2 CPM
meta   <- dat$meta     # one row per patient: survival, stage, MSI, ...

# low-level marker table: the two displayed cell types (cE07, cE09) plus the
# marker controls (cM10 granulocyte, cTNI02 CD4) shown in the forest panels.
lowlevel <- read_csv("./Results_paper/analyses/MMR_atlas_lowlevel_markers/Lowlevel_celltype_markers_pseudobulk.csv")
granulo <- filter(lowlevel, cell_type == "cM10 (Granulocyte)")
cd4     <- filter(lowlevel, cell_type == "cTNI02 (CD4+ IL7R+SELL+)")
cell_shown <- list(
  `cE07 (Goblet/Enterocyte)` = filter(lowlevel, cell_type == "cE07 (Goblet/Enterocyte)")$gene,
  `cE09 (Best4)`             = filter(lowlevel, cell_type == "cE09 (Best4)")$gene)
names(cell_shown) <- make.names(names(cell_shown))   # formula-safe names for coxph

# atlas DE toptables + foetal/stem GMT (the signature building blocks)
neu_epi <- "./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Epi:log2_granulo.csv"
tls_epi <- "./Results_paper/analyses/MMR_atlas_TLS_numeric/toptables/Epi:log2_cTNI02.csv"
gmt <- quiet(GSA.read.gmt(file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt")))
gs  <- setNames(gmt$genesets, gmt$geneset.names)

# building blocks pooled into the directional indices below
blocks <- list(
  Granulocyte_inflammation_up   = sig_from_tt(neu_epi, "up"),
  Granulocyte_inflammation_down = sig_from_tt(neu_epi, "down"),
  Fetal_up = gs$Fetal_up, Fetal_down = gs$Fetal_down,
  Stem_up  = gs$Stem_up,  Stem_down  = gs$Stem_down,
  TLS_sig_epi_up   = sig_from_tt(tls_epi, "up"),
  TLS_sig_epi_down = sig_from_tt(tls_epi, "down"))

# published stem/foetal reference sets for panel c (human only)
published <- read_csv(file.path(dirname(MSIGDB_DIR), "Publsihed gene sets.csv"),
                      show_col_types = FALSE) %>%
  dplyr::rename(Merlos_Suarez_ISC = `Merlos-Suarez ISC`, Mzoughi_OnF = `Mzoughi (OnF)`,
                Vasquez_RSC = `Vasquez RSC`, Moorman_Fetal = Ganesh_trim1_vs_trim2) %>%
  # Merlos-Suarez dropped, as in Figure 2. ssGSEA scores each signature
  # independently, so removing it leaves every other score unchanged.
  dplyr::select(Mzoughi_OnF, Vasquez_RSC, Moorman_Fetal)
published <- lapply(published, clean_gene_column)

# curated stem programmes for panel c
curated <- list(
  Regenerative_stem = c("ANXA1","TIMP2","CLU","IL1RN","ANXA5","ARL4C","CNN2","CXCL16",
                        "EFEMP1","FLNA","GLIPR1","ICAM1","LAPTM5","PDZK1IP1","PLAUR","PLK2",
                        "PMEPA1","RBMS1","S100A4","TSPAN4","TUBB6","VAMP5","WFDC2"),
  CBC_stem = c("OLFM4","ASCL2","EPHB2","EPHB3","LGR5","MEX3A","SLCO3A1","SMOC2","PROM1"))

# marker controls shown in the forest panels
controls <- list(Neutrophil_markers = granulo$gene, CD4_markers = cd4$gene)

# combine, restrict to genes present in the matrix, sanity-check, then score once
signatures <- c(blocks, published, curated, controls, cell_shown)
signatures <- lapply(signatures, intersect, rownames(logCPM))
print(sapply(signatures, length))   # sanity: no signature should be near-empty
scores <- score_sets(logCPM, signatures)   # signatures x patients

# ---- directional indices: pool coherent up/down halves into one score --------
#      (high = more of the programme). Built HERE, on the full scored cohort,
#      rather than inside the endpoint loop: `sdf` is filtered on non-missing
#      follow-up, PFI and OS drop different patients, and scaling within the loop
#      would give the same patient different index values on the two passes --
#      and so different Pearson r on the scatter panels for the same analysis.
#      run_cox() rescales within each fitted model, so HR-per-SD is unaffected.
score_df <- as.data.frame(t(scores)) %>%
  rownames_to_column("patient") %>%
  mutate(Granulocyte_inflammation = as.numeric(scale(Granulocyte_inflammation_up) -
                                                 scale(Granulocyte_inflammation_down)),
         Fetal_reversion = as.numeric(scale(Fetal_up)       - scale(Fetal_down)),
         Stem_reversion  = as.numeric(scale(Stem_up)        - scale(Stem_down)),
         TLS_reversion   = as.numeric(scale(TLS_sig_epi_up) - scale(TLS_sig_epi_down)))

# framework covariates for panel b: CMS (CMScaller), mRNAsi (Malta 2018), purity
# (ABSOLUTE). All patient-level and endpoint-invariant, so build once. Seeded
# immediately before the call so the CMS assignment is reproducible.
set.seed(42)
cms_res <- CMScaller(emat = logCPM, RNAseq = FALSE, rowNames = "symbol", doPlot = FALSE)
cms <- setNames(as.character(cms_res$prediction), rownames(cms_res))

mrnasi <- readxl::read_excel(paste0(tcga_dir, "mmc1.xlsx"), sheet = "StemnessScores_RNAexp") %>%
  filter(cancer.type %in% c("COAD", "READ"), substr(TCGAlong.id, 14, 15) == "01") %>%
  transmute(patient = substr(TCGAlong.id, 1, 12), mRNAsi = as.numeric(mRNAsi)) %>%
  distinct(patient, .keep_all = TRUE)
mrnasi <- setNames(mrnasi$mRNAsi, mrnasi$patient)   # named vector: patient -> mRNAsi

purity <- read_tsv(paste0(tcga_dir, "tcga_purity.tsv"), show_col_types = FALSE) %>%
  filter(substr(array, 14, 15) == "01") %>%
  transmute(patient = substr(array, 1, 12), purity = as.numeric(purity)) %>%
  filter(!is.na(purity)) %>% distinct(patient, .keep_all = TRUE)
purity <- setNames(purity$purity, purity$patient)   # named vector: patient -> purity

# =============================================================================
# E. ENDPOINT LOOP: build the six panels + assemble the figure, for PFI then OS
# =============================================================================
for (ENDPOINT in ENDPOINTS) {
  
  # ---- E1. assemble the per-patient survival + score table for this endpoint ---
  #          Scores and directional indices are precomputed in block D.
  sdf <- meta %>%
    left_join(score_df, by = "patient") %>%
    mutate(time  = .data[[paste0(ENDPOINT, ".time")]],
           event = .data[[ENDPOINT]],
           sex = factor(sex), location = factor(location), MSI_grp = factor(MSI_grp)) %>%
    filter(!is.na(time), !is.na(event), time > 0)
  
  # ---- E2. attach the (precomputed, endpoint-invariant) framework covariates ----
  sdf$CMS    <- factor(cms[sdf$patient])
  sdf$mRNAsi <- as.numeric(mrnasi[sdf$patient])
  sdf$purity <- as.numeric(purity[sdf$patient])
  
  # ---- E3. panels a/b: adjusted + fully-adjusted forests ------------------------
  #          Tags carry the panel letter so the tables match the figure panels.
  forest_adj  <- summary_forest(covars_adj,       "Adjusted (age, sex, stage, location, MSI)",
                                "a_adjusted")
  forest_full <- summary_forest(framework_covars, "Fully adjusted (+ CMS + mRNAsi + purity)",
                                "b_fully_adjusted",
                                level_order = levels(forest_adj$data$label),
                                show_y = FALSE)
  
  # ---- E4. panel c: stem/foetal dissociation (published + curated sets, by class)
  #          Descriptive HRs under the same covariate set as panel a (age, sex,
  #          stage, location, MSI): risk is foetal/oncofoetal-specific.
  # Panel c is its own analysis: BH is applied across these stem/foetal
  # programmes only, independently of the correction in panels a/b.
  stem_res <- map_dfr(stem_sets, run_cox, covars = covars_adj, model_label = "adjusted") %>%
    mutate(fdr = p.adjust(p, "BH"))
  stem_tbl <- format_table(stem_res, stem_class, panel = "c")
  write_csv(stem_tbl, paste0(tcga_dir, "Tables/TCGA_summary_", ENDPOINT, "_c_stem_foetal.csv"))
  
  # ---- combined table: every fitted result on the figure, one row per model x
  #      signature, keyed by panel. The per-panel CSVs above are subsets of this.
  #      FDRs are carried over unchanged: fdr_within_panel / n_tests_in_panel say
  #      so in the column names, so binding the panels cannot be read as one
  #      correction across all 21 tests.
  bind_rows(attr(forest_adj, "table"), attr(forest_full, "table"), stem_tbl) %>%
    write_csv(paste0(tcga_dir, "Tables/TCGA_summary_", ENDPOINT, "_all_panels.csv"))
  
  stem_panel <- stem_res %>%
    mutate(class = factor(stem_class[signature], levels = names(stem_pal)),
           label = recode(signature, !!!nice_labels), label = fct_reorder(label, HR)) %>%
    ggplot(aes(HR, label, colour = class)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, fatten = 2) +
    geom_text(aes(x = hi, label = paste0("FDR ", signif(fdr, 2))),
              hjust = -0.1, size = 1.6, colour = "grey30", show.legend = FALSE) +
    scale_colour_manual(values = stem_pal) +
    scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5), minor_breaks = NULL,
                  expand = expansion(mult = c(0.05, 0.85))) +
    labs(x = paste0("HR per SD (", ENDPOINT, ", adj.)"), y = NULL, colour = NULL,
         title = "Stem / fetal programs") +
    guides(colour = guide_legend(nrow = 4)) +
    blank_theme + theme(legend.position = "bottom", legend.key.size = unit(2.5, "mm"),
                        legend.text = element_text(size = 5.5),
                        plot.title = element_text(size = 8))
  
  # ---- E5. panels f/g: granulocyte response vs foetal and vs stem reversion ------
  corr_fetal <- corr_scatter("Fetal_reversion", nice_labels[["Fetal_reversion"]])
  corr_stem  <- corr_scatter("Stem_reversion",  nice_labels[["Stem_reversion"]])
  
  # ---- E6. assemble the 180 mm summary figure -----------------------------------
  # a forest_adj | b forest_full | c stem/foetal ; d TLS KM | e granulocyte KM ;
  # f granulo-vs-foetal | g granulo-vs-stem
  # Align f and g to each other first: aspect.ratio = 1 sizes each panel inside
  # whatever the axis labels leave, and their labels wrap to different numbers of
  # lines, so without this the two squares come out different sizes.
  fg <- plot_grid(corr_fetal, corr_stem, ncol = 2, align = "hv", axis = "tblr",
                  labels = c("f", "g"), label_size = 7)
  # a | b | c across the top; the KM pair, then the two scatters
  # a and b aligned to each other so their plotting areas match: a carries the
  # row labels for both, so without this its panel is narrower by the label
  # width. c is a separate analysis and is left to size itself.
  ab <- plot_grid(forest_adj, forest_full, ncol = 2, align = "h", axis = "tb",
                  labels = c("a", "b"), label_size = 7, rel_widths = c(1.45, 1))
  top <- plot_grid(ab, stem_panel, ncol = 2,
                   labels = c("", "c"), label_size = 7,
                   rel_widths = c(2.45, 1.35))
  summary_fig <- plot_grid(
    top,
    plot_grid(NULL,
              km_ggplot("TLS_reversion", nice_labels[["TLS_reversion"]]),
              km_ggplot("Granulocyte_inflammation", nice_labels[["Granulocyte_inflammation"]]),
              NULL,
              labels = c("", "d", "e", ""), label_size = 7, ncol = 4,
              rel_widths = c(0.12, 1, 1, 0.12)),
    fg,
    ncol = 1, rel_heights = c(1.15, 1, 1))
  ggsave(paste0(tcga_dir, "Plots/TCGA_summary_", ENDPOINT, ".pdf"),
         summary_fig, width = 180, height = 235, units = "mm")
  
  message("Done. Figure TCGA_summary_", ENDPOINT, ".pdf ; panel tables ",
          "TCGA_summary_", ENDPOINT, "_[a-c]_*.csv and _all_panels.csv in ",
          tcga_dir, "Tables/")
}   # ---- end ENDPOINT loop (PFI, OS) ----

# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()