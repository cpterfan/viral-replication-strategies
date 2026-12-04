#!/usr/bin/env Rscript
# =============================================================================
# Predicted viral lifestyle abundance in IBD cohorts
# =============================================================================

# Requirements
#   R >= 4.1, 
#   tidyverse, 
#   cowplot
# =============================================================================

# ---- CONFIGURATION ----------------------------------------------------------

data_dir <- "input/directory"
out_dir  <- "output/directory"

paths <- list(
  norman_tpm = file.path(data_dir, "jason_norman_tpms.tsv"),
  replidec   = file.path(data_dir, "gpd_replidec_prediction.tsv"),
  hill_long  = file.path(data_dir, "colin_hill_tpms_long_format.csv")
)

# TPM values sum to 1e6 per sample, so percent = TPM / 1e6 * 100 = TPM / 1e4.
TPM_TO_PERCENT <- 1e4

GROUP_LEVELS <- c("Control", "CD", "UC")  # plotting order, left to right

GROUP_COLORS <- c(Control = "#60A6D9",
                  CD      = "#D98A00",
                  UC      = "#80AC7B")

SUMMARY_COLOR <- "#212f3d"  # mean and error bar colour
JITTER_SEED   <- 42         # makes the jitter positions reproducible

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# ---- FUNCTIONS: DATA PREPARATION --------------------------------------------

#' Assign a disease group to sample names.
#'
#' @param sample_names Character vector of sample names.
#' @return Character vector: "Control", "CD" or "UC" (NA if no pattern matches).
assign_group <- function(sample_names) {
  case_when(
    str_detect(sample_names, "_HH_") ~ "Control",
    str_detect(sample_names, "_CD_") ~ "CD",
    str_detect(sample_names, "_UC_") ~ "UC",
    TRUE                             ~ NA_character_
  )
}

#' Sum contig-level TPM within each predicted lifestyle for one Norman cohort.
#'
#' Only contigs with a lifestyle prediction are kept.
#'
#' @param tpm     Data frame: `ID` plus one TPM column per sample.
#' @param labels  Data frame with unique `ID` and `final_label`.
#' @param cohort  "UK" (columns starting with `UK_`) or "US" (all other samples).
#' @return Wide data frame: one row per `final_label`, one column per sample.
sum_tpm_by_lifestyle <- function(tpm, labels, cohort = c("UK", "US")) {
  cohort <- match.arg(cohort)
  
  sample_cols <- setdiff(names(tpm), "ID")
  is_uk       <- str_starts(sample_cols, "UK_")
  sample_cols <- if (cohort == "UK") sample_cols[is_uk] else sample_cols[!is_uk]
  
  tpm %>%
    select(ID, all_of(sample_cols)) %>%
    inner_join(labels, by = "ID") %>%
    group_by(final_label) %>%
    summarise(across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)),
              .groups = "drop")
}

#' Reshape summed Norman data to long format and annotate disease group.
#'
#' @param summed Output of `sum_tpm_by_lifestyle()`.
#' @return Long data frame with `final_label`, `Sample`, `tpm`, `status`
#'   (factor: Control/CD/UC) and `percentage`.
to_long <- function(summed) {
  long <- summed %>%
    pivot_longer(-final_label, names_to = "Sample", values_to = "tpm") %>%
    mutate(status     = assign_group(Sample),
           percentage = tpm / TPM_TO_PERCENT)
  
  stopifnot("Some samples could not be assigned to CD/UC/Control" =
              !anyNA(long$status))
  
  long %>% mutate(status = factor(status, levels = GROUP_LEVELS))
}


# ---- FUNCTIONS: STATISTICS --------------------------------------------------

#' Wilcoxon rank-sum test of one disease group against controls.
#'
#' @param disease_vals Numeric vector (CD or UC).
#' @param control_vals Numeric vector (controls).
#' @return Tibble with `p` and rank-biserial `effect` (NA if the test fails).
wilcoxon_vs_control <- function(disease_vals, control_vals) {
  wt <- tryCatch(
    suppressWarnings(wilcox.test(disease_vals, control_vals, exact = FALSE)),
    error = function(e) NULL
  )
  if (is.null(wt)) return(tibble(p = NA_real_, effect = NA_real_))
  
  tibble(
    p      = wt$p.value,
    effect = unname(2 * wt$statistic /
                      (length(disease_vals) * length(control_vals)) - 1)
  )
}

#' Test CD and UC against controls within every lifestyle group.
#'
#' @param long_df Long data frame with `final_label`, `status`, `tpm`.
#' @return One row per `final_label`: medians (TPM), p-values, effect sizes.
#'   No multiple-testing correction is applied here (see `add_fdr()`).
test_all_lifestyles <- function(long_df) {
  long_df %>%
    group_by(final_label) %>%
    group_modify(function(d, key) {
      ctrl <- d$tpm[d$status == "Control"]
      uc   <- d$tpm[d$status == "UC"]
      cd   <- d$tpm[d$status == "CD"]
      res_uc <- wilcoxon_vs_control(uc, ctrl)
      res_cd <- wilcoxon_vs_control(cd, ctrl)
      
      tibble(
        Median_Control = median(ctrl, na.rm = TRUE),
        Median_UC      = median(uc,   na.rm = TRUE),
        Median_CD      = median(cd,   na.rm = TRUE),
        P_Value_UC     = res_uc$p,
        P_Value_CD     = res_cd$p,
        EffectSize_UC  = res_uc$effect,
        EffectSize_CD  = res_cd$effect
      )
    }) %>%
    ungroup()
}

#' Benjamini-Hochberg correction across all rows of `res`.
add_fdr <- function(res) {
  res %>%
    mutate(FDR_UC = p.adjust(P_Value_UC, method = "BH"),
           FDR_CD = p.adjust(P_Value_CD, method = "BH"))
}

#' Round all numeric columns (done last so FDR uses unrounded p-values).
round_results <- function(res, digits = 4) {
  mutate(res, across(where(is.numeric), ~ round(.x, digits)))
}


# ---- FUNCTIONS: PLOTTING ----------------------------------------------------

theme_ibd <- theme_classic(base_size = 14) +
  theme(
    strip.text       = element_text(face = "bold", size = 14),
    strip.background = element_blank(),
    axis.title       = element_text(size = 13),
    axis.text        = element_text(size = 12),
    axis.text.x      = element_text(angle = 90),
    panel.spacing    = unit(2, "lines"),
    legend.position  = "none"
  )

#' Jitter plot of relative abundance, one facet per lifestyle group.
#'
#' Points are samples; the large dot and error bar show mean +/- s.e.
#'
#' @param long_df       Long data frame with `status`, `percentage`, `final_label`.
#' @param x_label       X-axis title (cohort description).
#' @param control_label Tick label for the control group.
plot_abundance <- function(long_df, x_label, control_label = "Non-IBD") {
  ggplot(long_df, aes(x = status, y = percentage, color = status)) +
    geom_jitter(position = position_jitter(width = 0.15, seed = JITTER_SEED),
                size = 2, alpha = 0.6) +
    stat_summary(fun = mean, geom = "point",
                 size = 4, shape = 21, fill = SUMMARY_COLOR, color = SUMMARY_COLOR) +
    stat_summary(fun.data = mean_se, geom = "errorbar",
                 width = 0.2, linewidth = 1, color = SUMMARY_COLOR) +
    facet_wrap(~ final_label, scales = "free_y", nrow = 1) +
    scale_color_manual(values = GROUP_COLORS) +
    scale_x_discrete(labels = c(Control = control_label,
                                CD      = "Crohn's disease",
                                UC      = "Ulcerative colitis")) +
    labs(x = x_label, y = "Relative Abundance (%)") +
    theme_ibd
}


# ---- LOAD DATA --------------------------------------------------------------

norman_tpm <- read_tsv(paths$norman_tpm, show_col_types = FALSE)

lifestyle_labels <- read_tsv(paths$replidec, show_col_types = FALSE) %>%
  select(ID, final_label) %>%
  filter(!is.na(final_label))
stopifnot("Duplicated IDs in the lifestyle predictions" =
            !anyDuplicated(lifestyle_labels$ID))

stockdale_long <- read_csv(paths$hill_long, show_col_types = FALSE) %>%
  rename(final_label = group) %>%
  mutate(status     = factor(recode(status, Healthy = "Control"),
                             levels = GROUP_LEVELS),
         percentage = tpm / TPM_TO_PERCENT)


# ---- PREPARE NORMAN COHORTS -------------------------------------------------

norman_uk_long <- norman_tpm %>%
  sum_tpm_by_lifestyle(lifestyle_labels, "UK") %>%
  to_long()

norman_us_long <- norman_tpm %>%
  sum_tpm_by_lifestyle(lifestyle_labels, "US") %>%
  to_long()


# ---- FIGURES ----------------------------------------------------------------

plot_norman_us <- plot_abundance(
  norman_us_long, "Disease Type (Norman et al. study US samples)", "Non-IBD")

plot_norman_uk <- plot_abundance(
  norman_uk_long, "Disease Type (Norman et al. study UK samples)", "Household Control")

plot_stockdale <- plot_abundance(
  stockdale_long, "Disease Type (Stockdale et al. study)", "Non-IBD")

plot_merged <- plot_grid(plot_norman_us, plot_norman_uk, plot_stockdale,
                         ncol = 3, labels = "AUTO")

save_pdf <- function(plot, file, width = 5.5, height = 5) {
  ggsave(file.path(out_dir, file), plot = plot,
         width = width, height = height, units = "in")
}

save_pdf(plot_norman_uk, "jitter_norman_uk.pdf")
save_pdf(plot_norman_us, "jitter_norman_us.pdf")
save_pdf(plot_stockdale, "jitter_stockdale.pdf")
save_pdf(plot_merged,    "jitter_merged.pdf", width = 15.5)


# ---- STATISTICS -------------------------------------------------------------

# Norman: UK and US tested separately, FDR pooled over both cohorts.
norman_stats <- bind_rows(
  UK = test_all_lifestyles(norman_uk_long),
  US = test_all_lifestyles(norman_us_long),
  .id = "Cohort"
) %>%
  add_fdr() %>%
  round_results()

# Stockdale: FDR over the lifestyle groups of this cohort.
stockdale_stats <- test_all_lifestyles(stockdale_long) %>%
  add_fdr() %>%
  round_results()

write_tsv(norman_stats,    file.path(out_dir, "norman_statistics.tsv"))
write_tsv(stockdale_stats, file.path(out_dir, "stockdale_statistics.tsv"))

print(norman_stats)
print(stockdale_stats)
