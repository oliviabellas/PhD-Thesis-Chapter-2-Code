# ============================================================
# NORMALITY / RESIDUAL DIAGNOSTICS
# BDNF + FINAL 24 METABOLITES
# ============================================================

library(dplyr)
library(lme4)
library(lmerTest)

# ------------------------------------------------------------
# 1. BDNF
# ------------------------------------------------------------

# Uses the same df_bdnf and model_bdnf created in your
# final BDNF longitudinal analysis

bdnf_residuals <- residuals(model_bdnf)

bdnf_normality <- data.frame(
  Outcome = "BDNF_pro",
  Scale = "log10",
  N_residuals = length(bdnf_residuals),
  Shapiro_W = unname(shapiro.test(bdnf_residuals)$statistic),
  Shapiro_p = shapiro.test(bdnf_residuals)$p.value
)

print(bdnf_normality)


# ------------------------------------------------------------
# 2. FINAL 24 METABOLITES
# ------------------------------------------------------------

metabolites_24 <- c(
  "2AG",
  "AEA",
  "AA",
  "EA",
  "Glycerol",
  "2-Monolinolein",
  "Linoleic_acid",
  "alpha-Linolenic Acid",
  "Docosahexaenoic Acid",
  "Oleic acid",
  "Palmitoleic acid",
  "9-HpODE",
  "12_13-DiHOME",
  "9_10-dihydroxy-12Z-octadecenoic acid",
  "12_13Ep-9-KODE",
  "13-oxotrideca-9_11-dienoic acid",
  "Glycerophospho-N-palmitoyl ethanolamine",
  "2-arachidonyl-sn-glycero-3-phosphoethanolamine",
  "1-linoleoyl-sn-glycero-3-phosphoethanolamine",
  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC",
  "lysophosphatidylethanolamine",
  "Sphingosine-1-phosphate_d16_1",
  "Sphingosine 1-phosphate",
  "sphinganine 1-phosphate"
)

metabolite_labels <- c(
  "2AG" = "2-AG",
  "AEA" = "AEA",
  "AA" = "AA",
  "EA" = "EA",
  "Glycerol" = "GLY",
  "2-Monolinolein" = "2-LG",
  "Linoleic_acid" = "LA",
  "alpha-Linolenic Acid" = "ALA",
  "Docosahexaenoic Acid" = "DHA",
  "Oleic acid" = "OA",
  "Palmitoleic acid" = "POA",
  "9-HpODE" = "9-HpODE",
  "12_13-DiHOME" = "12,13-DiHOME",
  "9_10-dihydroxy-12Z-octadecenoic acid" = "9,10-DiHOME",
  "12_13Ep-9-KODE" = "12,13-Ep-9-KODE",
  "13-oxotrideca-9_11-dienoic acid" = "13-oxoTDA",
  "Glycerophospho-N-palmitoyl ethanolamine" = "GP-PEA",
  "2-arachidonyl-sn-glycero-3-phosphoethanolamine" = "LPE (20:4)",
  "1-linoleoyl-sn-glycero-3-phosphoethanolamine" = "LPE (18:2)",
  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC" = "LPC (18:2)",
  "lysophosphatidylethanolamine" = "LPE",
  "Sphingosine-1-phosphate_d16_1" = "S1P (d16:1)",
  "Sphingosine 1-phosphate" = "S1P",
  "sphinganine 1-phosphate" = "Sa1P"
)

normality_results <- list()
diagnostic_models <- list()

for(met in metabolites_24) {

  df_model <- df_long %>%
    filter(
      !is.na(ID),
      !is.na(Timepoint),
      !is.na(Age),
      !is.na(Baseline_BMI),
      !is.na(.data[[met]]),
      is.finite(as.numeric(.data[[met]])),
      as.numeric(.data[[met]]) > 0
    ) %>%
    mutate(
      log_metabolite = log(as.numeric(.data[[met]]))
    ) %>%
    droplevels()

  fit <- lmer(
    log_metabolite ~
      Timepoint +
      Age +
      Baseline_BMI +
      (1 | ID),
    data = df_model,
    REML = FALSE
  )

  diagnostic_models[[met]] <- fit

  res <- residuals(fit)
  sw <- shapiro.test(res)

  normality_results[[met]] <- data.frame(
    Metabolite = unname(metabolite_labels[met]),
    Raw_name = met,
    Scale = "natural log",
    N_residuals = length(res),
    Shapiro_W = unname(sw$statistic),
    Shapiro_p = sw$p.value
  )
}

normality_results <- bind_rows(normality_results)

normality_results <- bind_rows(
  bdnf_normality %>%
    rename(Metabolite = Outcome) %>%
    mutate(Raw_name = "BDNF_pro") %>%
    select(
      Metabolite,
      Raw_name,
      Scale,
      N_residuals,
      Shapiro_W,
      Shapiro_p
    ),
  normality_results
)

print(normality_results)
