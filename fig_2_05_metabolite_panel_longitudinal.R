# ============================================================
# FINAL 24-METABOLITE PANEL
# LOG-TRANSFORMED LONGITUDINAL ANALYSIS
#
# MODEL:
#   log(Metabolite) ~
#     Timepoint +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# MULTIPLE TESTING:
#
# Overall Timepoint effects:
#   BH correction across all 24 metabolites
#
# Planned pairwise comparisons:
#   T1 vs T0
#   T2 vs T0
#   T3 vs T0
#
#   Holm correction across the 3 comparisons
#   WITHIN each metabolite
#
# COVARIATES:
#   Age
#   Baseline BMI
#
#   Nominal p-values retained
#   BH correction additionally calculated separately across:
#     - 24 Age tests
#     - 24 Baseline BMI tests
#
# MODEL ESTIMATION:
#   REML = FALSE
#
# OUTPUT:
#   24_metabolite_LOG_longitudinal_analysis_HOLM_pairwise.xlsx
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(openxlsx)


# ============================================================
# 1. PREPARE VARIABLES
# ============================================================

df_long <- df %>%

  dplyr::mutate(

    ID =
      factor(ID),

    Timepoint =
      factor(
        as.character(Timepoint),
        levels = c(
          "T0",
          "T1",
          "T2",
          "T3"
        )
      ),

    Age =
      as.numeric(Age),

    Baseline_BMI =
      as.numeric(Baseline_BMI)

  )


# ============================================================
# 2. FINAL 24 METABOLITES
# Exact column names in df
# ============================================================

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


stopifnot(
  length(metabolites_24) == 24
)


# ============================================================
# 3. DISPLAY LABELS
# ============================================================

metabolite_labels <- c(

  "2AG" =
    "2-AG",

  "AEA" =
    "AEA",

  "AA" =
    "AA",

  "EA" =
    "EA",

  "Glycerol" =
    "GLY",

  "2-Monolinolein" =
    "2-LG",

  "Linoleic_acid" =
    "LA",

  "alpha-Linolenic Acid" =
    "ALA",

  "Docosahexaenoic Acid" =
    "DHA",

  "Oleic acid" =
    "OA",

  "Palmitoleic acid" =
    "POA",

  "9-HpODE" =
    "9-HpODE",

  "12_13-DiHOME" =
    "12,13-DiHOME",

  "9_10-dihydroxy-12Z-octadecenoic acid" =
    "9,10-DiHOME",

  "12_13Ep-9-KODE" =
    "12,13-Ep-9-KODE",

  "13-oxotrideca-9_11-dienoic acid" =
    "13-oxoTDA",

  "Glycerophospho-N-palmitoyl ethanolamine" =
    "GP-PEA",

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine" =
    "LPE (20:4)",

  "1-linoleoyl-sn-glycero-3-phosphoethanolamine" =
    "LPE (18:2)",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC" =
    "LPC (18:2)",

  "lysophosphatidylethanolamine" =
    "LPE",

  "Sphingosine-1-phosphate_d16_1" =
    "S1P (d16:1)",

  "Sphingosine 1-phosphate" =
    "S1P",

  "sphinganine 1-phosphate" =
    "Sa1P"

)


# ============================================================
# 4. CHECK THAT ALL METABOLITES EXIST
# ============================================================

missing_metabolites <- setdiff(
  metabolites_24,
  names(df_long)
)


if(length(missing_metabolites) > 0) {

  cat(
    "\nMissing metabolite columns:\n"
  )

  print(
    missing_metabolites
  )

  stop(
    "Analysis stopped because one or more metabolite columns are missing."
  )

}


cat(
  "\nAll 24 metabolites found.\n"
)


# ============================================================
# 5. CHECK ZERO / NEGATIVE VALUES
# ============================================================

log_check <- data.frame(

  Metabolite =
    metabolites_24,

  Label =
    unname(
      metabolite_labels[
        metabolites_24
      ]
    ),

  Minimum =
    sapply(

      metabolites_24,

      function(met) {

        x <- suppressWarnings(
          as.numeric(
            df_long[[met]]
          )
        )

        if(all(is.na(x))) {

          NA_real_

        } else {

          min(
            x,
            na.rm = TRUE
          )

        }

      }

    ),

  N_zero =
    sapply(

      metabolites_24,

      function(met) {

        x <- suppressWarnings(
          as.numeric(
            df_long[[met]]
          )
        )

        sum(
          x == 0,
          na.rm = TRUE
        )

      }

    ),

  N_negative =
    sapply(

      metabolites_24,

      function(met) {

        x <- suppressWarnings(
          as.numeric(
            df_long[[met]]
          )
        )

        sum(
          x < 0,
          na.rm = TRUE
        )

      }

    ),

  N_missing =
    sapply(

      metabolites_24,

      function(met) {

        x <- suppressWarnings(
          as.numeric(
            df_long[[met]]
          )
        )

        sum(
          is.na(x)
        )

      }

    )

)


cat(
  "\n============================================\n"
)

cat(
  "LOG-TRANSFORMATION CHECK\n"
)

cat(
  "============================================\n"
)

print(
  log_check,
  row.names = FALSE
)


# ============================================================
# 6. STORAGE OBJECTS
# ============================================================

models <- list()

overall_results <- list()

pairwise_results <- list()

fixed_effect_results <- list()

model_info <- list()

model_errors <- list()


# ============================================================
# 7. RUN ALL 24 MODELS
# ============================================================

for(met in metabolites_24) {


  cat(
    "\n\n============================================\n"
  )

  cat(
    "RUNNING: ",
    unname(
      metabolite_labels[met]
    ),
    "\n",
    sep = ""
  )

  cat(
    "============================================\n"
  )


  # ----------------------------------------------------------
  # Metabolite-specific complete-case dataset
  # ----------------------------------------------------------

  df_model <- df_long %>%

    dplyr::filter(

      !is.na(ID),

      !is.na(Timepoint),

      !is.na(Age),

      !is.na(Baseline_BMI),

      !is.na(
        .data[[met]]
      ),

      is.finite(
        as.numeric(
          .data[[met]]
        )
      ),

      as.numeric(
        .data[[met]]
      ) > 0

    ) %>%

    dplyr::mutate(

      log_metabolite =
        log(
          as.numeric(
            .data[[met]]
          )
        )

    ) %>%

    droplevels()


  # ----------------------------------------------------------
  # Basic checks
  # ----------------------------------------------------------

  if(nrow(df_model) == 0) {

    model_errors[[met]] <-
      "No usable observations."

    next

  }


  if(dplyr::n_distinct(df_model$Timepoint) < 2) {

    model_errors[[met]] <-
      "Insufficient Timepoint levels."

    next

  }


  # ----------------------------------------------------------
  # Sample information
  # ----------------------------------------------------------

  model_info[[met]] <- data.frame(

    Metabolite =
      unname(
        metabolite_labels[met]
      ),

    Raw_name =
      met,

    N_observations =
      nrow(df_model),

    N_participants =
      dplyr::n_distinct(
        df_model$ID
      ),

    N_T0 =
      sum(
        df_model$Timepoint == "T0"
      ),

    N_T1 =
      sum(
        df_model$Timepoint == "T1"
      ),

    N_T2 =
      sum(
        df_model$Timepoint == "T2"
      ),

    N_T3 =
      sum(
        df_model$Timepoint == "T3"
      ),

    row.names =
      NULL

  )


  # ==========================================================
  # 8. FIT LINEAR MIXED MODEL
  # ==========================================================

  model <- tryCatch(

    lmerTest::lmer(

      log_metabolite ~
        Timepoint +
        Age +
        Baseline_BMI +
        (1 | ID),

      data =
        df_model,

      REML =
        FALSE

    ),

    error = function(e) {

      model_errors[[met]] <<-
        conditionMessage(e)

      return(NULL)

    }

  )


  if(is.null(model)) {

    next

  }


  models[[met]] <-
    model


  # ==========================================================
  # 9. TYPE III MODEL TEST
  #
  # stats::anova() dispatches to the lmerTest method because
  # the model was fitted using lmerTest::lmer().
  # ==========================================================

  model_anova <- stats::anova(

    model,

    type =
      3,

    ddf =
      "Satterthwaite"

  )


  overall_results[[met]] <- data.frame(

    Metabolite =
      unname(
        metabolite_labels[met]
      ),

    Raw_name =
      met,

    Effect =
      rownames(
        model_anova
      ),

    F_value =
      as.numeric(
        model_anova[
          ,
          "F value"
        ]
      ),

    df_num =
      as.numeric(
        model_anova[
          ,
          "NumDF"
        ]
      ),

    df_den =
      as.numeric(
        model_anova[
          ,
          "DenDF"
        ]
      ),

    p_value =
      as.numeric(
        model_anova[
          ,
          "Pr(>F)"
        ]
      ),

    row.names =
      NULL

  )


  # ==========================================================
  # 10. FIXED-EFFECT COVARIATES
  # Age + Baseline BMI
  # ==========================================================

  coef_table <- as.data.frame(
    summary(model)$coefficients
  )


  coef_table$Term <-
    rownames(
      coef_table
    )


  fixed_effect_results[[met]] <- coef_table %>%

    dplyr::filter(

      Term %in%
        c(
          "Age",
          "Baseline_BMI"
        )

    ) %>%

    dplyr::transmute(

      Metabolite =
        unname(
          metabolite_labels[met]
        ),

      Raw_name =
        met,

      Covariate =
        as.character(Term),

      Beta =
        Estimate,

      SE =
        `Std. Error`,

      df =
        df,

      t_value =
        `t value`,

      p_value =
        `Pr(>|t|)`,

      Direction =
        dplyr::case_when(

          Estimate > 0 ~
            "Positive",

          Estimate < 0 ~
            "Negative",

          TRUE ~
            "No direction"

        )

    )


  # ==========================================================
  # 11. PLANNED T1/T2/T3 vs T0 CONTRASTS
  #
  # Holm correction across 3 contrasts
  # within each metabolite
  # ==========================================================

  emm <- emmeans::emmeans(

    model,

    ~ Timepoint

  )


  cont_holm <- emmeans::contrast(

    emm,

    method =
      "trt.vs.ctrl",

    ref =
      1,

    adjust =
      "holm"

  )


  temp <- as.data.frame(
    cont_holm
  )


  temp$Holm_p <-
    temp$p.value


  # ----------------------------------------------------------
  # Obtain nominal p-values separately
  # ----------------------------------------------------------

  cont_raw <- emmeans::contrast(

    emm,

    method =
      "trt.vs.ctrl",

    ref =
      1,

    adjust =
      "none"

  )


  temp_raw <- as.data.frame(
    cont_raw
  )


  temp$Raw_p <-
    temp_raw$p.value


  # ----------------------------------------------------------
  # Back-transform natural-log estimate
  # ----------------------------------------------------------

  temp$Fold_change <-
    exp(
      temp$estimate
    )


  temp$Percent_change <-
    (
      temp$Fold_change - 1
    ) * 100


  temp$Metabolite <-
    unname(
      metabolite_labels[met]
    )


  temp$Raw_name <-
    met


  temp$Significance <-
    dplyr::case_when(

      temp$Holm_p < 0.001 ~
        "***",

      temp$Holm_p < 0.01 ~
        "**",

      temp$Holm_p < 0.05 ~
        "*",

      TRUE ~
        ""

    )


  pairwise_results[[met]] <-
    temp

}


# ============================================================
# 12. COMBINE MODEL INFORMATION
# ============================================================

model_info <- dplyr::bind_rows(
  model_info
)


# ============================================================
# 13. COMBINE OVERALL MODEL RESULTS
# ============================================================

overall_results <- dplyr::bind_rows(
  overall_results
)


# ============================================================
# 14. EXTRACT OVERALL TIMEPOINT TESTS
# ============================================================

timepoint_results <- overall_results %>%

  dplyr::filter(
    Effect == "Timepoint"
  )


# ============================================================
# 15. BH CORRECTION ACROSS 24 OVERALL TIMEPOINT TESTS
# ============================================================

timepoint_results <- timepoint_results %>%

  dplyr::mutate(

    BH_p =
      stats::p.adjust(
        p_value,
        method =
          "BH"
      ),

    Significance =
      dplyr::case_when(

        BH_p < 0.001 ~
          "***",

        BH_p < 0.01 ~
          "**",

        BH_p < 0.05 ~
          "*",

        TRUE ~
          ""

      )

  ) %>%

  dplyr::arrange(
    BH_p
  )


# ============================================================
# 16. SIGNIFICANT OVERALL TIME EFFECTS
# ============================================================

significant_overall <- timepoint_results %>%

  dplyr::filter(
    BH_p < 0.05
  )


cat(
  "\n\n============================================\n"
)

cat(
  "OVERALL TIMEPOINT EFFECTS\n"
)

cat(
  "BH CORRECTION ACROSS 24 METABOLITES\n"
)

cat(
  "============================================\n"
)

print(
  as.data.frame(
    timepoint_results
  ),
  row.names = FALSE
)


cat(
  "\nBH-SIGNIFICANT OVERALL TIMEPOINT EFFECTS:\n"
)

print(
  as.data.frame(
    significant_overall
  ),
  row.names = FALSE
)


# ============================================================
# 17. COMBINE PAIRWISE RESULTS
# ============================================================

pairwise_results <- dplyr::bind_rows(
  pairwise_results
)


# ============================================================
# 18. FORMAT PAIRWISE RESULTS
# ============================================================

pairwise_results_final <- pairwise_results %>%

  dplyr::select(

    Metabolite,

    Raw_name,

    contrast,

    estimate,

    Fold_change,

    Percent_change,

    SE,

    df,

    t.ratio,

    Raw_p,

    Holm_p,

    Significance

  ) %>%

  dplyr::arrange(
    Metabolite,
    Holm_p
  )


# ============================================================
# 19. SIGNIFICANT PAIRWISE RESULTS
# ============================================================

significant_pairwise <- pairwise_results_final %>%

  dplyr::filter(
    Holm_p < 0.05
  )


cat(
  "\n\n============================================\n"
)

cat(
  "T1/T2/T3 vs T0\n"
)

cat(
  "HOLM CORRECTION WITHIN EACH METABOLITE\n"
)

cat(
  "============================================\n"
)

print(
  as.data.frame(
    pairwise_results_final
  ),
  row.names = FALSE
)


cat(
  "\nHOLM-SIGNIFICANT PAIRWISE RESULTS:\n"
)

print(
  as.data.frame(
    significant_pairwise
  ),
  row.names = FALSE
)


# ============================================================
# 20. COMBINE COVARIATE RESULTS
#
# p_value = nominal covariate p-value
#
# BH correction is additionally calculated separately across:
#   - 24 Age tests
#   - 24 Baseline BMI tests
# ============================================================

fixed_effect_results <- dplyr::bind_rows(
  fixed_effect_results
)


# ------------------------------------------------------------
# Rename Baseline_BMI for presentation
#
# Deliberately avoids recode() to prevent namespace conflicts.
# ------------------------------------------------------------

fixed_effect_results$Covariate[
  fixed_effect_results$Covariate == "Baseline_BMI"
] <- "Baseline BMI"


# ------------------------------------------------------------
# BH correction separately within Age and Baseline BMI
# ------------------------------------------------------------

fixed_effect_results <- fixed_effect_results %>%

  dplyr::group_by(
    Covariate
  ) %>%

  dplyr::mutate(

    BH_p =
      stats::p.adjust(
        p_value,
        method =
          "BH"
      )

  ) %>%

  dplyr::ungroup() %>%

  dplyr::mutate(

    # --------------------------------------------------------
    # Because outcome is natural-log transformed:
    #
    # exp(beta) = multiplicative change in metabolite
    # measurement per one-unit increase in covariate
    # --------------------------------------------------------

    Fold_change_per_unit =
      exp(Beta),

    Percent_change_per_unit =
      (
        exp(Beta) - 1
      ) * 100,

    Significance_nominal =
      dplyr::case_when(

        p_value < 0.001 ~
          "***",

        p_value < 0.01 ~
          "**",

        p_value < 0.05 ~
          "*",

        TRUE ~
          ""

      ),

    Significance_BH =
      dplyr::case_when(

        BH_p < 0.001 ~
          "***",

        BH_p < 0.01 ~
          "**",

        BH_p < 0.05 ~
          "*",

        TRUE ~
          ""

      )

  ) %>%

  dplyr::arrange(
    Covariate,
    p_value
  )


# ============================================================
# 21. NOMINALLY SIGNIFICANT COVARIATES
# ============================================================

significant_covariates_nominal <- fixed_effect_results %>%

  dplyr::filter(
    p_value < 0.05
  ) %>%

  dplyr::arrange(
    Covariate,
    p_value
  )


# ============================================================
# 22. BH-SIGNIFICANT COVARIATES
# ============================================================

significant_covariates_BH <- fixed_effect_results %>%

  dplyr::filter(
    BH_p < 0.05
  ) %>%

  dplyr::arrange(
    Covariate,
    BH_p
  )


cat(
  "\n\n============================================\n"
)

cat(
  "AGE + BASELINE BMI COVARIATE RESULTS\n"
)

cat(
  "============================================\n"
)


cat(
  "\nALL COVARIATE RESULTS:\n"
)

print(
  as.data.frame(
    fixed_effect_results
  ),
  row.names = FALSE
)


cat(
  "\nNOMINALLY SIGNIFICANT COVARIATES:\n"
)

print(
  as.data.frame(
    significant_covariates_nominal
  ),
  row.names = FALSE
)


cat(
  "\nBH-SIGNIFICANT COVARIATES:\n"
)

print(
  as.data.frame(
    significant_covariates_BH
  ),
  row.names = FALSE
)


# ============================================================
# 23. MODEL ERRORS
# ============================================================

if(length(model_errors) > 0) {

  model_errors_export <- data.frame(

    Metabolite =
      names(
        model_errors
      ),

    Error =
      unlist(
        model_errors
      ),

    row.names =
      NULL

  )

} else {

  model_errors_export <- data.frame(

    Metabolite =
      character(0),

    Error =
      character(0)

  )

}


# ============================================================
# 24. FORMAT OVERALL MODEL OUTPUT
# ============================================================

overall_model_export <- overall_results %>%

  dplyr::mutate(

    F_value =
      round(
        F_value,
3
      ),

    df_num =
      round(
        df_num,
2
      ),

    df_den =
      round(
        df_den,
2
      ),

    p_value =
      signif(
        p_value,
5
      )

  )


# ============================================================
# 25. FORMAT TIMEPOINT OUTPUT
# ============================================================

timepoint_export <- timepoint_results %>%

  dplyr::mutate(

    F_value =
      round(
        F_value,
3
      ),

    df_num =
      round(
        df_num,
2
      ),

    df_den =
      round(
        df_den,
2
      ),

    p_value =
      signif(
        p_value,
5
      ),

    BH_p =
      signif(
        BH_p,
5
      )

  )


# ============================================================
# 26. FORMAT SIGNIFICANT OVERALL OUTPUT
# ============================================================

significant_overall_export <- significant_overall %>%

  dplyr::mutate(

    F_value =
      round(
        F_value,
3
      ),

    df_num =
      round(
        df_num,
2
      ),

    df_den =
      round(
        df_den,
2
      ),

    p_value =
      signif(
        p_value,
5
      ),

    BH_p =
      signif(
        BH_p,
5
      )

  )


# ============================================================
# 27. FORMAT PAIRWISE OUTPUT
# ============================================================

pairwise_export <- pairwise_results_final %>%

  dplyr::mutate(

    estimate =
      signif(
        estimate,
5
      ),

    Fold_change =
      round(
        Fold_change,
3
      ),

    Percent_change =
      round(
        Percent_change,
1
      ),

    SE =
      signif(
        SE,
5
      ),

    df =
      round(
        df,
2
      ),

    t.ratio =
      round(
        t.ratio,
3
      ),

    Raw_p =
      signif(
        Raw_p,
5
      ),

    Holm_p =
      signif(
        Holm_p,
5
      )

  )


# ============================================================
# 28. FORMAT SIGNIFICANT PAIRWISE OUTPUT
# ============================================================

significant_pairwise_export <- significant_pairwise %>%

  dplyr::mutate(

    estimate =
      signif(
        estimate,
5
      ),

    Fold_change =
      round(
        Fold_change,
3
      ),

    Percent_change =
      round(
        Percent_change,
1
      ),

    SE =
      signif(
        SE,
5
      ),

    df =
      round(
        df,
2
      ),

    t.ratio =
      round(
        t.ratio,
3
      ),

    Raw_p =
      signif(
        Raw_p,
5
      ),

    Holm_p =
      signif(
        Holm_p,
5
      )

  )


# ============================================================
# 29. FORMAT ALL COVARIATE OUTPUT
# ============================================================

fixed_effect_export <- fixed_effect_results %>%

  dplyr::transmute(

    Metabolite =
      Metabolite,

    Raw_name =
      Raw_name,

    Covariate =
      Covariate,

    Beta =
      signif(
        Beta,
5
      ),

    Fold_change_per_unit =
      round(
        Fold_change_per_unit,
4
      ),

    Percent_change_per_unit =
      round(
        Percent_change_per_unit,
2
      ),

    SE =
      signif(
        SE,
5
      ),

    df =
      round(
        df,
2
      ),

    t_value =
      round(
        t_value,
3
      ),

    p_nominal =
      signif(
        p_value,
5
      ),

    p_BH =
      signif(
        BH_p,
5
      ),

    Direction =
      Direction,

    Significance_nominal =
      Significance_nominal,

    Significance_BH =
      Significance_BH

  )


# ============================================================
# 30. FORMAT NOMINALLY SIGNIFICANT COVARIATES
# ============================================================

covariates_nominal_export <- significant_covariates_nominal %>%

  dplyr::transmute(

    Metabolite =
      Metabolite,

    Raw_name =
      Raw_name,

    Covariate =
      Covariate,

    Beta =
      signif(
        Beta,
5
      ),

    Fold_change_per_unit =
      round(
        Fold_change_per_unit,
4
      ),

    Percent_change_per_unit =
      round(
        Percent_change_per_unit,
2
      ),

    SE =
      signif(
        SE,
5
      ),

    df =
      round(
        df,
2
      ),

    t_value =
      round(
        t_value,
3
      ),

    p_nominal =
      signif(
        p_value,
5
      ),

    p_BH =
      signif(
        BH_p,
5
      ),

    Direction =
      Direction,

    Significance_nominal =
      Significance_nominal,

    Significance_BH =
      Significance_BH

  )


# ============================================================
# 31. FORMAT BH-SIGNIFICANT COVARIATES
# ============================================================

covariates_BH_export <- significant_covariates_BH %>%

  dplyr::transmute(

    Metabolite =
      Metabolite,

    Raw_name =
      Raw_name,

    Covariate =
      Covariate,

    Beta =
      signif(
        Beta,
5
      ),

    Fold_change_per_unit =
      round(
        Fold_change_per_unit,
4
      ),

    Percent_change_per_unit =
      round(
        Percent_change_per_unit,
2
      ),

    SE =
      signif(
        SE,
5
      ),

    df =
      round(
        df,
2
      ),

    t_value =
      round(
        t_value,
3
      ),

    p_nominal =
      signif(
        p_value,
5
      ),

    p_BH =
      signif(
        BH_p,
5
      ),

    Direction =
      Direction,

    Significance_nominal =
      Significance_nominal,

    Significance_BH =
      Significance_BH

  )


# ============================================================
# 32. ANALYSIS SETTINGS
# ============================================================

analysis_settings <- data.frame(

  Setting = c(

    "Metabolites",

    "Outcome transformation",

    "Model",

    "Overall Timepoint correction",

    "Planned contrasts",

    "Pairwise correction",

    "Covariates",

    "Covariate nominal p-values",

    "Covariate BH correction",

    "Covariate back-transformation",

    "Model estimation",

    "Degrees of freedom"

  ),


  Value = c(

    "24",

    "Natural logarithm",

    "log(Metabolite) ~ Timepoint + Age + Baseline_BMI + (1 | ID)",

    "Benjamini-Hochberg across 24 metabolites",

    "T1 vs T0; T2 vs T0; T3 vs T0",

    "Holm across 3 contrasts within each metabolite",

    "Age + Baseline BMI",

    "Retained",

    "Benjamini-Hochberg separately across Age tests and Baseline BMI tests",

    "exp(beta) and percent change per one-unit increase",

    "Maximum likelihood (REML = FALSE)",

    "Satterthwaite"

  )

)


# ============================================================
# 33. EXPORT TO ONE EXCEL WORKBOOK
# ============================================================

output_file <-
  "24_metabolite_LOG_longitudinal_analysis_HOLM_pairwise.xlsx"


openxlsx::write.xlsx(

  list(

    "Model_Sample_Info" =
      model_info,

    "Overall_Model_Tests" =
      overall_model_export,

    "Overall_Time_BH" =
      timepoint_export,

    "Significant_Overall" =
      significant_overall_export,

    "Pairwise_T0_Holm" =
      pairwise_export,

    "Significant_Pairwise" =
      significant_pairwise_export,

    "Covariates_All" =
      fixed_effect_export,

    "Covariates_Nominal_Sig" =
      covariates_nominal_export,

    "Covariates_BH_Sig" =
      covariates_BH_export,

    "Log_Check" =
      log_check,

    "Model_Errors" =
      model_errors_export,

    "Analysis_Settings" =
      analysis_settings

  ),

  file =
    output_file,

  overwrite =
    TRUE

)


# ============================================================
# 34. FINAL SUMMARY
# ============================================================

cat(
  "\n\n============================================\n"
)

cat(
  "24-METABOLITE LONGITUDINAL ANALYSIS COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nBH-significant overall Timepoint effects:\n"
)

print(
  as.data.frame(
    significant_overall_export
  ),
  row.names = FALSE
)


cat(
  "\nHolm-significant T1/T2/T3 vs T0 comparisons:\n"
)

print(
  as.data.frame(
    significant_pairwise_export
  ),
  row.names = FALSE
)


cat(
  "\nNominally significant Age/BMI covariates:\n"
)

print(
  as.data.frame(
    covariates_nominal_export
  ),
  row.names = FALSE
)


cat(
  "\nBH-significant Age/BMI covariates:\n"
)

print(
  as.data.frame(
    covariates_BH_export
  ),
  row.names = FALSE
)


cat(
  "\nOutput workbook:\n",
  output_file,
  "\n",
  sep = ""
)
