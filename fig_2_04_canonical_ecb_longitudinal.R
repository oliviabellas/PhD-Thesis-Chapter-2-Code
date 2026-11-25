# ============================================================
# CANONICAL ENDOCANNABINOID PATHWAY METABOLITES
# LONGITUDINAL ANALYSIS
#
# Metabolites:
#   2-AG
#   AEA
#   AA
#   EA
#
# MODEL:
#
#   log(metabolite) ~
#     Timepoint +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# MULTIPLE TESTING:
#
# Overall Timepoint effects:
#   BH correction across the 4 metabolites
#
# Pairwise comparisons:
#   T1 vs T0
#   T2 vs T0
#   T3 vs T0
#
#   Holm correction across the 3 comparisons
#   within each metabolite
#
# Covariates:
#   Age
#   Baseline_BMI
#
# Raw concentrations are retained for plotting.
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

df <- df %>%

  mutate(

    ID = factor(ID),

    Timepoint = factor(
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
# 2. METABOLITES
# ============================================================

metabolites_4 <- c(
  "2AG",
  "AEA",
  "AA",
  "EA"
)


metabolite_labels <- c(

  "2AG" =
    "2-AG",

  "AEA" =
    "AEA",

  "AA" =
    "AA",

  "EA" =
    "EA"

)


# ============================================================
# 3. CHECK THAT ALL METABOLITE COLUMNS EXIST
# ============================================================

missing_metabolites <- setdiff(
  metabolites_4,
  names(df)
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

} else {

  cat(
    "\nAll four canonical pathway metabolites found in df.\n"
  )

}


# ============================================================
# 4. CHECK ZERO / NEGATIVE VALUES
#
# Natural logarithm requires values > 0.
#
# Non-positive observations are excluded only from the
# corresponding metabolite model.
# ============================================================

log_check <- data.frame(

  Metabolite =
    metabolites_4,

  Label =
    metabolite_labels[
      metabolites_4
    ],

  Minimum =
    sapply(

      metabolites_4,

      function(met) {

        min(
          df[[met]],
          na.rm = TRUE
        )

      }

    ),

  N_zero =
    sapply(

      metabolites_4,

      function(met) {

        sum(
          df[[met]] == 0,
          na.rm = TRUE
        )

      }

    ),

  N_negative =
    sapply(

      metabolites_4,

      function(met) {

        sum(
          df[[met]] < 0,
          na.rm = TRUE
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
  log_check
)


# ============================================================
# 5. STORAGE OBJECTS
# ============================================================

models <- list()

overall_results <- list()

pairwise_results <- list()

fixed_effect_results <- list()

model_info <- list()

model_errors <- list()


# ============================================================
# 6. RUN MODELS
# ============================================================

for(met in metabolites_4) {


  cat(
    "\n\n============================================\n"
  )

  cat(
    "RUNNING:",
    metabolite_labels[met],
    "\n"
  )

  cat(
    "============================================\n"
  )


  # ----------------------------------------------------------
  # METABOLITE-SPECIFIC DATA
  #
  # Include only observations with:
  #   metabolite > 0
  #   non-missing Timepoint
  #   non-missing Age
  #   non-missing Baseline_BMI
  #   non-missing ID
  # ----------------------------------------------------------

  df_model <- df %>%

    filter(

      !is.na(ID),

      !is.na(Timepoint),

      !is.na(Age),

      !is.na(Baseline_BMI),

      !is.na(
        .data[[met]]
      ),

      .data[[met]] > 0

    ) %>%

    mutate(

      log_metabolite =
        log(
          .data[[met]]
        )

    ) %>%

    droplevels()


  # ----------------------------------------------------------
  # DATA CHECKS
  # ----------------------------------------------------------

  if(nrow(df_model) == 0) {

    model_errors[[met]] <-
      "No usable observations."

    next

  }


  if(n_distinct(df_model$Timepoint) < 2) {

    model_errors[[met]] <-
      "Insufficient timepoints."

    next

  }


  # ----------------------------------------------------------
  # SAVE MODEL SAMPLE INFORMATION
  # ----------------------------------------------------------

  model_info[[met]] <-

    data.frame(

      Metabolite =
        metabolite_labels[met],

      N_observations =
        nrow(df_model),

      N_participants =
        n_distinct(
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
        )

    )


  # ==========================================================
  # 7. FIT LINEAR MIXED-EFFECTS MODEL
  # ==========================================================

  model <- tryCatch(

    lmer(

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
  # 8. TYPE III MODEL TESTS
  #
  # Includes:
  #   Timepoint
  #   Age
  #   Baseline_BMI
  # ==========================================================

  model_anova <- anova(

    model,

    type =
      3,

    ddf =
      "Satterthwaite"

  )


  overall_results[[met]] <-

    data.frame(

      Metabolite =
        metabolite_labels[met],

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
  # 9. FIXED EFFECT COEFFICIENTS
  #
  # Extract Age and Baseline_BMI:
  #   beta
  #   SE
  #   df
  #   t
  #   p
  # ==========================================================

  coef_table <- as.data.frame(
    coef(
      summary(model)
    )
  )


  coef_table$Term <-
    rownames(
      coef_table
    )


  fixed_effect_results[[met]] <-

    coef_table %>%

    filter(

      Term %in%
        c(
          "Age",
          "Baseline_BMI"
        )

    ) %>%

    transmute(

      Metabolite =
        metabolite_labels[met],

      Covariate =
        Term,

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
        case_when(

          Beta > 0 ~
            "Positive",

          Beta < 0 ~
            "Negative",

          TRUE ~
            "No direction"

        ),

      Significance =
        case_when(

          p_value < 0.001 ~
            "***",

          p_value < 0.01 ~
            "**",

          p_value < 0.05 ~
            "*",

          TRUE ~
            ""

        )

    )


  # ==========================================================
  # 10. T1/T2/T3 vs T0
  #
  # Planned contrasts only
  #
  # Holm correction across the three contrasts
  # WITHIN THIS METABOLITE
  # ==========================================================

  emm <- emmeans(

    model,

    ~ Timepoint

  )


  cont <- contrast(

    emm,

    method =
      "trt.vs.ctrl",

    ref =
      1,

    adjust =
      "holm"

  )


  temp <- as.data.frame(
    cont
  )


  # ----------------------------------------------------------
  # p.value returned by emmeans is already Holm-adjusted
  # ----------------------------------------------------------

  temp$Holm_p <-
    temp$p.value


  # ----------------------------------------------------------
  # Back-transform log-scale estimate
  #
  # exp(beta) = fold change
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
    metabolite_labels[met]


  temp$Significance <-

    case_when(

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
# 11. COMBINE MODEL INFORMATION
# ============================================================

model_info <-

  bind_rows(
    model_info
  )


# ============================================================
# 12. COMBINE TYPE III RESULTS
# ============================================================

overall_results <-

  bind_rows(
    overall_results
  )


# ============================================================
# 13. EXTRACT OVERALL TIMEPOINT TESTS ONLY
# ============================================================

timepoint_results <-

  overall_results %>%

  filter(
    Effect ==
      "Timepoint"
  )


# ============================================================
# 14. BH CORRECTION ACROSS THE FOUR OVERALL TIMEPOINT TESTS
# ============================================================

timepoint_results <-

  timepoint_results %>%

  mutate(

    BH_p =
      p.adjust(

        p_value,

        method =
          "BH"

      ),

    Significance =
      case_when(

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

  arrange(
    BH_p
  )


cat(
  "\n\n============================================\n"
)

cat(
  "OVERALL TIMEPOINT EFFECTS\n"
)

cat(
  "BH CORRECTION ACROSS FOUR METABOLITES\n"
)

cat(
  "============================================\n"
)

print(
  timepoint_results
)


# ============================================================
# 15. SIGNIFICANT OVERALL TIMEPOINT EFFECTS
# ============================================================

significant_overall <-

  timepoint_results %>%

  filter(
    BH_p < 0.05
  )


cat(
  "\n\nBH-SIGNIFICANT OVERALL TIMEPOINT EFFECTS:\n"
)

print(
  significant_overall
)


# ============================================================
# 16. COMBINE PAIRWISE RESULTS
# ============================================================

pairwise_results <-

  bind_rows(
    pairwise_results
  )


# ============================================================
# 17. FORMAT PAIRWISE RESULTS
# ============================================================

pairwise_results_final <-

  pairwise_results %>%

  select(

    Metabolite,

    contrast,

    estimate,

    Fold_change,

    Percent_change,

    SE,

    df,

    t.ratio,

    Holm_p,

    Significance

  ) %>%

  arrange(

    Metabolite,

    Holm_p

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
  pairwise_results_final
)


# ============================================================
# 18. SIGNIFICANT PAIRWISE RESULTS
# ============================================================

significant_pairwise <-

  pairwise_results_final %>%

  filter(
    Holm_p < 0.05
  )


cat(
  "\n\nHOLM-SIGNIFICANT PAIRWISE RESULTS:\n"
)

print(
  significant_pairwise
)


# ============================================================
# 19. COMBINE FIXED EFFECT COVARIATE RESULTS
# ============================================================

fixed_effect_results <-

  bind_rows(
    fixed_effect_results
  ) %>%

  arrange(

    Metabolite,

    Covariate

  )


significant_covariates <-

  fixed_effect_results %>%

  filter(
    p_value < 0.05
  )


cat(
  "\n\n============================================\n"
)

cat(
  "FIXED EFFECT COVARIATES\n"
)

cat(
  "============================================\n"
)

print(
  fixed_effect_results
)


cat(
  "\n\nSIGNIFICANT COVARIATES:\n"
)

print(
  significant_covariates
)


# ============================================================
# 20. MODEL ERRORS TABLE
# ============================================================

if(length(model_errors) > 0) {

  model_errors_export <-

    data.frame(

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

  model_errors_export <-

    data.frame(

      Metabolite =
        character(0),

      Error =
        character(0)

    )

}


# ============================================================
# 21. FORMAT TABLES FOR EXCEL
# ============================================================

overall_model_export <-

  overall_results %>%

  mutate(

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
4
      )

  )


timepoint_export <-

  timepoint_results %>%

  mutate(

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
4
      ),

    BH_p =
      signif(
        BH_p,
4
      )

  )


significant_overall_export <-

  timepoint_export %>%

  filter(
    BH_p < 0.05
  )


pairwise_export <-

  pairwise_results_final %>%

  mutate(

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

    Holm_p =
      signif(
        Holm_p,
4
      )

  )


significant_pairwise_export <-

  pairwise_export %>%

  filter(
    Holm_p < 0.05
  )


fixed_effect_export <-

  fixed_effect_results %>%

  mutate(

    Beta =
      signif(
        Beta,
5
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

    p_value =
      signif(
        p_value,
4
      )

  )


significant_covariates_export <-

  fixed_effect_export %>%

  filter(
    p_value < 0.05
  )


# ============================================================
# 22. EXPORT TO ONE EXCEL WORKBOOK
# ============================================================

write.xlsx(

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

    "Fixed_Effects" =
      fixed_effect_export,

    "Significant_Covariates" =
      significant_covariates_export,

    "Log_Check" =
      log_check,

    "Model_Errors" =
      model_errors_export

  ),

  file =
    "Canonical_Endocannabinoid_Pathway_Longitudinal_Analysis.xlsx",

  overwrite =
    TRUE

)


# ============================================================
# 23. FINAL SUMMARY
# ============================================================

cat(
  "\n\n============================================\n"
)

cat(
  "CANONICAL ENDOCANNABINOID PATHWAY ANALYSIS COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nOverall Timepoint effects:\n"
)

cat(
  "BH correction across 2-AG, AEA, AA and EA\n"
)


cat(
  "\nPairwise comparisons:\n"
)

cat(
  "T1/T2/T3 vs T0 with Holm correction within each metabolite\n"
)


cat(
  "\nBH-significant overall Timepoint effects:\n"
)

print(
  significant_overall
)


cat(
  "\nHolm-significant T1/T2/T3 vs T0 comparisons:\n"
)

print(
  significant_pairwise
)


cat(
  "\nSignificant covariates:\n"
)

print(
  significant_covariates
)


cat(
  "\nOutput workbook:\n"
)

cat(
  "Canonical_Endocannabinoid_Pathway_Longitudinal_Analysis.xlsx\n"
)
