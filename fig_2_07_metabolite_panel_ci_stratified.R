# ============================================================
# EXPANDED ENDOCANNABINOID-RELATED METABOLITE PANEL
# CI-STRATIFIED LONGITUDINAL ANALYSIS
#
# MODEL:
#
#   log(metabolite) ~
#     Timepoint * CI_status +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# MULTIPLE TESTING:
#
# 1. Timepoint x CI_status interaction
#    BH correction across all 24 metabolites
#
# 2. Within-group contrasts
#    T1 vs T0
#    T2 vs T0
#    T3 vs T0
#    Holm correction across the 3 contrasts
#    within each CI group and metabolite
#
# 3. Between-group contrasts
#    NCI vs CI at T0
#    NCI vs CI at T1
#    NCI vs CI at T2
#    NCI vs CI at T3
#    Holm correction across the 4 timepoints
#    within each metabolite
#
# Covariates:
#   Age
#   Baseline_BMI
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
      levels = c("T0", "T1", "T2", "T3")
    ),

    CI_status = factor(
      tolower(trimws(as.character(CI_status))),
      levels = c("nci", "ci")
    ),

    Age = as.numeric(Age),

    Baseline_BMI = as.numeric(Baseline_BMI)

  )


# ============================================================
# 2. FINAL 24-METABOLITE PANEL
# ============================================================

metabolites_24 <- c(

  "2AG",
  "AEA",
  "AA",
  "EA",
  "Glycerol",
  "Linoleic_acid",

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine",
  "Glycerophospho-N-palmitoyl ethanolamine",
  "1-linoleoyl-sn-glycero-3-phosphoethanolamine",

  "2-Monolinolein",
  "alpha-Linolenic Acid",
  "Docosahexaenoic Acid",
  "Oleic acid",
  "Palmitoleic acid",

  "9-HpODE",
  "12_13-DiHOME",
  "9_10-dihydroxy-12Z-octadecenoic acid",
  "12_13Ep-9-KODE",
  "13-oxotrideca-9_11-dienoic acid",

  "Sphingosine-1-phosphate_d16_1",
  "Sphingosine 1-phosphate",
  "sphinganine 1-phosphate",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC",
  "lysophosphatidylethanolamine"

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

  "Linoleic_acid" =
    "LA",

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine" =
    "ArPE",

  "Glycerophospho-N-palmitoyl ethanolamine" =
    "GP-PEA",

  "1-linoleoyl-sn-glycero-3-phosphoethanolamine" =
    "LysoPE (18:2)",

  "2-Monolinolein" =
    "2-LG",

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

  "Sphingosine-1-phosphate_d16_1" =
    "S1P (d16:1)",

  "Sphingosine 1-phosphate" =
    "S1P",

  "sphinganine 1-phosphate" =
    "Sa1P",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC" =
    "LPC (18:2)",

  "lysophosphatidylethanolamine" =
    "LPE"

)


# ============================================================
# 4. CHECK THAT ALL METABOLITE COLUMNS EXIST
# ============================================================

missing_metabolites <- setdiff(
  metabolites_24,
  names(df)
)


if(length(missing_metabolites) > 0) {

  cat("\nMissing metabolite columns:\n")

  print(
    missing_metabolites
  )

  stop(
    "Analysis stopped because one or more metabolite columns are missing."
  )

} else {

  cat(
    "\nAll 24 metabolites found in df.\n"
  )

}


# ============================================================
# 5. LOG-TRANSFORMATION CHECK
#
# Natural logarithm requires values > 0.
# Any non-positive value is excluded only from that
# metabolite-specific model.
# ============================================================

log_check <- data.frame(

  Metabolite =
    metabolites_24,

  Label =
    metabolite_labels[
      metabolites_24
    ],

  Minimum =
    sapply(

      metabolites_24,

      function(met) {

        min(
          df[[met]],
          na.rm = TRUE
        )

      }

    ),

  N_zero =
    sapply(

      metabolites_24,

      function(met) {

        sum(
          df[[met]] == 0,
          na.rm = TRUE
        )

      }

    ),

  N_negative =
    sapply(

      metabolites_24,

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
# 6. STORAGE OBJECTS
# ============================================================

models <- list()

overall_results <- list()

interaction_results <- list()

within_results <- list()

between_results <- list()

fixed_effect_results <- list()

model_info <- list()

model_errors <- list()


# ============================================================
# 7. RUN MODELS
# ============================================================

for(met in metabolites_24) {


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
  # ----------------------------------------------------------

  df_model <- df %>%
    filter(

      !is.na(ID),

      !is.na(Timepoint),

      !is.na(CI_status),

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


  if(n_distinct(df_model$CI_status) < 2) {

    model_errors[[met]] <-
      "Only one CI_status group available."

    next

  }


  # ----------------------------------------------------------
  # MODEL SAMPLE INFORMATION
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

      N_NCI =
        n_distinct(
          df_model$ID[
            df_model$CI_status == "nci"
          ]
        ),

      N_CI =
        n_distinct(
          df_model$ID[
            df_model$CI_status == "ci"
          ]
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
  # 8. FIT LINEAR MIXED-EFFECTS MODEL
  # ==========================================================

  model <- tryCatch(

    lmer(

      log_metabolite ~
        Timepoint * CI_status +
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
  # 9. TYPE III MODEL TESTS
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
  # 10. EXTRACT TIMEPOINT x CI STATUS INTERACTION
  # ==========================================================

  interaction_results[[met]] <-

    overall_results[[met]] %>%

    filter(
      Effect ==
        "Timepoint:CI_status"
    )


  # ==========================================================
  # 11. FIXED EFFECT COVARIATES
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
  # 12. WITHIN-GROUP CONTRASTS
  #
  # T1/T2/T3 vs T0
  #
  # Separately in:
  #   NCI
  #   CI
  #
  # Holm correction across 3 contrasts
  # within each CI group and metabolite
  # ==========================================================

  emm_time <- emmeans(

    model,

    ~ Timepoint | CI_status

  )


  within_cont <- contrast(

    emm_time,

    method =
      "trt.vs.ctrl",

    ref =
      1,

    adjust =
      "holm"

  )


  within_df <- as.data.frame(
    within_cont
  )


  # p.value returned by emmeans is already Holm-adjusted
  within_df$Holm_p <-
    within_df$p.value


  # ----------------------------------------------------------
  # Back-transform log estimate
  # ----------------------------------------------------------

  within_df$Fold_change <-
    exp(
      within_df$estimate
    )


  within_df$Percent_change <-
    (
      within_df$Fold_change - 1
    ) * 100


  within_df$Metabolite <-
    metabolite_labels[met]


  within_df$Significance <-

    case_when(

      within_df$Holm_p < 0.001 ~
        "***",

      within_df$Holm_p < 0.01 ~
        "**",

      within_df$Holm_p < 0.05 ~
        "*",

      TRUE ~
        ""

    )


  within_results[[met]] <-
    within_df


  # ==========================================================
  # 13. BETWEEN-GROUP CONTRASTS
  #
  # CI vs NCI at T0/T1/T2/T3
  #
  # Raw contrasts first, then Holm across 4 timepoints
  # within each metabolite
  # ==========================================================

  emm_group <- emmeans(

    model,

    ~ CI_status | Timepoint

  )


  between_cont <- contrast(

    emm_group,

    method =
      "revpairwise",

    adjust =
      "none"

  )


  between_df <- as.data.frame(
    between_cont
  )


  between_df$Raw_p <-
    between_df$p.value


  between_df$Holm_p <-

    p.adjust(

      between_df$Raw_p,

      method =
        "holm"

    )


  between_df$Fold_change <-
    exp(
      between_df$estimate
    )


  between_df$Percent_change <-
    (
      between_df$Fold_change - 1
    ) * 100


  between_df$Metabolite <-
    metabolite_labels[met]


  between_df$Significance <-

    case_when(

      between_df$Holm_p < 0.001 ~
        "***",

      between_df$Holm_p < 0.01 ~
        "**",

      between_df$Holm_p < 0.05 ~
        "*",

      TRUE ~
        ""

    )


  between_results[[met]] <-
    between_df

}


# ============================================================
# 14. COMBINE TYPE III RESULTS
# ============================================================

overall_results <-

  bind_rows(
    overall_results
  )


# ============================================================
# 15. COMBINE INTERACTION RESULTS
# ============================================================

interaction_results <-

  bind_rows(
    interaction_results
  )


# ============================================================
# 16. BH CORRECTION ACROSS ALL 24 INTERACTION TESTS
# ============================================================

interaction_results <-

  interaction_results %>%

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
  "TIMEPOINT x CI STATUS INTERACTIONS\n"
)

cat(
  "BH CORRECTION ACROSS 24 METABOLITES\n"
)

cat(
  "============================================\n"
)

print(
  interaction_results
)


# ============================================================
# 17. SIGNIFICANT INTERACTIONS
# ============================================================

significant_interactions <-

  interaction_results %>%

  filter(
    BH_p < 0.05
  )


cat(
  "\n\nBH-SIGNIFICANT INTERACTIONS:\n"
)

print(
  significant_interactions
)


# ============================================================
# 18. COMBINE WITHIN-GROUP RESULTS
# ============================================================

within_results <-

  bind_rows(
    within_results
  )


within_results_final <-

  within_results %>%

  select(

    Metabolite,

    CI_status,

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

    CI_status,

    Holm_p

  )


cat(
  "\n\n============================================\n"
)

cat(
  "WITHIN-GROUP T1/T2/T3 vs T0\n"
)

cat(
  "HOLM CORRECTION WITHIN EACH CI GROUP\n"
)

cat(
  "============================================\n"
)

print(
  within_results_final
)


# ============================================================
# 19. SIGNIFICANT WITHIN-GROUP RESULTS
# ============================================================

significant_within <-

  within_results_final %>%

  filter(
    Holm_p < 0.05
  )


cat(
  "\n\nHOLM-SIGNIFICANT WITHIN-GROUP RESULTS:\n"
)

print(
  significant_within
)


# ============================================================
# 20. COMBINE BETWEEN-GROUP RESULTS
# ============================================================

between_results <-

  bind_rows(
    between_results
  )


between_results_final <-

  between_results %>%

  select(

    Metabolite,

    Timepoint,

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

  arrange(

    Metabolite,

    Timepoint

  )


cat(
  "\n\n============================================\n"
)

cat(
  "BETWEEN-GROUP NCI vs CI AT EACH TIMEPOINT\n"
)

cat(
  "HOLM CORRECTION ACROSS T0-T3\n"
)

cat(
  "============================================\n"
)

print(
  between_results_final
)


# ============================================================
# 21. SIGNIFICANT BETWEEN-GROUP RESULTS
# ============================================================

significant_between <-

  between_results_final %>%

  filter(
    Holm_p < 0.05
  )


cat(
  "\n\nHOLM-SIGNIFICANT BETWEEN-GROUP RESULTS:\n"
)

print(
  significant_between
)


# ============================================================
# 22. COMBINE FIXED EFFECT COVARIATES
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
# 23. COMBINE MODEL INFO
# ============================================================

model_info <-

  bind_rows(
    model_info
  )


# ============================================================
# 24. MODEL ERRORS TABLE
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
# 25. FORMAT TABLES FOR EXCEL
# ============================================================

overall_export <-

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


interaction_export <-

  interaction_results %>%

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


significant_interactions_export <-

  interaction_export %>%

  filter(
    BH_p < 0.05
  )


within_export <-

  within_results_final %>%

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


significant_within_export <-

  within_export %>%

  filter(
    Holm_p < 0.05
  )


between_export <-

  between_results_final %>%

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

    Raw_p =
      signif(
        Raw_p,
4
      ),

    Holm_p =
      signif(
        Holm_p,
4
      )

  )


significant_between_export <-

  between_export %>%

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
# 26. EXPORT TO ONE EXCEL WORKBOOK
# ============================================================

write.xlsx(

  list(

    "Model_Sample_Info" =
      model_info,

    "Overall_Model_Tests" =
      overall_export,

    "Interaction_BH" =
      interaction_export,

    "Significant_Interactions" =
      significant_interactions_export,

    "Within_Group_Holm" =
      within_export,

    "Significant_Within" =
      significant_within_export,

    "Between_Group_Holm" =
      between_export,

    "Significant_Between" =
      significant_between_export,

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
    "Expanded_Endocannabinoid_Related_Panel_CI_Stratified_Analysis.xlsx",

  overwrite =
    TRUE

)


# ============================================================
# 27. FINAL SUMMARY
# ============================================================

cat(
  "\n\n============================================\n"
)

cat(
  "EXPANDED ENDOCANNABINOID-RELATED PANEL\n"
)

cat(
  "CI-STRATIFIED ANALYSIS COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nInteraction tests:\n"
)

cat(
  "Timepoint x CI_status with BH correction across 24 metabolites\n"
)


cat(
  "\nWithin-group comparisons:\n"
)

cat(
  "T1/T2/T3 vs T0 with Holm correction within each CI group\n"
)


cat(
  "\nBetween-group comparisons:\n"
)

cat(
  "NCI vs CI at T0-T3 with Holm correction across 4 timepoints\n"
)


cat(
  "\nBH-significant interactions:\n"
)

print(
  significant_interactions
)


cat(
  "\nHolm-significant within-group comparisons:\n"
)

print(
  significant_within
)


cat(
  "\nHolm-significant between-group comparisons:\n"
)

print(
  significant_between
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
  "Expanded_Endocannabinoid_Related_Panel_CI_Stratified_Analysis.xlsx\n"
)
