# ============================================================
# BDNF LONGITUDINAL ANALYSIS STRATIFIED BY COGNITIVE STATUS
#
# MODEL:
#   BDNF_pro ~
#     Time * CI_status +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# BDNF_pro is already log10-transformed.
#
# PRIMARY INFERENCE:
#   Overall Time × CI_status interaction:
#     Raw omnibus p-value
#
# PLANNED WITHIN-GROUP CONTRASTS:
#   T1 vs T0
#   T2 vs T0
#   T3 vs T0
#
#   Holm correction across the 3 contrasts
#   separately within CI and NCI
#
# OPTIONAL BETWEEN-GROUP CONTRASTS:
#   CI vs NCI at T0, T1, T2, T3
#   Holm correction across the 4 timepoints
#
# Covariates:
#   Age
#   Baseline BMI
#
# Output:
#   - One Excel workbook
#   - One compact summary CSV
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
# 1. PREPARE DATA
# ============================================================

df_bdnf_ci <- df %>%

  mutate(

    Time = factor(
      as.character(Timepoint),
      levels = c(
        "T0",
        "T1",
        "T2",
        "T3"
      )
    ),

    CI_status = factor(
      as.character(CI_status),
      levels = c(
        "nci",
        "ci"
      )
    ),

    ID = factor(ID),

    Age = as.numeric(Age),

    Baseline_BMI = as.numeric(Baseline_BMI),

    BDNF_pro = as.numeric(BDNF_pro)

  ) %>%

  filter(

    CI_status %in% c(
      "nci",
      "ci"
    ),

    !is.na(BDNF_pro),

    !is.na(Time),

    !is.na(CI_status),

    !is.na(Age),

    !is.na(Baseline_BMI),

    !is.na(ID)

  ) %>%

  droplevels()


# ============================================================
# 2. CHECK CI STATUS IS CONSTANT WITHIN PARTICIPANT
# ============================================================

status_check <- df_bdnf_ci %>%

  distinct(
    ID,
    CI_status
  ) %>%

  count(
    ID,
    name = "n_status"
  ) %>%

  filter(
    n_status > 1
  )


if (
  nrow(status_check) > 0
) {

  stop(
    "At least one participant has more than one CI_status."
  )

}


# ============================================================
# 3. SAMPLE INFORMATION
# ============================================================

sample_info <- df_bdnf_ci %>%

  group_by(
    CI_status
  ) %>%

  summarise(

    N_observations =
      n(),

    N_participants =
      n_distinct(ID),

    N_T0 =
      sum(Time == "T0"),

    N_T1 =
      sum(Time == "T1"),

    N_T2 =
      sum(Time == "T2"),

    N_T3 =
      sum(Time == "T3"),

    .groups =
      "drop"

  )


cat(
  "\n============================================\n",
  "SAMPLE INFORMATION\n",
  "============================================\n"
)

print(sample_info)


# ============================================================
# 4. FIT LINEAR MIXED-EFFECTS MODEL
# ============================================================

model_bdnf_ci <- lmer(

  BDNF_pro ~
    Time * CI_status +
    Age +
    Baseline_BMI +
    (1 | ID),

  data =
    df_bdnf_ci,

  REML =
    FALSE

)


# ============================================================
# 5. MODEL SUMMARY
# ============================================================

summary(model_bdnf_ci)


# ============================================================
# 6. TYPE III ANOVA
#
# Includes:
#   Time
#   CI_status
#   Time × CI_status
#   Age
#   Baseline_BMI
# ============================================================

anova_bdnf_ci <- anova(

  model_bdnf_ci,

  type =
    3,

  ddf =
    "Satterthwaite"

)


cat(
  "\n============================================\n",
  "TYPE III MODEL TESTS\n",
  "============================================\n"
)

print(anova_bdnf_ci)


# ============================================================
# 7. FORMAT OMNIBUS MODEL TESTS
# ============================================================

overall_tests <- data.frame(

  Effect =
    rownames(
      anova_bdnf_ci
    ),

  F_value =
    as.numeric(
      anova_bdnf_ci[, "F value"]
    ),

  df_num =
    as.numeric(
      anova_bdnf_ci[, "NumDF"]
    ),

  df_den =
    as.numeric(
      anova_bdnf_ci[, "DenDF"]
    ),

  p_value =
    as.numeric(
      anova_bdnf_ci[, "Pr(>F)"]
    ),

  row.names =
    NULL

) %>%

  mutate(

    Significance =
      case_when(

        p_value < 0.001 ~ "***",

        p_value < 0.01 ~ "**",

        p_value < 0.05 ~ "*",

        TRUE ~ ""

      )

  )


cat(
  "\n============================================\n",
  "OMNIBUS TESTS\n",
  "============================================\n"
)

print(overall_tests)


# ============================================================
# 8. EXTRACT TIME × CI STATUS INTERACTION
# ============================================================

interaction_result <- overall_tests %>%

  filter(
    Effect == "Time:CI_status"
  )


cat(
  "\n============================================\n",
  "TIME × CI STATUS INTERACTION\n",
  "============================================\n"
)

print(interaction_result)


# ============================================================
# 9. FIXED EFFECT COVARIATES
# ============================================================

coef_table <- as.data.frame(
  coef(
    summary(model_bdnf_ci)
  )
)


coef_table$Term <- rownames(
  coef_table
)


fixed_effects <- coef_table %>%

  filter(

    Term %in%
      c(
        "Age",
        "Baseline_BMI"
      )

  ) %>%

  transmute(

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

        Beta > 0 ~ "Positive",

        Beta < 0 ~ "Negative",

        TRUE ~ "No direction"

      ),

    Significance =
      case_when(

        p_value < 0.001 ~ "***",

        p_value < 0.01 ~ "**",

        p_value < 0.05 ~ "*",

        TRUE ~ ""

      )

  )


cat(
  "\n============================================\n",
  "COVARIATE EFFECTS\n",
  "============================================\n"
)

print(fixed_effects)


# ============================================================
# 10. ESTIMATED MARGINAL MEANS BY TIME AND CI STATUS
# ============================================================

emm_bdnf_ci <- emmeans(

  model_bdnf_ci,

  ~ Time | CI_status

)


cat(
  "\n============================================\n",
  "ESTIMATED MARGINAL MEANS\n",
  "============================================\n"
)

print(emm_bdnf_ci)


# ============================================================
# 11. WITHIN-GROUP PLANNED CONTRASTS
#
# T1 vs T0
# T2 vs T0
# T3 vs T0
#
# First obtain RAW p-values.
# Holm correction is then applied across the 3 contrasts
# separately within each CI-status group.
# ============================================================

within_raw <- contrast(

  emm_bdnf_ci,

  method =
    "trt.vs.ctrl",

  ref =
    1,

  adjust =
    "none"

) %>%

  as.data.frame()


within_results <- within_raw %>%

  group_by(
    CI_status
  ) %>%

  mutate(

    Raw_p =
      p.value,

    Holm_p =
      p.adjust(
        Raw_p,
        method = "holm"
      ),

    # BDNF_pro is log10-transformed
    Fold_change =
      10^estimate,

    Percent_change =
      (Fold_change - 1) * 100,

    Significance =
      case_when(

        Holm_p < 0.001 ~ "***",

        Holm_p < 0.01 ~ "**",

        Holm_p < 0.05 ~ "*",

        TRUE ~ ""

      )

  ) %>%

  ungroup()


cat(
  "\n============================================\n",
  "WITHIN-GROUP T1/T2/T3 vs T0\n",
  "HOLM CORRECTION WITHIN EACH CI GROUP\n",
  "============================================\n"
)

print(within_results)


# ============================================================
# 12. SIGNIFICANT WITHIN-GROUP CONTRASTS
# ============================================================

significant_within <- within_results %>%

  filter(
    Holm_p < 0.05
  )


cat(
  "\nHOLM-SIGNIFICANT WITHIN-GROUP CONTRASTS:\n"
)

print(significant_within)


# ============================================================
# 13. BETWEEN-GROUP COMPARISONS AT EACH TIMEPOINT
#
# CI vs NCI at T0, T1, T2, T3
#
# These are useful for determining whether BDNF differs
# between cognitive-status groups at individual timepoints.
#
# Holm correction across the 4 timepoint comparisons.
# ============================================================

emm_between <- emmeans(

  model_bdnf_ci,

  ~ CI_status | Time

)


between_raw <- contrast(

  emm_between,

  method =
    "revpairwise",

  adjust =
    "none"

) %>%

  as.data.frame()


between_results <- between_raw %>%

  mutate(

    Raw_p =
      p.value,

    Holm_p =
      p.adjust(
        Raw_p,
        method = "holm"
      ),

    Fold_change =
      10^estimate,

    Percent_change =
      (Fold_change - 1) * 100,

    Significance =
      case_when(

        Holm_p < 0.001 ~ "***",

        Holm_p < 0.01 ~ "**",

        Holm_p < 0.05 ~ "*",

        TRUE ~ ""

      )

  )


cat(
  "\n============================================\n",
  "CI vs NCI AT EACH TIMEPOINT\n",
  "HOLM CORRECTION ACROSS 4 TIMEPOINTS\n",
  "============================================\n"
)

print(between_results)


# ============================================================
# 14. FORMAT WITHIN-GROUP RESULTS FOR EXPORT
# ============================================================

within_export <- within_results %>%

  select(

    CI_status,

    contrast,

    estimate,

    SE,

    df,

    t.ratio,

    Raw_p,

    Holm_p,

    Fold_change,

    Percent_change,

    Significance

  ) %>%

  mutate(

    estimate =
      signif(
        estimate,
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
      )

  )


# ============================================================
# 15. FORMAT BETWEEN-GROUP RESULTS
# ============================================================

between_export <- between_results %>%

  select(

    Time,

    contrast,

    estimate,

    SE,

    df,

    t.ratio,

    Raw_p,

    Holm_p,

    Fold_change,

    Percent_change,

    Significance

  ) %>%

  mutate(

    estimate =
      signif(
        estimate,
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
      )

  )


# ============================================================
# 16. FORMAT OMNIBUS RESULTS
# ============================================================

overall_export <- overall_tests %>%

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
5
      )

  )


# ============================================================
# 17. FORMAT COVARIATES
# ============================================================

fixed_effects_export <- fixed_effects %>%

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
5
      )

  )


# ============================================================
# 18. CREATE COMPACT SUMMARY CSV
#
# Contains:
#   - Time × CI interaction
#   - NCI T1/T2/T3 vs T0
#   - CI T1/T2/T3 vs T0
#   - CI vs NCI at each timepoint
# ============================================================


# ------------------------------------------------------------
# Interaction row
# ------------------------------------------------------------

interaction_summary <- interaction_result %>%

  transmute(

    Analysis =
      "Omnibus interaction",

    Group =
      NA_character_,

    Timepoint =
      NA_character_,

    Contrast =
      "Time × CI_status",

    Estimate_log10 =
      NA_real_,

    Fold_change =
      NA_real_,

    Percent_change =
      NA_real_,

    SE =
      NA_real_,

    df_num =
      df_num,

    df_den =
      df_den,

    Statistic =
      F_value,

    Statistic_type =
      "F",

    Raw_p =
      p_value,

    Holm_p =
      NA_real_

  )


# ------------------------------------------------------------
# Within-group rows
# ------------------------------------------------------------

within_summary <- within_results %>%

  transmute(

    Analysis =
      "Within-group time contrast",

    Group =
      as.character(
        CI_status
      ),

    Timepoint =
      NA_character_,

    Contrast =
      contrast,

    Estimate_log10 =
      estimate,

    Fold_change =
      Fold_change,

    Percent_change =
      Percent_change,

    SE =
      SE,

    df_num =
      NA_real_,

    df_den =
      df,

    Statistic =
      t.ratio,

    Statistic_type =
      "t",

    Raw_p =
      Raw_p,

    Holm_p =
      Holm_p

  )


# ------------------------------------------------------------
# Between-group rows
# ------------------------------------------------------------

between_summary <- between_results %>%

  transmute(

    Analysis =
      "Between-group contrast",

    Group =
      NA_character_,

    Timepoint =
      as.character(
        Time
      ),

    Contrast =
      contrast,

    Estimate_log10 =
      estimate,

    Fold_change =
      Fold_change,

    Percent_change =
      Percent_change,

    SE =
      SE,

    df_num =
      NA_real_,

    df_den =
      df,

    Statistic =
      t.ratio,

    Statistic_type =
      "t",

    Raw_p =
      Raw_p,

    Holm_p =
      Holm_p

  )


# ------------------------------------------------------------
# Combine
# ------------------------------------------------------------

BDNF_CI_summary <- bind_rows(

  interaction_summary,

  within_summary,

  between_summary

) %>%

  mutate(

    Estimate_log10 =
      signif(
        Estimate_log10,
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

    Statistic =
      round(
        Statistic,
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
# 19. PRINT COMPACT SUMMARY
# ============================================================

cat(
  "\n\n============================================\n",
  "BDNF BY COGNITIVE STATUS SUMMARY\n",
  "============================================\n"
)

print(
  BDNF_CI_summary,
  row.names = FALSE
)


# ============================================================
# 20. EXPORT SUMMARY CSV
# ============================================================

write.csv(

  BDNF_CI_summary,

  "BDNF_CI_Status_Longitudinal_Summary.csv",

  row.names =
    FALSE

)


# ============================================================
# 21. ANALYSIS SETTINGS
# ============================================================

analysis_settings <- data.frame(

  Setting = c(

    "Outcome",

    "Outcome transformation",

    "Model",

    "Primary interaction",

    "Within-group contrasts",

    "Within-group adjustment",

    "Between-group contrasts",

    "Between-group adjustment",

    "Covariates",

    "Model estimation",

    "Degrees of freedom"

  ),

  Value = c(

    "BDNF_pro",

    "Already log10-transformed",

    "BDNF_pro ~ Time * CI_status + Age + Baseline_BMI + (1 | ID)",

    "Time × CI_status",

    "T1 vs T0; T2 vs T0; T3 vs T0 separately within NCI and CI",

    "Holm across 3 contrasts within each cognitive-status group",

    "CI vs NCI at T0, T1, T2 and T3",

    "Holm across 4 timepoint-specific group comparisons",

    "Age + Baseline BMI",

    "Maximum likelihood (REML = FALSE)",

    "Satterthwaite"

  )

)


# ============================================================
# 22. EXPORT ONE EXCEL WORKBOOK
# ============================================================

output_file <-
  "BDNF_CI_Status_Longitudinal_Analysis.xlsx"


write.xlsx(

  list(

    "Sample_Info" =
      sample_info,

    "Overall_Model_Tests" =
      overall_export,

    "Interaction" =
      interaction_result,

    "Within_Group_Holm" =
      within_export,

    "Significant_Within" =
      within_export %>%
      filter(
        Holm_p < 0.05
      ),

    "Between_Group_Holm" =
      between_export,

    "Significant_Between" =
      between_export %>%
      filter(
        Holm_p < 0.05
      ),

    "Fixed_Effects" =
      fixed_effects_export,

    "Summary" =
      BDNF_CI_summary,

    "Analysis_Settings" =
      analysis_settings

  ),

  file =
    output_file,

  overwrite =
    TRUE

)


# ============================================================
# 23. FINAL CONSOLE SUMMARY
# ============================================================

cat(
  "\n\n============================================\n",
  "BDNF BY COGNITIVE STATUS ANALYSIS COMPLETE\n",
  "============================================\n"
)


cat(
  "\nTime × CI status interaction:\n"
)

print(
  interaction_result
)


cat(
  "\nNCI and CI T1/T2/T3 vs T0 contrasts:\n"
)

print(
  within_export
)


cat(
  "\nCI vs NCI comparisons at each timepoint:\n"
)

print(
  between_export
)


cat(
  "\nFiles saved:\n",
  "BDNF_CI_Status_Longitudinal_Summary.csv\n",
  output_file,
  "\n",
  sep = ""
)
