# ============================================================
# BDNF LONGITUDINAL ANALYSIS
#
# MODEL:
#   BDNF_pro ~
#     Time +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# BDNF_pro is already log10-transformed.
#
# MULTIPLE TESTING:
#   Overall Time effect:
#     Single omnibus test - raw p-value retained
#
#   Planned pairwise contrasts:
#     T1 vs T0
#     T2 vs T0
#     T3 vs T0
#
#     Holm correction across the 3 contrasts
#
# Covariates:
#   Age
#   Baseline BMI
#
# Output:
#   One Excel workbook with separate tabs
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

df_bdnf <- df %>%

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

    ID = factor(ID),

    Age = as.numeric(Age),

    Baseline_BMI = as.numeric(Baseline_BMI),

    BDNF_pro = as.numeric(BDNF_pro)

  ) %>%

  filter(

    !is.na(BDNF_pro),

    !is.na(Time),

    !is.na(Age),

    !is.na(Baseline_BMI),

    !is.na(ID)

  ) %>%

  droplevels()


# ============================================================
# 2. SAMPLE INFORMATION
# ============================================================

sample_info <- data.frame(

  Outcome =
    "BDNF_pro",

  N_observations =
    nrow(df_bdnf),

  N_participants =
    n_distinct(df_bdnf$ID),

  N_T0 =
    sum(df_bdnf$Time == "T0"),

  N_T1 =
    sum(df_bdnf$Time == "T1"),

  N_T2 =
    sum(df_bdnf$Time == "T2"),

  N_T3 =
    sum(df_bdnf$Time == "T3")

)


print(sample_info)


# ============================================================
# 3. FIT LINEAR MIXED-EFFECTS MODEL
#
# BDNF_pro is already log10-transformed
# ============================================================

model_bdnf <- lmer(

  BDNF_pro ~
    Time +
    Age +
    Baseline_BMI +
    (1 | ID),

  data =
    df_bdnf,

  REML =
    FALSE

)


# ============================================================
# 4. MODEL SUMMARY
# ============================================================

summary(model_bdnf)


# ============================================================
# 5. TYPE III ANOVA
# SATTERTHWAITE DEGREES OF FREEDOM
# ============================================================

anova_bdnf <- anova(

  model_bdnf,

  type =
    3,

  ddf =
    "Satterthwaite"

)


print(anova_bdnf)


# ============================================================
# 6. OVERALL TIME EFFECT
# ============================================================

overall_time <- data.frame(

  Outcome =
    "BDNF_pro",

  Effect =
    "Time",

  F_value =
    as.numeric(
      anova_bdnf[
        "Time",
        "F value"
      ]
    ),

  df_num =
    as.numeric(
      anova_bdnf[
        "Time",
        "NumDF"
      ]
    ),

  df_den =
    as.numeric(
      anova_bdnf[
        "Time",
        "DenDF"
      ]
    ),

  p_value =
    as.numeric(
      anova_bdnf[
        "Time",
        "Pr(>F)"
      ]
    ),

  row.names =
    NULL

)


overall_time <- overall_time %>%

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
  "OVERALL TIME EFFECT\n",
  "============================================\n"
)


print(overall_time)


# ============================================================
# 7. FIXED EFFECT COVARIATES
# AGE + BASELINE BMI
# ============================================================

coef_table <- as.data.frame(
  coef(
    summary(model_bdnf)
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
  "FIXED EFFECT COVARIATES\n",
  "============================================\n"
)


print(fixed_effects)


# ============================================================
# 8. ESTIMATED MARGINAL MEANS
# ============================================================

emm_bdnf <- emmeans(

  model_bdnf,

  ~ Time

)


print(emm_bdnf)


# ============================================================
# 9. PLANNED CONTRASTS
#
# T1 vs T0
# T2 vs T0
# T3 vs T0
#
# Holm correction across the three contrasts
# ============================================================

contrasts_bdnf <- contrast(

  emm_bdnf,

  method =
    "trt.vs.ctrl",

  ref =
    1,

  adjust =
    "holm"

)


pairwise_results <- as.data.frame(
  contrasts_bdnf
)


# p.value returned by emmeans is already Holm-adjusted
pairwise_results$Holm_p <-
  pairwise_results$p.value


pairwise_results <- pairwise_results %>%

  mutate(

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
  "T1/T2/T3 vs T0\n",
  "HOLM CORRECTION ACROSS 3 CONTRASTS\n",
  "============================================\n"
)


print(pairwise_results)


# ============================================================
# 10. SIGNIFICANT PAIRWISE RESULTS
# ============================================================

significant_pairwise <- pairwise_results %>%

  filter(
    Holm_p < 0.05
  )


cat(
  "\nHOLM-SIGNIFICANT PAIRWISE RESULTS:\n"
)


print(significant_pairwise)


# ============================================================
# 11. FORMAT OUTPUT TABLES
# ============================================================

overall_time_export <- overall_time %>%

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


pairwise_export <- pairwise_results %>%

  select(

    contrast,

    estimate,

    SE,

    df,

    t.ratio,

    Holm_p,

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

    Holm_p =
      signif(
        Holm_p,
4
      )

  )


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
4
      )

  )


# ============================================================
# 12. ANALYSIS SETTINGS
# ============================================================

analysis_settings <- data.frame(

  Setting = c(

    "Outcome",

    "Outcome transformation",

    "Model",

    "Overall Time test",

    "Pairwise contrasts",

    "Pairwise multiple testing",

    "Covariates",

    "Model estimation",

    "Degrees of freedom"

  ),

  Value = c(

    "BDNF_pro",

    "Already log10-transformed",

    "BDNF_pro ~ Time + Age + Baseline_BMI + (1 | ID)",

    "Type III omnibus Time effect",

    "T1 vs T0; T2 vs T0; T3 vs T0",

    "Holm correction across 3 planned contrasts",

    "Age + Baseline BMI",

    "Maximum likelihood (REML = FALSE)",

    "Satterthwaite"

  )

)


# ============================================================
# 13. EXPORT TO ONE EXCEL WORKBOOK
# ============================================================

output_file <-
  "BDNF_Longitudinal_Analysis.xlsx"


write.xlsx(

  list(

    "Sample_Info" =
      sample_info,

    "Overall_Time" =
      overall_time_export,

    "Pairwise_T0_Holm" =
      pairwise_export,

    "Significant_Pairwise" =
      significant_pairwise,

    "Fixed_Effects" =
      fixed_effects_export,

    "Analysis_Settings" =
      analysis_settings

  ),

  file =
    output_file,

  overwrite =
    TRUE

)


# ============================================================
# 14. FINAL SUMMARY
# ============================================================

cat(
  "\n\n============================================\n",
  "BDNF LONGITUDINAL ANALYSIS COMPLETE\n",
  "============================================\n"
)


cat(
  "\nOverall Time effect:\n"
)


print(
  overall_time_export
)


cat(
  "\nT1/T2/T3 vs T0 with Holm correction:\n"
)


print(
  pairwise_export
)


cat(
  "\nSignificant covariates:\n"
)


print(
  fixed_effects_export %>%
    filter(
      p_value < 0.05
    )
)


cat(
  "\nOutput workbook:\n",
  output_file,
  "\n",
  sep = ""
)
