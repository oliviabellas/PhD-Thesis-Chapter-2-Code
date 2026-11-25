# ============================================================
# TIME-DEPENDENT METABOLITE COUPLING
# 24-METABOLITE PANEL
#
# MODEL:
#
#   log(Metabolite_Y) ~
#     log(Metabolite_X) * Timepoint +
#     Age +
#     Baseline_BMI +
#     (1 | ID)
#
# PRIMARY INFERENCE:
#
#   Omnibus log(Metabolite_X) × Timepoint interaction
#   tested using Type III Wald chi-square tests.
#
# MULTIPLE TESTING:
#
#   BH correction across all 276 unique metabolite pairs.
#
# OUTPUTS:
#
#   beta_T0
#   beta_T1
#   beta_T2
#   beta_T3
#   omnibus chi-square
#   raw p-value
#   BH-adjusted p-value
#   sample size for each pair
#
# 24 metabolites = 276 unique primary-orientation pairs
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(car)
library(readr)
library(openxlsx)


# ============================================================
# 1. PREPARE DATA
# ============================================================

df_time <- df_plot %>%
  mutate(

    ID = factor(ID),

    Timepoint = factor(
      trimws(as.character(Timepoint)),
      levels = c("T0", "T1", "T2", "T3")
    ),

    Age = as.numeric(Age),

    Baseline_BMI = as.numeric(Baseline_BMI)

  ) %>%

  filter(
    !is.na(Timepoint)
  )


# ============================================================
# 2. DEFINE FINAL 24-METABOLITE PANEL
#
# These are the R-safe column names used in df_plot
# ============================================================

metabolites_24 <- c(

  "X2AG",
  "AEA",
  "AA",
  "EA",
  "Glycerol",
  "Linoleic_acid",

  "X2.arachidonyl.sn.glycero.3.phosphoethanolamine",
  "Glycerophospho.N.palmitoyl.ethanolamine",
  "X1.linoleoyl.sn.glycero.3.phosphoethanolamine",

  "X2.Monolinolein",
  "alpha.Linolenic.Acid",
  "Docosahexaenoic.Acid",
  "Oleic.acid",
  "Palmitoleic.acid",

  "X9.HpODE",
  "X12_13.DiHOME",
  "X9_10.dihydroxy.12Z.octadecenoic.acid",
  "X12_13Ep.9.KODE",
  "X13.oxotrideca.9_11.dienoic.acid",

  "Sphingosine.1.phosphate_d16_1",
  "Sphingosine.1.phosphate",
  "sphinganine.1.phosphate",

  "X1.Linoleoyl.2.Hydroxy.sn.glycero.3.PC",
  "lysophosphatidylethanolamine"

)


# ============================================================
# 3. DISPLAY LABELS
#
# Short labels used in figures/results tables
# ============================================================

display_names <- c(

  "X2AG" =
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

  "X2.arachidonyl.sn.glycero.3.phosphoethanolamine" =
    "ArPE",

  "Glycerophospho.N.palmitoyl.ethanolamine" =
    "GP-PEA",

  "X1.linoleoyl.sn.glycero.3.phosphoethanolamine" =
    "LysoPE (18:2)",

  "X2.Monolinolein" =
    "2-LG",

  "alpha.Linolenic.Acid" =
    "ALA",

  "Docosahexaenoic.Acid" =
    "DHA",

  "Oleic.acid" =
    "OA",

  "Palmitoleic.acid" =
    "POA",

  "X9.HpODE" =
    "9-HpODE",

  "X12_13.DiHOME" =
    "12,13-DiHOME",

  "X9_10.dihydroxy.12Z.octadecenoic.acid" =
    "9,10-DiHOME",

  "X12_13Ep.9.KODE" =
    "12,13-Ep-9-KODE",

  "X13.oxotrideca.9_11.dienoic.acid" =
    "13-oxoTDA",

  "Sphingosine.1.phosphate_d16_1" =
    "S1P (d16:1)",

  "Sphingosine.1.phosphate" =
    "S1P",

  "sphinganine.1.phosphate" =
    "Sa1P",

  "X1.Linoleoyl.2.Hydroxy.sn.glycero.3.PC" =
    "LPC (18:2)",

  "lysophosphatidylethanolamine" =
    "LPE"

)


# ============================================================
# 4. CHECK ALL METABOLITES EXIST
# ============================================================

missing_mets <- setdiff(
  metabolites_24,
  names(df_time)
)


if(length(missing_mets) > 0) {

  cat(
    "\nMissing metabolites:\n"
  )

  print(
    missing_mets
  )

  stop(
    "Analysis stopped because one or more metabolites are missing."
  )

} else {

  cat(
    "\nAll 24 metabolites found.\n"
  )

}


# ============================================================
# 5. CHECK ZERO / NEGATIVE VALUES
#
# Natural-log transformation requires > 0.
#
# This is especially important for the corrected 2-AG value.
# ============================================================

log_check <- tibble(

  Metabolite =
    metabolites_24,

  Label =
    unname(
      display_names[metabolites_24]
    ),

  Minimum =
    map_dbl(

      metabolites_24,

      ~ min(
        df_time[[.x]],
        na.rm = TRUE
      )

    ),

  N_zero =
    map_int(

      metabolites_24,

      ~ sum(
        df_time[[.x]] == 0,
        na.rm = TRUE
      )

    ),

  N_negative =
    map_int(

      metabolites_24,

      ~ sum(
        df_time[[.x]] < 0,
        na.rm = TRUE
      )

    ),

  N_missing =
    map_int(

      metabolites_24,

      ~ sum(
        is.na(
          df_time[[.x]]
        )
      )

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
  n = Inf
)


# ------------------------------------------------------------
# Explicit 2-AG check
# ------------------------------------------------------------

cat(
  "\n2-AG CHECK:\n"
)

print(
  log_check %>%
    filter(
      Label == "2-AG"
    )
)


# ============================================================
# 6. LOG-TRANSFORM METABOLITES
#
# Non-positive values become NA for that metabolite only.
# ============================================================

log_names <- paste0(
  "log_m",
  seq_along(
    metabolites_24
  )
)


for(i in seq_along(metabolites_24)) {

  df_time[[log_names[i]]] <- ifelse(

    df_time[[metabolites_24[i]]] > 0,

    log(
      df_time[[metabolites_24[i]]]
    ),

    NA_real_

  )

}


# ============================================================
# 7. LOOKUP TABLE
# ============================================================

metabolite_lookup <- tibble(

  metabolite =
    metabolites_24,

  display_name =
    unname(
      display_names[
        metabolites_24
      ]
    ),

  log_var =
    log_names

)


# ============================================================
# 8. CREATE ALL UNIQUE PRIMARY-ORIENTATION PAIRS
#
# 24 choose 2 = 276 pairs
# ============================================================

pairs_24 <- combn(

  log_names,

  2,

  simplify =
    FALSE

)


cat(
  "\nNumber of primary-orientation pairs:",
  length(pairs_24),
  "\n"
)


if(length(pairs_24) != 276) {

  stop(
    "Expected 276 unique metabolite pairs."
  )

}


# ============================================================
# 9. FUNCTION TO RUN ONE TIME-COUPLING MODEL
# ============================================================

run_time_model_with_slopes <- function(pair) {


  outcome <-
    pair[1]

  predictor <-
    pair[2]


  # ----------------------------------------------------------
  # Pair-specific complete-case dataset
  # ----------------------------------------------------------

  dat <- df_time %>%

    select(

      ID,

      Timepoint,

      Age,

      Baseline_BMI,

      all_of(
        c(
          outcome,
          predictor
        )
      )

    ) %>%

    drop_na() %>%

    filter(

      is.finite(
        .data[[outcome]]
      ),

      is.finite(
        .data[[predictor]]
      )

    ) %>%

    droplevels()


  n_obs <-
    nrow(dat)

  n_ID <-
    n_distinct(
      dat$ID
    )


  # ----------------------------------------------------------
  # Timepoint-specific observation counts
  # ----------------------------------------------------------

  n_T0 <-
    sum(
      dat$Timepoint == "T0"
    )

  n_T1 <-
    sum(
      dat$Timepoint == "T1"
    )

  n_T2 <-
    sum(
      dat$Timepoint == "T2"
    )

  n_T3 <-
    sum(
      dat$Timepoint == "T3"
    )


  # ----------------------------------------------------------
  # Minimum-data requirement
  # ----------------------------------------------------------

  if(
    n_obs < 20 ||
    n_ID < 5 ||
    n_distinct(dat$Timepoint) < 2
  ) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n_obs =
          n_obs,

        n_ID =
          n_ID,

        n_T0 =
          n_T0,

        n_T1 =
          n_T1,

        n_T2 =
          n_T2,

        n_T3 =
          n_T3,

        beta_T0 =
          NA_real_,

        beta_T1 =
          NA_real_,

        beta_T2 =
          NA_real_,

        beta_T3 =
          NA_real_,

        chisq =
          NA_real_,

        df =
          NA_real_,

        p_value =
          NA_real_,

        singular =
          NA,

        error =
          "Too few observations"

      )

    )

  }


  # ==========================================================
  # MODEL
  # ==========================================================

  f <- as.formula(

    paste0(

      outcome,

      " ~ ",

      predictor,

      " * Timepoint + ",

      "Age + Baseline_BMI + (1 | ID)"

    )

  )


  mod <- try(

    lmer(

      f,

      data =
        dat,

      REML =
        FALSE,

      control =
        lmerControl(

          optimizer =
            "bobyqa",

          optCtrl =
            list(
              maxfun = 1e5
            )

        )

    ),

    silent =
      TRUE

  )


  # ----------------------------------------------------------
  # Model failure
  # ----------------------------------------------------------

  if(inherits(mod, "try-error")) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n_obs =
          n_obs,

        n_ID =
          n_ID,

        n_T0 =
          n_T0,

        n_T1 =
          n_T1,

        n_T2 =
          n_T2,

        n_T3 =
          n_T3,

        beta_T0 =
          NA_real_,

        beta_T1 =
          NA_real_,

        beta_T2 =
          NA_real_,

        beta_T3 =
          NA_real_,

        chisq =
          NA_real_,

        df =
          NA_real_,

        p_value =
          NA_real_,

        singular =
          NA,

        error =
          as.character(mod)

      )

    )

  }


  # ----------------------------------------------------------
  # Singularity check
  # ----------------------------------------------------------

  singular_flag <-
    isSingular(
      mod,
      tol = 1e-4
    )


  # ==========================================================
  # FIXED EFFECTS
  # ==========================================================

  fixed <-
    fixef(mod)


  # ----------------------------------------------------------
  # Baseline slope = predictor coefficient at T0
  # ----------------------------------------------------------

  beta_T0 <-
    unname(
      fixed[predictor]
    )


  # ----------------------------------------------------------
  # Extract predictor × Timepoint interaction contribution
  # ----------------------------------------------------------

  get_interaction <- function(tp) {


    term1 <- paste0(
      predictor,
      ":Timepoint",
      tp
    )


    term2 <- paste0(
      "Timepoint",
      tp,
      ":",
      predictor
    )


    if(term1 %in% names(fixed)) {

      return(
        unname(
          fixed[term1]
        )
      )

    }


    if(term2 %in% names(fixed)) {

      return(
        unname(
          fixed[term2]
        )
      )

    }


    return(
0
    )

  }


  # ----------------------------------------------------------
  # Timepoint-specific coupling slopes
  # ----------------------------------------------------------

  beta_T1 <-
    beta_T0 +
    get_interaction(
      "T1"
    )


  beta_T2 <-
    beta_T0 +
    get_interaction(
      "T2"
    )


  beta_T3 <-
    beta_T0 +
    get_interaction(
      "T3"
    )


  # ==========================================================
  # TYPE III WALD CHI-SQUARE INTERACTION TEST
  # ==========================================================

  aov_tab <- try(

    car::Anova(

      mod,

      type =
3

    ),

    silent =
      TRUE

  )


  if(inherits(aov_tab, "try-error")) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n_obs =
          n_obs,

        n_ID =
          n_ID,

        n_T0 =
          n_T0,

        n_T1 =
          n_T1,

        n_T2 =
          n_T2,

        n_T3 =
          n_T3,

        beta_T0 =
          beta_T0,

        beta_T1 =
          beta_T1,

        beta_T2 =
          beta_T2,

        beta_T3 =
          beta_T3,

        chisq =
          NA_real_,

        df =
          NA_real_,

        p_value =
          NA_real_,

        singular =
          singular_flag,

        error =
          "Anova failed"

      )

    )

  }


  # ----------------------------------------------------------
  # Find predictor × Timepoint interaction row
  # ----------------------------------------------------------

  interaction_candidates <- c(

    paste0(
      predictor,
      ":Timepoint"
    ),

    paste0(
      "Timepoint:",
      predictor
    )

  )


  interaction_row <- rownames(aov_tab)[

    rownames(aov_tab) %in%
      interaction_candidates

  ]


  if(length(interaction_row) == 0) {


    chisq_val <-
      NA_real_

    df_val <-
      NA_real_

    p_val <-
      NA_real_

    err <-
      "Interaction row not found"


  } else {


    chisq_val <-
      aov_tab[
        interaction_row[1],
        "Chisq"
      ]


    df_val <-
      aov_tab[
        interaction_row[1],
        "Df"
      ]


    p_val <-
      aov_tab[
        interaction_row[1],
        "Pr(>Chisq)"
      ]


    err <-
      NA_character_

  }


  # ==========================================================
  # RETURN
  # ==========================================================

  tibble(

    Outcome_log =
      outcome,

    Predictor_log =
      predictor,

    n_obs =
      n_obs,

    n_ID =
      n_ID,

    n_T0 =
      n_T0,

    n_T1 =
      n_T1,

    n_T2 =
      n_T2,

    n_T3 =
      n_T3,

    beta_T0 =
      beta_T0,

    beta_T1 =
      beta_T1,

    beta_T2 =
      beta_T2,

    beta_T3 =
      beta_T3,

    chisq =
      chisq_val,

    df =
      df_val,

    p_value =
      p_val,

    singular =
      singular_flag,

    error =
      err

  )

}


# ============================================================
# 10. RUN ALL 276 PRIMARY MODELS
# ============================================================

time_primary_results <- map_dfr(

  pairs_24,

  run_time_model_with_slopes

)


# ============================================================
# 11. ADD METABOLITE NAMES
# ============================================================

time_primary_results <- time_primary_results %>%

  left_join(

    metabolite_lookup,

    by =
      c(
        "Outcome_log" =
          "log_var"
      )

  ) %>%

  rename(

    Outcome =
      metabolite,

    Outcome_name =
      display_name

  ) %>%


  left_join(

    metabolite_lookup,

    by =
      c(
        "Predictor_log" =
          "log_var"
      )

  ) %>%

  rename(

    Predictor =
      metabolite,

    Predictor_name =
      display_name

  )


# ============================================================
# 12. BH CORRECTION ACROSS ALL 276 OMNIBUS INTERACTION TESTS
# ============================================================

time_primary_results <- time_primary_results %>%

  mutate(

    Pair =
      paste(
        Outcome_name,
        Predictor_name,
        sep = " ~ "
      ),

    p_BH =
      p.adjust(
        p_value,
        method = "BH"
      ),

    significant_BH =
      !is.na(p_BH) &
      p_BH < 0.05

  ) %>%

  select(

    Pair,

    Outcome,
    Outcome_name,

    Predictor,
    Predictor_name,

    n_obs,
    n_ID,

    n_T0,
    n_T1,
    n_T2,
    n_T3,

    beta_T0,
    beta_T1,
    beta_T2,
    beta_T3,

    chisq,
    df,

    p_value,
    p_BH,

    significant_BH,

    singular,
    error

  ) %>%

  arrange(
    p_BH
  )


# ============================================================
# 13. SIGNIFICANT PRIMARY RESULTS
# ============================================================

time_primary_significant <- time_primary_results %>%

  filter(
    significant_BH
  )


cat(
  "\n\n============================================\n"
)

cat(
  "BH-SIGNIFICANT TIME-DEPENDENT COUPLING PAIRS\n"
)

cat(
  "============================================\n"
)

print(
  time_primary_significant,
  n = Inf
)


# ============================================================
# 14. SUMMARY
# ============================================================

time_primary_summary <- time_primary_results %>%

  summarise(

    total_pairs =
      n(),

    successfully_tested =
      sum(
        !is.na(p_value)
      ),

    models_with_errors =
      sum(
        !is.na(error)
      ),

    singular_models =
      sum(
        singular %in% TRUE,
        na.rm = TRUE
      ),

    nominal_p_less_0.05 =
      sum(
        p_value < 0.05,
        na.rm = TRUE
      ),

    BH_significant =
      sum(
        significant_BH,
        na.rm = TRUE
      )

  )


cat(
  "\n\n============================================\n"
)

cat(
  "ANALYSIS SUMMARY\n"
)

cat(
  "============================================\n"
)

print(
  time_primary_summary
)


# ============================================================
# 15. SAMPLE SIZE RANGE
# ============================================================

sample_size_summary <- time_primary_results %>%

  summarise(

    min_observations =
      min(
        n_obs,
        na.rm = TRUE
      ),

    max_observations =
      max(
        n_obs,
        na.rm = TRUE
      ),

    min_participants =
      min(
        n_ID,
        na.rm = TRUE
      ),

    max_participants =
      max(
        n_ID,
        na.rm = TRUE
      )

  )


cat(
  "\n\nPAIR-SPECIFIC SAMPLE SIZE RANGE:\n"
)

print(
  sample_size_summary
)


# ============================================================
# 16. FORMAT FOR EXPORT
# ============================================================

time_primary_export <- time_primary_results %>%

  mutate(

    across(

      c(
        beta_T0,
        beta_T1,
        beta_T2,
        beta_T3,
        chisq
      ),

      ~ round(
        .x,
4
      )

    ),

    p_value =
      signif(
        p_value,
5
      ),

    p_BH =
      signif(
        p_BH,
5
      )

  )


time_primary_significant_export <-
  time_primary_export %>%

  filter(
    significant_BH
  )


# ============================================================
# 17. EXPORT CSV FILES
# ============================================================

write_csv(

  time_primary_export,

  paste0(

    "Time_Coupling_Primary_LMM_",
    "24Metabolites_",
    "All_276_Pairs.csv"

  )

)


write_csv(

  time_primary_significant_export,

  paste0(

    "Time_Coupling_Primary_LMM_",
    "24Metabolites_",
    "BH_Significant.csv"

  )

)


# ============================================================
# 18. EXPORT ONE EXCEL WORKBOOK
# ============================================================

write.xlsx(

  list(

    "All_276_Pairs" =
      time_primary_export,

    "BH_Significant" =
      time_primary_significant_export,

    "Analysis_Summary" =
      time_primary_summary,

    "Sample_Size_Range" =
      sample_size_summary,

    "Log_Check" =
      log_check

  ),

  file =
    "Time_Coupling_Primary_LMM_24Metabolites.xlsx",

  overwrite =
    TRUE

)


# ============================================================
# 19. FINAL PRINT
# ============================================================

cat(
  "\n\n============================================\n"
)

cat(
  "TIME-COUPLING ANALYSIS COMPLETE\n"
)

cat(
  "============================================\n"
)


cat(
  "\nStatistical framework:\n"
)

cat(
  "log(Y) ~ log(X) * Timepoint + Age + Baseline_BMI + (1 | ID)\n"
)


cat(
  "\nOmnibus interaction test:\n"
)

cat(
  "Type III Wald chi-square\n"
)


cat(
  "\nMultiple-testing correction:\n"
)

cat(
  "Benjamini-Hochberg across all 276 primary-orientation pairs\n"
)


cat(
  "\nBH-significant pairs:\n"
)

print(
  time_primary_significant,
  n = Inf
)


cat(
  "\nOutput workbook:\n"
)

cat(
  "Time_Coupling_Primary_LMM_24Metabolites.xlsx\n"
)
