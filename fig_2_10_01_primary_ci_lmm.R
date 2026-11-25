# ============================================================
# ANALYSIS 1: PRIMARY CI-STATUS LMM
# FINAL 24-METABOLITE PANEL
#
# Model:
# log(Metabolite_Y) ~ log(Metabolite_X) * CI_status +
#                     Timepoint + Age + Baseline_BMI + (1 | ID)
#
# CI is the reference group
#
# Outputs:
# beta_CI       = coupling slope in CI participants
# beta_NCI      = coupling slope in NCI participants
# delta_beta    = beta_NCI - beta_CI
# p.value       = CI_status interaction p-value
# p_BH          = BH-adjusted interaction p-value
#
# 24 metabolites = 276 unique primary-orientation pairs
#
# All results exported to ONE Excel workbook
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(openxlsx)


# ============================================================
# 1. PREP DATA
# ============================================================

df_ci <- df %>%

  filter(
    CI_status %in% c(
      "ci",
      "nci"
    )
  ) %>%

  mutate(

    # CI is the reference group
    CI_status = factor(
      CI_status,
      levels = c(
        "ci",
        "nci"
      )
    ),

    Timepoint = trimws(
      as.character(
        Timepoint
      )
    ),

    Timepoint = factor(
      Timepoint,
      levels = c(
        "T0",
        "T1",
        "T2",
        "T3"
      )
    ),

    Age = as.numeric(
      Age
    ),

    Baseline_BMI = as.numeric(
      Baseline_BMI
    ),

    ID = factor(
      ID
    )

  ) %>%

  filter(
    !is.na(
      Timepoint
    )
  )


# ============================================================
# 2. DEFINE FINAL 24-METABOLITE PANEL
# Actual column names in df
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
# 3. CHECK ALL 24 METABOLITES EXIST
# ============================================================

missing_mets <- setdiff(
  metabolites_24,
  names(
    df_ci
  )
)

if (
  length(
    missing_mets
  ) > 0
) {

  stop(
    "Missing metabolites: ",
    paste(
      missing_mets,
      collapse = ", "
    )
  )

}

cat(
  "All 24 metabolites found.\n"
)


# ============================================================
# 4. DISPLAY NAMES
# ============================================================

display_names <- c(

  "2AG" =
    "2-Arachidonoylglycerol",

  "AEA" =
    "Anandamide",

  "AA" =
    "Arachidonic acid",

  "EA" =
    "Ethanolamine",

  "Glycerol" =
    "Glycerol",

  "Linoleic_acid" =
    "Linoleic acid",

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine" =
    "2-arachidonyl-sn-glycero-3-phosphoethanolamine",

  "Glycerophospho-N-palmitoyl ethanolamine" =
    "Glycerophospho-N-palmitoyl ethanolamine",

  "1-linoleoyl-sn-glycero-3-phosphoethanolamine" =
    "1-Linoleoyl-sn-glycero-3-phosphoethanolamine",

  "2-Monolinolein" =
    "2-Linoleoylglycerol",

  "alpha-Linolenic Acid" =
    "α-Linolenic acid",

  "Docosahexaenoic Acid" =
    "Docosahexaenoic acid",

  "Oleic acid" =
    "Oleic acid",

  "Palmitoleic acid" =
    "Palmitoleic acid",

  "9-HpODE" =
    "9-HpODE",

  "12_13-DiHOME" =
    "12,13-DiHOME",

  "9_10-dihydroxy-12Z-octadecenoic acid" =
    "9,10-DiHOME",

  "12_13Ep-9-KODE" =
    "12,13-Ep-9-KODE",

  "13-oxotrideca-9_11-dienoic acid" =
    "13-Oxotrideca-9,11-dienoic acid",

  "Sphingosine-1-phosphate_d16_1" =
    "Sphingosine-1-phosphate (d16:1)",

  "Sphingosine 1-phosphate" =
    "Sphingosine-1-phosphate",

  "sphinganine 1-phosphate" =
    "Sphinganine-1-phosphate",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC" =
    "1-Linoleoyl-2-hydroxy-sn-glycero-3-phosphocholine",

  "lysophosphatidylethanolamine" =
    "Lysophosphatidylethanolamine"

)


# Check display names are complete

missing_display_names <- setdiff(
  metabolites_24,
  names(
    display_names
  )
)

if (
  length(
    missing_display_names
  ) > 0
) {

  stop(
    "Missing display names for: ",
    paste(
      missing_display_names,
      collapse = ", "
    )
  )

}


# ============================================================
# 5. LOG-POSITIVITY / DATA CHECK
# ============================================================

log_check <- map_dfr(

  metabolites_24,

  function(
    met
  ) {

    x <- df_ci[[met]]

    tibble(

      Metabolite =
        met,

      Display_name =
        unname(
          display_names[met]
        ),

      Minimum =
        if (
          all(
            is.na(
              x
            )
          )
        ) {

          NA_real_

        } else {

          min(
            x,
            na.rm = TRUE
          )

        },

      N_zero =
        sum(
          x == 0,
          na.rm = TRUE
        ),

      N_negative =
        sum(
          x < 0,
          na.rm = TRUE
        ),

      N_missing =
        sum(
          is.na(
            x
          )
        )

    )

  }

)


print(
  log_check,
  n = Inf
)


# ============================================================
# 6. LOG TRANSFORM WITH SAFE VARIABLE NAMES
# ============================================================

log_names <- paste0(
  "log_m",
  seq_along(
    metabolites_24
  )
)


for (
  i in seq_along(
    metabolites_24
  )
) {

  df_ci[[log_names[i]]] <- ifelse(

    df_ci[[metabolites_24[i]]] > 0,

    log(
      df_ci[[metabolites_24[i]]]
    ),

    NA_real_

  )

}


# ============================================================
# 7. METABOLITE LOOKUP TABLE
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


print(
  metabolite_lookup,
  n = Inf
)


# ============================================================
# 8. CREATE ALL PRIMARY-ORIENTATION PAIRS
# ============================================================

pairs_24 <- combn(

  log_names,

  2,

  simplify =
    FALSE

)


cat(
  "Number of metabolite pairs: ",
  length(
    pairs_24
  ),
  "\n",
  sep = ""
)


stopifnot(
  length(
    pairs_24
  ) == 276
)


# ============================================================
# 9. FUNCTION TO RUN ONE CI-STATUS LMM
# ============================================================

run_pair_model_24 <- function(
  pair
) {

  outcome <-
    pair[1]

  predictor <-
    pair[2]


  # ----------------------------------------------------------
  # Pair-specific complete-case data
  # ----------------------------------------------------------

  dat <- df_ci %>%

    select(

      ID,
      CI_status,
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

    )


  # ----------------------------------------------------------
  # Sample-size information
  # ----------------------------------------------------------

  n_obs <-
    nrow(
      dat
    )

  n_ID <-
    n_distinct(
      dat$ID
    )


  n_obs_CI <-
    sum(
      dat$CI_status == "ci"
    )


  n_obs_NCI <-
    sum(
      dat$CI_status == "nci"
    )


  n_ID_CI <- dat %>%

    filter(
      CI_status == "ci"
    ) %>%

    summarise(
      n =
        n_distinct(
          ID
        )
    ) %>%

    pull(
      n
    )


  n_ID_NCI <- dat %>%

    filter(
      CI_status == "nci"
    ) %>%

    summarise(
      n =
        n_distinct(
          ID
        )
    ) %>%

    pull(
      n
    )


  group_counts <- table(
    droplevels(
      dat$CI_status
    )
  )


  # ----------------------------------------------------------
  # Minimum data requirements
  # ----------------------------------------------------------

  if (

    n_obs < 10 ||

    n_ID < 5 ||

    length(
      group_counts
    ) < 2 ||

    any(
      group_counts < 3
    )

  ) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n =
          n_obs,

        n_ID =
          n_ID,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        beta_CI =
          NA_real_,

        beta_NCI =
          NA_real_,

        delta_beta =
          NA_real_,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        singular =
          NA,

        error =
          "Insufficient data"

      )

    )

  }


  # ----------------------------------------------------------
  # Model formula
  # ----------------------------------------------------------

  f <- as.formula(

    paste0(

      outcome,

      " ~ ",

      predictor,

      " * CI_status + ",

      "Timepoint + Age + Baseline_BMI + (1 | ID)"

    )

  )


  # ----------------------------------------------------------
  # Fit model
  # ----------------------------------------------------------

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
  # Handle model failure
  # ----------------------------------------------------------

  if (
    inherits(
      mod,
      "try-error"
    )
  ) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n =
          n_obs,

        n_ID =
          n_ID,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        beta_CI =
          NA_real_,

        beta_NCI =
          NA_real_,

        delta_beta =
          NA_real_,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        singular =
          NA,

        error =
          as.character(
            mod
          )

      )

    )

  }


  # ----------------------------------------------------------
  # Singular-fit check
  # ----------------------------------------------------------

  singular <- lme4::isSingular(
    mod,
    tol = 1e-4
  )


  # ----------------------------------------------------------
  # Extract fixed effects
  #
  # CI is reference group
  #
  # beta_CI:
  # predictor slope in CI participants
  #
  # delta_beta:
  # beta_NCI - beta_CI
  #
  # beta_NCI:
  # beta_CI + delta_beta
  # ----------------------------------------------------------

  fixed <-
    fixef(
      mod
    )


  predictor_term <-
    predictor


  interaction_term_1 <- paste0(
    predictor,
    ":CI_statusnci"
  )


  interaction_term_2 <- paste0(
    "CI_statusnci:",
    predictor
  )


  if (

    interaction_term_1 %in%
      names(
        fixed
      )

  ) {

    interaction_term <-
      interaction_term_1

  } else if (

    interaction_term_2 %in%
      names(
        fixed
      )

  ) {

    interaction_term <-
      interaction_term_2

  } else {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n =
          n_obs,

        n_ID =
          n_ID,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        beta_CI =
          NA_real_,

        beta_NCI =
          NA_real_,

        delta_beta =
          NA_real_,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        singular =
          singular,

        error =
          "Interaction term not found"

      )

    )

  }


  # ----------------------------------------------------------
  # Group-specific slopes
  # ----------------------------------------------------------

  beta_CI <- unname(
    fixed[
      predictor_term
    ]
  )


  delta_beta <- unname(
    fixed[
      interaction_term
    ]
  )


  beta_NCI <-
    beta_CI +
    delta_beta


  # ----------------------------------------------------------
  # Extract interaction statistics
  # ----------------------------------------------------------

  interaction_stats <- broom.mixed::tidy(

    mod,

    effects =
      "fixed"

  ) %>%

    filter(
      term ==
        interaction_term
    )


  if (
    nrow(
      interaction_stats
    ) == 0
  ) {

    return(

      tibble(

        Outcome_log =
          outcome,

        Predictor_log =
          predictor,

        n =
          n_obs,

        n_ID =
          n_ID,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        beta_CI =
          beta_CI,

        beta_NCI =
          beta_NCI,

        delta_beta =
          delta_beta,

        estimate =
          NA_real_,

        std.error =
          NA_real_,

        statistic =
          NA_real_,

        p.value =
          NA_real_,

        singular =
          singular,

        error =
          "Interaction statistics not found"

      )

    )

  }


  # ----------------------------------------------------------
  # Return model result
  # ----------------------------------------------------------

  tibble(

    Outcome_log =
      outcome,

    Predictor_log =
      predictor,

    n =
      n_obs,

    n_ID =
      n_ID,

    n_obs_CI =
      n_obs_CI,

    n_obs_NCI =
      n_obs_NCI,

    n_ID_CI =
      n_ID_CI,

    n_ID_NCI =
      n_ID_NCI,

    beta_CI =
      beta_CI,

    beta_NCI =
      beta_NCI,

    # NCI - CI
    delta_beta =
      delta_beta,

    estimate =
      interaction_stats$estimate[1],

    std.error =
      interaction_stats$std.error[1],

    statistic =
      interaction_stats$statistic[1],

    p.value =
      interaction_stats$p.value[1],

    singular =
      singular,

    error =
      NA_character_

  )

}


# ============================================================
# 10. RUN ALL 276 PRIMARY MODELS
# ============================================================

coupling_CI_results_24_with_slopes <- map_dfr(

  pairs_24,

  run_pair_model_24

) %>%


  # ----------------------------------------------------------
  # Add outcome metabolite information
  # ----------------------------------------------------------

  left_join(

    metabolite_lookup,

    by = c(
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


  # ----------------------------------------------------------
  # Add predictor metabolite information
  # ----------------------------------------------------------

  left_join(

    metabolite_lookup,

    by = c(
      "Predictor_log" =
        "log_var"
    )

  ) %>%

  rename(

    Predictor =
      metabolite,

    Predictor_name =
      display_name

  ) %>%


  # ----------------------------------------------------------
  # Pair label + BH correction
  # ----------------------------------------------------------

  mutate(

    Pair = paste(
      Outcome_name,
      Predictor_name,
      sep = " ~ "
    ),

    p_BH = p.adjust(
      p.value,
      method = "BH"
    ),

    significant_BH =
      !is.na(
        p_BH
      ) &
      p_BH < 0.05

  ) %>%


  # ----------------------------------------------------------
  # Final column order
  # ----------------------------------------------------------

  select(

    Pair,

    Outcome,
    Outcome_name,

    Predictor,
    Predictor_name,

    n,
    n_ID,

    n_obs_CI,
    n_obs_NCI,

    n_ID_CI,
    n_ID_NCI,

    beta_CI,
    beta_NCI,
    delta_beta,

    estimate,
    std.error,
    statistic,

    p.value,
    p_BH,
    significant_BH,

    singular,
    error

  ) %>%

  arrange(
    p_BH
  )


# ============================================================
# 11. CHECK RESULTS
# ============================================================

cat(

  "\nTotal models: ",

  nrow(
    coupling_CI_results_24_with_slopes
  ),

  "\n",

  sep = ""

)


stopifnot(
  nrow(
    coupling_CI_results_24_with_slopes
  ) == 276
)


cat(

  "Missing Outcome display names: ",

  sum(
    is.na(
      coupling_CI_results_24_with_slopes$Outcome_name
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Missing Predictor display names: ",

  sum(
    is.na(
      coupling_CI_results_24_with_slopes$Predictor_name
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Models with errors: ",

  sum(
    !is.na(
      coupling_CI_results_24_with_slopes$error
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Singular models: ",

  sum(
    coupling_CI_results_24_with_slopes$singular,
    na.rm = TRUE
  ),

  "\n",

  sep = ""

)


# ============================================================
# 12. BH-SIGNIFICANT RESULTS
# ============================================================

CI_BH_significant <- coupling_CI_results_24_with_slopes %>%

  filter(
    p_BH < 0.05
  )


cat(
  "\nBH-significant results:\n"
)


CI_BH_significant %>%

  select(

    Pair,

    n,
    n_ID,

    n_obs_CI,
    n_obs_NCI,

    n_ID_CI,
    n_ID_NCI,

    beta_CI,
    beta_NCI,
    delta_beta,

    p.value,
    p_BH,

    singular

  ) %>%

  print(
    n = Inf
  )


# ============================================================
# 13. SUMMARY
# ============================================================

CI_summary <- coupling_CI_results_24_with_slopes %>%

  summarise(

    total_pairs =
      n(),

    models_with_errors =
      sum(
        !is.na(
          error
        )
      ),

    singular_models =
      sum(
        singular,
        na.rm = TRUE
      ),

    nominal_p_less_0.05 =
      sum(
        p.value < 0.05,
        na.rm = TRUE
      ),

    BH_significant =
      sum(
        significant_BH,
        na.rm = TRUE
      )

  )


print(
  CI_summary
)


# ============================================================
# 14. SAMPLE-SIZE RANGE
# ============================================================

CI_sample_size_range <- coupling_CI_results_24_with_slopes %>%

  summarise(

    min_n_obs =
      min(
        n,
        na.rm = TRUE
      ),

    max_n_obs =
      max(
        n,
        na.rm = TRUE
      ),

    min_n_ID =
      min(
        n_ID,
        na.rm = TRUE
      ),

    max_n_ID =
      max(
        n_ID,
        na.rm = TRUE
      ),

    min_n_obs_CI =
      min(
        n_obs_CI,
        na.rm = TRUE
      ),

    max_n_obs_CI =
      max(
        n_obs_CI,
        na.rm = TRUE
      ),

    min_n_obs_NCI =
      min(
        n_obs_NCI,
        na.rm = TRUE
      ),

    max_n_obs_NCI =
      max(
        n_obs_NCI,
        na.rm = TRUE
      ),

    min_n_ID_CI =
      min(
        n_ID_CI,
        na.rm = TRUE
      ),

    max_n_ID_CI =
      max(
        n_ID_CI,
        na.rm = TRUE
      ),

    min_n_ID_NCI =
      min(
        n_ID_NCI,
        na.rm = TRUE
      ),

    max_n_ID_NCI =
      max(
        n_ID_NCI,
        na.rm = TRUE
      )

  )


print(
  CI_sample_size_range
)


# ============================================================
# 15. SINGULAR MODEL AUDIT
# ============================================================

singular_models <- coupling_CI_results_24_with_slopes %>%

  filter(
    singular %in% TRUE
  )


# ============================================================
# 16. MODEL ERROR AUDIT
# ============================================================

model_errors <- coupling_CI_results_24_with_slopes %>%

  filter(
    !is.na(
      error
    )
  )


# ============================================================
# 17. CREATE ONE EXCEL WORKBOOK
# ============================================================

output_file <-
  "CI_Status_Coupling_Primary_LMM_24Metabolites.xlsx"


wb <- createWorkbook()


# ------------------------------------------------------------
# Styles
# ------------------------------------------------------------

header_style <- createStyle(

  textDecoration =
    "bold",

  halign =
    "center",

  valign =
    "center",

  border =
    "Bottom"

)


significant_style <- createStyle(
  textDecoration = "bold"
)


# ============================================================
# SHEET 1: ALL 276 PAIRS
# ============================================================

addWorksheet(
  wb,
  "All_276_Pairs"
)


writeData(
  wb,
  sheet =
    "All_276_Pairs",
  x =
    coupling_CI_results_24_with_slopes
)


addStyle(

  wb,

  sheet =
    "All_276_Pairs",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  gridExpand =
    TRUE

)


freezePane(
  wb,
  sheet =
    "All_276_Pairs",
  firstRow =
    TRUE
)


addFilter(

  wb,

  sheet =
    "All_276_Pairs",

  rows =
    1,

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    )

)


setColWidths(

  wb,

  sheet =
    "All_276_Pairs",

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 2: BH-SIGNIFICANT PAIRS
# ============================================================

addWorksheet(
  wb,
  "BH_Significant"
)


writeData(
  wb,
  sheet =
    "BH_Significant",
  x =
    CI_BH_significant
)


addStyle(

  wb,

  sheet =
    "BH_Significant",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      CI_BH_significant
    ),

  gridExpand =
    TRUE

)


freezePane(
  wb,
  sheet =
    "BH_Significant",
  firstRow =
    TRUE
)


if (
  nrow(
    CI_BH_significant
  ) > 0
) {

  addFilter(

    wb,

    sheet =
      "BH_Significant",

    rows =
      1,

    cols =
      1:ncol(
        CI_BH_significant
      )

  )

}


setColWidths(

  wb,

  sheet =
    "BH_Significant",

  cols =
    1:ncol(
      CI_BH_significant
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 3: SUMMARY
# ============================================================

addWorksheet(
  wb,
  "Summary"
)


writeData(
  wb,
  sheet =
    "Summary",
  x =
    CI_summary
)


addStyle(

  wb,

  sheet =
    "Summary",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      CI_summary
    ),

  gridExpand =
    TRUE

)


setColWidths(

  wb,

  sheet =
    "Summary",

  cols =
    1:ncol(
      CI_summary
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 4: SAMPLE-SIZE RANGE
# ============================================================

addWorksheet(
  wb,
  "Sample_Size_Range"
)


writeData(
  wb,
  sheet =
    "Sample_Size_Range",
  x =
    CI_sample_size_range
)


addStyle(

  wb,

  sheet =
    "Sample_Size_Range",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      CI_sample_size_range
    ),

  gridExpand =
    TRUE

)


setColWidths(

  wb,

  sheet =
    "Sample_Size_Range",

  cols =
    1:ncol(
      CI_sample_size_range
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 5: LOG / DATA CHECK
# ============================================================

addWorksheet(
  wb,
  "Log_Check"
)


writeData(
  wb,
  sheet =
    "Log_Check",
  x =
    log_check
)


addStyle(

  wb,

  sheet =
    "Log_Check",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      log_check
    ),

  gridExpand =
    TRUE

)


freezePane(
  wb,
  sheet =
    "Log_Check",
  firstRow =
    TRUE
)


setColWidths(

  wb,

  sheet =
    "Log_Check",

  cols =
    1:ncol(
      log_check
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 6: SINGULAR MODEL AUDIT
# ============================================================

addWorksheet(
  wb,
  "Singular_Models"
)


writeData(
  wb,
  sheet =
    "Singular_Models",
  x =
    singular_models
)


addStyle(

  wb,

  sheet =
    "Singular_Models",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  gridExpand =
    TRUE

)


freezePane(
  wb,
  sheet =
    "Singular_Models",
  firstRow =
    TRUE
)


setColWidths(

  wb,

  sheet =
    "Singular_Models",

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  widths =
    "auto"

)


# ============================================================
# SHEET 7: MODEL ERROR AUDIT
# ============================================================

addWorksheet(
  wb,
  "Model_Errors"
)


writeData(
  wb,
  sheet =
    "Model_Errors",
  x =
    model_errors
)


addStyle(

  wb,

  sheet =
    "Model_Errors",

  style =
    header_style,

  rows =
    1,

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  gridExpand =
    TRUE

)


freezePane(
  wb,
  sheet =
    "Model_Errors",
  firstRow =
    TRUE
)


setColWidths(

  wb,

  sheet =
    "Model_Errors",

  cols =
    1:ncol(
      coupling_CI_results_24_with_slopes
    ),

  widths =
    "auto"

)


# ============================================================
# 18. SAVE WORKBOOK
# ============================================================

saveWorkbook(

  wb,

  file =
    output_file,

  overwrite =
    TRUE

)


# ============================================================
# 19. FINAL CHECK
# ============================================================

cat(

  "\n============================================\n",

  "CI-STATUS PRIMARY COUPLING ANALYSIS COMPLETE\n",

  "============================================\n",

  "Total pairs tested: ",

  nrow(
    coupling_CI_results_24_with_slopes
  ),

  "\n",

  "BH-significant pairs: ",

  sum(
    coupling_CI_results_24_with_slopes$p_BH < 0.05,
    na.rm = TRUE
  ),

  "\n",

  "Singular models: ",

  sum(
    coupling_CI_results_24_with_slopes$singular,
    na.rm = TRUE
  ),

  "\n",

  "Models with errors: ",

  sum(
    !is.na(
      coupling_CI_results_24_with_slopes$error
    )
  ),

  "\n\n",

  "Excel workbook saved as:\n",

  output_file,

  "\n\n",

  "Workbook tabs:\n",

  "1. All_276_Pairs\n",

  "2. BH_Significant\n",

  "3. Summary\n",

  "4. Sample_Size_Range\n",

  "5. Log_Check\n",

  "6. Singular_Models\n",

  "7. Model_Errors\n",

  sep = ""

)
