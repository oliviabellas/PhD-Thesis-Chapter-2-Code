# ============================================================
# ANALYSIS 2: REVERSED / SENSITIVITY CI-STATUS LMM
# FINAL 24-METABOLITE PANEL
#
# Model:
# log(Metabolite_X) ~ log(Metabolite_Y) * CI_status +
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
# 24 metabolites = 276 reversed-orientation models
#
# Export:
# ONE separate CSV containing all 276 reversed models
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
library(readr)


# ============================================================
# 1. CHECK REQUIRED OBJECTS EXIST
# ============================================================

required_objects <- c(
  "df_ci",
  "pairs_24",
  "metabolite_lookup"
)


missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1)
  )
]


if (
  length(
    missing_objects
  ) > 0
) {

  stop(
    "Run the final primary CI-status analysis setup first. ",
    "Missing objects: ",
    paste(
      missing_objects,
      collapse = ", "
    )
  )

}


# ============================================================
# 2. CREATE REVERSED PAIRS
# ============================================================

pairs_24_reversed <- map(
  pairs_24,
  rev
)


cat(
  "Number of reversed metabolite pairs: ",
  length(
    pairs_24_reversed
  ),
  "\n",
  sep = ""
)


stopifnot(
  length(
    pairs_24_reversed
  ) == 276
)


# ============================================================
# 3. FUNCTION TO RUN ONE REVERSED CI-STATUS LMM
# ============================================================

run_pair_model_24_reversed <- function(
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
# 4. RUN ALL 276 REVERSED MODELS
# ============================================================

coupling_CI_results_24_reversed_with_slopes <- map_dfr(

  pairs_24_reversed,

  run_pair_model_24_reversed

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
  # Pair labels + BH correction
  # ----------------------------------------------------------

  mutate(

    # Direction-independent pair label
    Pair = paste(
      pmin(
        Outcome_name,
        Predictor_name
      ),
      pmax(
        Outcome_name,
        Predictor_name
      ),
      sep = " ~ "
    ),

    # Actual reversed orientation
    Directional_Pair = paste(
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
    Directional_Pair,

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
# 5. CHECK RESULTS
# ============================================================

cat(

  "\nTotal reversed models: ",

  nrow(
    coupling_CI_results_24_reversed_with_slopes
  ),

  "\n",

  sep = ""

)


stopifnot(
  nrow(
    coupling_CI_results_24_reversed_with_slopes
  ) == 276
)


cat(

  "Missing Outcome display names: ",

  sum(
    is.na(
      coupling_CI_results_24_reversed_with_slopes$Outcome_name
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Missing Predictor display names: ",

  sum(
    is.na(
      coupling_CI_results_24_reversed_with_slopes$Predictor_name
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Models with errors: ",

  sum(
    !is.na(
      coupling_CI_results_24_reversed_with_slopes$error
    )
  ),

  "\n",

  sep = ""

)


cat(

  "Singular models: ",

  sum(
    coupling_CI_results_24_reversed_with_slopes$singular,
    na.rm = TRUE
  ),

  "\n",

  sep = ""

)


# ============================================================
# 6. VIEW BH-SIGNIFICANT REVERSED RESULTS
# ============================================================

CI_reversed_BH_significant <-
  coupling_CI_results_24_reversed_with_slopes %>%

  filter(
    p_BH < 0.05
  )


cat(
  "\nBH-significant reversed results:\n"
)


CI_reversed_BH_significant %>%

  select(

    Pair,
    Directional_Pair,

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
# 7. SUMMARY
# ============================================================

CI_reversed_summary <-
  coupling_CI_results_24_reversed_with_slopes %>%

  summarise(

    total_models =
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
  CI_reversed_summary
)


# ============================================================
# 8. EXPORT ONE SEPARATE CSV
# ============================================================

output_file <-
  "CI_Status_Coupling_Reversed_LMM_24Metabolites_All_276_Pairs.csv"


write_csv(

  coupling_CI_results_24_reversed_with_slopes,

  output_file

)


# ============================================================
# 9. FINAL CHECK
# ============================================================

cat(

  "\n============================================\n",

  "REVERSED / SENSITIVITY CI-STATUS ANALYSIS COMPLETE\n",

  "============================================\n",

  "Total reversed pairs tested: ",

  nrow(
    coupling_CI_results_24_reversed_with_slopes
  ),

  "\n",

  "BH-significant pairs: ",

  sum(
    coupling_CI_results_24_reversed_with_slopes$p_BH < 0.05,
    na.rm = TRUE
  ),

  "\n",

  "Singular models: ",

  sum(
    coupling_CI_results_24_reversed_with_slopes$singular,
    na.rm = TRUE
  ),

  "\n",

  "Models with errors: ",

  sum(
    !is.na(
      coupling_CI_results_24_reversed_with_slopes$error
    )
  ),

  "\n\n",

  "CSV saved as:\n",

  output_file,

  "\n",

  sep = ""

)
