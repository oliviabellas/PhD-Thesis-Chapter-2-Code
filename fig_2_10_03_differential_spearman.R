# ============================================================
# FINAL ANALYSIS:
# DIFFERENTIAL SPEARMAN CORRELATION
# CI vs NCI
#
# FINAL 24-METABOLITE PANEL
# 276 UNIQUE METABOLITE PAIRS
# 50,000 PARTICIPANT-LEVEL PERMUTATIONS
#
# Effect:
# delta_rho = rho_CI - rho_NCI
#
# Analysis:
#   - Spearman correlation calculated separately in CI and NCI
#   - Difference in correlation assessed by permutation
#   - CI/NCI labels permuted at PARTICIPANT (ID) level
#   - Repeated observations from the same participant remain together
#
# Multiple testing:
# BH correction across all 276 metabolite pairs
#
# Output:
# ONE Excel workbook with separate tabs
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(tidyr)
library(purrr)
library(openxlsx)
library(parallel)


# ============================================================
# 1. SETTINGS
# ============================================================

set.seed(123)

n_perm <- 50000
perm_chunk_size <- 5000


# ------------------------------------------------------------
# CPU cores
# ------------------------------------------------------------

if (.Platform$OS.type == "windows") {

  n_cores <- 1

} else {

  available_cores <- parallel::detectCores()

  if (
    is.na(available_cores) ||
    available_cores < 2
  ) {

    n_cores <- 1

  } else {

    n_cores <- min(
      4,
      available_cores - 1
    )

  }

}


cat(
  "\n============================================\n",
  "FINAL DIFFERENTIAL SPEARMAN ANALYSIS\n",
  "============================================\n",
  "Permutations per pair: ", n_perm, "\n",
  "Permutation chunk size: ", perm_chunk_size, "\n",
  "CPU cores: ", n_cores, "\n",
  sep = ""
)


# ============================================================
# 2. START TIMER
# ============================================================

analysis_start <- Sys.time()

cat(
  "\nAnalysis started: ",
  format(
    analysis_start,
    "%Y-%m-%d %H:%M:%S"
  ),
  "\n",
  sep = ""
)


# ============================================================
# 3. PREP DATA
# ============================================================

df_perm <- df %>%

  filter(
    CI_status %in% c(
      "ci",
      "nci"
    )
  ) %>%

  mutate(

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
# 4. FINAL 24-METABOLITE PANEL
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
# 5. CHECK ALL METABOLITES EXIST
# ============================================================

missing_mets <- setdiff(
  metabolites_24,
  names(df_perm)
)


if (
  length(missing_mets) > 0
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
# 6. DISPLAY NAMES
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


missing_display_names <- setdiff(
  metabolites_24,
  names(display_names)
)


if (
  length(missing_display_names) > 0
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
# 7. CHECK CI STATUS IS CONSTANT WITHIN ID
# ============================================================

ID_status_check <- df_perm %>%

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
  nrow(ID_status_check) > 0
) {

  stop(
    "At least one participant has more than one CI_status."
  )

}


cat(
  "CI_status is constant within each participant.\n"
)


# ============================================================
# 8. DATA CHECK
# ============================================================

data_check <- map_dfr(

  metabolites_24,

  function(met) {

    x <- suppressWarnings(
      as.numeric(
        df_perm[[met]]
      )
    )


    tibble(

      Metabolite =
        met,

      Display_name =
        unname(
          display_names[met]
        ),

      Minimum =
        if (
          all(is.na(x))
        ) {

          NA_real_

        } else {

          min(
            x,
            na.rm = TRUE
          )

        },

      Maximum =
        if (
          all(is.na(x))
        ) {

          NA_real_

        } else {

          max(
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
          is.na(x)
        ),

      N_nonfinite =
        sum(
          !is.finite(x) &
            !is.na(x)
        )

    )

  }

)


print(
  data_check,
  n = Inf
)


# ============================================================
# 9. CREATE ALL 276 UNIQUE PAIRS
# ============================================================

pairs_24 <- combn(
  metabolites_24,
  2,
  simplify = FALSE
)


stopifnot(
  length(pairs_24) == 276
)


cat(
  "\nNumber of unique metabolite pairs: ",
  length(pairs_24),
  "\n",
  sep = ""
)


# ============================================================
# 10. PREPARE EACH PAIR
# ============================================================

prepare_pair <- function(
  pair,
  pair_number
) {

  met1 <- pair[1]
  met2 <- pair[2]


  dat <- df_perm %>%

    transmute(

      ID =
        as.character(ID),

      CI_status =
        as.character(CI_status),

      X =
        suppressWarnings(
          as.numeric(
            .data[[met1]]
          )
        ),

      Y =
        suppressWarnings(
          as.numeric(
            .data[[met2]]
          )
        )

    ) %>%

    filter(

      !is.na(ID),

      !is.na(CI_status),

      is.finite(X),

      is.finite(Y)

    )


  id_status_pair <- dat %>%

    distinct(
      ID,
      CI_status
    )


  status_check <- id_status_pair %>%

    count(
      ID
    ) %>%

    filter(
      n > 1
    )


  if (
    nrow(status_check) > 0
  ) {

    stop(
      "CI_status varies within ID for pair ",
      met1,
      " ~ ",
      met2
    )

  }


  n_obs_total <- nrow(dat)

  n_obs_CI <- sum(
    dat$CI_status == "ci"
  )

  n_obs_NCI <- sum(
    dat$CI_status == "nci"
  )

  n_ID_total <- nrow(
    id_status_pair
  )

  n_ID_CI <- sum(
    id_status_pair$CI_status == "ci"
  )

  n_ID_NCI <- sum(
    id_status_pair$CI_status == "nci"
  )


  if (

    n_obs_CI < 10 ||

    n_obs_NCI < 10 ||

    n_ID_CI < 3 ||

    n_ID_NCI < 3

  ) {

    return(

      list(

        valid =
          FALSE,

        pair_number =
          pair_number,

        met1 =
          met1,

        met2 =
          met2,

        n_obs_total =
          n_obs_total,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_total =
          n_ID_total,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        reason =
          "Insufficient data"

      )

    )

  }


  # ----------------------------------------------------------
  # Rank values ONCE across the pair-specific dataset
  #
  # Spearman correlation = Pearson correlation of ranks
  # ----------------------------------------------------------

  x_rank <- rank(
    dat$X,
    ties.method = "average"
  )

  y_rank <- rank(
    dat$Y,
    ties.method = "average"
  )


  id_levels <- id_status_pair$ID


  id_index <- match(
    dat$ID,
    id_levels
  )


  if (
    any(is.na(id_index))
  ) {

    stop(
      "ID mapping failed for pair ",
      met1,
      " ~ ",
      met2
    )

  }


  CI_obs <- dat$CI_status == "ci"

  NCI_obs <- dat$CI_status == "nci"


  # ----------------------------------------------------------
  # Group-specific Spearman correlations
  # ----------------------------------------------------------

  rho_CI <- suppressWarnings(
    cor(
      x_rank[CI_obs],
      y_rank[CI_obs],
      method = "pearson"
    )
  )


  rho_NCI <- suppressWarnings(
    cor(
      x_rank[NCI_obs],
      y_rank[NCI_obs],
      method = "pearson"
    )
  )


  if (

    !is.finite(rho_CI) ||

    !is.finite(rho_NCI)

  ) {

    return(

      list(

        valid =
          FALSE,

        pair_number =
          pair_number,

        met1 =
          met1,

        met2 =
          met2,

        n_obs_total =
          n_obs_total,

        n_obs_CI =
          n_obs_CI,

        n_obs_NCI =
          n_obs_NCI,

        n_ID_total =
          n_ID_total,

        n_ID_CI =
          n_ID_CI,

        n_ID_NCI =
          n_ID_NCI,

        reason =
          "Observed Spearman correlation undefined"

      )

    )

  }


  delta_rho <- rho_CI - rho_NCI


  permutation_key <- paste0(
    "N",
    n_ID_total,
    "_CI",
    n_ID_CI
  )


  list(

    valid =
      TRUE,

    pair_number =
      pair_number,

    met1 =
      met1,

    met2 =
      met2,

    x_rank =
      x_rank,

    y_rank =
      y_rank,

    id_index =
      id_index,

    n_obs_total =
      n_obs_total,

    n_obs_CI =
      n_obs_CI,

    n_obs_NCI =
      n_obs_NCI,

    n_ID_total =
      n_ID_total,

    n_ID_CI =
      n_ID_CI,

    n_ID_NCI =
      n_ID_NCI,

    rho_CI =
      rho_CI,

    rho_NCI =
      rho_NCI,

    delta_rho =
      delta_rho,

    permutation_key =
      permutation_key,

    reason =
      NA_character_

  )

}


# ============================================================
# 11. PREPARE ALL PAIRS
# ============================================================

cat(
  "\nPreparing all pair-specific datasets...\n"
)


pair_data <- map2(

  pairs_24,

  seq_along(pairs_24),

  prepare_pair

)


valid_pair_flags <- map_lgl(
  pair_data,
  "valid"
)


cat(
  "Valid pairs prepared: ",
  sum(valid_pair_flags),
  " / 276\n",
  sep = ""
)


valid_pair_data <- pair_data[
  valid_pair_flags
]


if (
  length(valid_pair_data) == 0
) {

  stop(
    "No valid metabolite pairs."
  )

}


# ============================================================
# 12. UNIQUE PERMUTATION STRUCTURES
# ============================================================

perm_structures <- tibble(

  key =
    map_chr(
      valid_pair_data,
      "permutation_key"
    ),

  n_ID_total =
    map_int(
      valid_pair_data,
      "n_ID_total"
    ),

  n_ID_CI =
    map_int(
      valid_pair_data,
      "n_ID_CI"
    )

) %>%

  distinct()


cat(
  "\nUnique participant permutation structures: ",
  nrow(perm_structures),
  "\n",
  sep = ""
)


print(
  perm_structures,
  n = Inf
)


# ============================================================
# 13. CREATE PARTICIPANT-LEVEL PERMUTATION MATRICES
# ============================================================

make_permutation_matrix <- function(
  n_ID_total,
  n_ID_CI,
  n_perm,
  seed
) {

  set.seed(seed)


  out <- matrix(
    FALSE,
    nrow = n_perm,
    ncol = n_ID_total
  )


  for (
    i in seq_len(n_perm)
  ) {

    CI_positions <- sample.int(
      n = n_ID_total,
      size = n_ID_CI,
      replace = FALSE
    )


    out[
      i,
      CI_positions
    ] <- TRUE

  }


  out

}


# ============================================================
# 14. BUILD PERMUTATION CACHE
# ============================================================

cat(
  "\nGenerating participant-level permutation matrices...\n"
)


perm_cache <- vector(
  "list",
  nrow(perm_structures)
)


names(perm_cache) <- perm_structures$key


for (
  i in seq_len(
    nrow(perm_structures)
  )
) {

  this_key <- perm_structures$key[i]


  cat(
    "Generating ",
    n_perm,
    " permutations for ",
    this_key,
    "...\n",
    sep = ""
  )


  perm_cache[[this_key]] <- make_permutation_matrix(

    n_ID_total =
      perm_structures$n_ID_total[i],

    n_ID_CI =
      perm_structures$n_ID_CI[i],

    n_perm =
      n_perm,

    seed =
      123 + i

  )

}


# ============================================================
# 15. VECTORIZED DIFFERENTIAL CORRELATION FUNCTION
# ============================================================

calculate_permuted_delta <- function(
  G,
  x,
  y
) {

  n_total <- length(x)


  total_x <- sum(x)
  total_y <- sum(y)

  total_x2 <- sum(x^2)
  total_y2 <- sum(y^2)

  total_xy <- sum(x * y)


  # ----------------------------------------------------------
  # CI statistics
  # ----------------------------------------------------------

  n_CI <- rowSums(G)


  sum_x_CI <- as.vector(
    G %*% x
  )

  sum_y_CI <- as.vector(
    G %*% y
  )

  sum_x2_CI <- as.vector(
    G %*% (x^2)
  )

  sum_y2_CI <- as.vector(
    G %*% (y^2)
  )

  sum_xy_CI <- as.vector(
    G %*% (x * y)
  )


  ss_x_CI <-
    sum_x2_CI -
    (
      sum_x_CI^2 /
      n_CI
    )


  ss_y_CI <-
    sum_y2_CI -
    (
      sum_y_CI^2 /
      n_CI
    )


  cov_CI <-
    sum_xy_CI -
    (
      sum_x_CI *
      sum_y_CI /
      n_CI
    )


  rho_CI_perm <-
    cov_CI /
    sqrt(
      ss_x_CI *
      ss_y_CI
    )


  # ----------------------------------------------------------
  # NCI statistics
  # ----------------------------------------------------------

  n_NCI <-
    n_total -
    n_CI


  sum_x_NCI <-
    total_x -
    sum_x_CI


  sum_y_NCI <-
    total_y -
    sum_y_CI


  sum_x2_NCI <-
    total_x2 -
    sum_x2_CI


  sum_y2_NCI <-
    total_y2 -
    sum_y2_CI


  sum_xy_NCI <-
    total_xy -
    sum_xy_CI


  ss_x_NCI <-
    sum_x2_NCI -
    (
      sum_x_NCI^2 /
      n_NCI
    )


  ss_y_NCI <-
    sum_y2_NCI -
    (
      sum_y_NCI^2 /
      n_NCI
    )


  cov_NCI <-
    sum_xy_NCI -
    (
      sum_x_NCI *
      sum_y_NCI /
      n_NCI
    )


  rho_NCI_perm <-
    cov_NCI /
    sqrt(
      ss_x_NCI *
      ss_y_NCI
    )


  # ----------------------------------------------------------
  # Differential Spearman statistic
  # ----------------------------------------------------------

  delta_perm <-
    rho_CI_perm -
    rho_NCI_perm


  delta_perm[
    !is.finite(delta_perm)
  ] <- NA_real_


  delta_perm

}


# ============================================================
# 16. RUN PERMUTATIONS FOR ONE PAIR
# ============================================================

run_pair_permutation <- function(
  pair_info
) {

  if (
    !pair_info$valid
  ) {

    return(

      tibble(

        Pair_number =
          pair_info$pair_number,

        Metabolite_1 =
          pair_info$met1,

        Metabolite_1_name =
          unname(
            display_names[
              pair_info$met1
            ]
          ),

        Metabolite_2 =
          pair_info$met2,

        Metabolite_2_name =
          unname(
            display_names[
              pair_info$met2
            ]
          ),

        n_obs_total =
          pair_info$n_obs_total,

        n_obs_CI =
          pair_info$n_obs_CI,

        n_obs_NCI =
          pair_info$n_obs_NCI,

        n_ID_total =
          pair_info$n_ID_total,

        n_ID_CI =
          pair_info$n_ID_CI,

        n_ID_NCI =
          pair_info$n_ID_NCI,

        rho_CI =
          NA_real_,

        rho_NCI =
          NA_real_,

        delta_rho =
          NA_real_,

        abs_delta_rho =
          NA_real_,

        p_perm =
          NA_real_,

        n_valid_perm =
          0L,

        analysis_status =
          pair_info$reason

      )

    )

  }


  ID_perm <- perm_cache[[pair_info$permutation_key]]

  x <- pair_info$x_rank

  y <- pair_info$y_rank

  id_index <- pair_info$id_index

  observed_delta <- pair_info$delta_rho


  permutation_starts <- seq(
    from = 1,
    to = n_perm,
    by = perm_chunk_size
  )


  extreme_count <- 0L
  valid_count <- 0L


  for (
    start_row in permutation_starts
  ) {

    end_row <- min(
      start_row +
        perm_chunk_size -
        1,
      n_perm
    )


    G_ID <- ID_perm[
      start_row:end_row,
      ,
      drop = FALSE
    ]


    G_obs <- G_ID[
      ,
      id_index,
      drop = FALSE
    ]


    storage.mode(G_obs) <- "double"


    delta_perm <- calculate_permuted_delta(

      G =
        G_obs,

      x =
        x,

      y =
        y

    )


    valid <- is.finite(
      delta_perm
    )


    valid_count <-
      valid_count +
      sum(valid)


    if (
      any(valid)
    ) {

      extreme_count <-
        extreme_count +
        sum(
          abs(
            delta_perm[valid]
          ) >=
            abs(
              observed_delta
            )
        )

    }

  }


  if (
    valid_count == 0
  ) {

    p_perm <- NA_real_

  } else {

    p_perm <- (
      extreme_count + 1
    ) / (
      valid_count + 1
    )

  }


  tibble(

    Pair_number =
      pair_info$pair_number,

    Metabolite_1 =
      pair_info$met1,

    Metabolite_1_name =
      unname(
        display_names[
          pair_info$met1
        ]
      ),

    Metabolite_2 =
      pair_info$met2,

    Metabolite_2_name =
      unname(
        display_names[
          pair_info$met2
        ]
      ),

    n_obs_total =
      pair_info$n_obs_total,

    n_obs_CI =
      pair_info$n_obs_CI,

    n_obs_NCI =
      pair_info$n_obs_NCI,

    n_ID_total =
      pair_info$n_ID_total,

    n_ID_CI =
      pair_info$n_ID_CI,

    n_ID_NCI =
      pair_info$n_ID_NCI,

    rho_CI =
      pair_info$rho_CI,

    rho_NCI =
      pair_info$rho_NCI,

    delta_rho =
      pair_info$delta_rho,

    abs_delta_rho =
      abs(
        pair_info$delta_rho
      ),

    p_perm =
      p_perm,

    n_valid_perm =
      as.integer(
        valid_count
      ),

    analysis_status =
      ifelse(
        valid_count == n_perm,
        "OK",
        "Some invalid permutations"
      )

  )

}


# ============================================================
# 17. RUN ALL 276 PAIRS
# ============================================================

cat(
  "\n============================================\n",
  "RUNNING 276 PAIRS × 50,000 PERMUTATIONS\n",
  "============================================\n",
  sep = ""
)


if (
  n_cores > 1
) {

  permutation_results_list <- parallel::mclapply(

    pair_data,

    run_pair_permutation,

    mc.cores =
      n_cores,

    mc.preschedule =
      TRUE,

    mc.set.seed =
      FALSE

  )

} else {

  permutation_results_list <- lapply(

    pair_data,

    run_pair_permutation

  )

}


perm_results <- bind_rows(
  permutation_results_list
)


# ============================================================
# 18. ADD LABELS + BH CORRECTION
# ============================================================

perm_results <- perm_results %>%

  mutate(

    Pair = paste(
      Metabolite_1_name,
      Metabolite_2_name,
      sep = " ~ "
    ),

    p_BH = p.adjust(
      p_perm,
      method = "BH"
    ),

    significant_BH =
      !is.na(p_BH) &
      p_BH < 0.05,

    BH_lt_0.10 =
      !is.na(p_BH) &
      p_BH < 0.10

  ) %>%

  select(

    Pair_number,
    Pair,

    Metabolite_1,
    Metabolite_1_name,

    Metabolite_2,
    Metabolite_2_name,

    n_obs_total,
    n_obs_CI,
    n_obs_NCI,

    n_ID_total,
    n_ID_CI,
    n_ID_NCI,

    rho_CI,
    rho_NCI,

    delta_rho,
    abs_delta_rho,

    p_perm,
    p_BH,

    significant_BH,
    BH_lt_0.10,

    n_valid_perm,
    analysis_status

  ) %>%

  arrange(
    p_BH,
    p_perm
  )


# ============================================================
# 19. CHECK FINAL RESULT COUNT
# ============================================================

stopifnot(
  nrow(perm_results) == 276
)


# ============================================================
# 20. SIGNIFICANT RESULTS
# ============================================================

BH_significant_results <- perm_results %>%

  filter(
    p_BH < 0.05
  )


BH_0.10_results <- perm_results %>%

  filter(
    p_BH < 0.10
  )


cat(
  "\nBH < 0.05 results:\n"
)


BH_significant_results %>%

  select(

    Pair,

    n_ID_CI,
    n_ID_NCI,

    rho_CI,
    rho_NCI,

    delta_rho,

    p_perm,
    p_BH

  ) %>%

  print(
    n = Inf
  )


# ============================================================
# 21. SUMMARY
# ============================================================

perm_summary <- perm_results %>%

  summarise(

    total_pairs =
      n(),

    valid_pairs =
      sum(
        !is.na(p_perm)
      ),

    nominal_p_less_0.05 =
      sum(
        p_perm < 0.05,
        na.rm = TRUE
      ),

    BH_less_0.10 =
      sum(
        p_BH < 0.10,
        na.rm = TRUE
      ),

    BH_less_0.05 =
      sum(
        p_BH < 0.05,
        na.rm = TRUE
      ),

    pairs_with_all_permutations =
      sum(
        n_valid_perm == n_perm,
        na.rm = TRUE
      ),

    pairs_with_invalid_permutations =
      sum(
        n_valid_perm < n_perm,
        na.rm = TRUE
      )

  )


print(
  perm_summary
)


# ============================================================
# 22. SAMPLE-SIZE RANGE
# ============================================================

sample_size_range <- perm_results %>%

  summarise(

    min_n_obs_total =
      min(
        n_obs_total,
        na.rm = TRUE
      ),

    max_n_obs_total =
      max(
        n_obs_total,
        na.rm = TRUE
      ),

    min_n_ID_total =
      min(
        n_ID_total,
        na.rm = TRUE
      ),

    max_n_ID_total =
      max(
        n_ID_total,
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
  sample_size_range
)


# ============================================================
# 23. QC PAIRS
# ============================================================

QC_pairs <- perm_results %>%

  filter(
    analysis_status != "OK"
  )


# ============================================================
# 24. END TIMER
# ============================================================

analysis_end <- Sys.time()


elapsed_seconds <- as.numeric(
  difftime(
    analysis_end,
    analysis_start,
    units = "secs"
  )
)


elapsed_minutes <-
  elapsed_seconds / 60


elapsed_hours <-
  elapsed_seconds / 3600


runtime_summary <- tibble(

  Analysis =
    "Differential Spearman correlation: CI vs NCI",

  Start_time =
    format(
      analysis_start,
      "%Y-%m-%d %H:%M:%S"
    ),

  End_time =
    format(
      analysis_end,
      "%Y-%m-%d %H:%M:%S"
    ),

  Elapsed_seconds =
    round(
      elapsed_seconds,
1
    ),

  Elapsed_minutes =
    round(
      elapsed_minutes,
2
    ),

  Elapsed_hours =
    round(
      elapsed_hours,
3
    ),

  Permutations_per_pair =
    n_perm,

  Metabolite_pairs =
    276,

  CPU_cores =
    n_cores,

  Permutation_chunk_size =
    perm_chunk_size

)


# ============================================================
# 25. ANALYSIS SETTINGS
# ============================================================

analysis_settings <- tibble(

  Setting = c(

    "Metabolites",

    "Unique metabolite pairs",

    "Analysis type",

    "Correlation",

    "Group contrast",

    "Permutation level",

    "Repeated-measures handling",

    "Analytic sample",

    "Permutations per pair",

    "Permutation p-value",

    "Multiple-testing correction",

    "Primary significance threshold",

    "Random seed",

    "CPU cores",

    "Permutation chunk size"

  ),

  Value = c(

    "24",

    "276",

    "Differential Spearman correlation",

    "Group-specific Spearman rank correlation",

    "delta_rho = rho_CI - rho_NCI",

    "Participant (ID)",

    "All repeated observations for an ID retain the same permuted CI/NCI label",

    "Pair-specific complete-case dataset",

    as.character(
      n_perm
    ),

    "(extreme permutations + 1) / (valid permutations + 1), two-sided",

    "Benjamini-Hochberg across 276 pairs",

    "BH-adjusted p < 0.05",

    "123",

    as.character(
      n_cores
    ),

    as.character(
      perm_chunk_size
    )

  )

)


# ============================================================
# 26. CREATE WORKBOOK
# ============================================================

output_file <-
  "CI_Status_Differential_Spearman_50000Perm_24Metabolites.xlsx"


wb <- createWorkbook()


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


add_output_sheet <- function(
  wb,
  sheet_name,
  data,
  filter_sheet = TRUE
) {

  addWorksheet(
    wb,
    sheet_name
  )


  writeData(
    wb,
    sheet = sheet_name,
    x = data
  )


  if (
    ncol(data) > 0
  ) {

    addStyle(

      wb,

      sheet =
        sheet_name,

      style =
        header_style,

      rows =
        1,

      cols =
        seq_len(
          ncol(data)
        ),

      gridExpand =
        TRUE

    )


    setColWidths(

      wb,

      sheet =
        sheet_name,

      cols =
        seq_len(
          ncol(data)
        ),

      widths =
        "auto"

    )

  }


  freezePane(
    wb,
    sheet = sheet_name,
    firstRow = TRUE
  )


  if (

    filter_sheet &&

    nrow(data) > 0 &&

    ncol(data) > 0

  ) {

    addFilter(

      wb,

      sheet =
        sheet_name,

      rows =
        1,

      cols =
        seq_len(
          ncol(data)
        )

    )

  }

}


# ============================================================
# 27. ADD WORKBOOK SHEETS
# ============================================================

add_output_sheet(
  wb,
  "All_276_Pairs",
  perm_results
)


add_output_sheet(
  wb,
  "BH_lt_0.05",
  BH_significant_results
)


add_output_sheet(
  wb,
  "BH_lt_0.10",
  BH_0.10_results
)


add_output_sheet(
  wb,
  "Summary",
  perm_summary,
  filter_sheet = FALSE
)


add_output_sheet(
  wb,
  "Sample_Size_Range",
  sample_size_range,
  filter_sheet = FALSE
)


add_output_sheet(
  wb,
  "Data_Check",
  data_check
)


add_output_sheet(
  wb,
  "QC_Pairs",
  QC_pairs
)


add_output_sheet(
  wb,
  "Analysis_Settings",
  analysis_settings,
  filter_sheet = FALSE
)


add_output_sheet(
  wb,
  "Runtime",
  runtime_summary,
  filter_sheet = FALSE
)


# ============================================================
# 28. SAVE WORKBOOK
# ============================================================

saveWorkbook(

  wb,

  file =
    output_file,

  overwrite =
    TRUE

)


# ============================================================
# 29. FINAL CONSOLE SUMMARY
# ============================================================

cat(

  "\n============================================\n",

  "FINAL DIFFERENTIAL SPEARMAN COMPLETE\n",

  "============================================\n",

  "Metabolites: 24\n",

  "Unique pairs: ",
  nrow(
    perm_results
  ),

  "\n",

  "Permutations per pair: ",
  n_perm,

  "\n",

  "BH < 0.05 pairs: ",
  sum(
    perm_results$p_BH < 0.05,
    na.rm = TRUE
  ),

  "\n",

  "BH < 0.10 pairs: ",
  sum(
    perm_results$p_BH < 0.10,
    na.rm = TRUE
  ),

  "\n",

  "Pairs with fewer than ",
  n_perm,
  " valid permutations: ",
  sum(
    perm_results$n_valid_perm < n_perm,
    na.rm = TRUE
  ),

  "\n\n",

  "Started: ",
  format(
    analysis_start,
    "%Y-%m-%d %H:%M:%S"
  ),

  "\n",

  "Finished: ",
  format(
    analysis_end,
    "%Y-%m-%d %H:%M:%S"
  ),

  "\n",

  "Elapsed time: ",
  round(
    elapsed_hours,
3
  ),
  " hours",

  "\n\n",

  "Workbook saved as:\n",

  output_file,

  "\n",

  sep = ""

)
