# ============================================================
# CI/NCI METABOLITE COUPLING FIGURE
# REFINED 24-METABOLITE PANEL
#
# 2 BH-significant metabolite pairs:
#
# A. PRIMARY ORIENTATION
#    AA ~ LA × CI_status
#
# B. REVERSED / SENSITIVITY ORIENTATION
#    12,13-DiHOME ~ 2-AG × CI_status
#
# Two equal-sized panels with shared legend
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(ggplot2)
library(patchwork)


# ============================================================
# 1. PREP DATA
# ============================================================

df_ci_plot <- df %>%

  mutate(

    Timepoint = trimws(
      as.character(Timepoint)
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

    CI_status = factor(
      CI_status,
      levels = c(
        "nci",
        "ci"
      )
    )
  ) %>%

  filter(
    CI_status %in% c(
      "nci",
      "ci"
    ),
    !is.na(CI_status)
  ) %>%

  mutate(

    # --------------------------------------------------------
    # AA
    # --------------------------------------------------------

    log_AA = ifelse(
      AA > 0,
      log(AA),
      NA_real_
    ),


    # --------------------------------------------------------
    # Linoleic acid
    # --------------------------------------------------------

    log_LA = ifelse(
      Linoleic_acid > 0,
      log(Linoleic_acid),
      NA_real_
    ),


    # --------------------------------------------------------
    # 2-AG
    # Actual df column = "2AG"
    # --------------------------------------------------------

    log_2AG = ifelse(
      .data[["2AG"]] > 0,
      log(
        .data[["2AG"]]
      ),
      NA_real_
    ),


    # --------------------------------------------------------
    # 12,13-DiHOME
    # Actual df column = "12_13-DiHOME"
    # --------------------------------------------------------

    log_DiHOME = ifelse(
      .data[["12_13-DiHOME"]] > 0,
      log(
        .data[["12_13-DiHOME"]]
      ),
      NA_real_
    )
  )


# ============================================================
# 2. STYLE SETTINGS
# MATCH TIME-COUPLING FIGURES
# ============================================================

point_size <- 0.45
point_alpha <- 0.65

line_size <- 1.05
border_size <- 0.45

axis_title_size <- 16
axis_text_size <- 14

legend_title_size <- 13
legend_text_size <- 11

base_size <- 16

ci_level <- 0.95
ci_alpha <- 0.12


# ============================================================
# 3. COLOURS
# ============================================================

ci_colours <- c(

  "nci" =
    "#b97c9f",

  "ci" =
    "#572431"
)


ci_labels <- c(

  "nci" =
    "NCI",

  "ci" =
    "CI"
)


# ============================================================
# 4. AXIS LABELS
# ============================================================

lab_logAA <-
  expression(
    log(bold("AA"))
  )


lab_logLA <-
  expression(
    log(bold("LA"))
  )


lab_log2AG <-
  expression(
    log(bold("2-AG"))
  )


lab_logDiHOME <-
  expression(
    log(bold("12,13-DiHOME"))
  )


# ============================================================
# 5. PLOT FUNCTION
# ============================================================

make_ci_plot <- function(
  data,
  x_var,
  y_var,
  x_lab,
  y_lab
) {

  plot_data <- data %>%

    filter(

      !is.na(
        .data[[x_var]]
      ),

      !is.na(
        .data[[y_var]]
      ),

      is.finite(
        .data[[x_var]]
      ),

      is.finite(
        .data[[y_var]]
      ),

      !is.na(
        CI_status
      )
    )


  ggplot(

    plot_data,

    aes(
      x =
        .data[[x_var]],

      y =
        .data[[y_var]],

      colour =
        CI_status,

      fill =
        CI_status
    )

  ) +


    # --------------------------------------------------------
    # Points
    # --------------------------------------------------------

    geom_point(
      size =
        point_size,

      alpha =
        point_alpha
    ) +


    # --------------------------------------------------------
    # Group-specific fitted relationships
    # --------------------------------------------------------

    geom_smooth(

      aes(
        linetype =
          CI_status
      ),

      method =
        "lm",

      formula =
        y ~ x,

      se =
        TRUE,

      level =
        ci_level,

      alpha =
        ci_alpha,

      linewidth =
        line_size
    ) +


    # --------------------------------------------------------
    # Colours
    # --------------------------------------------------------

    scale_colour_manual(
      values =
        ci_colours,

      labels =
        ci_labels
    ) +


    scale_fill_manual(
      values =
        ci_colours,

      labels =
        ci_labels
    ) +


    # --------------------------------------------------------
    # Line types
    # --------------------------------------------------------

    scale_linetype_manual(

      values = c(

        "nci" =
          "solid",

        "ci" =
          "longdash"
      ),

      labels =
        ci_labels
    ) +


    guides(
      linetype =
        "none"
    ) +


    # --------------------------------------------------------
    # Labels
    # --------------------------------------------------------

    labs(

      x =
        x_lab,

      y =
        y_lab,

      colour =
        "Cognitive\nstatus",

      fill =
        "Cognitive\nstatus"
    ) +


    # --------------------------------------------------------
    # Theme
    # --------------------------------------------------------

    theme_classic(
      base_size =
        base_size
    ) +


    theme(

      # Ensures both plotting regions are square
      aspect.ratio =
        1,

      axis.line =
        element_blank(),


      panel.border =
        element_rect(
          colour =
            "black",

          fill =
            NA,

          linewidth =
            border_size
        ),


      axis.title.x =
        element_text(
          size =
            axis_title_size
        ),


      axis.title.y =
        element_text(
          size =
            axis_title_size
        ),


      axis.text.x =
        element_text(
          size =
            axis_text_size
        ),


      axis.text.y =
        element_text(
          size =
            axis_text_size
        ),


      legend.title =
        element_text(
          size =
            legend_title_size,

          face =
            "bold"
        ),


      legend.text =
        element_text(
          size =
            legend_text_size
        ),


      # Same margins for both plots
      plot.margin =
        margin(
          t = 44,
          r = 20,
          b = 14,
          l = 20,
          unit = "pt"
        )
    )
}


# ============================================================
# 6. PANEL A
#
# PRIMARY ORIENTATION
#
# AA ~ LA × CI_status
#
# x = LA
# y = AA
# ============================================================

p1 <- make_ci_plot(

  df_ci_plot,

  x_var =
    "log_LA",

  y_var =
    "log_AA",

  x_lab =
    lab_logLA,

  y_lab =
    lab_logAA
)


# ============================================================
# 7. PANEL B
#
# REVERSED / SENSITIVITY ORIENTATION
#
# 12,13-DiHOME ~ 2-AG × CI_status
#
# x = 2-AG
# y = 12,13-DiHOME
# ============================================================

p2 <- make_ci_plot(

  df_ci_plot,

  x_var =
    "log_2AG",

  y_var =
    "log_DiHOME",

  x_lab =
    lab_log2AG,

  y_lab =
    lab_logDiHOME
)


# ============================================================
# 8. COMBINE
#
# Equal panel widths
# Shared legend outside both plots
# ============================================================

final_plot <- (

  p1 +
  p2

) +

  plot_layout(

    ncol =
      2,

    widths =
      c(
        1,
1
      ),

    guides =
      "collect"
  ) &

  theme(

    legend.position =
      "right",

    legend.justification =
      "center"
  )


final_plot


# ============================================================
# 9. EXPORT PNG
#
# Extra width is provided for the shared legend,
# not for panel B itself.
# ============================================================

ggsave(

  "CI_NCI_LMM_Significant_2Pairs_Coupling_Panel_equal_size.png",

  final_plot,

  width =
    7.4,

  height =
    3.5,

  units =
    "in",

  dpi =
    1000,

  bg =
    "white",

  limitsize =
    FALSE
)


# ============================================================
# 10. EXPORT SVG
# ============================================================

ggsave(

  "CI_NCI_LMM_Significant_2Pairs_Coupling_Panel_equal_size.svg",

  final_plot,

  width =
    7.4,

  height =
    3.5,

  units =
    "in",

  bg =
    "white",

  limitsize =
    FALSE
)
