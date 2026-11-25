# ============================================================
# TIME-DEPENDENT METABOLITE COUPLING
# FINAL REORDERED VERSION
#
# PRIMARY ONLY
# A. LPE (20:4) ~ S1P
# B. LPE (20:4) ~ Sa1P
# C. LPE (20:4) ~ OA
# D. LA ~ ALA
# E. LA ~ POA
# F. 2-LG ~ Sa1P
# G. 9,10-DiHOME ~ S1P (d16:1)
#
# SENSITIVITY ONLY
# H. LA ~ AEA
# I. LA ~ AA
# J. 9,10-DiHOME ~ AA
#
# ROBUST IN BOTH ORIENTATIONS
# K. 2-LG ~ OA
# L. LA ~ DHA
# M. 2-LG ~ S1P (d16:1)
#
# DISPLAY:
# Row 1 = 5 standard plots
# Row 2 = 5 standard plots
# Row 3 = 3 robust plots, 25% larger and centred
#
# NO A-M PANEL ANNOTATIONS
# MODERATE SPACING TO MATCH REFERENCE
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

library(dplyr)
library(ggplot2)
library(patchwork)
library(cowplot)


# ============================================================
# 1. PREP DATA
# ============================================================

df_plot2 <- df_plot %>%

  mutate(

    Time =
      trimws(
        as.character(Timepoint)
      ),

    Time =
      factor(
        Time,
        levels = c(
          "T0",
          "T1",
          "T2",
          "T3"
        )
      ),


    # --------------------------------------------------------
    # AA
    # --------------------------------------------------------

    log_AA =
      ifelse(
        AA > 0,
        log(AA),
        NA_real_
      ),


    # --------------------------------------------------------
    # AEA
    # --------------------------------------------------------

    log_AEA =
      ifelse(
        AEA > 0,
        log(AEA),
        NA_real_
      ),


    # --------------------------------------------------------
    # LA
    # --------------------------------------------------------

    log_LA =
      ifelse(
        Linoleic_acid > 0,
        log(Linoleic_acid),
        NA_real_
      ),


    # --------------------------------------------------------
    # LPE (20:4)
    #
    # Internal variable name retained as log_ArPE
    # --------------------------------------------------------

    log_ArPE =
      ifelse(
        X2.arachidonyl.sn.glycero.3.phosphoethanolamine > 0,
        log(
          X2.arachidonyl.sn.glycero.3.phosphoethanolamine
        ),
        NA_real_
      ),


    # --------------------------------------------------------
    # 2-LG
    # --------------------------------------------------------

    log_2LG =
      ifelse(
        X2.Monolinolein > 0,
        log(X2.Monolinolein),
        NA_real_
      ),


    # --------------------------------------------------------
    # ALA
    # --------------------------------------------------------

    log_ALA =
      ifelse(
        alpha.Linolenic.Acid > 0,
        log(alpha.Linolenic.Acid),
        NA_real_
      ),


    # --------------------------------------------------------
    # DHA
    # --------------------------------------------------------

    log_DHA =
      ifelse(
        Docosahexaenoic.Acid > 0,
        log(Docosahexaenoic.Acid),
        NA_real_
      ),


    # --------------------------------------------------------
    # OA
    # --------------------------------------------------------

    log_OA =
      ifelse(
        Oleic.acid > 0,
        log(Oleic.acid),
        NA_real_
      ),


    # --------------------------------------------------------
    # POA
    # --------------------------------------------------------

    log_POA =
      ifelse(
        Palmitoleic.acid > 0,
        log(Palmitoleic.acid),
        NA_real_
      ),


    # --------------------------------------------------------
    # 9,10-DiHOME
    # --------------------------------------------------------

    log_9_10_DiHOME =
      ifelse(
        X9_10.dihydroxy.12Z.octadecenoic.acid > 0,
        log(
          X9_10.dihydroxy.12Z.octadecenoic.acid
        ),
        NA_real_
      ),


    # --------------------------------------------------------
    # S1P (d16:1)
    # --------------------------------------------------------

    log_S1Pd16 =
      ifelse(
        Sphingosine.1.phosphate_d16_1 > 0,
        log(
          Sphingosine.1.phosphate_d16_1
        ),
        NA_real_
      ),


    # --------------------------------------------------------
    # S1P
    # --------------------------------------------------------

    log_S1P =
      ifelse(
        Sphingosine.1.phosphate > 0,
        log(
          Sphingosine.1.phosphate
        ),
        NA_real_
      ),


    # --------------------------------------------------------
    # Sa1P
    # --------------------------------------------------------

    log_Sa1P =
      ifelse(
        sphinganine.1.phosphate > 0,
        log(
          sphinganine.1.phosphate
        ),
        NA_real_
      )

  ) %>%

  filter(
    !is.na(Time)
  )


# ============================================================
# 2. STYLE SETTINGS
# ============================================================

point_size <-
0.45

point_alpha <-
0.65

line_size <-
1.05

border_size <-
0.45


axis_title_size <-
11

axis_text_size <-
9

legend_title_size <-
13

legend_text_size <-
11

base_size <-
11


panel_width <-
3

panel_height <-
3


show_ci <-
  TRUE

ci_level <-
0.95

ci_alpha <-
0.12


time_colours <- c(

  "T0" =
    "#C6D069",

  "T1" =
    "#B2AFDF",

  "T2" =
    "#7B2B3A",

  "T3" =
    "#000000"

)


# ============================================================
# 3. AXIS LABELS
# ============================================================

lab_logAA <-
  expression(
    log(bold("AA"))
  )


lab_logAEA <-
  expression(
    log(bold("AEA"))
  )


lab_logLA <-
  expression(
    log(bold("LA"))
  )


lab_logArPE <-
  expression(
    log(bold("LPE (20:4)"))
  )


lab_log2LG <-
  expression(
    log(bold("2-LG"))
  )


lab_logALA <-
  expression(
    log(bold("ALA"))
  )


lab_logDHA <-
  expression(
    log(bold("DHA"))
  )


lab_logOA <-
  expression(
    log(bold("OA"))
  )


lab_logPOA <-
  expression(
    log(bold("POA"))
  )


lab_log9_10_DiHOME <-
  expression(
    log(bold("9,10-DiHOME"))
  )


lab_logS1Pd16 <-
  expression(
    log(bold("S1P (d16:1)"))
  )


lab_logS1P <-
  expression(
    log(bold("S1P"))
  )


lab_logSa1P <-
  expression(
    log(bold("Sa1P"))
  )


# ============================================================
# 4. PLOT FUNCTION
# ============================================================

make_plot <- function(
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
        Time,

      fill =
        Time

    )

  ) +


    geom_point(

      size =
        point_size,

      alpha =
        point_alpha

    ) +


    geom_smooth(

      method =
        "lm",

      formula =
        y ~ x,

      se =
        show_ci,

      level =
        ci_level,

      alpha =
        ci_alpha,

      linewidth =
        line_size

    ) +


    scale_colour_manual(
      values =
        time_colours
    ) +


    scale_fill_manual(
      values =
        time_colours
    ) +


    labs(

      x =
        x_lab,

      y =
        y_lab,

      colour =
        "Timepoint",

      fill =
        "Timepoint"

    ) +


    theme_classic(
      base_size =
        base_size
    ) +


    theme(

      # Square plotting regions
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


      plot.title =
        element_blank(),


      # ------------------------------------------------------
      # MODERATE SPACING
      #
      # This is the spacing used to reproduce the reference:
      # not squashed, but without the very large white gaps.
      # ------------------------------------------------------

      plot.margin =
        margin(

          t = 12,
          r = 12,
          b = 12,
          l = 12,

          unit =
            "pt"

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
        )

    )

}


# ============================================================
# 5. PRIMARY-ORIENTATION ONLY
#
# 7 plots
# ============================================================


# ------------------------------------------------------------
# A
# LPE (20:4) ~ S1P
# ------------------------------------------------------------

pA <- make_plot(

  df_plot2,

  "log_S1P",
  "log_ArPE",

  lab_logS1P,
  lab_logArPE

)


# ------------------------------------------------------------
# B
# LPE (20:4) ~ Sa1P
# ------------------------------------------------------------

pB <- make_plot(

  df_plot2,

  "log_Sa1P",
  "log_ArPE",

  lab_logSa1P,
  lab_logArPE

)


# ------------------------------------------------------------
# C
# LPE (20:4) ~ OA
# ------------------------------------------------------------

pC <- make_plot(

  df_plot2,

  "log_OA",
  "log_ArPE",

  lab_logOA,
  lab_logArPE

)


# ------------------------------------------------------------
# D
# LA ~ ALA
# ------------------------------------------------------------

pD <- make_plot(

  df_plot2,

  "log_ALA",
  "log_LA",

  lab_logALA,
  lab_logLA

)


# ------------------------------------------------------------
# E
# LA ~ POA
# ------------------------------------------------------------

pE <- make_plot(

  df_plot2,

  "log_POA",
  "log_LA",

  lab_logPOA,
  lab_logLA

)


# ------------------------------------------------------------
# F
# 2-LG ~ Sa1P
# ------------------------------------------------------------

pF <- make_plot(

  df_plot2,

  "log_Sa1P",
  "log_2LG",

  lab_logSa1P,
  lab_log2LG

)


# ------------------------------------------------------------
# G
# 9,10-DiHOME ~ S1P (d16:1)
# ------------------------------------------------------------

pG <- make_plot(

  df_plot2,

  "log_S1Pd16",
  "log_9_10_DiHOME",

  lab_logS1Pd16,
  lab_log9_10_DiHOME

)


# ============================================================
# 6. SENSITIVITY-ORIENTATION ONLY
#
# 3 plots
# ============================================================


# ------------------------------------------------------------
# H
# LA ~ AEA
# ------------------------------------------------------------

pH <- make_plot(

  df_plot2,

  "log_AEA",
  "log_LA",

  lab_logAEA,
  lab_logLA

)


# ------------------------------------------------------------
# I
# LA ~ AA
# ------------------------------------------------------------

pI <- make_plot(

  df_plot2,

  "log_AA",
  "log_LA",

  lab_logAA,
  lab_logLA

)


# ------------------------------------------------------------
# J
# 9,10-DiHOME ~ AA
# ------------------------------------------------------------

pJ <- make_plot(

  df_plot2,

  "log_AA",
  "log_9_10_DiHOME",

  lab_logAA,
  lab_log9_10_DiHOME

)


# ============================================================
# 7. ROBUST IN BOTH ORIENTATIONS
#
# Displayed using primary orientation
# ============================================================


# ------------------------------------------------------------
# K
# 2-LG ~ OA
# ------------------------------------------------------------

pK <- make_plot(

  df_plot2,

  "log_OA",
  "log_2LG",

  lab_logOA,
  lab_log2LG

)


# ------------------------------------------------------------
# L
# LA ~ DHA
# ------------------------------------------------------------

pL <- make_plot(

  df_plot2,

  "log_DHA",
  "log_LA",

  lab_logDHA,
  lab_logLA

)


# ------------------------------------------------------------
# M
# 2-LG ~ S1P (d16:1)
# ------------------------------------------------------------

pM <- make_plot(

  df_plot2,

  "log_S1Pd16",
  "log_2LG",

  lab_logS1Pd16,
  lab_log2LG

)


# ============================================================
# 8. TOP SECTION
#
# Row 1:
# pA pB pC pD pE
#
# Row 2:
# pF pG pH pI pJ
#
# NO explicit spacer row.
# The 12-pt plot margins create the desired gap.
# ============================================================

top_section <- wrap_plots(

  pA,
  pB,
  pC,
  pD,
  pE,

  pF,
  pG,
  pH,
  pI,
  pJ,

  ncol =
    5,

  guides =
    "collect"

)


# ============================================================
# 9. ROBUST SECTION
#
# K L M
#
# 25% larger and centred
# ============================================================

robust_section <- wrap_plots(

  plot_spacer(),

  pK,
  pL,
  pM,

  plot_spacer(),

  ncol =
    5,

  widths =
    c(
      0.625,
      1.25,
      1.25,
      1.25,
0.625
    ),

  guides =
    "collect"

)


# ============================================================
# 10. COMBINE FULL FIGURE
#
# Top section contains TWO standard rows.
# Robust section contains ONE 25%-larger row.
#
# No explicit spacer rows.
# ============================================================

fig_time_coupling_updated <- (

  top_section /

  robust_section

) +

  plot_layout(

    heights =
      c(
        2,
1.25
      ),

    guides =
      "collect"

  ) &

  theme(

    legend.position =
      "right"

  )


# ============================================================
# 11. VIEW
# ============================================================

fig_time_coupling_updated


# ============================================================
# 12. EXPORT DIMENSIONS
#
# Moderate spacing to match reference.
# ============================================================

figure_width <-
  panel_width * 5 + 1.5

figure_height <-
  panel_height * 3.25


# ============================================================
# 13. EXPORT COMBINED FIGURE — PNG
# ============================================================

ggsave(

  filename =
    "TimeCoupling_All13_Reordered_Final.png",

  plot =
    fig_time_coupling_updated,

  width =
    figure_width,

  height =
    figure_height,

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
# 14. EXPORT COMBINED FIGURE — SVG
# ============================================================

ggsave(

  filename =
    "TimeCoupling_All13_Reordered_Final.svg",

  plot =
    fig_time_coupling_updated,

  width =
    figure_width,

  height =
    figure_height,

  units =
    "in",

  bg =
    "white",

  limitsize =
    FALSE

)


# ============================================================
# 15. SEPARATE LEGEND
# ============================================================

legend_plot <- make_plot(

  df_plot2,

  "log_OA",
  "log_2LG",

  lab_logOA,
  lab_log2LG

) +

  theme(
    legend.position =
      "right"
  )


legend_only <- cowplot::get_legend(
  legend_plot
)


# ============================================================
# 16. VIEW LEGEND
# ============================================================

cowplot::plot_grid(
  legend_only
)


# ============================================================
# 17. EXPORT LEGEND — PNG
# ============================================================

ggsave(

  filename =
    "TimeCoupling_Legend.png",

  plot =
    cowplot::plot_grid(
      legend_only
    ),

  width =
    2.2,

  height =
    2.2,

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
# 18. EXPORT LEGEND — SVG
# ============================================================

ggsave(

  filename =
    "TimeCoupling_Legend.svg",

  plot =
    cowplot::plot_grid(
      legend_only
    ),

  width =
    2.2,

  height =
    2.2,

  units =
    "in",

  bg =
    "white",

  limitsize =
    FALSE

)


# ============================================================
# 19. SUMMARY
# ============================================================

cat(

  "\nTime-coupling figure complete.",

  "\n\nPrimary-only: 7 pairs",
  "\nSensitivity-only: 3 pairs",
  "\nRobust in both orientations: 3 pairs",

  "\n\nNo A-M panel annotations added.",
  "\nPanel margins = 12 pt.",
  "\nNo explicit spacer rows.",
  "\nRobust panels = 25% larger and centred.",

  "\n",

  sep =
    ""

)
