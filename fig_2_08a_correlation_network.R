# ============================================================
# GLOBAL 24-METABOLITE CORRELATION NETWORK
# TRUE CIRCULAR CONFIGURATION
#
# EDGE STYLING:
# - Significant within-pathway relationships:
#     pathway-coloured solid
# - Significant between-pathway relationships:
#     black solid
# - Non-significant relationships:
#     grey dashed
#
# DISPLAY THRESHOLD:
# - |rho| >= 0.20
#
# SIGNIFICANCE:
# - BH p < 0.05
#
# UPDATED:
# - Explicit mathematical circle coordinates
# - Fixed 1:1 aspect ratio
# - Wrapped node labels so all abbreviations fit inside nodes
# ============================================================


library(dplyr)
library(tidyr)
library(Hmisc)
library(igraph)
library(tidygraph)
library(ggraph)
library(ggplot2)
library(grid)


# ============================================================
# 1. 24-METABOLITE PANEL
# ABBREVIATIONS + PATHWAYS
# ============================================================

metabolite_info <- tibble::tribble(

  ~raw_name, ~display_name, ~pathway,


  # ----------------------------------------------------------
  # ENDOCANNABINOID
  # ----------------------------------------------------------

  "2AG",
  "2-AG",
  "Endocannabinoid",

  "AEA",
  "AEA",
  "Endocannabinoid",

  "AA",
  "AA",
  "Endocannabinoid",

  "EA",
  "EA",
  "Endocannabinoid",

  "Glycerol",
  "GLY",
  "Endocannabinoid",

  "2-Monolinolein",
  "2-LG",
  "Endocannabinoid",


  # ----------------------------------------------------------
  # FATTY ACIDS
  # ----------------------------------------------------------

  "Linoleic_acid",
  "LA",
  "Fatty acids",

  "alpha-Linolenic Acid",
  "ALA",
  "Fatty acids",

  "Docosahexaenoic Acid",
  "DHA",
  "Fatty acids",

  "Oleic acid",
  "OA",
  "Fatty acids",

  "Palmitoleic acid",
  "POA",
  "Fatty acids",


  # ----------------------------------------------------------
  # OXYLIPINS
  # ----------------------------------------------------------

  "9-HpODE",
  "9-HpODE",
  "Oxylipins",

  "12_13-DiHOME",
  "12,13-DiHOME",
  "Oxylipins",

  "9_10-dihydroxy-12Z-octadecenoic acid",
  "9,10-DiHOME",
  "Oxylipins",

  "12_13Ep-9-KODE",
  "12,13-Ep-9-KODE",
  "Oxylipins",

  "13-oxotrideca-9_11-dienoic acid",
  "13-oxoTDA",
  "Oxylipins",


  # ----------------------------------------------------------
  # PHOSPHOLIPIDS
  # ----------------------------------------------------------

  "Glycerophospho-N-palmitoyl ethanolamine",
  "GP-PEA",
  "Phospholipids",

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine",
  "LPE (20:4)",
  "Phospholipids",

  "1-linoleoyl-sn-glycero-3-phosphoethanolamine",
  "LPE (18:2)",
  "Phospholipids",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC",
  "LPC (18:2)",
  "Phospholipids",

  "lysophosphatidylethanolamine",
  "LPE",
  "Phospholipids",


  # ----------------------------------------------------------
  # SPHINGOLIPIDS
  # ----------------------------------------------------------

  "Sphingosine-1-phosphate_d16_1",
  "S1P (d16:1)",
  "Sphingolipids",

  "Sphingosine 1-phosphate",
  "S1P",
  "Sphingolipids",

  "sphinganine 1-phosphate",
  "Sa1P",
  "Sphingolipids"

)


# ============================================================
# 2. PATHWAY ORDER
# ============================================================

pathway_levels <- c(

  "Endocannabinoid",
  "Fatty acids",
  "Oxylipins",
  "Phospholipids",
  "Sphingolipids"

)


# ============================================================
# 3. PATHWAY FILL COLOURS
# ============================================================

pathway_colours <- c(

  "Endocannabinoid" =
    "#CFE8B9",

  "Fatty acids" =
    "#9BB7E5",

  "Oxylipins" =
    "#E87769",

  "Phospholipids" =
    "#D19B6E",

  "Sphingolipids" =
    "#E5C7D4"

)


# ============================================================
# 4. PATHWAY BORDER / WITHIN-PATHWAY EDGE COLOURS
# ============================================================

pathway_border_colours <- c(

  "Endocannabinoid" =
    "#7CA05C",

  "Fatty acids" =
    "#4D75B8",

  "Oxylipins" =
    "#A73328",

  "Phospholipids" =
    "#8F5F36",

  "Sphingolipids" =
    "#A96D84"

)


# ============================================================
# 5. SELECT 24 METABOLITES
# ============================================================

metabolites_24 <-
  metabolite_info$raw_name


metabolite_data <- df_ci %>%

  select(
    all_of(
      metabolites_24
    )
  ) %>%

  mutate(
    across(
      everything(),
      as.numeric
    )
  )


# ============================================================
# 6. SPEARMAN CORRELATIONS
# ============================================================

cor_results <- Hmisc::rcorr(

  as.matrix(
    metabolite_data
  ),

  type =
    "spearman"

)


rho_matrix <-
  cor_results$r

p_matrix <-
  cor_results$P

n_matrix <-
  cor_results$n


# ============================================================
# 7. CREATE ALL UNIQUE PAIRS
# ============================================================

pair_index <- which(

  upper.tri(
    rho_matrix
  ),

  arr.ind =
    TRUE

)


network_results <- tibble(

  from =
    rownames(rho_matrix)[
      pair_index[, 1]
    ],

  to =
    colnames(rho_matrix)[
      pair_index[, 2]
    ],

  rho =
    rho_matrix[
      pair_index
    ],

  p =
    p_matrix[
      pair_index
    ],

  n =
    n_matrix[
      pair_index
    ]

) %>%

  mutate(

    abs_rho =
      abs(rho),

    p_BH =
      p.adjust(
        p,
        method =
          "BH"
      ),

    FDR =
      ifelse(
        p_BH < 0.05,
        "BH < 0.05",
        "BH ≥ 0.05"
      )

  )


# ============================================================
# 8. DISPLAYED NETWORK EDGES
# ============================================================

edge_threshold <-
0.2


network_edges <- network_results %>%

  filter(

    !is.na(rho),

    abs_rho >=
      edge_threshold

  )


# ============================================================
# 9. ADD PATHWAYS TO EDGES + STYLE
# ============================================================

edge_lookup <- metabolite_info %>%

  select(
    raw_name,
    pathway
  )


network_edges_styled <- network_edges %>%

  left_join(

    edge_lookup %>%
      rename(

        from =
          raw_name,

        from_pathway =
          pathway

      ),

    by =
      "from"

  ) %>%

  left_join(

    edge_lookup %>%
      rename(

        to =
          raw_name,

        to_pathway =
          pathway

      ),

    by =
      "to"

  ) %>%

  mutate(

    same_pathway =
      from_pathway ==
      to_pathway,

    significant =
      p_BH < 0.05,


    # --------------------------------------------------------
    # EDGE COLOUR
    # --------------------------------------------------------

    edge_colour =
      case_when(

        significant &
          same_pathway ~

          unname(
            pathway_border_colours[
              from_pathway
            ]
          ),

        significant &
          !same_pathway ~

          "black",

        !significant ~

          "grey78",

        TRUE ~

          "grey78"

      ),


    # --------------------------------------------------------
    # EDGE LINE TYPE
    # --------------------------------------------------------

    edge_linetype =
      ifelse(

        significant,

        "solid",

        "dashed"

      ),


    # --------------------------------------------------------
    # EDGE ALPHA
    # --------------------------------------------------------

    edge_alpha =
      ifelse(

        significant,

        0.50,

0.42

      )

  )


# ============================================================
# 10. CREATE NODE TABLE
#
# node_label is ONLY for plotting.
# display_name remains the official abbreviation.
# ============================================================

nodes <- metabolite_info %>%

  mutate(

    pathway =
      factor(
        pathway,
        levels =
          pathway_levels
      ),


    # --------------------------------------------------------
    # WRAPPED NODE LABELS
    # --------------------------------------------------------

    node_label =
      case_when(

        display_name == "12,13-DiHOME" ~
          "12,13-\nDiHOME",

        display_name == "9,10-DiHOME" ~
          "9,10-\nDiHOME",

        display_name == "12,13-Ep-9-KODE" ~
          "12,13-Ep-\n9-KODE",

        display_name == "13-oxoTDA" ~
          "13-oxoTDA",

        display_name == "LPE (20:4)" ~
          "LPE\n(20:4)",

        display_name == "LPE (18:2)" ~
          "LPE\n(18:2)",

        display_name == "LPC (18:2)" ~
          "LPC\n(18:2)",

        display_name == "S1P (d16:1)" ~
          "S1P\n(d16:1)",

        TRUE ~
          display_name

      )

  ) %>%

  transmute(

    name =
      raw_name,

    display_name =
      display_name,

    node_label =
      node_label,

    pathway =
      pathway

  )


# ============================================================
# 11. BUILD GRAPH
# ============================================================

graph_circle <- tbl_graph(

  nodes =
    nodes,

  edges =
    network_edges_styled,

  directed =
    FALSE

)


# ============================================================
# 12. TRUE CIRCLE COORDINATES
#
# Nodes are placed at equal angular intervals around a
# mathematically exact unit circle.
#
# Starting angle = 90 degrees so the first nodes begin at top.
# ============================================================

n_nodes <-
  nrow(nodes)


theta <- seq(

  from =
    pi / 2,

  to =
    pi / 2 - 2 * pi,

  length.out =
    n_nodes + 1

)[
  1:n_nodes
]


circle_x <-
  cos(theta)

circle_y <-
  sin(theta)


network_layout_circle <- create_layout(

  graph_circle,

  layout =
    "manual",

  x =
    circle_x,

  y =
    circle_y

)


# ============================================================
# 13. CIRCULAR NETWORK
# ============================================================

network_plot_circle <- ggraph(
  network_layout_circle
) +


  # ========================================================
  # EDGES
  # ========================================================

  geom_edge_link(

    aes(

      edge_colour =
        edge_colour,

      edge_linetype =
        edge_linetype,

      edge_alpha =
        edge_alpha

    ),

    linewidth =
      0.60,

    show.legend =
      TRUE

  ) +


  scale_edge_colour_identity(

    guide =
      "none"

  ) +


  scale_edge_linetype_identity(

    breaks = c(

      "solid",

      "dashed"

    ),

    labels = c(

      "Significant metabolic\nrelationship (BH p < 0.05)",

      "Non-significant\nmetabolic relationship"

    ),

    name =
      "Edge key",

    guide =
      "legend"

  ) +


  scale_edge_alpha_identity(

    guide =
      "none"

  ) +


  # ========================================================
  # NODES
  # ========================================================

  geom_node_point(

    aes(

      fill =
        pathway,

      colour =
        pathway

    ),

    shape =
      21,

    size =
      19,

    stroke =
1

  ) +


  scale_fill_manual(

    values =
      pathway_colours,

    breaks =
      pathway_levels,

    name =
      "Pathway"

  ) +


  scale_colour_manual(

    values =
      pathway_border_colours,

    breaks =
      pathway_levels,

    guide =
      "none"

  ) +


  # ========================================================
  # NODE LABELS
  #
  # Slightly smaller font + wrapped labels
  # ========================================================

  geom_node_text(

    aes(

      label =
        node_label

    ),

    size =
      2.95,

    fontface =
      "bold",

    lineheight =
      0.88,

    colour =
      "black"

  ) +


  # ========================================================
  # LEGENDS
  # ========================================================

  guides(

    fill =
      guide_legend(

        order =
          1,

        override.aes =
          list(

            shape =
              21,

            size =
              8,

            stroke =
              1,

            colour =
              pathway_border_colours[
                pathway_levels
              ]

          )

      ),


    edge_linetype =
      guide_legend(

        order =
          2,

        override.aes =
          list(

            edge_colour =
              c(
                "black",
                "grey78"
              ),

            edge_alpha =
              c(
                0.85,
0.42
              ),

            edge_width =
0.8

          )

      )

  ) +


  # ========================================================
  # FORCE TRUE CIRCLE
  #
  # This prevents the network from becoming an ellipse.
  # ========================================================

  coord_fixed(

    ratio =
      1,

    xlim =
      c(-1.14, 1.14),

    ylim =
      c(-1.14, 1.14),

    clip =
      "off"

  ) +


  # ========================================================
  # THEME
  # ========================================================

  theme_void() +

  theme(

    legend.position =
      "right",

    legend.title =
      element_text(

        face =
          "bold",

        size =
12

      ),

    legend.text =
      element_text(

        size =
10

      ),

    legend.spacing.y =
      unit(
        0.15,
        "cm"
      ),

    plot.margin =
      margin(
        12,
        12,
        12,
12
      )

  )


# ============================================================
# 14. VIEW
# ============================================================

network_plot_circle


# ============================================================
# 15. EXPORT PNG
#
# Wider canvas accommodates legend,
# while coord_fixed() preserves the circular network itself.
# ============================================================

ggsave(

  filename =
    "Global_24_metabolite_correlation_network_CIRCLE_black_crosspath.png",

  plot =
    network_plot_circle,

  width =
    11,

  height =
    9,

  units =
    "in",

  dpi =
    1000,

  bg =
    "white"

)


# ============================================================
# 16. EXPORT SVG
# ============================================================

ggsave(

  filename =
    "Global_24_metabolite_correlation_network_CIRCLE_black_crosspath.svg",

  plot =
    network_plot_circle,

  width =
    11,

  height =
    9,

  units =
    "in",

  bg =
    "white"

)


# ============================================================
# 17. EXPORT RESULTS
# ============================================================

write.csv(

  network_results,

  "Global_24_metabolite_correlation_network_ALL_RESULTS.csv",

  row.names =
    FALSE

)


write.csv(

  network_edges_styled,

  "Global_24_metabolite_correlation_network_DISPLAYED_EDGES.csv",

  row.names =
    FALSE

)


# ============================================================
# 18. SUMMARY
# ============================================================

cat(

  "\nNetwork complete.\n",

  "\nDisplayed edge threshold: |rho| >= ",
  edge_threshold,

  "\nSignificant within-pathway edges: pathway-coloured solid",

  "\nSignificant between-pathway edges: black solid",

  "\nNon-significant edges: grey dashed",

  "\nNodes placed on exact mathematical circle",

  "\nTotal displayed edges: ",
  nrow(network_edges_styled),

  "\nBH-significant displayed edges: ",
  sum(
    network_edges_styled$significant,
    na.rm =
      TRUE
  ),

  "\n",

  sep =
    ""

)
