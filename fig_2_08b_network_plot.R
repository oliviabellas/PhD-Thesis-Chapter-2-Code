# ============================================================
# 24-METABOLITE ECS-RELATED CORRELATION NETWORK
#
# Significant within-pathway edges = pathway colour
# Significant between-pathway edges = black
# Non-significant edges = darker grey dashed
# Nodes arranged in a true circle by pathway
# ============================================================


# ============================================================
# 0. LIBRARIES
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
# ACTUAL COLUMN NAMES IN df_ci
# ============================================================

metabs_24 <- c(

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
# 2. CHECK ALL REQUIRED COLUMNS EXIST
# ============================================================

missing_metabs <- setdiff(
  metabs_24,
  colnames(df_ci)
)

if(length(missing_metabs) > 0) {

  stop(
    paste(
      "Missing metabolites:",
      paste(
        missing_metabs,
        collapse = ", "
      )
    )
  )

} else {

  cat(
    "All 24 metabolites found in df_ci.\n"
  )
}


# ============================================================
# 3. DISPLAY LABELS
# ============================================================

clean_metabolite_name <- function(x) {

  case_when(

    x == "2AG" ~
      "2-AG",

    x == "AEA" ~
      "AEA",

    x == "AA" ~
      "AA",

    x == "EA" ~
      "EA",

    x == "Glycerol" ~
      "GLY",

    x == "Linoleic_acid" ~
      "LA",

    x == "2-arachidonyl-sn-glycero-3-phosphoethanolamine" ~
      "LPE\n(20:4)",

    x == "Glycerophospho-N-palmitoyl ethanolamine" ~
      "GP-PEA",

    x == "1-linoleoyl-sn-glycero-3-phosphoethanolamine" ~
      "LPE\n(18:2)",

    x == "2-Monolinolein" ~
      "2-LG",

    x == "alpha-Linolenic Acid" ~
      "ALA",

    x == "Docosahexaenoic Acid" ~
      "DHA",

    x == "Oleic acid" ~
      "OA",

    x == "Palmitoleic acid" ~
      "POA",

    x == "9-HpODE" ~
      "9-\nHpODE",

    x == "12_13-DiHOME" ~
      "12,13-\nDiHOME",

    x == "9_10-dihydroxy-12Z-octadecenoic acid" ~
      "9,10-\nDiHOME",

    x == "12_13Ep-9-KODE" ~
      "12,13-Ep-\n9-KODE",

    # TDA now entirely on second line
    x == "13-oxotrideca-9_11-dienoic acid" ~
      "13-oxo\nTDA",

    x == "Sphingosine-1-phosphate_d16_1" ~
      "S1P\n(d16:1)",

    x == "Sphingosine 1-phosphate" ~
      "S1P",

    x == "sphinganine 1-phosphate" ~
      "Sa1P",

    x == "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC" ~
      "LPC\n(18:2)",

    x == "lysophosphatidylethanolamine" ~
      "LPE",

    TRUE ~
      x
  )
}


# ============================================================
# 4. PATHWAY LOOKUP
# ============================================================

pathway_lookup <- tibble::tribble(

  ~name,
  ~pathway,

  # ENDOCANNABINOID

  "2AG",
  "Endocannabinoid",

  "AEA",
  "Endocannabinoid",

  "AA",
  "Endocannabinoid",

  "EA",
  "Endocannabinoid",

  "Glycerol",
  "Endocannabinoid",

  "2-Monolinolein",
  "Endocannabinoid",

  # FATTY ACIDS

  "Linoleic_acid",
  "Fatty acids",

  "alpha-Linolenic Acid",
  "Fatty acids",

  "Docosahexaenoic Acid",
  "Fatty acids",

  "Oleic acid",
  "Fatty acids",

  "Palmitoleic acid",
  "Fatty acids",

  # OXYLIPINS

  "9-HpODE",
  "Oxylipins",

  "12_13-DiHOME",
  "Oxylipins",

  "9_10-dihydroxy-12Z-octadecenoic acid",
  "Oxylipins",

  "12_13Ep-9-KODE",
  "Oxylipins",

  "13-oxotrideca-9_11-dienoic acid",
  "Oxylipins",

  # PHOSPHOLIPIDS

  "2-arachidonyl-sn-glycero-3-phosphoethanolamine",
  "Phospholipids",

  "Glycerophospho-N-palmitoyl ethanolamine",
  "Phospholipids",

  "1-linoleoyl-sn-glycero-3-phosphoethanolamine",
  "Phospholipids",

  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC",
  "Phospholipids",

  "lysophosphatidylethanolamine",
  "Phospholipids",

  # SPHINGOLIPIDS

  "Sphingosine-1-phosphate_d16_1",
  "Sphingolipids",

  "Sphingosine 1-phosphate",
  "Sphingolipids",

  "sphinganine 1-phosphate",
  "Sphingolipids"
)


# ============================================================
# 5. PATHWAY ORDER + COLOURS
# ============================================================

pathway_levels <- c(

  "Endocannabinoid",
  "Fatty acids",
  "Oxylipins",
  "Phospholipids",
  "Sphingolipids"
)


# ------------------------------------------------------------
# NODE FILL COLOURS
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# DARKER MATCHING NODE BORDER / WITHIN-PATHWAY EDGE COLOURS
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# EDGE COLOURS
#
# Same pathway + significant      = pathway colour
# Different pathway + significant = black
# Non-significant                 = grey55
# ------------------------------------------------------------

edge_colours <- c(

  pathway_border_colours,

  "Between pathways" =
    "black",

  "Non-significant" =
    "grey55"
)


# ============================================================
# 6. PREPARE DATA + SPEARMAN CORRELATIONS
# ============================================================

df_network <- df_ci %>%

  select(
    all_of(
      metabs_24
    )
  ) %>%

  mutate(
    across(
      everything(),
      ~ as.numeric(.x)
    )
  )


corr_res <- Hmisc::rcorr(

  as.matrix(
    df_network
  ),

  type =
    "spearman"
)


rho_mat <- corr_res$r
p_mat <- corr_res$P
n_mat <- corr_res$n


# ============================================================
# 7. CREATE TABLE OF ALL METABOLITE PAIRS
# ============================================================

rho_long <- as.data.frame(
  as.table(rho_mat)
) %>%

  rename(
    from = Var1,
    to = Var2,
    rho = Freq
  )


p_long <- as.data.frame(
  as.table(p_mat)
) %>%

  rename(
    from = Var1,
    to = Var2,
    p_value = Freq
  )


n_long <- as.data.frame(
  as.table(n_mat)
) %>%

  rename(
    from = Var1,
    to = Var2,
    n = Freq
  )


edge_df <- rho_long %>%

  left_join(
    p_long,
    by = c(
      "from",
      "to"
    )
  ) %>%

  left_join(
    n_long,
    by = c(
      "from",
      "to"
    )
  ) %>%

  mutate(
    from = as.character(from),
    to = as.character(to)
  ) %>%

  filter(
    from < to
  ) %>%

  mutate(

    abs_rho =
      abs(rho),

    # BH correction across all 276 unique pairs

    p_BH =
      p.adjust(
        p_value,
        method = "BH"
      ),

    FDR =
      ifelse(
        p_BH < 0.05,
        "BH < 0.05",
        "BH ≥ 0.05"
      )
  ) %>%

  arrange(
    p_BH
  )


# ============================================================
# 8. CHECK EXPECTED NUMBER OF UNIQUE PAIRS
# ============================================================

expected_pairs <- choose(
  length(metabs_24),
2
)


if(
  nrow(edge_df) != expected_pairs
) {

  warning(
    paste(
      "Expected",
      expected_pairs,
      "unique metabolite pairs but found",
      nrow(edge_df)
    )
  )
}


# ============================================================
# 9. DEFINE NODE ORDER FOR CIRCULAR LAYOUT
#
# Keeps each pathway together around the circle.
# ============================================================

node_order <- c(

  # Endocannabinoid
  "2AG",
  "AEA",
  "AA",
  "EA",
  "Glycerol",
  "2-Monolinolein",

  # Fatty acids
  "Linoleic_acid",
  "alpha-Linolenic Acid",
  "Docosahexaenoic Acid",
  "Oleic acid",
  "Palmitoleic acid",

  # Oxylipins
  "9-HpODE",
  "12_13-DiHOME",
  "9_10-dihydroxy-12Z-octadecenoic acid",
  "12_13Ep-9-KODE",
  "13-oxotrideca-9_11-dienoic acid",

  # Phospholipids
  "Glycerophospho-N-palmitoyl ethanolamine",
  "2-arachidonyl-sn-glycero-3-phosphoethanolamine",
  "1-linoleoyl-sn-glycero-3-phosphoethanolamine",
  "1-Linoleoyl-2-Hydroxy-sn-glycero-3-PC",
  "lysophosphatidylethanolamine",

  # Sphingolipids
  "Sphingosine-1-phosphate_d16_1",
  "Sphingosine 1-phosphate",
  "sphinganine 1-phosphate"
)


# ============================================================
# 10. CREATE NODE TABLE
# ============================================================

nodes <- data.frame(

  name =
    node_order

) %>%

  left_join(
    pathway_lookup,
    by = "name"
  ) %>%

  mutate(

    pathway =
      factor(
        pathway,
        levels = pathway_levels
      ),

    label =
      clean_metabolite_name(
        name
      )
  )


# ------------------------------------------------------------
# CHECK PATHWAY ASSIGNMENTS
# ------------------------------------------------------------

if(
  any(
    is.na(
      nodes$pathway
    )
  )
) {

  stop(
    paste(
      "Missing pathway assignments for:",
      paste(
        nodes$name[
          is.na(
            nodes$pathway
          )
        ],
        collapse = ", "
      )
    )
  )
}


# ============================================================
# 11. FILTER EDGES FOR NETWORK VISUALISATION
# ============================================================

edge_threshold <- 0.20


network_edges <- edge_df %>%

  filter(
    !is.na(rho),
    abs_rho >= edge_threshold
  ) %>%

  left_join(

    nodes %>%
      select(
        from = name,
        pathway_from = pathway
      ),

    by = "from"
  ) %>%

  left_join(

    nodes %>%
      select(
        to = name,
        pathway_to = pathway
      ),

    by = "to"
  ) %>%

  mutate(

    # --------------------------------------------------------
    # Biological relationship of edge
    # --------------------------------------------------------

    edge_pathway =
      ifelse(
        pathway_from == pathway_to,
        as.character(pathway_from),
        "Between pathways"
      ),

    # --------------------------------------------------------
    # FINAL DISPLAY COLOUR GROUP
    #
    # Non-significant = grey regardless of pathway
    #
    # Significant + same pathway = pathway colour
    #
    # Significant + different pathways = BLACK
    # --------------------------------------------------------

    edge_colour_group =
      case_when(

        FDR == "BH ≥ 0.05" ~
          "Non-significant",

        pathway_from != pathway_to ~
          "Between pathways",

        TRUE ~
          as.character(pathway_from)
      ),

    edge_colour_group =
      factor(
        edge_colour_group,
        levels = c(
          pathway_levels,
          "Between pathways",
          "Non-significant"
        )
      )
  )


# ============================================================
# 12. NETWORK SUMMARY
# ============================================================

message(

  "Network threshold: |rho| >= ",
  edge_threshold,

  "\nTotal possible metabolite pairs: ",
  nrow(edge_df),

  "\nDisplayed network edges: ",
  nrow(network_edges),

  "\nBH-significant displayed edges: ",
  sum(
    network_edges$p_BH < 0.05,
    na.rm = TRUE
  ),

  "\nNon-significant displayed edges: ",
  sum(
    network_edges$p_BH >= 0.05,
    na.rm = TRUE
  )
)


# ============================================================
# 13. CREATE GRAPH
# ============================================================

graph <- tbl_graph(

  nodes =
    nodes,

  edges =
    network_edges,

  directed =
    FALSE
)


# ============================================================
# 14. CREATE TRUE CIRCULAR LAYOUT
# ============================================================

network_layout <- create_layout(

  graph,

  layout =
    "circle"
)


# ------------------------------------------------------------
# ROTATE CIRCLE SO 2-AG IS AT THE TOP
# ------------------------------------------------------------

x_old <- network_layout$x
y_old <- network_layout$y

network_layout$x <- -y_old
network_layout$y <-  x_old


# ============================================================
# 15. NETWORK PLOT
# ============================================================

fixed_node_size <- 18

node_outline_thickness <- 1.0


network_plot <- ggraph(

  network_layout

) +


  # ==========================================================
  # EDGES
  #
  # Significant within pathway = pathway colour + solid
  # Significant between pathways = black + solid
  # Non-significant = darker grey + dashed
  # ==========================================================

  geom_edge_link(

    aes(

      colour =
        edge_colour_group,

      linetype =
        FDR,

      alpha =
        FDR
    ),

    linewidth =
0.5
  ) +


  # ==========================================================
  # NODES
  # ==========================================================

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
      fixed_node_size,

    stroke =
      node_outline_thickness
  ) +


  # ==========================================================
  # NODE LABELS
  # ==========================================================

  geom_node_text(

    aes(
      label =
        label
    ),

    colour =
      "black",

    fontface =
      "bold",

    size =
      3.1,

    lineheight =
0.82
  ) +


  # ==========================================================
  # EDGE COLOURS
  # ==========================================================

  scale_edge_colour_manual(

    values =
      edge_colours,

    drop =
      FALSE,

    guide =
      "none"
  ) +


  # ==========================================================
  # EDGE SIGNIFICANCE LINETYPE
  # ==========================================================

  scale_edge_linetype_manual(

    values = c(

      "BH < 0.05" =
        "solid",

      "BH ≥ 0.05" =
        "dashed"
    ),

    breaks = c(

      "BH < 0.05",

      "BH ≥ 0.05"
    ),

    labels = c(

      "Significant metabolic\nrelationship (BH p < 0.05)",

      "Non-significant metabolic\nrelationship"
    ),

    name =
      "Edge key"
  ) +


  # ==========================================================
  # EDGE ALPHA
  # ==========================================================

  scale_edge_alpha_manual(

    values = c(

      "BH < 0.05" =
        0.85,

      "BH ≥ 0.05" =
0.7
    ),

    guide =
      "none"
  ) +


  # ==========================================================
  # NODE FILL COLOURS
  # ==========================================================

  scale_fill_manual(

    values =
      pathway_colours,

    breaks =
      pathway_levels,

    drop =
      FALSE,

    name =
      "Pathway"
  ) +


  # ==========================================================
  # NODE BORDER COLOURS
  # ==========================================================

  scale_colour_manual(

    values =
      pathway_border_colours,

    breaks =
      pathway_levels,

    drop =
      FALSE,

    name =
      "Pathway"
  ) +


  # ==========================================================
  # LEGENDS
  # ==========================================================

  guides(

    # --------------------------------------------------------
    # PATHWAY LEGEND
    # --------------------------------------------------------

    fill =
      guide_legend(

        override.aes =
          list(

            size =
              10,

            shape =
              21,

            stroke =
              node_outline_thickness,

            colour =
              pathway_border_colours[
                pathway_levels
              ]
          ),

        order =
1
      ),


    # Hide duplicate node-border legend

    colour =
      "none",


    # Hide edge-colour legend

    edge_colour =
      "none",


    # --------------------------------------------------------
    # BLACK EDGE KEY
    # --------------------------------------------------------

    edge_linetype =
      guide_legend(

        override.aes =
          list(

            colour =
              "black",

            alpha =
              1,

            linewidth =
1.3
          ),

        keyheight =
          unit(
            1.35,
            "cm"
          ),

        order =
2
      )
  ) +


  # ==========================================================
  # EQUAL ASPECT RATIO
  # ==========================================================

  coord_equal() +


  # ==========================================================
  # LABELS
  # ==========================================================

  labs(

    title =
      NULL,

    subtitle =
      NULL
  ) +


  # ==========================================================
  # THEME
  # ==========================================================

  theme_void(
    base_size = 14
  ) +

  theme(

    legend.position =
      "right",

    legend.title =
      element_text(

        face =
          "bold",

        size =
14
      ),

    legend.text =
      element_text(

        size =
          12,

        lineheight =
1.1499999999999999
      ),

    legend.key.height =
      unit(
        0.85,
        "cm"
      ),

    legend.key.width =
      unit(
        1.1,
        "cm"
      ),

    legend.spacing.y =
      unit(
        0.20,
        "cm"
      ),

    panel.background =
      element_blank(),

    plot.background =
      element_blank(),

    plot.margin =
      margin(
        10,
        10,
        10,
10
      )
  )


# ============================================================
# 16. VIEW PLOT
# ============================================================

network_plot


# ============================================================
# 17. SAVE FIGURE — PNG
# ============================================================

ggsave(

  "Global_24_metabolite_correlation_network.png",

  network_plot,

  width =
    12,

  height =
    10,

  units =
    "in",

  dpi =
    1000,

  bg =
    "white"
)


# ============================================================
# 18. SAVE FIGURE — SVG
# ============================================================

ggsave(

  "Global_24_metabolite_correlation_network.svg",

  network_plot,

  width =
    12,

  height =
    10,

  units =
    "in",

  bg =
    "white"
)


# ============================================================
# 19. SAVE FULL CORRELATION RESULTS
# ============================================================

write.csv(

  edge_df,

  "Global_24_metabolite_correlation_results.csv",

  row.names =
    FALSE
)


write.csv(

  network_edges,

  "Global_24_metabolite_network_edges_rho_0.20.csv",

  row.names =
    FALSE
)
