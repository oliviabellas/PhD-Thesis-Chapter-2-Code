library(dplyr)
library(ggplot2)
library(ggtext)

# Keep complete BDNF/FACT-Cog observations
fact_bdnf_data <- predict_all %>%
  filter(
    !is.na(ID),
    !is.na(BDNF),
    !is.na(FACT_Cog)
  )

# Create participant-mean-centred variables
plot_data <- fact_bdnf_data %>%
  group_by(ID) %>%
  mutate(
    BDNF_centered = BDNF - mean(BDNF, na.rm = TRUE),
    FACT_Cog_centered = FACT_Cog - mean(FACT_Cog, na.rm = TRUE)
  ) %>%
  ungroup()

# Common within-participant slope
# BDNF is Y; FACT-Cog is X
rm_slope <- unname(
  coef(
    lm(
      BDNF_centered ~ FACT_Cog_centered - 1,
      data = plot_data
    )
  )[1]
)

rm_slope

# Participant-specific parallel lines
participant_lines <- fact_bdnf_data %>%
  group_by(ID) %>%
  summarise(
    mean_BDNF = mean(BDNF),
    mean_FACT_Cog = mean(FACT_Cog),
    min_FACT_Cog = min(FACT_Cog),
    max_FACT_Cog = max(FACT_Cog),
    .groups = "drop"
  ) %>%
  mutate(
    intercept = mean_BDNF - rm_slope * mean_FACT_Cog,
    y_start = intercept + rm_slope * min_FACT_Cog,
    y_end = intercept + rm_slope * max_FACT_Cog
  )

# Plot
p_d <- ggplot(
  fact_bdnf_data,
  aes(x = FACT_Cog, y = BDNF)
) +
  geom_segment(
    data = participant_lines,
    aes(
      x = min_FACT_Cog,
      xend = max_FACT_Cog,
      y = y_start,
      yend = y_end
    ),
    inherit.aes = FALSE,
    linewidth = 0.50,
    colour = "grey80"
  ) +
  geom_point(
    size = 0.8,
    colour = "black"
  ) +
  labs(
    x = "**FACT-Cog** score",
    y = "**BDNF** (ng/mL)"
  ) +
  scale_x_continuous(
    limits = c(55, 148),
    breaks = c(55, 74, 93, 111, 130, 148),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 60),
    breaks = seq(0, 60, 10),
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.title.x = ggtext::element_markdown(size = 8),
    axis.title.y = ggtext::element_markdown(size = 8),

    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),

    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = 0.25),
    axis.ticks.length = unit(4, "pt"),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.25
    ),

    panel.background = element_blank(),
    plot.background = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

p_d
