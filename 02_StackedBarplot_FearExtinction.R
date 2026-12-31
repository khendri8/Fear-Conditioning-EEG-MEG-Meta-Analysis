# ============================================================
# Spectral findings during fear extinction
# Stacked bar chart: increases, decreases, no effect and not assessed
#
# Based on eligible extinction studies only
# N = 16
# ============================================================


# Load packages
library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)


# ------------------------------------------------------------
# Data
# Based on updated combined table
# Studies without eligible extinction outcomes excluded
# ------------------------------------------------------------

heatmap_data <- data.frame(
  Frequency_band = c(
    "Delta",
    "Theta",
    "Alpha",
    "Beta",
    "Gamma"
  ),
  Increase = c(
    0, 0, 0, 0, 1
  ),
  Decrease = c(
    1, 4, 5, 1, 1
  ),
  No_effect = c(
    2, 3, 4, 4, 4
  ),
  Not_assessed = c(
    13, 9, 7, 11, 10
  )
)


# ============================================================
# 1. FREQUENCY-BAND ASSESSMENT
# Reviewer comment 11: show the number and proportion of
# assessed versus not assessed studies in each frequency band,
# distinguishing the three reported directions within Assessed.
# ============================================================

# Denominator: all eligible studies for this conditioning phase.
n_eligible <- 16

assessment_counts <- heatmap_data |>
  mutate(
    Frequency_band = factor(
      Frequency_band,
      levels = rev(heatmap_data$Frequency_band)
    ),
    Assessed = Increase + Decrease + No_effect,
    Assessed_proportion = Assessed / n_eligible,
    Assessed_label = sprintf(
      "%d\n(%.1f%%)", Assessed, 100 * Assessed_proportion
    )
  )

# Check that the input counts agree with the eligible study total.
stopifnot(
  all(assessment_counts$Increase >= 0),
  all(assessment_counts$Decrease >= 0),
  all(assessment_counts$No_effect >= 0),
  all(assessment_counts$Not_assessed >= 0),
  all(assessment_counts$Assessed + assessment_counts$Not_assessed ==
        n_eligible)
)

# Four mutually exclusive outcome categories per frequency band.
assessment_data <- assessment_counts |>
  select(Frequency_band, Increase, Decrease, No_effect, Not_assessed) |>
  pivot_longer(
    cols = c(Increase, Decrease, No_effect, Not_assessed),
    names_to = "Status",
    values_to = "N"
  ) |>
  mutate(
    Status = factor(
      Status,
      levels = c("Increase", "Decrease", "No_effect", "Not_assessed"),
      labels = c("Increase", "Decrease", "No effect", "Not assessed")
    ),
    Proportion = N / n_eligible
  ) |>
  group_by(Frequency_band) |>
  arrange(Status, .by_group = TRUE) |>
  mutate(
    # Midpoint of each segment, in the same order as the stack.
    Label_position = cumsum(Proportion) - Proportion / 2,

    # Counts in the direction-of-effect segments; count and percentage
    # in the not-assessed segment. Zero-width segments are unlabelled.
    Label = case_when(
      N == 0 ~ "",
      Status == "Not assessed" ~ sprintf("%d\n(%.1f%%)", N, 100 * Proportion),
      TRUE ~ as.character(N)
    ),
    Label_colour = if_else(
      Status %in% c("Increase", "Decrease"), "white", "black"
    )
  ) |>
  ungroup()

assessment_colours <- c(
  "Increase" = "#287D8E",
  "Decrease" = "#B75D55",
  "No effect" = "#E9C66D",
  "Not assessed" = "#D9D9D9"
)

assessment_plot <- ggplot(
  assessment_data,
  aes(
    x = Proportion,
    y = Frequency_band,
    fill = Status
  )
) +

  geom_col(
    width = 0.75,
    orientation = "y",
    position = position_stack(reverse = TRUE)
  ) +

  geom_text(
    aes(
      x = Label_position,
      label = Label,
      colour = Label_colour
    ),
    size = 3.5,
    fontface = "bold",
    lineheight = 0.95,
    show.legend = FALSE
  ) +

  # Total assessed (all three coloured categories) printed at right.
  geom_text(
    data = assessment_counts,
    aes(x = 1.10, y = Frequency_band, label = Assessed_label),
    inherit.aes = FALSE,
    size = 3.5,
    fontface = "bold",
    lineheight = 0.95
  ) +

  scale_colour_identity() +

  scale_fill_manual(
    values = assessment_colours,
    breaks = names(assessment_colours),
    labels = c(
      "CS+ > CS-",
      "CS+ < CS-",
      "No effect",
      "Not assessed"
    ),
    name = NULL
  ) +

  scale_x_continuous(
    limits = c(0, 1.22), # space for assessed totals
    breaks = seq(0, 1, by = 0.25),
    labels = label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_discrete(expand = expansion(add = 0.6)) +

  labs(
    title = "Frequency-band assessment during fear extinction",
    subtitle = "Total assessed shown at right",
    x = sprintf("Proportion of studies (N = %d)", n_eligible),
    y = "Frequency band"
  ) +

  theme_minimal(base_size = 17) +

  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),

    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 19,
      margin = margin(b = 15)
    ),

    axis.title.x = element_text(
      face = "bold",
      size = 17,
      margin = margin(t = 12)
    ),

    axis.title.y = element_text(
      face = "bold",
      size = 17,
      margin = margin(r = 12)
    ),

    axis.text = element_text(size = 15),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    plot.subtitle = element_text(hjust = 0.5, size = 11)
  )


print(assessment_plot)


# ============================================================
# 2. SAVE STACKED BAR CHART
# ============================================================

ggsave(
  filename = "fear_extinction_assessment_stacked.png",
  plot = assessment_plot,
  width = 10.5,
  height = 5.65,
  units = "in",
  dpi = 300
)

ggsave(
  filename = "fear_extinction_assessment_stacked.pdf",
  plot = assessment_plot,
  width = 10.5,
  height = 5.65,
  units = "in"
)
