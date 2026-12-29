# ============================================================
# Spectral findings during fear extinction
# Main heatmap: direction of observed effects
# Separate plot: number of studies not assessing each band
#
# Based on eligible extinction studies only
# N = 16
# ============================================================


# Load packages
library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)
library(patchwork)
library(grid)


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
# 1. MAIN HEATMAP
# Increase / decrease / no effect only
# ============================================================

heatmap_long <- heatmap_data |>
  select(
    Frequency_band,
    Increase,
    Decrease,
    No_effect
  ) |>
  pivot_longer(
    cols = -Frequency_band,
    names_to = "Outcome",
    values_to = "N"
  ) |>
  mutate(
    
    Outcome = factor(
      Outcome,
      levels = c(
        "Increase",
        "Decrease",
        "No_effect"
      ),
      labels = c(
        "Increase (\u2191)",
        "Decrease (\u2193)",
        "No effect (0)"
      )
    ),
    
    Frequency_band = factor(
      Frequency_band,
      levels = rev(
        c(
          "Delta",
          "Theta",
          "Alpha",
          "Beta",
          "Gamma"
        )
      )
    ),
    
    # White labels on darker cells,
    # black labels on lighter cells
    Label_colour = ifelse(
      N < 3,
      "white",
      "black"
    )
  )


# ------------------------------------------------------------
# Create main heatmap
# ------------------------------------------------------------

heatmap_plot <- ggplot(
  heatmap_long,
  aes(
    x = Outcome,
    y = Frequency_band,
    fill = N
  )
) +
  
  geom_tile() +
  
  geom_text(
    aes(
      label = N,
      colour = Label_colour
    ),
    size = 6,
    fontface = "bold"
  ) +
  
  scale_colour_identity() +
  
  scale_fill_viridis_c(
    name = "Number of studies",
    option = "D",
    breaks = pretty_breaks(n = 5),
    limits = c(
      0,
      max(heatmap_long$N)
    )
  ) +
  
  labs(
    title = "Spectral findings during fear extinction",
    x = "Reported direction of effect",
    y = "Frequency band"
  ) +
  
  theme_minimal(
    base_size = 17
  ) +
  
  theme(
    
    panel.grid = element_blank(),
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 19,
      margin = margin(
        b = 15
      )
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 17,
      margin = margin(
        t = 12
      )
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 17,
      margin = margin(
        r = 12
      )
    ),
    
    axis.text.x = element_text(
      size = 15,
      angle = 0,
      hjust = 0.5
    ),
    
    axis.text.y = element_text(
      size = 15
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 15
    ),
    
    legend.text = element_text(
      size = 13
    )
  ) +
  
  coord_fixed(
    ratio = 0.8
  )


heatmap_plot


# ============================================================
# 2. NOT ASSESSED
# Separate figure rather than part of the heatmap
# ============================================================

not_assessed_data <- heatmap_data |>
  select(
    Frequency_band,
    Not_assessed
  ) |>
  mutate(
    Frequency_band = factor(
      Frequency_band,
      levels = rev(
        c(
          "Delta",
          "Theta",
          "Alpha",
          "Beta",
          "Gamma"
        )
      )
    )
  )


not_assessed_plot <- ggplot(
  not_assessed_data,
  aes(
    x = Not_assessed,
    y = Frequency_band
  )
) +
  
  geom_col(
    width = 0.65,
    fill = "grey70"
  ) +
  
  geom_text(
    aes(
      label = Not_assessed
    ),
    hjust = -0.35,
    size = 5.5,
    fontface = "bold"
  ) +
  
  scale_x_continuous(
    limits = c(
      0,
      max(not_assessed_data$Not_assessed) + 2
    ),
    breaks = pretty_breaks(n = 5),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  labs(
    title = "Frequency bands not assessed",
    x = "Number of studies",
    y = "Frequency band"
  ) +
  
  theme_minimal(
    base_size = 17
  ) +
  
  theme(
    
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 19,
      margin = margin(
        b = 15
      )
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 17,
      margin = margin(
        t = 12
      )
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 17,
      margin = margin(
        r = 12
      )
    ),
    
    axis.text = element_text(
      size = 15
    )
  )


not_assessed_plot


# ============================================================
# 3. COMBINE HEATMAP + NOT-ASSESSED PLOT
# ============================================================


# ------------------------------------------------------------
# Prepare heatmap for combined figure
# ------------------------------------------------------------

heatmap_plot_combined <- heatmap_plot +
  labs(
    title = "Reported direction of effect",
    x = NULL
  ) +
  
  scale_x_discrete(
    labels = c(
      "Increase",
      "Decrease",
      "No effect"
    ),
    expand = expansion(
      mult = c(0.02, 0.02)
    )
  ) +
  
  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(6, "cm"),
      barheight = unit(0.35, "cm")
    )
  ) +
  
  theme(
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 18,
      margin = margin(
        b = 10
      )
    ),
    
    axis.text.x = element_text(
      size = 12.5,
      angle = 0,
      hjust = 0.5,
      lineheight = 0.9,
      margin = margin(
        t = 8
      )
    ),
    
    axis.text.y = element_text(
      size = 14
    ),
    
    axis.title.y = element_text(
      size = 15,
      face = "bold",
      margin = margin(
        r = 10
      )
    ),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      face = "bold",
      size = 13
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    plot.margin = margin(
      t = 5,
      r = 0,
      b = 5,
      l = 0
    ),
    
    aspect.ratio = 0.72
  )


# ------------------------------------------------------------
# Prepare not-assessed plot
# ------------------------------------------------------------

not_assessed_plot_combined <- not_assessed_plot +
  labs(
    title = "Not assessed",
    y = NULL
  ) +
  
  theme(
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 18,
      margin = margin(
        b = 10
      )
    ),
    
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    
    axis.text.x = element_text(
      size = 12
    ),
    
    axis.title.x = element_text(
      size = 15,
      face = "bold",
      margin = margin(
        t = 10
      )
    ),
    
    plot.margin = margin(
      t = 5,
      r = 0,
      b = 5,
      l = 0
    )
  )


# ------------------------------------------------------------
# Combine both panels
# ------------------------------------------------------------

combined_plot <-
  heatmap_plot_combined +
  not_assessed_plot_combined +
  plot_layout(
    widths = c(
      1.35,
      1
    )
  ) +
  plot_annotation(
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 20,
        hjust = 0.5,
        margin = margin(
          b = 12
        )
      )
    )
  )


combined_plot


# ============================================================
# SAVE COMBINED FIGURE
# ============================================================

ggsave(
  filename = "fear_extinction_combined_figure.png",
  plot = combined_plot,
  width = 10,
  height = 5.65,
  units = "in",
  dpi = 300
)

ggsave(
  filename = "fear_extinction_combined_figure.pdf",
  plot = combined_plot,
  width = 10,
  height = 5.67,
  units = "in"
)
