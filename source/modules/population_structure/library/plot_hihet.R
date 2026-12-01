library(tidyverse)
library(patchwork)

# Argument order is set by PLOT_HIHET in process/plot.nf
args <- commandArgs(trailing = TRUE)
hihet_path <- args[1]
sample_metadata_path <- args[2]
population_metadata_path <- args[3]

hihet <- read.table(hihet_path, header = TRUE)
k <- sub("^k", "", tools::file_path_sans_ext(basename(hihet_path)))
sample_metadata <- read.table(
  sample_metadata_path,
  sep = ",",
  header = FALSE,
  col.names = c("ID", "Species", "Population", "Sex")
)

# Only the first two columns are named as additional metadata may be added later
read_group_metadata <- function(path) {
  group_metadata <- read.table(
    path,
    sep = ",",
    header = FALSE,
    comment.char = "" # Avoids hex codes reading in as comments
  )
  names(group_metadata)[1:2] <- c("GROUP", "COLOUR")
  group_metadata
}

group_palette <- function(group_metadata) {
  setNames(group_metadata$COLOUR, group_metadata$GROUP)
}

population_palette <- group_palette(read_group_metadata(population_metadata_path))

plot_data <- hihet |>
  left_join(sample_metadata, by = "ID") |>
  separate(COMPARISON, into = c("P1", "P2"), sep = "-") |>
  mutate(Population = factor(Population, levels = names(population_palette)))

triangle_data <- plot_data |>
  distinct(P1, P2) |>
  crossing(
    data.frame(
      x = c(0, 1, 0.5, 0),
      y = c(0, 0, 1, 0)
    )
  )

hihet_plot <- plot_data |>
  ggplot(
    aes(
      x = HI,
      y = HET,
      fill = Population
    )
  ) +
  xlab("Hybrid Index") +
  ylab("Heterozygosity") +
  coord_equal() +
  facet_grid(cols = vars(P1), rows = vars(P2), switch = "x") +
  geom_polygon(
    data = triangle_data,
    aes(x = x, y = y),
    colour = "black",
    fill = NA,
    linewidth = 0.1,
    inherit.aes = FALSE
  ) +
  stat_function(
    fun = \(x) x * 2 * (1 - x),
    xlim = c(0, 1),
    linetype = 2,
    linewidth = 0.15,
    colour = "black"
  ) +
  geom_text(
    data = plot_data |> distinct(P1, P2) |> mutate(LABEL = P1),
    aes(
      label = LABEL,
      colour = factor(P1, levels = paste("p", seq(9), sep = "")) # Cols in palette
    ),
    x = 0, y = -0.1,
    hjust = 0.5,
    vjust = 0.5,
    size = 6 / .pt,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_text(
    data = plot_data |> distinct(P1, P2) |> mutate(LABEL = P2),
    aes(
      label = LABEL,
      colour = factor(P2, levels = paste("p", seq(9), sep = "")) # Cols in palette
    ),
    x = 1, y = -0.1,
    hjust = 0.5,
    vjust = 0.5,
    size = 6 / .pt,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_point(
    size = min(2.5, 2.5 / (0.75 * length(unique(plot_data$P1)))),
    pch = 21,
    stroke = 0.15
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(shape = 22, size = 2.5)
    )
  ) +
  scale_colour_brewer(palette = "Set1") +
  scale_fill_manual(values = population_palette, drop = TRUE) +
  scale_x_continuous(
    expand = expansion(add = 0.2),
    guide = guide_axis(cap = "both"),
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    labels = c(0, 0.5, 1)
  ) +
  scale_y_continuous(
    expand = expansion(add = 0.2),
    guide = guide_axis(cap = "both"),
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    labels = c(0, 0.5, 1)
  ) +
  theme_bw() +
  theme(
    axis.line = element_line(colour = "black", linewidth = 0.15),
    axis.text = element_text(colour = "black", size = 6),
    axis.title = element_text(size = 6, face = "bold"),
    axis.ticks = element_line(linewidth = 0.15),
    legend.position = "inside",
    legend.position.inside = c(0.95, 0.95),
    legend.justification.inside = c(1, 1),
    legend.key.height = unit(2, "mm"),
    legend.key.spacing.y = unit(0, "mm"),
    legend.margin = margin(t = 0, b = 0, unit = "mm"),
    legend.text = element_text(size = 6, hjust = 0),
    legend.title = element_text(size = 6, face = "bold", hjust = 0),
    strip.placement = "inside",
    strip.background.x = element_rect(fill = NA, colour = NA),
    strip.text.x = element_text(colour = NA, size = 0, margin = margin(t = 2, unit = "mm")),
    strip.background.y = element_blank(),
    strip.text.y = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.spacing = unit(0, "lines")
  )

ggsave(
  plot = hihet_plot,
  filename = paste("k", k, "_hihet.png", sep = ""),
  dpi = 600,
  width = 6.75 / 2,
  height = 6.75 / 2
)
