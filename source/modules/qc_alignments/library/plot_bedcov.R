library(tidyverse)
library(patchwork)

# Argument order is set by PLOT_SAMTOOLS_BEDCOV in process/plot.nf
args <- commandArgs(trailing = TRUE)
bedcov_path <- args[1]
chrom_string <- args[2]
chrom_label_path <- args[3]
bedcov_reference_path <- args[4]

name <- basename(bedcov_path)
chroms <- strsplit(chrom_string, ",")[[1]]

read_bedcov <- function(path) {
  read.table(
    path,
    header = FALSE,
    col.names = c("ID", "CHROM", "BIN_START", "BIN_END", "TOTAL_READ_BASE_COUNT")
  ) |>
    filter(CHROM %in% chroms) |>
    group_by(CHROM, BIN_START) |>
    summarise(MEAN_READ_BASE_COUNT = mean(TOTAL_READ_BASE_COUNT))
}

data <- read_bedcov(bedcov_path)
scale_reference_data <- read_bedcov(bedcov_reference_path)
chroms <- chroms[chroms %in% data$CHROM] # If expected chroms are not in data
chrom_labels <- read.table(chrom_label_path, sep = ",") |> filter(V1 %in% chroms)
renamed_chroms <- chrom_labels$V1
names(renamed_chroms) <- chrom_labels$V2

n_chroms <- length(chroms)
bin_size <- data$BIN_START[2] - data$BIN_START[1]
xmax <- max(data$BIN_START) + bin_size
depth_max <- max(log2(scale_reference_data$MEAN_READ_BASE_COUNT / bin_size), na.rm = TRUE)

depth_plot <- data |>
  ggplot(
    aes(
      x = BIN_START,
      y = factor(CHROM, levels = rev(chroms)),
      fill = log2(MEAN_READ_BASE_COUNT / bin_size)
    )
  ) +
  ggtitle("Chromosome") +
  geom_tile(height = 0.75, colour = "black", fill = "black") +
  geom_tile(height = 0.75) +
  scale_fill_viridis_c(
    limits = c(0, depth_max),
    option = "mako"
  ) +
  scale_x_continuous(
    guide = guide_axis(cap = TRUE),
    expand = expansion(add = 0),
    limits = c((xmax * -0.015), (xmax * 1.03)),
    breaks = seq(from = 0, to = xmax, length.out = 3),
    labels = scales::label_number(
      accuracy = 1,
      scale  = 1 / 1e6,
      suffix   = " mbp"
    )
  ) +
  scale_y_discrete(
    expand = expansion(add = 1),
    labels = rev(names(renamed_chroms))
  ) +
  theme_void() +
  theme(
    axis.line.x = element_line(colour = "black", linewidth = 0.1),
    axis.text.x = element_text(size = 5, margin = margin(t = 1, unit = "mm")),
    axis.text.y = element_text(size = 5, hjust = 1),
    axis.ticks.length = unit(0.5, "mm"),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.1),
    plot.title = element_text(size = 6, face = "bold", hjust = 0),
    legend.position = "none"
  )

depth_key <- data |>
  ggplot(
    aes(
      y = 0,
      x = seq(0, depth_max, length.out = nrow(data)),
      fill = seq(0, depth_max, length.out = nrow(data))
    )
  ) +
  ggtitle(expression(bold("Sequencing Depth" ~ italic("log")[2] ~ italic("Binned Means")))) +
  coord_cartesian(expand = FALSE) +
  geom_tile(show.legend = FALSE, height = 1.075, colour = "black") +
  geom_raster(show.legend = FALSE) +
  scale_x_continuous(
    expand = expansion(add = 0),
    limit = c(depth_max * -0.015, depth_max * 1.03),
    labels = scales::number_format(accuracy = 0.1)
  ) +
  scale_fill_viridis_c(option = "mako") +
  theme_void() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 5, margin = margin(t = 1, unit = "mm")),
    axis.ticks.length = unit(0.25, units = "mm"),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.15),
    plot.title = element_text(size = 6, face = "bold", hjust = 0, vjust = 4)
  )

inches_per_chrom <- 0.125

ggsave(
  plot = (depth_key / plot_spacer() / depth_plot) + plot_layout(heights = c(0.75, 0.75, n_chroms)),
  filename = paste(name, ".png", sep = ""),
  dpi = 600,
  height = (n_chroms * inches_per_chrom) + 1,
  width = 6.75,
  bg = "white"
)
