library(tidyverse)
library(patchwork)

# Argument order is set by PLOT_CANDIDATE_REGION in process/plot.nf
args <- commandArgs(trailing = TRUE)
scan_dir <- args[1L]
genotype_path <- args[2L]
gene_path <- args[3L]
sample_path <- args[4L]
population_metadata_path <- args[5L]
chrom_label_path <- args[6L]
region_string <- args[7L]
pair_name <- args[8L]
plot_common_path <- args[9L]

# Sources plot_common.R
source(plot_common_path)

population_metadata <- read_group_metadata(population_metadata_path)
chrom_labels <- read.table(chrom_label_path, sep = ",", header = FALSE)
names(chrom_labels)[1L:2L] <- c("CHROM", "LABEL")

# Region arrives as chrom:start-end, 1-based inclusive
region <- str_split_1(region_string, "[:-]")
region_chrom <- region[1L]
region_start <- as.numeric(region[2L])
region_end <- as.numeric(region[3L])
region_label <- chrom_labels$LABEL[match(region_chrom, chrom_labels$CHROM)]

# The pair names the figure and also decides which populations are drawn
pair <- str_split_1(pair_name, "_")
colours <- c(
    population_metadata$COLOUR[match(pair, population_metadata$GROUP)],
    PAIR = "grey30"
)
names(colours)[1L:2L] <- pair
pair_label <- paste(pair[1L], "\u00d7", pair[2L])

# ---- Output geometry -------------------------------------------------------

# Genotype tiles are sized against the saved image
figure_width <- 6.75
figure_dpi <- 600L

# Genotype tile width is given in pixels of the full figure width
tile_pixels <- 2.7
axis_slots <- figure_width * figure_dpi / tile_pixels

# ---- Statistics ------------------------------------------------------------

# One table per statistic, each spanning every candidate region of this pair
scan_paths <- list.files(scan_dir, pattern = "_candidates\\..+\\.tsv$", full.names = TRUE)
scans <- map_dfr(
    scan_paths,
    function(path) {
        stat <- basename(path) |>
            str_remove("^.*_candidates\\.") |>
            str_remove("\\.tsv$")
        table <- read.delim(path, na.strings = c("NA", "nan", "")) |>
            mutate(STAT = stat)
        return(table)
    }
)

# pixy is run once over every focal population
scans <- scans |>
    filter(
        CHR == region_chrom,
        WINDOW_START <= region_end,
        WINDOW_END >= region_start,
        POP_A %in% pair,
        is.na(POP_B) | POP_B %in% pair
    ) |>
    mutate(
        # Starts are 1-based, so the half-open centre keeps a window inside the axis
        MIDPOINT = (WINDOW_START - 1L + WINDOW_END) / 2L,
        ROLE = if_else(is.na(POP_B), POP_A, "PAIR"),
        SERIES = if_else(is.na(POP_B), POP_A, pair_label)
    )

if (nrow(scans) == 0L) {
    stop("No fine-scan window falls in ", region_string, " for ", pair_name, ".", call. = FALSE)
}

# pixy returns NA where a window holds no callable site
scans <- scans |>
    filter(any(is.finite(STAT_VALUE)), .by = STAT)

if (nrow(scans) == 0L) {
    stop(
        "No statistic has a finite value in ", region_string, " for ", pair_name, ".",
        call. = FALSE
    )
}

# Catalogue order from plot_common.R enforces track order
stats <- intersect(names(stat_catalogue), unique(scans$STAT))

# A statistic missing from the catalogue would lose its track with no other sign
stopifnot("every scanned statistic has a catalogue entry" = all(unique(scans$STAT) %in% stats))

# A statistic set may be per-population only, pairwise only, or both
key_roles <- intersect(c(pair, "PAIR"), unique(scans$ROLE))
key_labels <- if_else(key_roles == "PAIR", pair_label, key_roles)

# ---- Panel builders --------------------------------------------------------

# Points of separation between adjacent tracks, and between track groups
track_gap <- 6L
group_gap <- 12L

# Keys sit under the relevant panel and are not collected figure-wide
key_theme <- function() {
    return(theme(
        legend.text = element_text(size = 5L),
        legend.key.size = unit(2L, "mm"),
        legend.position = "bottom",
        legend.justification = "left",
        legend.margin = margin(t = 1L, b = 0L),
        legend.box.spacing = unit(1L, "mm")
    ))
}

# 'pad' widens the limits so that tiles in the genotype panel overhanging the edges are not clipped
region_scale <- function(show_axis, pad = 0.0) {
    return(scale_x_continuous(
        expand = expansion(add = 0L),
        limits = c(region_start - 1L - pad, region_end + pad),
        guide = if (show_axis) guide_axis(cap = "both") else waiver(),
        labels = if (show_axis) scales::label_number(scale = 1e-6, accuracy = 0.01) else NULL
    ))
}

# Calls are irregularly spaced, so each needs a fixed slice of the axis rather than a raster cell
genotype_panel <- function(calls, samples) {
    tile_width <- (region_end - region_start + 1L) / axis_slots
    order <- levels(samples$SAMPLE)
    block_label <- samples |>
        summarise(MARKER = SAMPLE[ceiling(n() / 2L)], .by = POPULATION)
    plot <- ggplot(calls, aes(x = POS, y = SAMPLE, fill = STATE)) +
        geom_tile(width = tile_width) +
        scale_fill_manual(
            values = c(REF = "grey88", ALT = "grey15", MISSING = "white"),
            na.value = "white",
            breaks = c("REF", "ALT", "MISSING"),
            labels = c("Reference", "Non-reference", "Missing"),
            guide = guide_legend(
                title = NULL,
                override.aes = list(colour = "black", linewidth = 0.15)
            )
        ) +
        ggtitle(bquote(bold("Genotypes"))) +
        region_scale(show_axis = FALSE, pad = tile_width / 2.0) +
        scale_y_discrete(
            limits = order,
            breaks = as.character(block_label$MARKER),
            labels = block_label$POPULATION,
            expand = expansion(add = 0L)
        ) +
        labs(x = NULL, y = NULL) +
        base_theme() +
        key_theme() +
        theme(
            axis.line.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.text.y = element_text(angle = 90L, hjust = 0.5),
            panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.15),
            plot.margin = margin(b = track_gap + group_gap, r = 3L)
        )
    return(plot)
}

# Carry the key under the last track as each track reuses the colours
statistic_panel <- function(stat, show_key) {
    data <- filter(scans, STAT == stat)
    entry <- stat_catalogue[[stat]]
    breaks <- axis_breaks(data$STAT_VALUE, n = 3L)
    # Glyphs are drawn for all roles (PopA, PopB, A x B) by including at least an empty row for each
    key_rows <- data.frame(
        MIDPOINT = NA_real_,
        STAT_VALUE = NA_real_,
        ROLE = key_roles,
        SERIES = key_labels
    )
    plot <- ggplot(data, aes(x = MIDPOINT, y = STAT_VALUE, colour = ROLE, group = SERIES)) +
        geom_line(data = if (show_key) key_rows else data[0L, ], linewidth = 0.25, na.rm = TRUE) +
        geom_line(linewidth = 0.25) +
        scale_colour_manual(
            values = colours,
            # The key is drawn on one track only, so it must name roles that track lacks
            limits = key_roles,
            labels = key_labels,
            guide = if (show_key) guide_legend(title = NULL) else "none"
        ) +
        ggtitle(track_title(entry$title, entry$symbol)) +
        region_scale(show_axis = FALSE) +
        scale_y_continuous(
            guide = guide_axis(cap = "both"),
            expand = expansion(add = 0L),
            limits = range(breaks),
            breaks = breaks
        ) +
        labs(x = NULL, y = NULL) +
        base_theme() +
        key_theme() +
        theme(plot.margin = margin(
            b = track_gap + if (show_key) group_gap else 0L,
            r = 3L
        ))
    return(plot)
}

# Gene features are packed into as few rows as they fit in, so the track stays shallow
assign_gene_rows <- function(genes) {
    genes <- arrange(genes, START)
    occupied <- numeric(0L)
    rows <- integer(nrow(genes))
    for (index in seq_len(nrow(genes))) {
        free <- which(occupied < genes$START[index])
        slot <- if (length(free) > 0L) free[1L] else length(occupied) + 1L
        rows[index] <- slot
        occupied[slot] <- genes$END[index]
    }
    genes$ROW <- rows
    return(genes)
}

gene_panel <- function(genes) {
    plot <- ggplot(genes) +
        geom_segment(
            aes(x = START, xend = END, y = ROW, yend = ROW),
            linewidth = 0.8,
            colour = "grey30",
            lineend = "butt"
        ) +
        geom_text(
            aes(x = (START + END) / 2L, y = ROW + 0.45, label = NAME),
            size = 1.4,
            colour = "black"
        ) +
        ggtitle(bquote(bold("Annotated features"))) +
        region_scale(show_axis = TRUE) +
        scale_y_continuous(
            limits = c(0.3, max(genes$ROW, 1L) + 0.8),
            expand = expansion(add = 0L)
        ) +
        labs(x = paste0("Position on chromosome ", region_label, " (Mb)"), y = NULL) +
        base_theme() +
        theme(
            axis.line.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.text.y = element_blank(),
            axis.line.x = element_line(colour = "black", linewidth = 0.15),
            axis.ticks.x = element_line(colour = "black", linewidth = 0.15),
            axis.title.x = element_text(margin = margin(t = 2L)),
            plot.margin = margin(r = 3L)
        )
    return(plot)
}

# ---- Figure ----------------------------------------------------------------

samples <- read.delim(
    sample_path,
    header = FALSE,
    col.names = c("SAMPLE", "POPULATION"),
    colClasses = "character"
)
samples <- samples |>
    filter(POPULATION %in% pair) |>
    arrange(match(POPULATION, pair), SAMPLE)
# Genotype panel drawn bottom-up so the first population of the pair is above
samples$SAMPLE <- factor(samples$SAMPLE, levels = rev(samples$SAMPLE))

calls <- read.delim(genotype_path, check.names = FALSE) |>
    pivot_longer(-c("CHROM", "POS"), names_to = "SAMPLE", values_to = "CALL") |>
    filter(SAMPLE %in% levels(samples$SAMPLE)) |>
    mutate(
        # REF vs ALT holds at any ploidy
        STATE = factor(
            case_when(
                str_detect(CALL, fixed(".")) ~ "MISSING",
                str_detect(CALL, "[1-9]") ~ "ALT",
                .default = "REF"
            ),
            levels = c("REF", "ALT", "MISSING")
        ),
        SAMPLE = factor(SAMPLE, levels = levels(samples$SAMPLE))
    )

tracks <- imap(stats, function(stat, index) {
    return(statistic_panel(stat, show_key = index == length(stats)))
})

genes <- read.delim(gene_path, colClasses = c(CHR = "character"))
genes <- filter(genes, TYPE == "gene")
if (nrow(genes) == 0L) {
    genes <- data.frame(START = NA_real_, END = NA_real_, NAME = NA_character_, ROW = 1L)
} else {
    # A feature may run past the region, and the scale would censor it away rather than cut it
    genes <- genes |>
        mutate(START = pmax(START, region_start - 1L), END = pmin(END, region_end)) |>
        assign_gene_rows()
}

# Statistic tracks are fixed height; the genotype panel grows with the number of samples
statistic_height <- 0.5
key_height <- 0.16
gap_height <- group_gap / 72.0
tile_map_height <- 0.02 * nrow(samples) + 0.35
gene_track_height <- 0.14 * max(genes$ROW, 1L) + 0.45

# Each panel is given the height its own key and margin take, so the tracks keep alloted height
figure <- wrap_plots(
    c(list(genotype_panel(calls, samples)), tracks, list(gene_panel(genes))),
    ncol = 1L,
    heights = c(
        tile_map_height + key_height + gap_height,
        rep(statistic_height, length(tracks) - 1L),
        statistic_height + key_height + gap_height,
        gene_track_height
    )
)

# Coordinates are formatted explicitly: paste0() would render e.g. 200000 as 2e+05
ggsave(
    filename = paste0(
        pair_name, "_", region_chrom, "_",
        format(region_start, scientific = FALSE, trim = TRUE), "_",
        format(region_end, scientific = FALSE, trim = TRUE), ".candidate.png"
    ),
    plot = figure,
    dpi = figure_dpi,
    height = statistic_height * length(tracks) + tile_map_height + gene_track_height +
        2L * key_height + 2L * gap_height + 0.2,
    width = figure_width,
    bg = "white"
)
