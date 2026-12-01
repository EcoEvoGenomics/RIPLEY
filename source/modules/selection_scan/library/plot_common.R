# Common presentation for selection scan figures.

# Only the first two columns are named, so further columns may be added later
read_group_metadata <- function(path) {
    group_metadata <- read.table(
        path,
        sep = ",",
        header = FALSE,
        comment.char = "" # Avoids hex codes reading in as comments
    )
    names(group_metadata)[1L:2L] <- c("GROUP", "COLOUR")
    return(group_metadata)
}

# Label stats manually here; unlisted stats fall back to raw colname and trip guards downstream
stat_catalogue <- list(
    pi = list(title = "Nucleotide diversity", symbol = quote(pi), short = quote(pi)),
    watterson_theta = list(
        title = "Watterson's estimator",
        symbol = quote(theta[W]),
        short = quote(theta[W])
    ),
    tajima_d = list(title = "Tajima's", symbol = quote(D), short = quote(D)),
    ihs = list(
        title = "Integrated haplotype score",
        symbol = quote(max ~ group("|", iHS, "|")),
        short = quote(iHS)
    ),
    dxy = list(title = "Absolute divergence", symbol = quote(d[XY]), short = quote(d[XY])),
    fst = list(title = "Fixation index", symbol = quote(F[ST]), short = quote(F[ST])),
    xpehh = list(
        title = "Extended haplotype homozygosity",
        symbol = quote(max ~ group("|", xpEHH, "|")),
        short = quote(xpEHH)
    )
)

# A name ending in _A or _B would be split by stat_base and read as a role by stat_role
stopifnot(!str_ends(names(stat_catalogue), "_[AB]"))

track_title <- function(text, symbol) {
    if (is.null(symbol)) {
        return(bquote(bold(.(text))))
    }
    return(bquote(bold(.(text)) ~ italic(.(symbol))))
}

# calculate_dcms.R suffixes a statistic per population of the pair; the rest are pairwise
stat_role <- function(column) {
    stopifnot("p-value columns carry no role" = !any(str_ends(column, "_P")))
    role <- rep("PAIR", length(column))
    role[str_ends(column, "_A")] <- "A"
    role[str_ends(column, "_B")] <- "B"
    return(role)
}

stat_base <- function(column) {
    stopifnot("p-value columns have no catalogue entry" = !any(str_ends(column, "_P")))
    return(str_remove(column, "_[AB]$"))
}

# Where rows are too short for a full title, the conventional symbol stands alone
short_label <- function(column) {
    entry <- stat_catalogue[[stat_base(column)]]
    if (is.null(entry)) {
        return(bquote(.(column)))
    }
    return(bquote(italic(.(entry$short))))
}

# Loose breaks bracket the data, so pinning the limits to them caps every axis identically.
# They are resolved here rather than by the scale, which would re-derive them from the
# limits it was given and could widen the set beyond those limits.
axis_breaks <- function(values, n = 4L) {
    return(scales::extended_breaks(n = n, only.loose = TRUE)(range(values, na.rm = TRUE)))
}

# The lighter tone is the track colour blended halfway to white
shade_pair <- function(colour) {
    return(c(`FALSE` = colour, `TRUE` = colorRampPalette(c(colour, "white"))(4L)[2L]))
}

base_theme <- function() {
    return(theme_classic(base_size = 6L) +
        theme(
            axis.line.x = element_blank(),
            axis.line.y = element_line(colour = "black", linewidth = 0.15),
            axis.ticks = element_line(colour = "black", linewidth = 0.15),
            axis.ticks.length = unit(0.5, "mm"),
            axis.text = element_text(size = 5L),
            axis.ticks.x = element_blank(),
            axis.title = element_text(size = 6L),
            plot.title = element_text(size = 6L, hjust = 0L, margin = margin(b = 4L))
        ))
}
