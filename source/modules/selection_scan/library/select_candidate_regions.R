# Candidate region selection from genome-wide DCMS tables.
# Top-scoring windows are taken per population pair, then merged where they overlap or abut.

options(scipen = 999L)

# Written by calculate_dcms.R
required_columns <- c(
    "CHR",
    "WINDOW_START",
    "WINDOW_END",
    "DCMS"
)

read_dcms_table <- function(path) {
    table <- read.delim(
        path,
        header = TRUE,
        na.strings = c("NA", "nan", ""),
        colClasses = c(CHR = "character")
    )

    missing_columns <- setdiff(required_columns, colnames(table))
    if (length(missing_columns) > 0L) {
        stop(
            basename(path), " lacks DCMS column(s) ", paste(missing_columns, collapse = ", "), ".",
            call. = FALSE
        )
    }

    return(table[, required_columns])
}

select_top_windows <- function(table, top_percent) {

    scored <- table[!is.na(table$DCMS), , drop = FALSE]
    if (nrow(scored) == 0L) {
        stop("No window carries a DCMS value.", call. = FALSE)
    }

    threshold <- stats::quantile(scored$DCMS, probs = 1.0 - top_percent / 100.0, names = FALSE)
    selected <- scored[scored$DCMS >= threshold, , drop = FALSE]
    if (nrow(selected) == 0L) {
        stop("No window scored at or above the DCMS threshold ", threshold, ".", call. = FALSE)
    }

    return(selected)
}

merge_selected_windows <- function(windows) {

    windows <- windows[order(windows$CHR, windows$WINDOW_START), , drop = FALSE]
    regions <- list()
    open_region <- NULL

    for (row_index in seq_len(nrow(windows))) {

        window <- windows[row_index, ]

        # Coordinates are 1-based inclusive, so abutting windows are one base apart
        extends_open_region <- !is.null(open_region) &&
            window$CHR == open_region$CHR &&
            window$WINDOW_START <= open_region$REGION_END + 1L

        if (extends_open_region) {
            open_region$REGION_END <- max(open_region$REGION_END, window$WINDOW_END)
            open_region$PEAK_DCMS <- max(open_region$PEAK_DCMS, window$DCMS)
            open_region$N_WINDOWS <- open_region$N_WINDOWS + 1L
            next
        }

        if (!is.null(open_region)) {
            regions[[length(regions) + 1L]] <- open_region
        }
        open_region <- data.frame(
            CHR = window$CHR,
            REGION_START = window$WINDOW_START,
            REGION_END = window$WINDOW_END,
            PEAK_DCMS = window$DCMS,
            N_WINDOWS = 1L
        )

    }

    regions[[length(regions) + 1L]] <- open_region
    return(do.call(rbind, regions))
}

main <- function() {

    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 2L) {
        stop("Usage: select_candidate_regions.R <dcms_directory> <top_percent>", call. = FALSE)
    }

    dcms_directory <- args[1L]
    top_percent_string <- args[2L]

    top_percent <- suppressWarnings(as.numeric(top_percent_string))
    if (is.na(top_percent) || top_percent <= 0.0 || top_percent > 100.0) {
        stop("Top % must be a number in (0, 100], not '", top_percent_string, "'.", call. = FALSE)
    }

    table_paths <- sort(list.files(dcms_directory, pattern = "\\.dcms\\.tsv$", full.names = TRUE))
    if (length(table_paths) == 0L) {
        stop("No <pair>.dcms.tsv was staged in ", dcms_directory, ".", call. = FALSE)
    }

    for (path in table_paths) {

        pair <- sub("\\.dcms\\.tsv$", "", basename(path))
        regions <- merge_selected_windows(
            select_top_windows(read_dcms_table(path), top_percent)
        )

        bed <- data.frame(regions$CHR, regions$REGION_START - 1L, regions$REGION_END)
        write.table(bed, file = paste0(pair, ".candidates.bed"),
                    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

        write.table(regions, file = paste0(pair, ".candidates.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)

    }

    return()

}

main()
