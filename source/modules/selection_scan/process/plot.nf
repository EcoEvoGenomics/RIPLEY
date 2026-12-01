process PLOT_DCMS {

    label "RPLOT"

    input:
    path(rscript)
    path(dcms_tables, stageAs: "dcms/*")
    path(population_metadata)
    path(chrom_labels)
    path(plot_common)

    output:
    path("*.png")

    script:
    """
    Rscript ${rscript} dcms/ ${population_metadata} ${chrom_labels} ${plot_common}
    """
}
