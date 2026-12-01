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

process PLOT_CANDIDATE_REGION {

    label "RPLOT"

    input:
    tuple val(pair), val(chrom), val(start), val(end), path(scans, stageAs: "scan/*"), path(genotypes), path(genes)
    path(samples)
    path(population_metadata)
    path(chrom_labels)
    path(rscript)
    path(plot_common)

    output:
    path("*.candidate.png")

    script:
    """
    Rscript ${rscript} \
        scan/ \
        ${genotypes} \
        ${genes} \
        ${samples} \
        ${population_metadata} \
        ${chrom_labels} \
        ${chrom}:${start}-${end} \
        ${pair} \
        ${plot_common}
    """
}
