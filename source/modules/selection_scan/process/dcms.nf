process CALCULATE_DCMS {

    label "RBASE"

    input:
    path(calculate_dcms_rscript)
    path(tables, stageAs: "dcms/*")

    output:
    path("*.dcms.tsv")

    script:
    """
    Rscript ${calculate_dcms_rscript}
    """
}

process SELECT_CANDIDATE_REGIONS {

    label "RBASE"

    input:
    path(select_candidate_regions_rscript)
    path(tables, stageAs: "dcms/*")
    val(top_percent)

    output:
    path("*.candidates.bed"), emit: bed
    path("*.candidates.tsv"), emit: table

    script:
    """
    Rscript ${select_candidate_regions_rscript} dcms ${top_percent}
    """
}
