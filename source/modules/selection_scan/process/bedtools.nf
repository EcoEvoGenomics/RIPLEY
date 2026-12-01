process BEDTOOLS_INTERSECT_WINDOWS {

    // Drops variant-free windows from BEDTOOLS_MAKEWINDOWS

    label "BEDTOOLS"

    input:
    path(windows_bed)
    path(vcf)

    output:
    path("${vcf.simpleName}.windows.txt"), emit: regions_base_one

    script:
    """
    bedtools intersect -u -a ${windows_bed} -b ${vcf} > ${vcf.simpleName}.windows.bed
    awk -v OFS="\\t" '{print \$1"_"sprintf("%06d", ++n[\$1]), \$1":"\$2"-"\$3}' ${vcf.simpleName}.windows.bed \
        | sed 's/:0-/:1-/g' > ${vcf.simpleName}.windows.txt
    """
}

process BEDTOOLS_MAKEWINDOWS_IN_REGIONS {

    // Lays a fine grid inside the candidate regions of one population pair

    label "BEDTOOLS"

    input:
    tuple val(pair), path(regions_bed)
    val(size)
    val(step)

    output:
    tuple val(pair), path("${pair}.candidate_windows.bed")

    script:
    """
    bedtools makewindows -b ${regions_bed} -w ${size} -s ${step} > ${pair}.candidate_windows.bed
    """
}
