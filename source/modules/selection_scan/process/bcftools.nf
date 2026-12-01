process BCFTOOLS_BCF_TO_VCF {

    label "BCFTOOLS"

    input:
    tuple path(bcf), path(csi)

    output:
    path("${bcf.simpleName}.vcf.gz")

    script:
    """
    bcftools view \
        --threads ${task.cpus} \
        --output-type z --output ${bcf.simpleName}.vcf.gz \
        ${bcf}
    """
}

process BCFTOOLS_QUERY_REGION_GENOTYPES {

    label "BCFTOOLS"

    input:
    tuple val(pair), val(chrom), val(start), val(end), path(vcf), path(csi)

    output:
    tuple val(pair), val(chrom), val(start), val(end), path("${pair}.${chrom}_${start}_${end}.genotypes.tsv")

    script:
    """
    bcftools query --list-samples ${vcf} \
        | paste -s -d "\\t" - \
        | sed 's/^/CHROM\\tPOS\\t/' > ${pair}.${chrom}_${start}_${end}.genotypes.tsv

    bcftools query \
        --regions ${chrom}:${start}-${end} \
        --format '%CHROM\\t%POS[\\t%GT]\\n' \
        ${vcf} >> ${pair}.${chrom}_${start}_${end}.genotypes.tsv
    """
}
