process GFF_SUBSET_REGION_GENETRACK {

    // Gene track for one candidate region; attributes are reduced to a label

    input:
    tuple val(pair), val(chrom), val(start), val(end), path(gff)

    output:
    tuple val(pair), val(chrom), val(start), val(end), path("${pair}.${chrom}_${start}_${end}.genes.tsv")

    script:
    """
    awk -v OFS="\\t" -v chrom="${chrom}" -v start=${start} -v end=${end} '
        BEGIN { print "CHR", "START", "END", "STRAND", "TYPE", "NAME" }
        /^#/ { next }
        \$1 == chrom && (\$3 == "gene") && \$4 <= end && \$5 >= start {
            name = ""
            fallback = ""
            n = split(\$9, attributes, ";")
            for (i = 1; i <= n; i++) {
                if (attributes[i] ~ /^Name=/) { name = substr(attributes[i], 6) }
                if (attributes[i] ~ /^ID=/) { fallback = substr(attributes[i], 4) }
            }
            if (name == "") { name = fallback }
            print \$1, \$4, \$5, \$7, \$3, name
        }
    ' ${gff} > ${pair}.${chrom}_${start}_${end}.genes.tsv
    """
}
