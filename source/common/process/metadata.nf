process METADATA_LIST_POPULATION_MEMBERS {

    input:
    each(population)
    path(metadata)
    
    output:
    path("${population}.list")

    script:
    """
    # Quotes are stripped because PARSE_METADATA accepts quoted CSV fields, and
    # validation there guarantees every field is otherwise strictly alphanumeric
    awk -F, '{gsub(/"/, ""); if (\$3 == "${population}") print \$1}' "${metadata}" > "${population}.list"
    if [[ \$(wc -l < "${population}.list") -eq 0 ]]; then
        echo "ERROR: The population ${population} has no members."
        exit 1
    fi
    """
}
