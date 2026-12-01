include { SELECT_CANDIDATE_REGIONS } from "../process/dcms.nf"
include { BEDTOOLS_MAKEWINDOWS_IN_REGIONS } from "../process/bedtools.nf"
include { BCFTOOLS_QUERY_REGION_GENOTYPES } from "../process/bcftools.nf"
include { GFF_SUBSET_REGION_GENETRACK } from "../process/gff.nf"
include { PIXY_STATS; RECAST_PIXY_FOR_DCMS } from "../process/pixy.nf"
include { REHH_FINE_IHS; REHH_FINE_XPEHH } from "../process/rehh.nf"
include { PLOT_CANDIDATE_REGION } from "../process/plot.nf"

workflow RUN_CANDIDATE_REGIONS {

    take:
    dcms_tables
    vcfs_indexed
    marker_scans
    marker_scan_pairs
    focal_population_map
    gff
    population_metadata
    chrom_labels
    stats
    top_percent
    window_size
    step_size

    main:
    def dcms_contracts = file("${moduleDir}/../library/recast_for_dcms.R", checkIfExists: true)
    def requested_stats = (stats instanceof List) ? stats : [stats]

    candidates = SELECT_CANDIDATE_REGIONS(
        file("${moduleDir}/../library/select_candidate_regions.R", checkIfExists: true),
        dcms_tables.collect(),
        top_percent
    )

    // One BED per pair, keyed by pair
    regions_bed = candidates.bed.flatten().map { bed -> tuple(bed.simpleName, bed) }

    // One row per candidate -> one bespoke genome interval per figure
    regions = candidates.table
        .flatten()
        .map { table -> tuple(table.simpleName, table) }
        .splitCsv(elem: 1, header: true, sep: "\t")
        .map { pair, row -> tuple(pair, row.CHR, row.REGION_START as int, row.REGION_END as int) }

    // For each pair, rescan only chromosomes where pair has candidate regions
    targets = regions.map { pair, chrom, _start, _end -> tuple(pair, chrom) }.unique()
    indexed_by_chrom = vcfs_indexed.map { vcf, csi -> tuple(vcf.simpleName, vcf, csi) }

    popmap = focal_population_map.collectFile(name: "candidate.popmap.tsv", sort: true) { sample, population ->
        "${sample}\t${population}\n"
    }

    // ---- Fine pixy scan ----------------------------------------------------

    candidate_windows = BEDTOOLS_MAKEWINDOWS_IN_REGIONS(regions_bed, window_size, step_size)

    // The key carries the pair in front of the chromosome, so that the pair
    // survives the trip through RECAST_PIXY_FOR_DCMS as the file's simple name
    pixy_input = candidate_windows
        .combine(targets, by: 0)
        .map { pair, bed, chrom -> tuple(chrom, pair, bed) }
        .combine(indexed_by_chrom, by: 0)
        .map { chrom, pair, bed, vcf, csi -> tuple("${pair}.${chrom}", vcf, csi, bed) }

    pixy = PIXY_STATS(pixy_input, popmap.first(), requested_stats)

    // The stat sits second from last whether or not the name carries a pair
    pixy_fine = RECAST_PIXY_FOR_DCMS(
        pixy.map { tsv -> tuple(tsv, tsv.name.tokenize(".")[-2]) },
        dcms_contracts
    )

    // ---- Fine haplotype scan -----------------------------------------------

    ihs_input = targets
        .map { pair, chrom -> tuple(chrom, pair) }
        .combine(marker_scans.map { csv -> tuple(csv.simpleName.tokenize("_")[0], csv.simpleName.tokenize("_")[1], csv) }, by: 0)
        .filter { _chrom, pair, pop, _csv -> pair.tokenize("_").contains(pop) }
        .map { chrom, pair, pop, csv -> tuple(pair, chrom, pop, csv) }
        .combine(regions_bed, by: 0)

    xpehh_input = targets
        .map { pair, chrom -> tuple(chrom, pair) }
        .combine(marker_scan_pairs, by: 0)
        .filter { _chrom, pair, pop_a, pop_b, _csv_a, _csv_b -> [pop_a, pop_b].sort().join("_") == pair }
        .map { chrom, pair, pop_a, pop_b, csv_a, csv_b -> tuple(pair, chrom, pop_a, pop_b, csv_a, csv_b) }
        .combine(regions_bed, by: 0)

    fine_ihs = REHH_FINE_IHS(ihs_input, window_size, step_size, dcms_contracts)
    fine_xpehh = REHH_FINE_XPEHH(xpehh_input, window_size, step_size, dcms_contracts)

    // ---- One table per pair per statistic -----------------------------------

    scan_tables = pixy_fine
        .map { tsv -> tuple(tsv.name.tokenize(".")[0], tsv.name.tokenize(".")[1], tsv) }
        .mix(fine_ihs.mix(fine_xpehh).map { pair, tsv -> tuple(pair, tsv.name.tokenize(".")[-2], tsv) })
        .collectFile(keepHeader: true, skip: 1, sort: true) { pair, stat, tsv ->
            tuple("${pair}_candidates.${stat}.tsv", tsv)
        }

    scans_by_pair = scan_tables
        .map { tsv -> tuple(tsv.name.split("_candidates\\.")[0], tsv) }
        .groupTuple()

    // ---- Annotations ---------------------------------------------------------

    genotypes = BCFTOOLS_QUERY_REGION_GENOTYPES(
        regions
            .map { pair, chrom, start, end -> tuple(chrom, pair, start, end) }
            .combine(indexed_by_chrom, by: 0)
            .map { chrom, pair, start, end, vcf, csi -> tuple(pair, chrom, start, end, vcf, csi) }
    )

    genes = GFF_SUBSET_REGION_GENETRACK(regions.combine(gff))

    // ---- Combine all components in plots -------------------------------------

    plots = PLOT_CANDIDATE_REGION(
        genes
            .join(genotypes, by: [0, 1, 2, 3])
            .map { pair, chrom, start, end, gene_table, call_table -> tuple(pair, chrom, start, end, call_table, gene_table) }
            .combine(scans_by_pair, by: 0)
            .map { pair, chrom, start, end, call_table, gene_table, tables -> tuple(pair, chrom, start, end, tables, call_table, gene_table) },
        popmap.first(),
        population_metadata.first(),
        chrom_labels.first(),
        file("${moduleDir}/../library/plot_candidate_region.R", checkIfExists: true),
        file("${moduleDir}/../library/plot_common.R", checkIfExists: true)
    )

    emit:
    regions = candidates.table
    scans = scan_tables
    plots = plots

}
