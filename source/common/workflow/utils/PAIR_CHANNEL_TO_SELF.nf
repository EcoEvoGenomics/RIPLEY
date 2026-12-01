// Paths compare by their full location, whose work directory component is a
// per-task hash, so pairs of them would be ordered at random. Only the file
// name is stable. Non-path items keep their natural ordering.
def pairOrderingKey(entry) {
    if (entry instanceof Path) {
        return entry.name
    }
    if (entry instanceof Collection) {
        return entry.collect { item -> pairOrderingKey(item) }
    }
    return entry
}

workflow PAIR_CHANNEL_TO_SELF {

    // TAKE --------------------------------------------------------
    // input_channel    <- [A, B, C]
    // EMIT --------------------------------------------------------
    // pairwise_channel -> [[A, B], [A, C], [B, C]]
    // -------------------------------------------------------------
    //
    // Does not work on tuple channels because of flattening
    //
    // Pairwise channel self-comparison without item self-comparison
    // by David Mas-Ponte. See GitHub:
    // https://github.com/nextflow-io/nextflow/discussions/2109

    take:
    input_channel

    main:
    pairwise_channel = input_channel
        .combine(input_channel)
        .filter { combined -> combined[0] != combined[1] }
        .map { combined -> combined.sort(false) { entry -> pairOrderingKey(entry) } }
        .unique()

    emit:
    pairwise_channel

}
