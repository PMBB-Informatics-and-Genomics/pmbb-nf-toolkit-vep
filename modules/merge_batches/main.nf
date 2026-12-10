// Concatenate the combined tables of the chunks in one batch (batches_file), sorted by position.
process MERGE_BATCHES {
    label 'process_high'
    tag "${batch}"
    publishDir "${params.outdir}/results_byBatch", mode: params.publish_dir_mode

    input:
    tuple val(batch), path(input_files)

    output:
    tuple val(batch), path("${batch}.vep_annotations.tsv"), emit: tsv

    script:
    """
    vep_chunks_to_batches.py \\
        --input_file_list "${input_files.join(' ')}" \\
        --output_file ${batch}.vep_annotations.tsv \\
        --direct_files
    """

    stub:
    """
    touch ${batch}.vep_annotations.tsv
    """
}
