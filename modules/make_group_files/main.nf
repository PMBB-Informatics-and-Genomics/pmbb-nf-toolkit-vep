// BRaVa annotations and SAIGE group files for one batch. Rules: group_files: in the plugins YAML.
process MAKE_GROUP_FILES {
    label 'process_high'
    tag "${batch}"
    publishDir "${params.outdir}/results_byBatch_groupFiles", mode: params.publish_dir_mode

    input:
    tuple val(batch), path(input_tsv)
    path plugins_config

    output:
    tuple val(batch), path("${batch}.brava_annotations.tsv"), emit: annotations
    tuple val(batch), path("${batch}.saige_group_file.txt"),  emit: group_file
    tuple val(batch), path("${batch}.dropped_genes.txt"),     emit: dropped_genes

    script:
    """
    make_group_files.py \\
        --input_tsv ${input_tsv} \\
        --output_prefix ${batch} \\
        --config ${plugins_config} \\
        --output_dir .
    """

    stub:
    """
    touch ${batch}.brava_annotations.tsv ${batch}.saige_group_file.txt ${batch}.dropped_genes.txt
    """
}
