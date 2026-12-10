// Join the plugin outputs of one chunk into one table, one row per variant and feature.
// Shared columns are collapsed by plugin order and `column_sources` in the plugins YAML.
process COMBINE_PLUGIN_RESULTS {
    label 'process_high'
    tag "${chunk}"
    publishDir "${params.outdir}/results_byChunk", mode: params.publish_dir_mode

    input:
    tuple val(chunk), path(plugin_results)
    path plugins_config

    output:
    tuple val(chunk), path("${params.input_prefix}${chunk}.vep_annotations.tsv"), emit: tsv

    script:
    """
    combine_plugin_results.py \\
        --input_prefix ${params.input_prefix}${chunk} \\
        --input_file_list ${plugin_results} \\
        --plugins_config ${plugins_config}
    """

    stub:
    """
    touch ${params.input_prefix}${chunk}.vep_annotations.tsv
    """
}
