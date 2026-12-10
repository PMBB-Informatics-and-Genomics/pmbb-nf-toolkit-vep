// One VEP run per chunk and plugin, offline from the cache, tab output.
// `command` is the plugin's command from the plugins YAML with ${NAME} placeholders already
// replaced (main.nf): files listed under a plugin's `files:` are staged in plugin_data/.
process RUN_VEP_PLUGIN {
    label 'process_medium'
    tag "${chunk}.${plugin_name}"
    publishDir "${params.outdir}/results_byChunk_byPlugin", mode: params.publish_dir_mode

    input:
    tuple val(chunk), path(vcf), val(plugin_name), val(command), path(plugin_files, stageAs: 'plugin_data/*')
    path vep_cache, stageAs: 'vep_cache'
    tuple path(fasta), path(fasta_index)

    output:
    tuple val(chunk), path("${params.input_prefix}${chunk}.${plugin_name}.tsv"), emit: tsv

    script:
    def extra = params.vep_extra_args ?: ''
    """
    vep \\
        --input_file ${vcf} \\
        --output_file ${params.input_prefix}${chunk}.${plugin_name}.tsv \\
        --format vcf \\
        --offline \\
        --cache \\
        --dir_cache vep_cache \\
        --species ${params.species} \\
        --assembly ${params.assembly} \\
        --cache_version ${params.cache_version} \\
        --fasta ${fasta} \\
        --hgvs \\
        --tab \\
        --no_escape \\
        --no_stats \\
        --force_overwrite \\
        --buffer_size ${params.buffer_size} \\
        --fork ${task.cpus} \\
        ${extra} \\
        ${command}
    """

    stub:
    """
    touch ${params.input_prefix}${chunk}.${plugin_name}.tsv
    """
}
