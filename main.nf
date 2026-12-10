#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-vep: Ensembl VEP annotation, one run per input chunk and plugin, combined
 * per chunk, merged per batch, and optionally turned into BRaVa annotations and SAIGE group files.
 */
nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'

include { UNTAR_VEP_CACHE }        from './modules/untar_vep_cache/main.nf'
include { RUN_VEP_PLUGIN }         from './modules/run_vep_plugin/main.nf'
include { COMBINE_PLUGIN_RESULTS } from './modules/combine_plugin_results/main.nf'
include { MERGE_BATCHES }          from './modules/merge_batches/main.nf'
include { MAKE_GROUP_FILES }       from './modules/make_group_files/main.nf'

// A local path, or a URL (http, https, s3, ...). Local paths must exist.
def isRemote(String p) { p ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/ }
def inputFile(String p, String what) {
    def f = file(p)
    if (!isRemote(p) && !f.exists()) error "ERROR: ${what} not found: ${p}"
    return f
}

// Parse the plugins YAML into [name, command, [files]] for every enabled plugin.
// files: entries are staged into plugin_data/ and their ${NAME} placeholders point there.
def readPluginsConfig(String path) {
    def cfg = new groovy.yaml.YamlSlurper().parseText(inputFile(path, '--plugins_config_file').text) ?: [:]
    if (cfg.ref_fasta) {
        error "ERROR: ref_fasta in ${path} is no longer read. Give the reference FASTA with --fasta."
    }
    if (!(cfg.plugins instanceof Map) || !cfg.plugins) error "ERROR: ${path} has no plugins: section."
    def enabled = cfg.plugins.findAll { name, p -> p instanceof Map && p.enabled == true }
    if (!enabled) error "ERROR: no plugin in ${path} has enabled: true."
    def specs = enabled.collect { name, p ->
        if (!(name ==~ /[A-Za-z0-9_.-]+/)) error "ERROR: plugin name '${name}' in ${path}: use letters, digits, '_', '-' or '.'."
        if (!p.command) error "ERROR: plugin '${name}' in ${path} has no command."
        def command = p.command as String
        def files = []
        (p.files ?: [:]).each { key, value ->
            def paths = (value instanceof List ? value : [value]).collect { it as String }
            if (!paths) error "ERROR: plugin '${name}' files.${key} in ${path} is empty."
            def staged = paths.collect { inputFile(it, "plugin '${name}' files.${key}") }
            files.addAll(staged)
            command = command.replace("\${${key}}", "plugin_data/${staged[0].name}")
        }
        (p.variables ?: [:]).each { key, value ->
            def v = value as String
            if (v.contains('${vep_data_directory}')) {
                error "ERROR: plugin '${name}' variables.${key} in ${path} uses \${vep_data_directory}, which was removed. List data files under files: instead."
            }
            command = command.replace("\${${key}}", v)
        }
        def unresolved = (command =~ /\$\{([^}]+)\}/).collect { it[1] }
        if (unresolved) error "ERROR: plugin '${name}' in ${path}: no files: or variables: entry for ${unresolved.unique().join(', ')}."
        def names = files*.name
        def clash = names.findAll { n -> names.count(n) > 1 }.unique()
        if (clash) error "ERROR: plugin '${name}' in ${path} stages two files named ${clash.join(', ')}; rename one."
        [name as String, command, files]
    }
    def pluginNames = specs.collect { it[0] }
    (cfg.column_sources ?: [:]).each { column, plugin ->
        if (!(plugin in pluginNames)) {
            error "ERROR: column_sources in ${path} sets ${column} from plugin '${plugin}', which is not an enabled plugin (${pluginNames.join(', ')})."
        }
    }
    return [specs: specs, column_sources: cfg.column_sources ?: [:]]
}

workflow {
    validateParameters()

    // Renamed or removed in the port from geno_pheno_workbench
    def renamed = [output_directory: 'outdir', vep_data_directory: 'vep_cache']
    renamed.each { old, now ->
        if (params.containsKey(old)) error "ERROR: --${old} was renamed to --${now}."
    }
    if (params.containsKey('download_vep_cache')) {
        error "ERROR: --download_vep_cache was removed. Download the cache once (see README, Inputs) and pass it with --vep_cache."
    }
    def ignored = ['vep_sif', 'python', 'cpu'].findAll { params.containsKey(it) }
    if (ignored) {
        log.warn "Ignoring removed parameter(s): ${ignored.collect { '--' + it }.join(', ')}. " +
                 "The container comes from the profile; VEP --fork uses the task's CPUs (process_medium)."
    }

    def plugins = readPluginsConfig(params.plugins_config_file)
    def pluginNames = plugins.specs.collect { it[0] }
    def chunks = inputFile(params.chunks_file, '--chunks_file').readLines()*.trim().findAll { it && !it.startsWith('#') }
    if (!chunks) error "ERROR: ${params.chunks_file} lists no chunks."

    // batch -> chunks (batches_file: batch<TAB>chunk, one row per chunk); default one batch per chunk
    def batches = [:]
    if (params.batches_file) {
        inputFile(params.batches_file, '--batches_file').readLines().each { line ->
            def fields = line.trim().split('\t')*.trim()
            if (!line.trim() || line.startsWith('#')) return
            if (fields.size() < 2) error "ERROR: ${params.batches_file}: expected batch<TAB>chunk, got '${line}'."
            batches.get(fields[0], []) << fields[1]
        }
    } else {
        chunks.each { batches[it] = [it] }
    }
    def unbatched = chunks.findAll { c -> !batches.values().any { c in it } }
    if (unbatched) log.warn "Chunk(s) in no batch, so not merged: ${unbatched.join(', ')}"
    def unknown = batches.collectMany { b, cs -> cs.findAll { !(it in chunks) } }.unique()
    if (unknown) log.warn "batches_file lists chunk(s) that are not in chunks_file: ${unknown.join(', ')}"

    def info = [
        'run as'           : workflow.commandLine,
        'started at'       : "${workflow.start}",
        'container'        : workflow.container ? "${workflow.container}" : 'none',
        '--input_directory': params.input_directory,
        'input files'      : "${params.input_prefix}<chunk>${params.input_suffix}",
        '--chunks_file'    : "${params.chunks_file} (${chunks.size()} chunks)",
        '--batches_file'   : params.batches_file ?: 'not set (one batch per chunk)',
        '--plugins_config_file': params.plugins_config_file,
        'enabled plugins'  : pluginNames.join(', '),
        'column sources'   : plugins.column_sources ?: 'none (first non-missing value in plugin order)',
        '--vep_cache'      : "${params.vep_cache} (${params.species} ${params.cache_version}_${params.assembly})",
        '--fasta'          : params.fasta,
        '--make_group_files': params.make_group_files,
        '--outdir'         : params.outdir,
    ]
    log.info((['  VEP  ' + '=' * 50] + info.collect { k, v -> String.format('  %-22s : %s', k, v) } + ['  ' + '=' * 55]).join('\n'))

    // References
    def cache = params.vep_cache ==~ /.*\.(tar\.gz|tgz)$/
        ? UNTAR_VEP_CACHE(Channel.value(inputFile(params.vep_cache, '--vep_cache'))).cache
        : Channel.value(inputFile(params.vep_cache, '--vep_cache'))
    def fastaIndex = [inputFile("${params.fasta}.fai", 'FASTA index (--fasta + .fai)')]
    if (params.fasta.endsWith('.gz')) fastaIndex << inputFile("${params.fasta}.gzi", 'bgzip index (--fasta + .gzi)')
    def fasta = Channel.value([inputFile(params.fasta, '--fasta'), fastaIndex])
    def pluginsConfig = Channel.value(inputFile(params.plugins_config_file, '--plugins_config_file'))

    // chunk x plugin
    def chunkVcfs = Channel.fromList(chunks.collect { c ->
        [c, inputFile("${params.input_directory}/${params.input_prefix}${c}${params.input_suffix}", "input VCF for chunk ${c}")]
    })
    def runs = chunkVcfs.combine(Channel.fromList(plugins.specs))
        .map { chunk, vcf, name, command, files -> [chunk, vcf, name, command, files] }

    RUN_VEP_PLUGIN(runs, cache, fasta)

    // all plugin outputs of a chunk, in a fixed order (stable -resume hashes)
    def perChunk = RUN_VEP_PLUGIN.out.tsv
        .groupTuple(size: pluginNames.size())
        .map { chunk, files -> [chunk, files.sort { it.name }] }
    COMBINE_PLUGIN_RESULTS(perChunk, pluginsConfig)

    def perBatch = COMBINE_PLUGIN_RESULTS.out.tsv
        .flatMap { chunk, tsv -> batches.findAll { b, cs -> chunk in cs }.collect { b, cs -> [b, tsv] } }
        .groupTuple()
        .map { batch, files -> [batch, files.sort { it.name }] }
    MERGE_BATCHES(perBatch)

    if (params.make_group_files) {
        MAKE_GROUP_FILES(MERGE_BATCHES.out.tsv, pluginsConfig)
    }
}

// Run manifest (I/O standard v0, manifest.schema.json): {outdir}/manifest.json
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last().toLowerCase()
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'png', 'html', 'txt', 'json'].contains(ext) ? ext : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def descriptions = [
        'results_byChunk_byPlugin': 'Raw VEP tab output per chunk and plugin',
        'results_byChunk'         : 'Plugin outputs joined per chunk',
        'results_byBatch'         : 'Combined annotations merged per batch',
    ]
    outputs.each { o ->
        def dir = o.path.tokenize('/')[0]
        if (o.path.endsWith('.saige_group_file.txt')) o.description = 'SAIGE gene-based test group file (var/anno rows per gene)'
        else if (o.path.endsWith('.brava_annotations.tsv')) o.description = 'BRaVa annotation per variant and gene'
        else if (descriptions[dir]) o.description = descriptions[dir]
    }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
