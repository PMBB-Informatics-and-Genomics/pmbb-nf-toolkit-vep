// Unpack a VEP cache tarball (homo_sapiens/<version>_<assembly>/ at its root) into a directory
// that RUN_VEP_PLUGIN stages as --dir_cache. Skipped when --vep_cache is already a directory.
process UNTAR_VEP_CACHE {
    label 'process_single'
    tag "${archive.name}"

    input:
    path archive

    output:
    path 'vep_cache', emit: cache

    script:
    """
    mkdir -p vep_cache
    tar -xzf ${archive} -C vep_cache
    """

    stub:
    """
    mkdir -p vep_cache
    """
}
