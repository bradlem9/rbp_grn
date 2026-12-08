// Collect Salmon's detected library type and mapping rate for every sample into one
// table, and fail the run if samples disagree on the library type, contradict a stated
// strandedness, map below params.min_percent_mapped, or are missing (bin/check_libtype.py).
// The table is published to NFS with the quantifications.
process CHECK_LIBTYPE {
    tag "${params.study_batch}"
    container params.containers['rbp-grn-python']

    publishDir "${params.publish_dir}/results/${params.study_batch}/salmon", mode: 'copy',
        pattern: 'libtype_summary.tsv'

    input:
    path samplesheet
    val samples          // sample ids, in the same order as salmon_dirs
    path salmon_dirs, stageAs: 'salmon/*'

    output:
    path "libtype_summary.tsv", emit: summary
    path "versions.yml", emit: versions

    script:
    def pairs = [samples, salmon_dirs instanceof List ? salmon_dirs : [salmon_dirs]]
        .transpose()
        .collect { s, d -> "'${s}=${d}'" }
        .join(' ')
    """
    check_libtype.py \\
        --samplesheet '${samplesheet}' \\
        --out libtype_summary.tsv \\
        --min-percent-mapped ${params.min_percent_mapped} \\
        ${pairs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tgroup\\texpected_format\\n' > libtype_summary.tsv
    for s in ${samples.join(' ')}; do printf '%s\\tstub\\tISR\\n' "\$s" >> libtype_summary.tsv; done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
