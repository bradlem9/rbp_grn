// Route A (once): join the experiments table with every knockdown's diffSplice result and
// fail if any knockdown has no result or an empty one (bin/collect_experiments.py).
// experiments.tsv and the dPSI files are published together, so the table's relative
// paths (dpsi/<ENCSR>.dpsi) resolve next to it on NFS.
process COLLECT_EXPERIMENTS {
    tag "${dpsi instanceof List ? dpsi.size() : 1} knockdowns"
    container params.containers['rbp-grn-python']

    publishDir "${params.publish_dir}/results/knockdown/route_a", mode: 'copy',
        pattern: '{experiments.tsv,dpsi/*.dpsi}'

    input:
    path partial
    path dpsi, stageAs: 'dpsi/*'

    output:
    path "experiments.tsv", emit: experiments
    path "dpsi/*.dpsi", emit: dpsi, includeInputs: true
    path "versions.yml", emit: versions

    script:
    """
    collect_experiments.py --partial ${partial} --dpsi-dir dpsi --out experiments.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    cp ${partial} experiments.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
