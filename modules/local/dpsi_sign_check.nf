// Route A (once): confirm, for every knockdown, that SUPPA2's dPSI equals knockdown minus
// control by correlating it with mean(PSI_kd) - mean(PSI_ctrl) recomputed from the
// per-condition PSI files (data_procurement/03b_check_dpsi_sign.py --n 0). Fails the run
// otherwise, before any labels are built.
process DPSI_SIGN_CHECK {
    tag "${params.gencode_release}"
    container params.containers['rbp-grn-python']

    publishDir "${params.publish_dir}/results/knockdown/route_a", mode: 'copy',
        pattern: '03b_check_dpsi_sign_*.log'

    input:
    path experiments
    path dpsi, stageAs: 'dpsi/*'
    path psi, stageAs: 'suppa/psi/*'
    path code, stageAs: 'code/*'

    output:
    path "03b_check_dpsi_sign_*.log", emit: log
    path "versions.yml", emit: versions

    script:
    """
    PYTHONPATH=code python code/data_procurement/03b_check_dpsi_sign.py \\
        --suppa-dir suppa \\
        --experiments ${experiments} \\
        --n 0 \\
        --log-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    touch 03b_check_dpsi_sign_stub.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
