// Route A preparation (once): merge the SUPPA2 event files into events.ioe, check that the
// ENCODE quantifications use the same transcript IDs as the annotation, and write one TPM
// table per knockdown and per control set, the knockdown -> condition plan, and the
// experiments table without results (data_procurement/03_route_a_suppa.py --prepare-only).
//
// The repository's Python code (data_procurement/, edgeprior/) is staged as inputs so the
// container sees it wherever the project directory is mounted.
process ROUTE_A_PREPARE {
    tag "GENCODE ${annotation}"
    container params.containers['rbp-grn-python']

    // outputs are under prep/ in the task directory; publish them without that prefix
    publishDir "${params.publish_dir}/results/knockdown/route_a", mode: 'copy',
        pattern: '{prep/events.ioe,prep/plan.tsv,prep/experiments_partial.tsv,03_route_a_prepare_*.log}',
        saveAs: { fn -> fn.startsWith('prep/') ? fn.substring(5) : fn }

    input:
    path ioe_files, stageAs: 'events_in/*'
    path gtf
    path kd_experiments
    path kd_files
    path tq_dir, stageAs: 'quantifications'
    val annotation
    path code, stageAs: 'code/*'

    output:
    path "prep/events.ioe", emit: events
    path "prep/tpm/*.tpm", emit: tpm
    path "prep/plan.tsv", emit: plan
    path "prep/experiments_partial.tsv", emit: experiments
    path "03_route_a_prepare_*.log", emit: log
    path "versions.yml", emit: versions

    script:
    """
    mkdir -p encode
    ln -s ../${kd_experiments} encode/kd_experiments.tsv
    ln -s ../${kd_files} encode/kd_files.tsv
    PYTHONPATH=code python code/data_procurement/03_route_a_suppa.py \\
        --prepare-only \\
        --ioe-files events_in/*.ioe \\
        --gtf ${gtf} \\
        --annotation ${annotation} \\
        --encode-dir encode \\
        --tq-dir quantifications \\
        --out prep \\
        --log-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p prep/tpm
    printf 'seqname\\tgene_id\\tevent_id\\talternative_transcripts\\ttotal_transcripts\\n' > prep/events.ioe
    printf 'ENCSRKD1_rep1\\nT1\\t1.0\\n' > prep/tpm/ENCSRKD1.tpm
    printf 'CTRL_rep1\\nT1\\t1.0\\n' > prep/tpm/CTRL_ENCSRCT1.tpm
    printf 'experiment_id\\tkd_condition\\tctrl_condition\\nENCSRKD1\\tENCSRKD1\\tCTRL_ENCSRCT1\\n' > prep/plan.tsv
    printf 'experiment_id\\trbp\\tformat\\tkd_is_cond2\\tcontrols\\tpath\\nENCSRKD1\\tRBPX\\tsuppa\\t1\\tENCSRCT1\\tdpsi/ENCSRKD1.dpsi\\n' > prep/experiments_partial.tsv
    touch 03_route_a_prepare_stub.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
