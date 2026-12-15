// eCLIP peak overlap per (event, RBP, region channel), the external "direct binding"
// feature of the edge-prior model (data_procurement/06_eclip_features.py; thresholds D12:
// log2 fold-enrichment >= 3 and -log10 p >= 3 over size-matched input, the
// replicate-merged peak file per experiment, K562 and HepG2 pooled per RBP).
//
// The peak BEDs (about 250 files, ~21 MB in total) are downloaded from the ENCODE portal
// into the task directory, so nothing is written beside the staged inputs. params.eclip_raw_dir
// (optional) names a directory of already-downloaded <accession>.bed.gz files, copied in
// first; the script then downloads only what is missing (it checks each file's md5), which
// saves a rerun that is not resumed from fetching them again. Contig names and strand are
// checked against the event regions, and a run in which no region overlaps any peak fails.
//
// LEAKAGE (D12): eCLIP is a feature only, never a source of evaluation labels, and every
// evaluation is reported with and without it (`evaluate --drop ext__eclip`).
process ECLIP_FEATURES {
    tag "log2FC >= ${params.eclip_min_log2fc}, -log10p >= ${params.eclip_min_log10p}"
    container params.containers['rbp-grn-python']

    publishDir "${params.publish_dir}/results/knockdown/eclip", mode: 'copy',
        pattern: '{eclip.tsv.gz,06_eclip_features_*.log}'

    input:
    path region_coords
    path eclip_files
    path eclip_raw, stageAs: 'raw_in'      // [] when params.eclip_raw_dir is not set
    path code, stageAs: 'code/*'

    output:
    path "eclip.tsv.gz", emit: features
    path "06_eclip_features_*.log", emit: log
    path "versions.yml", emit: versions

    script:
    """
    mkdir -p encode
    ln -s ../${eclip_files} encode/eclip_files.tsv
    # start from any peaks already downloaded, then let the script fetch the rest
    if [ -d raw_in ]; then cp -rL raw_in eclip_raw; else mkdir -p eclip_raw; fi
    PYTHONPATH=code python code/data_procurement/06_eclip_features.py \\
        --encode-dir encode \\
        --raw-dir eclip_raw \\
        --coords ${region_coords} \\
        --min-log2fc ${params.eclip_min_log2fc} \\
        --min-log10p ${params.eclip_min_log10p} \\
        --out eclip.tsv.gz \\
        --log-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    python3 -c "import gzip; gzip.open('eclip.tsv.gz','wt').write('event_id\\trbp\\tpeaks_alt\\tpeaks_any\\n')"
    touch 06_eclip_features_stub.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
