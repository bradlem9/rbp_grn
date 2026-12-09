// Event tables (once; Component 2): for every SUPPA2 event of the chosen types that was
// tested in at least one knockdown, the alternative segment and its flanks in transcript
// orientation, their genomic coordinates (1-based closed, as GTF/SUPPA2), the
// isoform -> event map and, if a phyloP bigWig is given, mean conservation per region
// (data_procurement/04_build_event_tables.py; event types D8, flank and truncation D9).
// The script checks that event contigs agree with the genome FASTA and the bigWig and
// counts every event it drops.
process BUILD_EVENT_TABLES {
    tag "flank ${params.event_flank}"
    container params.containers['rbp-grn-python']

    publishDir "${params.publish_dir}/results/knockdown", mode: 'copy',
        pattern: 'event_tables/*'

    input:
    path ioe
    path genome
    path dpsi, stageAs: 'dpsi/*'
    path phylop            // [] when params.use_phylop is false
    path code, stageAs: 'code/*'

    output:
    path "event_tables/events.tsv", emit: events
    path "event_tables/regions.tsv", emit: regions
    path "event_tables/region_coords.tsv", emit: region_coords
    path "event_tables/isoform_events.tsv", emit: isoform_events
    path "event_tables/regions.fa", emit: regions_fa
    path "event_tables/04_build_event_tables_*.log", emit: log
    path "versions.yml", emit: versions

    script:
    def phylop_arg = phylop ? "--phylop ${phylop}" : ''
    """
    # pyfaidx writes its .fai index next to the path it is given: the staged link in the
    # task directory, never next to the input on NFS (checked with pyfaidx in the image).
    mkdir -p event_tables
    PYTHONPATH=code python code/data_procurement/04_build_event_tables.py \\
        --ioe ${ioe} \\
        --genome ${genome} \\
        --from-dpsi dpsi \\
        --flank ${params.event_flank} \\
        --max-alt ${params.event_max_alt} \\
        --types ${params.event_types.join(' ')} \\
        ${phylop_arg} \\
        --out event_tables \\
        --log-dir event_tables

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        pyfaidx: \$(python3 -c 'import pyfaidx; print(pyfaidx.__version__)')
        pybigwig: \$(python3 -c 'import pyBigWig; print(getattr(pyBigWig, "__version__", "unknown"))')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p event_tables
    printf 'event_id\\tgene_id\\tchrom\\tstrand\\tevent_type\\talt_len\\talt_truncated\\n' > event_tables/events.tsv
    printf 'event_id\\tchannel\\tsequence\\n' > event_tables/regions.tsv
    printf 'event_id\\tchannel\\tchrom\\tstart\\tend\\tstrand\\n' > event_tables/region_coords.tsv
    printf 'event_id\\tisoform_id\\tgene_id\\tsign\\n' > event_tables/isoform_events.tsv
    touch event_tables/regions.fa event_tables/04_build_event_tables_stub.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
