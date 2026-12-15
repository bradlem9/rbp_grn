// rbp_grn pipeline (Nextflow 25.10.2, DSL2). Two branches, each switched by a parameter:
//
// STUDY (params.run_study): download the study RNA-seq FASTQs with size and MD5 checks,
//   quantify transcripts with Salmon against a decoy-aware GENCODE index, and check the
//   detected library type and mapping rate across samples.
// KNOCKDOWN (params.run_knockdown), route A: SUPPA2 events from the GENCODE GTF, one TPM
//   table per ENCODE knockdown and control set, PSI per condition, diffSplice per
//   knockdown (dPSI = knockdown - control), collected into experiments.tsv and checked
//   for the dPSI sign; then the event tables (sequences, coordinates, isoform map,
//   conservation) for every event tested in a knockdown, and the eCLIP direct-binding
//   features for those regions. Motif features, training and prediction follow in later
//   changes.

include { FETCH_FASTQ          } from './modules/local/fetch_fastq'
include { SALMON_INDEX         } from './modules/nf-core/salmon/index/main'
include { SALMON_QUANT         } from './modules/nf-core/salmon/quant/main'
include { CHECK_LIBTYPE        } from './modules/local/check_libtype'
include { SUPPA_GENERATEEVENTS } from './modules/nf-core/suppa/generateevents/main'
include { ROUTE_A_PREPARE      } from './modules/local/route_a_prepare'
include { SUPPA_PSIPEREVENT    } from './modules/nf-core/suppa/psiperevent/main'
include { SUPPA_DIFFSPLICE     } from './modules/nf-core/suppa/diffsplice/main'
include { COLLECT_EXPERIMENTS  } from './modules/local/collect_experiments'
include { DPSI_SIGN_CHECK      } from './modules/local/dpsi_sign_check'
include { BUILD_EVENT_TABLES   } from './modules/local/build_event_tables'
include { ECLIP_FEATURES       } from './modules/local/eclip_features'

workflow STUDY {
    take:
    samplesheet   // path (string) of the study samplesheet
    transcripts   // GENCODE transcript FASTA (.gz)
    genome        // genome FASTA (.gz), used as Salmon decoys
    gtf           // GENCODE GTF
    rel           // GENCODE release

    main:
    ch_samplesheet = channel.value(file(samplesheet, checkIfExists: true))

    // Sample identity comes from the samplesheet rows, never from file names or order.
    ch_samples = channel.fromPath(samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            ['sample', 'run', 'group', 'strandedness', 'fastq_1', 'fastq_2', 'bytes_1',
             'bytes_2', 'md5_1', 'md5_2'].each { col ->
                if (!row[col]) {
                    error "Samplesheet row missing '${col}': ${row}"
                }
            }
            if (!(row.sample ==~ /[A-Za-z0-9_.-]+/)) {
                error "Unsupported characters in sample '${row.sample}'"
            }
            if (!(row.run ==~ /[SED]RR\d+/)) {
                error "Bad run accession '${row.run}' for ${row.sample}"
            }
            // file:// URLs only in the cloud test profile (local synthetic FASTQs)
            def scheme = params.allow_file_urls ? '(https://|file:///)' : 'https://'
            [1, 2].each { m ->
                def url_pattern = scheme + '[A-Za-z0-9._/-]+_' + m + '\\.fastq\\.gz'
                if (!(row["fastq_${m}"] ==~ url_pattern)) {
                    error "${row.sample}: fastq_${m} must be an https URL ending _${m}.fastq.gz: ${row["fastq_${m}"]}"
                }
                if (!(row["md5_${m}"] ==~ /[0-9a-f]{32}/)) {
                    error "${row.sample}: md5_${m} is not an MD5"
                }
                if (!(row["bytes_${m}"] ==~ /\d+/)) {
                    error "${row.sample}: bytes_${m} is not a byte count"
                }
            }
            if (!(row.strandedness in ['auto', 'unstranded', 'forward', 'reverse'])) {
                error "${row.sample}: strandedness must be auto, unstranded, forward or reverse"
            }
            def meta = [id: row.sample, run: row.run, group: row.group,
                        strandedness: row.strandedness, single_end: false]
            [meta, [row.fastq_1, row.fastq_2], [row.bytes_1 as Long, row.bytes_2 as Long],
             [row.md5_1, row.md5_2]]
        }

    // Duplicate samples or runs would silently overwrite each other's outputs.
    ch_samples
        .map { meta, _u, _s, _m -> [meta.id, meta.run] }
        .toList()
        .map { pairs ->
            ['sample', 'run'].eachWithIndex { what, i ->
                def dups = pairs.collect { p -> p[i] }.countBy { k -> k }.findAll { _k, n -> n > 1 }.keySet()
                if (dups) {
                    error "Duplicate ${what}s in the samplesheet: ${dups}"
                }
            }
            if (!pairs) {
                error "Samplesheet ${samplesheet} has no samples"
            }
            log.info "Samplesheet: ${pairs.size()} samples"
            pairs.size()
        }

    FETCH_FASTQ(ch_samples)

    ch_index_in = channel.value([[id: "gencode_v${rel}"], file(transcripts, checkIfExists: true),
                                 file(genome, checkIfExists: true)])
    SALMON_INDEX(ch_index_in)

    ch_ref = SALMON_INDEX.out.index
        .map { _meta, index -> [[id: "gencode_v${rel}"], index, file(gtf, checkIfExists: true), []] }
    SALMON_QUANT(FETCH_FASTQ.out.reads, ch_ref)

    // One CHECK_LIBTYPE over all samples, with ids and directories in matching order.
    ch_results = SALMON_QUANT.out.results
        .toSortedList { a, b -> a[0].id <=> b[0].id }
    CHECK_LIBTYPE(
        ch_samplesheet,
        ch_results.map { rs -> rs.collect { r -> r[0].id } },
        ch_results.map { rs -> rs.collect { r -> r[1] } },
    )

    emit:
    versions = FETCH_FASTQ.out.versions.mix(CHECK_LIBTYPE.out.versions)
}

workflow KNOCKDOWN {
    take:
    gtf           // GENCODE GTF: the release ENCODE quantified with (D2)
    rel           // GENCODE release
    genome_plain  // uncompressed genome FASTA (pyfaidx)

    main:
    def enc = "${params.data_dir}/encode"
    // Repository code for the Python steps, staged into each task (see ROUTE_A_PREPARE).
    def code = [file("${projectDir}/data_procurement", checkIfExists: true),
                file("${projectDir}/edgeprior", checkIfExists: true)]
    ch_gtf = channel.value(file(gtf, checkIfExists: true))

    // Event types as in 03_route_a_suppa.py; boundary, threshold and exon length are left
    // at SUPPA2's defaults (an empty value omits the option; inputs cannot be null).
    SUPPA_GENERATEEVENTS(
        ch_gtf.map { g -> [[id: 'events'], g] },
        'ioe', false, 'SE SS MX RI FL', '', '', '',
    )

    ROUTE_A_PREPARE(
        SUPPA_GENERATEEVENTS.out.events.map { _meta, files -> files },
        ch_gtf,
        file("${enc}/kd_experiments.tsv", checkIfExists: true),
        file("${enc}/kd_files.tsv", checkIfExists: true),
        file(params.encode_quant_dir ?: "${enc}/quantifications", checkIfExists: true),
        "V${rel}",
        code,
    )
    ch_events = ROUTE_A_PREPARE.out.events.map { ioe -> [[id: 'events'], ioe] }

    // One condition per knockdown and per control set; the TPM file name is the
    // condition key written by ROUTE_A_PREPARE.
    ch_tpm = ROUTE_A_PREPARE.out.tpm
        .flatten()
        .map { f -> [[id: f.baseName], f] }
    // --total-filter 0 is SUPPA2's default, as in 03_route_a_suppa.py
    SUPPA_PSIPEREVENT(ch_tpm, ch_events, 0)

    // condition key -> [tpm, psi]
    ch_conditions = ch_tpm
        .join(SUPPA_PSIPEREVENT.out.psi.map { meta, psi -> [meta, psi] }, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, tpm, psi -> [meta.id, tpm, psi] }

    // plan rows: experiment, knockdown condition, control condition. Condition 1 is the
    // control and condition 2 the knockdown, so dPSI = knockdown - control (kd_is_cond2=1).
    ch_plan = ROUTE_A_PREPARE.out.plan
        .splitCsv(header: true, sep: '\t')
        .map { r -> [r.experiment_id, r.kd_condition, r.ctrl_condition] }
    ch_pairs = ch_plan
        .map { e, k, c -> [c, e, k] }
        .combine(ch_conditions, by: 0)                 // [ctrl, exp, kd, ctrl_tpm, ctrl_psi]
        .map { c, e, k, ct, cp -> [k, e, c, ct, cp] }
        .combine(ch_conditions, by: 0)                 // [kd, exp, ctrl, ctrl_tpm, ctrl_psi, kd_tpm, kd_psi]
        .combine(ROUTE_A_PREPARE.out.events)
        // the module names its outputs after the first input's meta.id: the experiment
        .multiMap { k, e, c, ct, cp, kt, kp, ioe ->
            events: [[id: e], ioe]
            cond1: [[id: e], c, ct, cp]
            cond2: [[id: e], k, kt, kp]
        }
    SUPPA_DIFFSPLICE(
        ch_pairs.events,
        ch_pairs.cond1,
        ch_pairs.cond2,
        // method, area, lower bound, paired, gene correction, alpha, save TPM events,
        // combination, median, TPM threshold, NaN threshold ('' = SUPPA2 default), as in
        // 03_route_a_suppa.py (D11)
        'empirical', '', '', false, false, '', false, false, false,
        params.route_a_tpm_threshold, '',
    )

    COLLECT_EXPERIMENTS(
        ROUTE_A_PREPARE.out.experiments,
        SUPPA_DIFFSPLICE.out.dpsi.map { _meta, f -> f }.collect(),
    )
    DPSI_SIGN_CHECK(
        COLLECT_EXPERIMENTS.out.experiments,
        COLLECT_EXPERIMENTS.out.dpsi,
        SUPPA_PSIPEREVENT.out.psi.map { _meta, f -> f }.collect(),
        code,
    )

    // Event tables for the events tested in at least one knockdown. Starts only after the
    // dPSI sign check has passed, so a sign error never reaches the tables.
    def phylop = params.use_phylop
        ? file(params.phylop_bigwig ?: "${params.data_dir}/reference/hg38.phyloP100way.bw", checkIfExists: true)
        : []
    BUILD_EVENT_TABLES(
        ROUTE_A_PREPARE.out.events,
        file(genome_plain, checkIfExists: true),
        COLLECT_EXPERIMENTS.out.dpsi.combine(DPSI_SIGN_CHECK.out.log).map { files -> files[0..-2] },
        phylop,
        code,
    )

    // eCLIP direct-binding features for the same event regions (D12). Optional: without
    // eclip_files.tsv, or for an eCLIP-free feature set.
    ch_eclip = channel.empty()
    ch_eclip_versions = channel.empty()
    if (params.use_eclip) {
        ECLIP_FEATURES(
            BUILD_EVENT_TABLES.out.region_coords,
            file(params.eclip_files_tsv ?: "${enc}/eclip_files.tsv", checkIfExists: true),
            params.eclip_raw_dir ? file(params.eclip_raw_dir, checkIfExists: true) : [],
            code,
        )
        ch_eclip = ECLIP_FEATURES.out.features
        ch_eclip_versions = ECLIP_FEATURES.out.versions
    }

    emit:
    experiments = COLLECT_EXPERIMENTS.out.experiments
    eclip = ch_eclip
    events = BUILD_EVENT_TABLES.out.events
    regions = BUILD_EVENT_TABLES.out.regions
    isoform_events = BUILD_EVENT_TABLES.out.isoform_events
    versions = ROUTE_A_PREPARE.out.versions
        .mix(COLLECT_EXPERIMENTS.out.versions, DPSI_SIGN_CHECK.out.versions,
             BUILD_EVENT_TABLES.out.versions, ch_eclip_versions)
}

workflow {
    // Images from docs/containers.tsv that processes in this workflow use. A name missing
    // from the TSV would leave `container` null and run the task outside Singularity
    // without any error, so stop before any task starts.
    def required_containers = ['rbp-grn-python']
    def missing_containers = required_containers.findAll { n -> !params.containers[n] }
    if (missing_containers) {
        error "No published image for ${missing_containers} in ${params.containers_tsv} (build and record it with scripts/build_containers.sh)"
    }
    ['publish_dir', 'study_batch', 'genome_build', 'gencode_release'].each { p ->
        if (params[p] == null || params[p] == '') {
            error "Missing --${p} (set it in conf/params.cluster.yaml)"
        }
    }
    if (!(params.study_batch ==~ /[A-Za-z0-9_-]+/)) {
        error "study_batch '${params.study_batch}' may only contain letters, digits, _ and -"
    }
    if (!params.run_study && !params.run_knockdown) {
        error "Nothing to run: run_study and run_knockdown are both false"
    }
    def ref_dir = "${params.data_dir}/reference"
    def rel = params.gencode_release
    def transcripts = params.transcripts_fasta ?: "${ref_dir}/gencode.v${rel}.transcripts.fa.gz"
    def genome = params.genome_fasta ?: "${ref_dir}/GRCh38.primary_assembly.genome.fa.gz"
    def gtf = params.gtf ?: "${ref_dir}/gencode.v${rel}.annotation.gtf"
    def genome_plain = params.genome_fasta_plain ?: "${ref_dir}/GRCh38.primary_assembly.genome.fa"
    def samplesheet = params.samplesheet ?: "${params.rnaseq_dir}/samplesheet_${params.study_batch}.csv"
    log.info "Reference: ${params.genome_build} (${params.genome_source}), GENCODE v${rel}"
    log.info "Branches: study=${params.run_study} knockdown=${params.run_knockdown}"

    ch_versions = channel.empty()
    if (params.run_study) {
        log.info "Samplesheet: ${samplesheet}"
        STUDY(samplesheet, transcripts, genome, gtf, rel)
        ch_versions = ch_versions.mix(STUDY.out.versions)
    }
    if (params.run_knockdown) {
        KNOCKDOWN(gtf, rel, genome_plain)
        ch_versions = ch_versions.mix(KNOCKDOWN.out.versions)
    }

    // Run report: reference, study and settings of this run, next to the tool versions.
    channel.of(
        "genome_build: ${params.genome_build}\n",
        "genome_source: ${params.genome_source}\n",
        "gencode_release: ${rel}\n",
        "transcripts_fasta: ${transcripts}\n",
        "genome_fasta: ${genome}\n",
        "gtf: ${gtf}\n",
        "study_accession: ${params.study_accession}\n",
        "study_batch: ${params.study_batch}\n",
        "samplesheet: ${samplesheet}\n",
        "salmon_index_args: '${params.salmon_index_args}'\n",
        "salmon_quant_args: '${params.salmon_quant_args}'\n",
        "min_percent_mapped: ${params.min_percent_mapped}\n",
        "run_study: ${params.run_study}\n",
        "run_knockdown: ${params.run_knockdown}\n",
        "encode_annotation: V${rel}\n",
        "route_a_tpm_threshold: ${params.route_a_tpm_threshold}\n",
        "event_types: ${params.event_types}\n",
        "event_flank: ${params.event_flank}\n",
        "event_max_alt: ${params.event_max_alt}\n",
        "use_eclip: ${params.use_eclip}\n",
        "eclip_min_log2fc: ${params.eclip_min_log2fc}\n",
        "eclip_min_log10p: ${params.eclip_min_log10p}\n",
        "phylop_bigwig: ${params.use_phylop ? (params.phylop_bigwig ?: "${params.data_dir}/reference/hg38.phyloP100way.bw") : 'none'}\n",
        "pipeline_commit: ${workflow.commitId ?: 'unknown (not run from a git revision)'}\n",
        "nextflow_version: ${nextflow.version}\n",
        "session_id: ${workflow.sessionId}\n",
    ).collectFile(
        name: 'run_report.yml',
        storeDir: "${params.publish_dir}/results/${params.study_batch}/pipeline_info",
        sort: false,
    )

    // Tool versions: local modules write versions.yml, nf-core modules use the
    // 'versions' topic.
    ch_topic_versions = channel.topic('versions')
        .map { proc, tool, version -> "\"${proc}\":\n    ${tool}: ${version}\n" }
    ch_versions
        .map { f -> f.text.trim() + '\n' }
        .mix(ch_topic_versions)
        .unique()
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.publish_dir}/results/${params.study_batch}/pipeline_info",
            sort: true,
        )
}
