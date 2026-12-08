// Download both FASTQ files of one paired-end sample from ENA over HTTPS and verify each
// against the size and MD5 in the samplesheet before it becomes a task output.
//
// bin/fetch_url.sh does the transfer (resume after dropped connections; see its header);
// bin/verify_file.py (copied from fengplab/PTM) checks size and MD5, streaming the file.
// Files are named <run>_1.fastq.gz / <run>_2.fastq.gz from the samplesheet, never from
// the server's names. They stay in the work directory (BeeGFS) and are not published.
process FETCH_FASTQ {
    tag "${meta.id} (${meta.run})"
    // rbp-grn-python image (curl and Python from pixi.lock); address from
    // docs/containers.tsv via params.containers (nextflow.config).
    container params.containers['rbp-grn-python']
    maxForks params.max_downloads

    input:
    tuple val(meta), val(urls), val(sizes), val(md5s)

    output:
    tuple val(meta), path("${meta.run}_{1,2}.fastq.gz"), emit: reads
    path "versions.yml", emit: versions

    script:
    // run accessions are checked against SRR/ERR/DRR\d+ in main.nf; URLs and MD5s are
    // checked there too, so single quotes are safe here.
    """
    for mate in 1 2; do
        case \$mate in
            1) url='${urls[0]}'; size=${sizes[0]}; md5='${md5s[0]}' ;;
            2) url='${urls[1]}'; size=${sizes[1]}; md5='${md5s[1]}' ;;
        esac
        out="${meta.run}_\${mate}.fastq.gz"
        fetch_url.sh "\$url" "dl_\$out" ${params.download_attempts} ${params.download_retry_wait}
        verify_file.py --file "dl_\$out" --size "\$size" --md5 "\$md5"
        mv "dl_\$out" "\$out"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        curl: \$(curl --version | head -1 | cut -d' ' -f2)
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    printf '@r1/1\\nACGT\\n+\\nIIII\\n' | gzip -c > '${meta.run}_1.fastq.gz'
    printf '@r1/2\\nACGT\\n+\\nIIII\\n' | gzip -c > '${meta.run}_2.fastq.gz'
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        curl: stub
    END_VERSIONS
    """
}
