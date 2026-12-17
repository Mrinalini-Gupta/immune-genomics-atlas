process SALMON_INDEX {

    cpus 2
    memory '5 GB'
    maxForks 1

    publishDir "${params.outdir}", mode: 'copy'

    input:
    path transcriptome

    output:
    path "salmon_index", emit: index

    script:
    """
    "${params.conda_exe}" run --no-capture-output \
        -p "${params.salmon_env}" salmon index \
        --transcripts "${transcriptome}" \
        --index salmon_index \
        --gencode \
        --sparse \
        --kmerLen 25 \
        --threads ${task.cpus}
    """
}
