process MULTIQC {

    cpus 1
    memory '2 GB'

    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path reports

    output:
    path "multiqc_report.html"
    path "multiqc_data"

    script:
    """
    "${params.conda_exe}" run --no-capture-output \
        -n iga-ngs multiqc \
        --module fastqc \
        --module fastp \
        --force --outdir . .
    """
}
