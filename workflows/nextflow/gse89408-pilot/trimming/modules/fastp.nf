process FASTP {

    tag "$sample"
    cpus 2
    memory '3 GB'
    maxForks 1

    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample),
        path("${sample}_1.trim.fastq.gz"),
        path("${sample}_2.trim.fastq.gz"),
        emit: reads

    path "${sample}_fastp.json", emit: reports
    path "${sample}_fastp.html"

    script:
    """
    "${params.conda_exe}" run --no-capture-output \
        -p "${params.fastp_env}" fastp \
        --in1 "${r1}" \
        --in2 "${r2}" \
        --out1 "${sample}_1.trim.fastq.gz" \
        --out2 "${sample}_2.trim.fastq.gz" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 40 \
        --length_required 30 \
        --n_base_limit 5 \
        --disable_trim_poly_g \
        --dont_eval_duplication \
        --thread ${task.cpus} \
        --json "${sample}_fastp.json" \
        --html "${sample}_fastp.html"
    """
}
