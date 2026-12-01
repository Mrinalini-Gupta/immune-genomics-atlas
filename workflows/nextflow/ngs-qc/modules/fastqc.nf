process FASTQC {

    tag "${reads.baseName}"

    cpus 1
    memory '768 MB'



    input:
    path reads

    output:
    path "*_fastqc.zip", emit: zip
    path "*_fastqc.html", emit: html


    script:
    """
    conda run --no-capture-output \
        --name iga-ngs \
        bash -c '
            export JAVA_HOME="\$CONDA_PREFIX/lib/jvm"
            export PATH="\$JAVA_HOME/bin:\$PATH"
            exec fastqc "\$@"
        ' bash --threads ${task.cpus} --outdir . "${reads}"
    """
}
