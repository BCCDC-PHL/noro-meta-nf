process fastqc {

    tag { sample_id }

    publishDir "${params.outdir}/qc/fastqc_html", pattern: "*_fastqc.html", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_1), path(reads_2)

    output:
    tuple val(sample_id), path("*_fastqc.html"), emit: html
    tuple val(sample_id), path("*_fastqc.zip"), emit: zip
    tuple val(sample_id), path("${sample_id}_fastqc_provenance.yml"), emit: provenance

    script:
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_fastqc_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_fastqc_provenance.yml
    printf -- "    - tool_name: fastqc\\n"          >> ${sample_id}_fastqc_provenance.yml
    printf -- "      tool_version: \$(fastqc --version 2>&1 | sed -n '1 p')\\n" >> ${sample_id}_fastqc_provenance.yml

    fastqc --threads ${task.cpus} ${reads_1} ${reads_2}
    """
}

process quast {

    publishDir "${params.outdir}/qc", pattern: "quast_report.{tsv,pdf}", mode: 'copy'

    input:
    path(contig_files)

    output:
    path("quast_report.tsv"), emit: tsv
    path("quast_report.pdf"), emit: pdf

    script:
    """
    quast -o quast_results ${contig_files}
    mv quast_results/report.tsv quast_report.tsv
    mv quast_results/report.pdf quast_report.pdf
    """
}

process multiqc {

    executor 'local'

    publishDir "${params.outdir}", pattern: "*_multiqc_report.html", mode: 'copy'

    input:
    path('*')

    output:
    path("${params.run_name}_multiqc_report.html")

    script:
    """
    multiqc . --filename ${params.run_name}_multiqc_report.html
    """
}
