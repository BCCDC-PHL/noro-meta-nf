process kraken2 {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}_kraken2.report", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_1), path(reads_2)

    output:
    tuple val(sample_id), path("${sample_id}_kraken2.report"), path("${sample_id}_kraken2.out"), emit: main
    path("${sample_id}_kraken2.report"), emit: report
    tuple val(sample_id), path("${sample_id}_kraken2_provenance.yml"), emit: provenance

    script:
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_kraken2_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_kraken2_provenance.yml
    printf -- "    - tool_name: kraken2\\n"         >> ${sample_id}_kraken2_provenance.yml
    printf -- "      tool_version: \$(kraken2 --version | head -n1 | cut -d' ' -f3)\\n" >> ${sample_id}_kraken2_provenance.yml
    printf -- "      parameters:\\n"                >> ${sample_id}_kraken2_provenance.yml
    printf -- "        - parameter: database\\n"    >> ${sample_id}_kraken2_provenance.yml
    printf -- "          value: ${params.kraken2_database}\\n" >> ${sample_id}_kraken2_provenance.yml

    kraken2 \
        --confidence 0.1 \
        --threads ${task.cpus} \
        --db ${params.kraken2_database} \
        --paired ${reads_1} ${reads_2} \
        --report ${sample_id}_kraken2.report \
        > ${sample_id}_kraken2.out
    """
}

process extract_kraken_reads {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}_R{1,2}.taxid_${params.k2_extract_taxid}.fastq.gz", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_1), path(reads_2), path(kraken2_report), path(kraken2_out)

    output:
    tuple val(sample_id), path("${sample_id}_R1.taxid_${params.k2_extract_taxid}.fastq.gz"), path("${sample_id}_R2.taxid_${params.k2_extract_taxid}.fastq.gz")

    script:
    def r1 = "${sample_id}_R1.taxid_${params.k2_extract_taxid}.fastq"
    def r2 = "${sample_id}_R2.taxid_${params.k2_extract_taxid}.fastq"
    """
    extract_kraken_reads.py \
        --fastq-output \
        -k ${kraken2_out} \
        -r ${kraken2_report} \
        -1 ${reads_1} \
        -2 ${reads_2} \
        -o ${r1} \
        -o2 ${r2} \
        -t ${params.k2_extract_taxid} \
        --include-children
    gzip ${r1} ${r2}
    """
}
