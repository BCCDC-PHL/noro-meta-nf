process hash_files {

    tag { sample_id + " / " + file_type }

    input:
    tuple val(sample_id), path(files_to_hash), val(file_type)

    output:
    tuple val(sample_id), path("${sample_id}_${file_type}.sha256.csv"), emit: csv
    tuple val(sample_id), path("${sample_id}_${file_type}_provenance.yml"), emit: provenance

    script:
    """
    shasum -a 256 ${files_to_hash} | tr -s ' ' ',' > ${sample_id}_${file_type}.sha256.csv
    while IFS=',' read -r hash filename; do
        printf -- "- input_filename: \$filename\\n"          >> ${sample_id}_${file_type}_provenance.yml
        printf -- "  input_path: \$(realpath \$filename)\\n" >> ${sample_id}_${file_type}_provenance.yml
        printf -- "  sha256: \$hash\\n"                      >> ${sample_id}_${file_type}_provenance.yml
    done < ${sample_id}_${file_type}.sha256.csv
    """
}

process fastp {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}*{csv,html}", mode: 'copy'

    input:
    tuple val(sample_id), path(fastq1), path(fastq2)

    output:
    tuple val(sample_id), path("${sample_id}_R1.trim.fastq.gz"), path("${sample_id}_R2.trim.fastq.gz"), emit: trimmed_reads
    tuple val(sample_id), path("${sample_id}.fastp.json"), emit: json
    tuple val(sample_id), path("${sample_id}.fastp.html"), emit: html
    tuple val(sample_id), path("${sample_id}_fastp.csv"), emit: csv
    tuple val(sample_id), path("${sample_id}_fastp_provenance.yml"), emit: provenance

    script:
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_fastp_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_fastp_provenance.yml
    printf -- "    - tool_name: fastp\\n"           >> ${sample_id}_fastp_provenance.yml
    printf -- "      tool_version: \$(fastp --version 2>&1 | cut -d ' ' -f 2)\\n" >> ${sample_id}_fastp_provenance.yml

    fastp \
        -w ${task.cpus} \
        -i ${fastq1} \
        -I ${fastq2} \
        -o ${sample_id}_R1.trim.fastq.gz \
        -O ${sample_id}_R2.trim.fastq.gz \
        -j ${sample_id}.fastp.json \
        -h ${sample_id}.fastp.html \
        --detect_adapter_for_pe

    fastp_json_to_csv.py ${sample_id}.fastp.json > ${sample_id}_fastp.csv
    """
}

process cutadapt {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}_cutadapt.log", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_1), path(reads_2)
    path(primers)

    output:
    tuple val(sample_id), path("${sample_id}_R1.primertrim.fastq.gz"), path("${sample_id}_R2.primertrim.fastq.gz"), emit: trimmed_reads
    path("${sample_id}_cutadapt.log"), emit: log
    tuple val(sample_id), path("${sample_id}_cutadapt_provenance.yml"), emit: provenance

    script:
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_cutadapt_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_cutadapt_provenance.yml
    printf -- "    - tool_name: cutadapt\\n"        >> ${sample_id}_cutadapt_provenance.yml
    printf -- "      tool_version: \$(cutadapt --version)\\n" >> ${sample_id}_cutadapt_provenance.yml

    cutadapt \
        -j ${task.cpus} \
        -g file:${primers} \
        -G file:${primers} \
        -o ${sample_id}_R1.primertrim.fastq.gz \
        -p ${sample_id}_R2.primertrim.fastq.gz \
        ${reads_1} \
        ${reads_2} \
        > ${sample_id}_cutadapt.log
    """
}

process index_human_reference {

    tag { human_reference.name }

    storeDir "${params.pipeline_cache}/human_index"

    input:
    path(human_reference)

    output:
    tuple val("${human_reference.name}"), path("${human_reference.name}.*")

    script:
    """
    bwa index -a bwtsw -b 10000000 ${human_reference}
    """
}

process dehost_fastq {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}_dehost_metrics.txt", mode: 'copy'

    input:
    tuple val(sample_id), path(reads_1), path(reads_2)
    tuple val(index_name), path(index_files)

    output:
    tuple val(sample_id), path("${sample_id}_R1.dehost.fastq.gz"), path("${sample_id}_R2.dehost.fastq.gz"), emit: fastq
    tuple val(sample_id), path("${sample_id}_dehost_metrics.txt"), emit: metrics
    tuple val(sample_id), path("${sample_id}_dehost_provenance.yml"), emit: provenance

    script:
    // An empty keep list: reads whose primary alignment is to the human reference are removed, the rest kept
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_dehost_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_dehost_provenance.yml
    printf -- "    - tool_name: bwa\\n"             >> ${sample_id}_dehost_provenance.yml
    printf -- "      tool_version: \$(bwa 2>&1 | sed -n '3p' | cut -d' ' -f2)\\n" >> ${sample_id}_dehost_provenance.yml
    printf -- "    - tool_name: samtools\\n"        >> ${sample_id}_dehost_provenance.yml
    printf -- "      tool_version: \$(samtools --version 2>&1 | head -n1 | cut -d' ' -f2)\\n" >> ${sample_id}_dehost_provenance.yml

    touch keep_none.txt
    bwa mem -t ${task.cpus} -T 30 ${index_name} ${reads_1} ${reads_2} | \
        dehost.py -r keep_none.txt -n ${sample_id} -o ${sample_id}.dehosted.bam 2> ${sample_id}_dehost_metrics.txt
    samtools sort -n --threads ${task.cpus} ${sample_id}.dehosted.bam | \
        samtools fastq --threads ${task.cpus} -1 ${sample_id}_R1.dehost.fastq.gz -2 ${sample_id}_R2.dehost.fastq.gz -0 /dev/null -s /dev/null -n
    """
}
