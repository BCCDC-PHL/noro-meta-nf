process make_blast_database {

    tag { fasta.simpleName }

    storeDir "${params.pipeline_cache}/blastdb/${fasta.simpleName}"

    input:
    path(fasta)

    output:
    tuple val("${fasta.simpleName}"), path("${fasta.simpleName}.*")

    script:
    """
    makeblastdb -dbtype nucl -in ${fasta} -out ${fasta.simpleName}
    """
}

process blastn {

    tag { sample_id }

    publishDir "${params.outdir}/${sample_id}/", pattern: "${sample_id}_blastn*.tsv", mode: 'copy'

    input:
    tuple val(sample_id), path(contigs)
    tuple val(db_name), path(db_files)

    output:
    tuple val(sample_id), path("${sample_id}_blastn.tsv"), emit: hits
    tuple val(sample_id), path("${sample_id}_blastn_top_hits.tsv"), emit: top_hits
    tuple val(sample_id), path("${sample_id}_blastn_provenance.yml"), emit: provenance

    script:
    // bitscore is column 12, which the top-hit sort relies on
    def outfmt = 'qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'
    """
    printf -- "- process_name: ${task.process}\\n" >> ${sample_id}_blastn_provenance.yml
    printf -- "  tools:\\n"                         >> ${sample_id}_blastn_provenance.yml
    printf -- "    - tool_name: blastn\\n"          >> ${sample_id}_blastn_provenance.yml
    printf -- "      tool_version: \$(blastn -version 2>&1 | head -n1 | cut -d' ' -f2)\\n" >> ${sample_id}_blastn_provenance.yml
    printf -- "      parameters:\\n"                >> ${sample_id}_blastn_provenance.yml
    printf -- "        - parameter: database\\n"    >> ${sample_id}_blastn_provenance.yml
    printf -- "          value: ${db_name}\\n"      >> ${sample_id}_blastn_provenance.yml

    blastn \
        -num_threads ${task.cpus} \
        -query ${contigs} \
        -db ${db_name} \
        -outfmt "6 ${outfmt}" \
        > ${sample_id}_blastn.tsv

    printf "sample_id\\t${outfmt.replace(' ', '\\t')}\\n" > ${sample_id}_blastn_top_hits.tsv
    sort -t \$'\\t' -k1,1 -k12,12gr ${sample_id}_blastn.tsv \
        | awk -v s=${sample_id} 'BEGIN{FS=OFS="\\t"} !seen[\$1]++ {print s, \$0}' \
        >> ${sample_id}_blastn_top_hits.tsv
    """
}
