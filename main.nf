#!/usr/bin/env nextflow

/*
 *   noro-meta-nf
 *   ------------
 *   Describe what is in a norovirus specimen: read quality, host fraction,
 *   Kraken2 taxonomic composition, de novo assembly, and optional BLASTn of
 *   the contigs against a norovirus reference set.
 */

nextflow.enable.dsl = 2

include { hash_files }            from './modules/prep.nf'
include { fastp }                 from './modules/prep.nf'
include { cutadapt }              from './modules/prep.nf'
include { index_human_reference } from './modules/prep.nf'
include { dehost_fastq }          from './modules/prep.nf'
include { kraken2 }               from './modules/classify.nf'
include { extract_kraken_reads }  from './modules/classify.nf'
include { assembly }              from './modules/assembly.nf'
include { make_blast_database }   from './modules/blast.nf'
include { blastn }                from './modules/blast.nf'
include { fastqc }                from './modules/qc.nf'
include { quast }                 from './modules/qc.nf'
include { multiqc }               from './modules/qc.nf'
include { pipeline_provenance }   from './modules/provenance.nf'
include { collect_provenance }    from './modules/provenance.nf'

log.info """
  Norovirus Metagenomics Pipeline
  ===================================
  projectDir        : ${projectDir}
  launchDir         : ${launchDir}
  fastqInputDir     : ${params.fastq_input}
  samplesheet       : ${params.samplesheet_input}
  kraken2 database  : ${params.kraken2_database}
  human reference   : ${params.human_reference}
  blastn database   : ${params.blastn_database}
  primers           : ${params.primers}
  pipeline_cache    : ${params.pipeline_cache}
  outdir            : ${params.outdir}
  pipeline run name : ${workflow.runName}
  pipeline version  : ${workflow.manifest.version}
  run_name          : ${params.run_name}
  user              : ${workflow.userName}
  Git repository    : ${workflow.repository}
  git commit id     : ${workflow.commitId}
  branch            : ${workflow.revision}
""".stripIndent()


workflow {

    if (params.fastq_input == 'NO_FILE' && params.samplesheet_input == 'NO_FILE') {
        error "ERROR: Missing required inputs. One of '--fastq_input' or '--samplesheet_input' must be provided."
    }
    if (params.kraken2_database == 'NO_FILE') {
        error "ERROR: Missing required input '--kraken2_database'."
    }

    ch_workflow_metadata = Channel.value([
        workflow.sessionId,
        workflow.runName,
        workflow.manifest.name,
        workflow.manifest.version,
        workflow.start,
    ])

    ch_pipeline_provenance = pipeline_provenance(ch_workflow_metadata)

    // A samplesheet (columns ID, R1, R2) wins when given; otherwise discover FASTQ pairs under --fastq_input.
    if (params.samplesheet_input != 'NO_FILE') {
        ch_fastq_input = Channel.fromPath(params.samplesheet_input, checkIfExists: true)
            .splitCsv(header: true)
            .map{ it -> [it['ID'], file(it['R1'], checkIfExists: true), file(it['R2'], checkIfExists: true)] }
    } else {
        ch_fastq_input = Channel.fromFilePairs( params.fastq_search_path, flat: true )
            .map{ it -> [it[0].split('_')[0], it[1], it[2]] }
            .unique{ it -> it[0] }
            .ifEmpty{ error "ERROR: No FASTQ pairs found in '${params.fastq_input}'." }
    }

    main:

    hash_files(ch_fastq_input.map{ it -> [it[0], [it[1], it[2]]] }.combine(Channel.of("fastq_input")))

    // Quality and adapter trimming, then optional primer trimming
    fastp(ch_fastq_input)
    ch_trimmed = fastp.out.trimmed_reads
    ch_cutadapt_log = Channel.empty()
    ch_cutadapt_provenance = Channel.empty()
    if (params.primers != 'NO_FILE') {
        cutadapt(fastp.out.trimmed_reads, Channel.fromPath(params.primers, checkIfExists: true).first())
        ch_trimmed = cutadapt.out.trimmed_reads
        ch_cutadapt_log = cutadapt.out.log
        ch_cutadapt_provenance = cutadapt.out.provenance
    }
    fastqc(ch_trimmed)

    // Kraken2 sees every trimmed read, so the report includes the host fraction
    kraken2(ch_trimmed)
    if (params.k2_extract_taxid) {
        extract_kraken_reads(ch_trimmed.join(kraken2.out.main))
    }

    // Optional host depletion before assembly
    ch_assembly_reads = ch_trimmed
    ch_dehost_provenance = Channel.empty()
    if (params.human_reference != 'NO_FILE') {
        index_human_reference(Channel.fromPath(params.human_reference, checkIfExists: true))
        dehost_fastq(ch_trimmed, index_human_reference.out.first())
        ch_assembly_reads = dehost_fastq.out.fastq
        ch_dehost_provenance = dehost_fastq.out.provenance
    }

    assembly(ch_assembly_reads)
    quast(assembly.out.contigs.map{ it -> it[1] }.collect())

    // Optional BLASTn of contigs against a user database, with the best hit per contig
    ch_blastn_provenance = Channel.empty()
    if (params.blastn_database != 'NO_FILE') {
        make_blast_database(Channel.fromPath(params.blastn_database, checkIfExists: true))
        blastn(assembly.out.contigs, make_blast_database.out.first())
        blastn.out.top_hits
            .map{ it -> it[1] }
            .collectFile(name: "${params.outdir}/${params.run_name}_blastn_top_hits.tsv", keepHeader: true, skip: 1, sort: { it.name })
        ch_blastn_provenance = blastn.out.provenance
    }

    ch_multiqc_inputs = Channel.empty()
    ch_multiqc_inputs = ch_multiqc_inputs.mix(fastp.out.json.map{ it -> it[1] })
    ch_multiqc_inputs = ch_multiqc_inputs.mix(fastqc.out.zip.map{ it -> it[1] })
    ch_multiqc_inputs = ch_multiqc_inputs.mix(ch_cutadapt_log)
    ch_multiqc_inputs = ch_multiqc_inputs.mix(kraken2.out.report)
    ch_multiqc_inputs = ch_multiqc_inputs.mix(quast.out.tsv)
    multiqc(ch_multiqc_inputs.flatten().collect().ifEmpty([]))

    ch_provenance = hash_files.out.provenance
    ch_provenance = ch_provenance.mix(fastp.out.provenance)
    ch_provenance = ch_provenance.mix(ch_cutadapt_provenance)
    ch_provenance = ch_provenance.mix(fastqc.out.provenance)
    ch_provenance = ch_provenance.mix(kraken2.out.provenance)
    ch_provenance = ch_provenance.mix(ch_dehost_provenance)
    ch_provenance = ch_provenance.mix(assembly.out.provenance)
    ch_provenance = ch_provenance.mix(ch_blastn_provenance)

    // mix + groupTuple rather than a join chain: errorStrategy 'ignore' on assembly means a
    // join would drop a failed sample's whole record. Shape: [sample_id, [files]]
    ch_provenance = ch_provenance.groupTuple()
        .combine(ch_pipeline_provenance)
        .map{ it -> [it[0], [it[2]] + it[1].sort{ f -> f.name }] }

    collect_provenance(ch_provenance)
}
