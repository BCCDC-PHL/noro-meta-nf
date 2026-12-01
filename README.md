# noro-meta-nf

A Nextflow pipeline that describes what is in a norovirus specimen sequenced on Illumina: read quality, how much of the sample is host, what Kraken2 finds in it, and what assembles out of it. It is a screening companion to [noro-typing-nf](https://github.com/BCCDC-PHL/noro-typing-nf), useful before typing or when a sample types poorly.

## Steps

```mermaid
graph TD
    A[FASTQ pairs] --> B(fastp)
    B --> C(cutadapt primer trimming, optional)
    C --> D(FastQC)
    C --> E(Kraken2)
    E --> F(Extract reads for one taxon, optional)
    C --> G(Remove human reads, optional)
    G --> H(rnaviralSPAdes)
    H --> I(QUAST)
    H --> J(BLASTn vs your database, optional)
    B & C & D & E & I --> K(MultiQC)
```

Kraken2 runs on every trimmed read, before host removal, so its report shows the host fraction. Assembly runs on the host-depleted reads when `--human_reference` is given.

## Quick start

```bash
nextflow run BCCDC-PHL/noro-meta-nf -r v0.2.0 \
    -profile conda \
    --fastq_input /path/to/run_fastqs \
    --kraken2_database /path/to/k2_database \
    --human_reference /path/to/GRCh38.fasta \
    --blastn_database /path/to/norovirus_references.fasta \
    --pipeline_cache /path/to/noro-meta-nf-cache \
    --outdir results
```

`-profile conda` builds the environments in `environments/` on first use. Without it, the tools in `environments/environment.yml` and `environments/kraken.yaml` must already be on `PATH`.

The BWA index of the human reference and the BLAST database are built on first use and stored under `--pipeline_cache`, keyed by file name. Point every run at the same `--pipeline_cache` to reuse them.

The pipeline is tested with Nextflow 24.10.

## Inputs

Reads are given the same two ways as noro-typing-nf:

- `--fastq_input`: a directory. Files named `*_R1_001`, `*_R1` or `*_1` (and their R2 mates) with a `.fastq.gz`, `.fq.gz`, `.fastq` or `.fq` extension are paired up. The sample ID is the part of the file name before the first underscore, and the directory name is the run name.
- `--samplesheet_input`: a CSV with columns `ID`, `R1` and `R2`. Set `--run_name` to name the run.

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--fastq_input` | | Directory of paired FASTQ files |
| `--samplesheet_input` | | CSV with `ID`, `R1`, `R2` columns, instead of `--fastq_input` |
| `--kraken2_database` | required | Kraken2 database directory |
| `--k2_extract_taxid` | | Write the reads Kraken2 assigns to this taxon and its children to FASTQ (142786 is Norovirus) |
| `--human_reference` | | Human genome FASTA; reads whose primary alignment is to it are removed before assembly |
| `--primers` | | Primer FASTA; cutadapt trims these from the 5' end of both reads |
| `--blastn_database` | | Nucleotide FASTA to BLASTn the contigs against |
| `--outdir` | `results` | Output directory |
| `--run_name` | input directory name | Prefix for run-level outputs |
| `--pipeline_cache` | `./noro-meta-nf-cache` | Where built indexes and databases are stored and reused |
| `--cache` | | Conda environment cache directory |

## Outputs

```
results/
├── <run_name>_multiqc_report.html           fastp, FastQC, cutadapt, Kraken2 and QUAST
├── <run_name>_blastn_top_hits.tsv           best hit per contig for every sample, with --blastn_database
├── qc/
│   ├── quast_report.tsv, quast_report.pdf
│   └── fastqc_html/
├── <run_name>_noro-meta-nf_nextflow_{report,timeline}.html, ..._trace.txt
└── <sample>/
    ├── <sample>_fastp.csv, <sample>.fastp.html
    ├── <sample>_cutadapt.log                 with --primers
    ├── <sample>_kraken2.report
    ├── <sample>_R{1,2}.taxid_<taxid>.fastq.gz with --k2_extract_taxid
    ├── <sample>_dehost_metrics.txt           with --human_reference
    ├── <sample>_contigs.fa
    ├── <sample>_blastn.tsv                   all hits, with --blastn_database
    ├── <sample>_blastn_top_hits.tsv
    └── <sample>_<timestamp>_provenance.yml
```

The BLASTn tables use the columns `qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore`; the top-hit table keeps the highest-bitscore hit for each contig and adds a `sample_id` column. The number of contigs with a norovirus top hit, and how different their hits are, is a quick indication of how many strains a sample holds.

Each sample's `_provenance.yml` records the pipeline name, version and Nextflow session, the SHA-256 of each input FASTQ, and the version of every tool that processed the sample.

## Citation

Manuscript in preparation. Until then, cite this repository.

## License

MIT. See [LICENSE](LICENSE).
