/*
 * Reference genome preparation: a .fai index and a sequence .dict are both
 * required by GATK (BaseRecalibrator, HaplotypeCaller, etc. all refuse to
 * run without them), and a bwa index is required for alignment. All three
 * are cheap to build for a single chr20-sized FASTA, so we build them as
 * part of the pipeline rather than requiring pre-built indices as input.
 */

process PREPARE_REFERENCE {
    tag "$fasta.baseName"
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path fasta

    output:
    path fasta, emit: fasta
    path "${fasta}.fai", emit: fai
    path "${fasta.baseName}.dict", emit: dict

    script:
    """
    samtools faidx ${fasta}
    gatk CreateSequenceDictionary -R ${fasta} -O ${fasta.baseName}.dict
    """
}

process BWA_INDEX {
    tag "$fasta.baseName"

    input:
    path fasta

    output:
    path "${fasta}.*", emit: index

    script:
    """
    bwa index ${fasta}
    """
}
