/*
 * Base Quality Score Recalibration (BQSR): Illumina's own quality scores are
 * systematically biased (by cycle, motif, machine) rather than truly random
 * noise, so GATK models the bias empirically and rewrites the scores.
 * That model needs a set of "known" variant sites (dbSNP + Mills indels) to
 * subtract out real biological variation first — without them, BaseRecalibrator
 * can't tell a real SNP from a systematic sequencing error and the model is
 * useless. This is also exactly why main.nf exposes --skip_bqsr: if those
 * known-sites resources are ever unreachable, the rest of Best Practices
 * (which doesn't depend on BQSR) can still run on the un-recalibrated BAM.
 */

process BASE_RECALIBRATOR {
    tag "$sample_name"

    input:
    tuple val(sample_name), path(bam), path(bai)
    path fasta
    path fai
    path dict
    path known_sites_vcfs
    path known_sites_tbis

    output:
    tuple val(sample_name), path("${sample_name}.recal.table"), emit: table

    script:
    def known_sites_args = known_sites_vcfs.collect { "--known-sites $it" }.join(' ')
    """
    gatk BaseRecalibrator \\
        -I ${bam} \\
        -R ${fasta} \\
        ${known_sites_args} \\
        -O ${sample_name}.recal.table
    """
}

process APPLY_BQSR {
    tag "$sample_name"
    publishDir "${params.outdir}/bqsr", mode: 'copy'

    input:
    tuple val(sample_name), path(bam), path(bai), path(recal_table)
    path fasta
    path fai
    path dict

    output:
    tuple val(sample_name), path("${sample_name}.recal.bam"), path("${sample_name}.recal.bai"), emit: bam

    script:
    """
    gatk ApplyBQSR \\
        -I ${bam} \\
        -R ${fasta} \\
        --bqsr-recal-file ${recal_table} \\
        -O ${sample_name}.recal.bam
    """
}
