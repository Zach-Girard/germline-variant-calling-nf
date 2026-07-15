/*
 * MarkDuplicates: flags PCR/optical duplicates from library prep and
 * sequencing so HaplotypeCaller doesn't double-count the same DNA fragment
 * as independent evidence for a variant, which would artificially inflate
 * confidence at duplicated positions. Reads are flagged, not removed —
 * GATK's downstream tools already know to skip flagged reads, and keeping
 * them in the BAM preserves the option to inspect duplicate-only coverage.
 */

process MARK_DUPLICATES {
    tag "$sample_name"
    publishDir "${params.outdir}/markdup", mode: 'copy', pattern: '*.metrics.txt'

    input:
    tuple val(sample_name), path(bam), path(bai)

    output:
    tuple val(sample_name), path("${sample_name}.dedup.bam"), path("${sample_name}.dedup.bam.bai"), emit: bam
    path "${sample_name}.dedup.metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \\
        -I ${bam} \\
        -O ${sample_name}.dedup.bam \\
        -M ${sample_name}.dedup.metrics.txt
    samtools index ${sample_name}.dedup.bam
    """
}
