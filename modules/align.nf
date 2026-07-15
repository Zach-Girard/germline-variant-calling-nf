/*
 * Alignment: bwa mem against the chr20 reference, followed by coordinate
 * sorting. Kept as two processes (rather than piping bwa mem straight into
 * samtools sort) so each stage shows up as its own node in the Nextflow
 * execution report/DAG — useful when this is the thing a reviewer opens
 * first to understand what the pipeline actually does.
 */

process BWA_MEM {
    tag "$sample_name"

    input:
    tuple val(sample_name), path(reads_r1), path(reads_r2)
    path fasta
    path bwa_index

    output:
    tuple val(sample_name), path("${sample_name}.bam"), emit: bam

    script:
    // GATK tools (BaseRecalibrator, HaplotypeCaller) validate the read group
    // on every read and will error out with no RG at all; ID/LB/PL are
    // required fields, SM is what ties the BAM to "this is NA12878" for any
    // downstream cohort merge, even though we only ever run one sample here.
    """
    bwa mem -t ${task.cpus} \\
        -R "@RG\\tID:${sample_name}\\tSM:${sample_name}\\tLB:${sample_name}\\tPL:ILLUMINA" \\
        ${fasta} ${reads_r1} ${reads_r2} \\
        | samtools view -b -o ${sample_name}.bam -
    """
}

process SORT_BAM {
    tag "$sample_name"

    input:
    tuple val(sample_name), path(bam)

    output:
    tuple val(sample_name), path("${sample_name}.sorted.bam"), path("${sample_name}.sorted.bam.bai"), emit: bam

    script:
    """
    samtools sort -@ ${task.cpus} -o ${sample_name}.sorted.bam ${bam}
    samtools index ${sample_name}.sorted.bam
    """
}
