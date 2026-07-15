/*
 * Variant calling via the GVCF workflow: HaplotypeCaller emits per-sample
 * likelihoods (a GVCF) rather than final genotypes, and GenotypeGVCFs does
 * the actual genotyping. For a single sample this is one extra step versus
 * calling genotypes directly — but it's the pattern GATK recommends even
 * for n=1, because it's what lets the exact same GVCF be reused unchanged
 * if this sample is ever joint-genotyped alongside others later (the whole
 * point of a GVCF is that you don't have to re-run HaplotypeCaller to add
 * a sample to a cohort).
 */

process HAPLOTYPE_CALLER {
    tag "$sample_name"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_name), path(bam), path(bai)
    path fasta
    path fai
    path dict

    output:
    tuple val(sample_name), path("${sample_name}.g.vcf.gz"), path("${sample_name}.g.vcf.gz.tbi"), emit: gvcf

    script:
    """
    gatk HaplotypeCaller \\
        -I ${bam} \\
        -R ${fasta} \\
        -ERC GVCF \\
        -O ${sample_name}.g.vcf.gz
    """
}

process GENOTYPE_GVCFS {
    tag "$sample_name"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_name), path(gvcf), path(gvcf_tbi)
    path fasta
    path fai
    path dict

    output:
    tuple val(sample_name), path("${sample_name}.raw.vcf.gz"), path("${sample_name}.raw.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk GenotypeGVCFs \\
        -V ${gvcf} \\
        -R ${fasta} \\
        -O ${sample_name}.raw.vcf.gz
    """
}
