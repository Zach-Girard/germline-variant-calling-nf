/*
 * Hard-filtering: with only one sample, VQSR isn't an option (it needs many
 * samples/known truth sites to train a statistical model), so GATK's own
 * Best Practices recommendation for small cohorts is hard thresholds on a
 * handful of QC annotations instead. SNPs and indels are filtered with
 * different expressions/thresholds because the annotations behave
 * differently for the two variant types (e.g. indels tolerate much higher
 * FS/lower ReadPosRankSum before it's actually evidence of a problem), so
 * we split, filter each separately, and merge the results back into one VCF.
 */

process VARIANT_FILTRATION {
    tag "$sample_name"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi)
    path fasta
    path fai
    path dict

    output:
    tuple val(sample_name), path("${sample_name}.filtered.vcf.gz"), path("${sample_name}.filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk SelectVariants -R ${fasta} -V ${vcf} --select-type-to-include SNP -O snps.vcf.gz
    gatk SelectVariants -R ${fasta} -V ${vcf} --select-type-to-include INDEL -O indels.vcf.gz

    gatk VariantFiltration -R ${fasta} -V snps.vcf.gz -O snps.filtered.vcf.gz \\
        --filter-name "QD2"            --filter-expression "QD < 2.0" \\
        --filter-name "FS60"           --filter-expression "FS > 60.0" \\
        --filter-name "MQ40"           --filter-expression "MQ < 40.0" \\
        --filter-name "MQRankSum-12.5" --filter-expression "MQRankSum < -12.5" \\
        --filter-name "ReadPosRankSum-8" --filter-expression "ReadPosRankSum < -8.0" \\
        --filter-name "SOR3"           --filter-expression "SOR > 3.0"

    gatk VariantFiltration -R ${fasta} -V indels.vcf.gz -O indels.filtered.vcf.gz \\
        --filter-name "QD2"             --filter-expression "QD < 2.0" \\
        --filter-name "FS200"           --filter-expression "FS > 200.0" \\
        --filter-name "ReadPosRankSum-20" --filter-expression "ReadPosRankSum < -20.0" \\
        --filter-name "SOR10"           --filter-expression "SOR > 10.0"

    gatk MergeVcfs \\
        -I snps.filtered.vcf.gz -I indels.filtered.vcf.gz \\
        -O ${sample_name}.filtered.vcf.gz
    """
}
