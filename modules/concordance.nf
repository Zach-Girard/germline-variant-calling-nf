/*
 * Benchmarks our filtered calls against the GIAB truth set: this is what
 * turns "the pipeline ran without crashing" into an actual, quantified
 * claim about accuracy. Restricting to the GIAB high-confidence BED (`-R`)
 * matters because outside those regions the "truth" VCF isn't actually
 * validated truth — comparing there would mix real errors with regions
 * GIAB itself doesn't trust, making the score meaningless in either
 * direction.
 */

process CONCORDANCE {
    tag "$sample_name"
    publishDir "${params.outdir}/concordance", mode: 'copy'

    input:
    tuple val(sample_name), path(vcf), path(vcf_tbi)
    path truth_vcf
    path truth_vcf_tbi
    path truth_bed

    output:
    path "isec/*", emit: isec
    path "${sample_name}.concordance_summary.csv", emit: summary
    path "${sample_name}.concordance.png", emit: plot

    script:
    """
    # Only PASS sites go into the benchmark — FILTER'd-out calls were
    # already judged not-a-variant by VARIANT_FILTRATION, so counting them
    # here would understate precision for a reason we already know about.
    bcftools view -f PASS -Oz -o ${sample_name}.pass.vcf.gz ${vcf}
    tabix -p vcf ${sample_name}.pass.vcf.gz

    bcftools isec -R ${truth_bed} -p isec ${sample_name}.pass.vcf.gz ${truth_vcf}

    evaluate_concordance.py isec \\
        --sample-name ${sample_name} \\
        --out-csv ${sample_name}.concordance_summary.csv \\
        --out-plot ${sample_name}.concordance.png
    """
}
