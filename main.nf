#!/usr/bin/env nextflow
/*
 * GATK4 Germline Variant Calling Pipeline
 *
 * Single-sample germline SNP/indel calling for NA12878 (GIAB HG001),
 * restricted to chr20:12,100,000-17,900,000 ("20p12.1"), following GATK4
 * Best Practices:
 *
 *   BWA-MEM -> MarkDuplicates -> BQSR -> HaplotypeCaller (GVCF) ->
 *   GenotypeGVCFs -> hard-filter -> concordance vs. GIAB truth set
 *
 * Run with:  nextflow run main.nf -profile conda
 * See README.md for the full write-up and bin/download_test_data.sh for
 * how the input data is staged.
 */
nextflow.enable.dsl=2

include { PREPARE_REFERENCE; BWA_INDEX }        from './modules/reference.nf'
include { BWA_MEM; SORT_BAM }                    from './modules/align.nf'
include { MARK_DUPLICATES }                       from './modules/markdup.nf'
include { BASE_RECALIBRATOR; APPLY_BQSR }         from './modules/bqsr.nf'
include { HAPLOTYPE_CALLER; GENOTYPE_GVCFS }      from './modules/call.nf'
include { VARIANT_FILTRATION }                    from './modules/filter.nf'
include { CONCORDANCE }                           from './modules/concordance.nf'

workflow {
    reads_ch = Channel.of(
        tuple(params.sample_name, file(params.reads_r1), file(params.reads_r2))
    )

    fasta_ch = Channel.fromPath(params.reference, checkIfExists: true)

    // known_sites is a single comma-separated params string (see
    // nextflow.config) rather than a samplesheet column, since this
    // pipeline is intentionally single-sample; splitting it here keeps
    // main.nf as the one place that has to know about that convention.
    known_sites_vcfs_ch = Channel.fromPath(
        params.known_sites.split(',') as List, checkIfExists: true
    ).collect()
    known_sites_tbis_ch = Channel.fromPath(
        params.known_sites.split(',').collect { "${it}.tbi" }, checkIfExists: true
    ).collect()

    truth_vcf_ch = Channel.fromPath(params.truth_vcf, checkIfExists: true)
    truth_vcf_tbi_ch = Channel.fromPath("${params.truth_vcf}.tbi", checkIfExists: true)
    truth_bed_ch = Channel.fromPath(params.truth_bed, checkIfExists: true)

    PREPARE_REFERENCE(fasta_ch)
    BWA_INDEX(fasta_ch)

    BWA_MEM(reads_ch, PREPARE_REFERENCE.out.fasta, BWA_INDEX.out.index)
    SORT_BAM(BWA_MEM.out.bam)
    MARK_DUPLICATES(SORT_BAM.out.bam)

    if (params.skip_bqsr) {
        // Fallback path documented in the README: skips straight to calling
        // on the deduplicated-but-not-recalibrated BAM.
        recal_bam_ch = MARK_DUPLICATES.out.bam
    } else {
        BASE_RECALIBRATOR(
            MARK_DUPLICATES.out.bam,
            PREPARE_REFERENCE.out.fasta, PREPARE_REFERENCE.out.fai, PREPARE_REFERENCE.out.dict,
            known_sites_vcfs_ch, known_sites_tbis_ch
        )
        // BaseRecalibrator only produces a table; ApplyBQSR needs the
        // original BAM alongside it, so we join the two back together.
        recal_input_ch = MARK_DUPLICATES.out.bam.join(BASE_RECALIBRATOR.out.table)
        APPLY_BQSR(
            recal_input_ch,
            PREPARE_REFERENCE.out.fasta, PREPARE_REFERENCE.out.fai, PREPARE_REFERENCE.out.dict
        )
        recal_bam_ch = APPLY_BQSR.out.bam
    }

    HAPLOTYPE_CALLER(
        recal_bam_ch,
        PREPARE_REFERENCE.out.fasta, PREPARE_REFERENCE.out.fai, PREPARE_REFERENCE.out.dict
    )
    GENOTYPE_GVCFS(
        HAPLOTYPE_CALLER.out.gvcf,
        PREPARE_REFERENCE.out.fasta, PREPARE_REFERENCE.out.fai, PREPARE_REFERENCE.out.dict
    )
    VARIANT_FILTRATION(
        GENOTYPE_GVCFS.out.vcf,
        PREPARE_REFERENCE.out.fasta, PREPARE_REFERENCE.out.fai, PREPARE_REFERENCE.out.dict
    )
    CONCORDANCE(
        VARIANT_FILTRATION.out.vcf,
        truth_vcf_ch, truth_vcf_tbi_ch, truth_bed_ch
    )
}
