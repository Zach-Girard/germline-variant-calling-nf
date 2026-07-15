# germline-variant-calling-nf

A Nextflow DSL2 implementation of the GATK4 Best Practices workflow for
single-sample germline short-variant calling — **BWA-MEM → MarkDuplicates →
BQSR → HaplotypeCaller → hard-filtering** — benchmarked against a real
[Genome in a Bottle (GIAB)](https://www.nist.gov/programs-projects/genome-bottle)
truth set instead of just eyeballing the output VCF.

[![CI](https://github.com/Zach-Girard/germline-variant-calling-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/Zach-Girard/germline-variant-calling-nf/actions/workflows/ci.yml)

## Why this exists

Most "I ran GATK" portfolio projects stop at producing a VCF. The harder —
and more useful — question is *how good are those calls?* This pipeline
calls variants for NA12878 (GIAB sample HG001) and then scores its own
output against NIST's independently-generated high-confidence truth set,
reporting precision/recall/F1 by variant type. That scoring step is the
actual point of the repo.

## Results

Run on a real, region-sliced whole-genome NA12878 dataset (see
[Dataset](#dataset) below):

| variant type | precision | recall | F1 |
|---|---|---|---|
| SNP | 0.996 | 0.993 | 0.995 |
| INDEL | 0.986 | 0.983 | 0.984 |
| **ALL** | **0.995** | **0.992** | **0.994** |

![Concordance vs. GIAB truth set](docs/figures/concordance.png)

Full numbers: [`docs/example_results/concordance_summary.csv`](docs/example_results/concordance_summary.csv).
An example of the filtered calls themselves: [`docs/example_results/NA12878.filtered.example.vcf`](docs/example_results/NA12878.filtered.example.vcf).

Post-BQSR coverage across the target region, confirming the ~30x depth the
source dataset advertises:

![Coverage across 20p12.1](docs/figures/coverage.png)

## Pipeline

```mermaid
flowchart TD
    dl["download_test_data.sh:\nregion-slice remote NA12878 BAM -> FASTQ\n+ chr20 reference + GIAB truth set"]
    idx[BWA_INDEX]
    align[BWA_MEM]
    sort[SORT_BAM]
    dedup[MARK_DUPLICATES]
    bqsr["BASE_RECALIBRATOR + APPLY_BQSR"]
    hc["HAPLOTYPE_CALLER (GVCF mode)"]
    geno[GENOTYPE_GVCFS]
    filt["VARIANT_FILTRATION (hard-filter, SNP/indel separately)"]
    concord["CONCORDANCE (bcftools isec + precision/recall/F1)"]

    dl --> idx --> align --> sort --> dedup --> bqsr --> hc --> geno --> filt --> concord
```

| Stage | Tool | Why |
|---|---|---|
| Alignment | `bwa mem` + `samtools sort` | Standard short-read aligner for GATK Best Practices |
| Duplicate marking | `gatk MarkDuplicates` | Flags PCR/optical duplicates so they don't inflate variant confidence |
| BQSR | `gatk BaseRecalibrator` + `ApplyBQSR` | Corrects systematic (not random) bias in Illumina quality scores |
| Variant calling | `gatk HaplotypeCaller -ERC GVCF` + `GenotypeGVCFs` | GVCF workflow, the pattern GATK recommends even for a single sample |
| Filtering | `gatk VariantFiltration` | Hard thresholds (QD/FS/MQ/MQRankSum/ReadPosRankSum/SOR); SNPs and indels use different thresholds because the annotations behave differently for each |
| Benchmarking | `bcftools isec` + `bin/evaluate_concordance.py` | Precision/recall/F1 vs. GIAB truth, restricted to GIAB's high-confidence regions |

## Dataset

Single sample: **NA12878 (GIAB HG001)**, restricted to
**chr20:12,100,000-17,900,000** ("20p12.1", GRCh37/b37/hg19 coordinates) —
the same region used by the well-known
[Garrison alignment-and-variant-calling-tutorial](https://github.com/ekg/alignment-and-variant-calling-tutorial),
chosen because it has a citable precedent and a truth set that lines up
exactly. Real 30x Illumina data, not synthetic — same lesson carried over
from [`rnaseq-diffexp`](https://github.com/Zach-Girard/rnaseq-diffexp): small
*real* data beats large synthetic data for a portfolio project's CI.

Nothing here is a full-genome download:

- **Reads**: streamed directly out of the public NA12878 30x BAM using
  `samtools view <url> 20:12100000-17900000` — pulls only that ~5.8Mb window
  via the remote `.bai` index, not the whole 300GB+ file.
- **Reference**: chr20-only FASTA (UCSC hg19, coordinate-identical to
  GRCh37/b37 chr20 — verified both report exactly 63,025,520 bp).
- **Truth set**: GIAB NISTv3.3.2 high-confidence VCF, region-sliced remotely
  via `tabix`; high-confidence BED downloaded once (~12MB) and filtered locally.
- **BQSR known-sites** (dbSNP 138, Mills indels): these two are the one
  exception. The upstream files are plain gzip, not bgzip, so they can't be
  range-queried remotely like everything else here. They were sliced to this
  same region **once** and the small results are committed under
  [`resources/known_sites/`](resources/known_sites/) (3MB + 46KB) instead of
  re-downloading and decompressing a 1.5GB file on every run.

Run `bin/download_test_data.sh` to fetch everything above into `data/`
(gitignored — regenerated fresh, not committed).

## Quickstart

```bash
git clone https://github.com/Zach-Girard/germline-variant-calling-nf.git
cd germline-variant-calling-nf

# Fetches reads/reference/truth set into data/ (known-sites are already
# committed under resources/known_sites/, see Dataset above)
bin/download_test_data.sh

# Requires nextflow + conda; everything else is resolved automatically
nextflow run main.nf -profile conda
```

Or, if you'd rather manage the environment yourself (this is what CI does,
to avoid Nextflow solving a second conda environment on top of the one
already active):

```bash
conda env create -f environment.yml
conda activate variantcall
nextflow run main.nf
```

Outputs land under `results/`: aligned/deduplicated/recalibrated BAMs,
GVCF and final filtered VCF, and the concordance report
(`results/concordance/*.concordance_summary.csv` + `.png`).

### Fallback: `--skip_bqsr`

If the known-sites resources are ever unreachable, `--skip_bqsr` runs the
rest of Best Practices on the deduplicated (but not recalibrated) BAM
instead of failing outright. On this dataset it barely moves the needle
(ALL F1 0.9935 with BQSR vs. 0.9936 without) — expected, since BQSR corrects
a systematic bias that's small to begin with on modern Illumina data, but
the escape hatch matters more on data where it isn't.

## Repository structure

```
main.nf                        Entry workflow wiring the modules together
nextflow.config                 Params, conda profile, resource limits
modules/                        One module per Best-Practices stage
bin/
  download_test_data.sh          Region-slice remote data into data/ (not committed)
  evaluate_concordance.py        bcftools isec output -> precision/recall/F1 + plot
resources/known_sites/          Pre-sliced dbSNP/Mills VCFs for BQSR (committed, see Dataset)
docs/figures/                   Concordance bar chart, coverage plot
docs/example_results/           Concordance summary CSV + example filtered VCF
.github/workflows/ci.yml        Runs the full pipeline on every push
environment.yml, LICENSE, .gitignore
```

## Out of scope (v1)

Documented here rather than silently missing:

- **Joint genotyping / trios** — this is single-sample by design; the GVCF
  step exists specifically so a sample could be added to a cohort later
  without re-running HaplotypeCaller, but no cohort is built here.
- **VQSR** — needs many samples to train a reliable model; GATK's own
  recommendation for small single-sample projects is hard-filtering, which
  is what this pipeline does.
- **Structural variants** — out of scope for a short-variant (SNP/indel) pipeline.
- **hap.py-based benchmarking** — `bcftools isec` is used instead because
  hap.py's dependency chain is notoriously fragile to install; the tradeoff
  (documented in `bin/evaluate_concordance.py`) is slightly less precise
  handling of complex/multi-allelic sites, in exchange for a benchmark that
  actually runs reliably in CI.

## Skills demonstrated

Nextflow DSL2 · GATK4 Best Practices · BWA · samtools/bcftools · variant
benchmarking against a ground-truth set (precision/recall/F1) · reproducible
conda environments · GitHub Actions CI · remote data streaming via HTTP/FTP
range requests (no full-genome downloads anywhere in this pipeline).
