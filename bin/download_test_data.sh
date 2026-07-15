#!/usr/bin/env bash
#
# Fetches a small, real test dataset for the germline variant-calling pipeline:
# a single-sample slice of NA12878 (GIAB HG001) restricted to chr20:12,100,000-17,900,000
# ("20p12.1"), plus the matching GIAB truth set used to score the pipeline's output.
#
# Nothing here is a full-genome download. Every remote file supports HTTP/FTP range
# requests via its index (.bai for the BAM, .tbi for the truth VCF), so samtools/tabix
# pull down only the bytes covering our target region instead of the whole file. The
# one exception is the GATK known-sites bundle used for BQSR (dbSNP, Mills indels):
# those are plain gzip, not bgzip, so they can't be range-queried remotely. They were
# pre-sliced once to this same region and are committed under resources/known_sites/
# instead of being re-fetched here — see README.md for how that was done.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"
DATA_DIR="$REPO_ROOT/data"

REGION_CHR="20"
REGION_START="12100000"
REGION_END="17900000"
REGION="${REGION_CHR}:${REGION_START}-${REGION_END}"
REGION_LABEL="20p12.1"

# Same NA12878 30x downsampled BAM used by the well-known Garrison
# alignment-and-variant-calling-tutorial, which established this exact region as
# having a matching GIAB truth set. Streaming a ~5.8Mb slice out of a 30x whole-genome
# BAM via its remote index is the same range-request trick used for the RNA-seq
# project's Ensembl downloads, just applied to a BAM instead of a FASTA.
NA12878_BAM_URL="ftp://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/RMNISTHS_30xdownsample.bam"

# hg19 chr20 is coordinate-identical to GRCh37/b37 chr20 (verified: both report
# 63,025,520 bp) for every position outside of a handful of unplaced/mitochondrial
# contigs we don't touch here. We use UCSC's mirror rather than Ensembl's GRCh37
# archive because the Ensembl FTP endpoint intermittently fails TLS verification
# from this network (self-signed cert in chain) while UCSC's does not.
CHR20_FASTA_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr20.fa.gz"

# GIAB NISTv3.3.2 high-confidence calls for HG001/NA12878 on GRCh37 — the same
# release used by the reference tutorial for this region, so results are directly
# comparable to a citable precedent instead of an ad hoc benchmark.
GIAB_BASE_URL="https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv3.3.2/GRCh37"
GIAB_VCF_NAME="HG001_GRCh37_GIAB_highconf_CG-IllFB-IllGATKHC-Ion-10X-SOLID_CHROM1-X_v.3.3.2_highconf_PGandRTGphasetransfer.vcf.gz"
GIAB_BED_NAME="HG001_GRCh37_GIAB_highconf_CG-IllFB-IllGATKHC-Ion-10X-SOLID_CHROM1-X_v.3.3.2_highconf_nosomaticdel.bed"

log() { printf '\n[download_test_data] %s\n' "$1"; }

require_cmd() {
    if ! command -v "$1" >/dev/null 2>&1; then
        echo "ERROR: required tool '$1' not found on PATH. Install it (see environment.yml) before running this script." >&2
        exit 1
    fi
}
for tool in samtools tabix bgzip curl awk; do
    require_cmd "$tool"
done

mkdir -p "$DATA_DIR/reads" "$DATA_DIR/reference" "$DATA_DIR/truth"

# --- 1. Region-slice the remote NA12878 BAM straight to paired FASTQ -------------
R1="$DATA_DIR/reads/NA12878_${REGION_LABEL}_R1.fastq.gz"
R2="$DATA_DIR/reads/NA12878_${REGION_LABEL}_R2.fastq.gz"
if [[ -s "$R1" && -s "$R2" ]]; then
    log "Reads already present, skipping BAM slice: $R1"
else
    log "Streaming region $REGION from remote NA12878 30x BAM (this fetches only that region via the .bai index, not the full 300GB+ file)..."
    REGION_BAM="$DATA_DIR/reads/na12878.${REGION_LABEL}.region.bam"
    samtools view -b -o "$REGION_BAM" "$NA12878_BAM_URL" "$REGION"

    # The window slice is coordinate-based, so any read pair with one mate inside the
    # window and one mate outside it will show up here as a singleton. samtools fastq's
    # -s/-0 sinks below intentionally discard those instead of emitting unpaired reads
    # that would confuse an aligner expecting clean R1/R2 pairs.
    log "Collating region BAM by read name and converting to paired FASTQ..."
    samtools collate -u -O "$REGION_BAM" "$DATA_DIR/reads/collate_tmp" \
        | samtools fastq -1 "$R1" -2 "$R2" -0 /dev/null -s /dev/null -n -
    rm -f "$REGION_BAM"
    log "Wrote $(gzip -dc "$R1" | wc -l | awk '{print $1/4}') read pairs to $R1 / $R2"
fi

# --- 2. chr20 reference FASTA, renamed to GIAB/b37's "20" contig convention -----
REF_FASTA="$DATA_DIR/reference/chr20.fa"
if [[ -s "$REF_FASTA" ]]; then
    log "Reference FASTA already present, skipping: $REF_FASTA"
else
    log "Downloading chr20 reference FASTA (UCSC hg19)..."
    curl -sSL "$CHR20_FASTA_URL" | gzip -dc | sed "1s/>chr20/>${REGION_CHR}/" > "$REF_FASTA"
fi
samtools faidx "$REF_FASTA"

# --- 3. GIAB truth VCF, region-sliced remotely via tabix ------------------------
TRUTH_VCF="$DATA_DIR/truth/HG001_${REGION_LABEL}_highconf.vcf.gz"
if [[ -s "$TRUTH_VCF" ]]; then
    log "Truth VCF already present, skipping: $TRUTH_VCF"
else
    log "Slicing GIAB high-confidence truth VCF to $REGION (remote tabix range query)..."
    tabix -h "$GIAB_BASE_URL/$GIAB_VCF_NAME" "$REGION" \
        | sed 's/HG001/NA12878/' \
        | bgzip > "$TRUTH_VCF"
    tabix -p vcf "$TRUTH_VCF"
fi

# --- 4. GIAB high-confidence callable regions BED -------------------------------
# Not bgzipped/tabix-indexed upstream (it's a plain BED), so we download the full
# ~12MB file once and filter locally rather than trying a remote range query.
TRUTH_BED="$DATA_DIR/truth/HG001_${REGION_LABEL}_highconf.bed"
if [[ -s "$TRUTH_BED" ]]; then
    log "Truth BED already present, skipping: $TRUTH_BED"
else
    log "Downloading and filtering GIAB high-confidence callable-regions BED to $REGION..."
    curl -sSL "$GIAB_BASE_URL/$GIAB_BED_NAME" \
        | awk -v chr="$REGION_CHR" -v start="$REGION_START" -v end="$REGION_END" \
            '$1 == chr && $3 > start && $2 < end' \
        > "$TRUTH_BED"
fi

log "Done. Test data staged under: $DATA_DIR"
log "Pre-sliced BQSR known-sites (dbSNP/Mills) are committed under resources/known_sites/ — nothing more to fetch for those."
