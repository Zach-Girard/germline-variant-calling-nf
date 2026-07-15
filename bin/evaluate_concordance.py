#!/usr/bin/env python3
"""
Turns a bcftools isec output directory into precision/recall/F1 numbers,
split by SNP vs. indel, plus a summary CSV and a bar chart.

bcftools isec of (our filtered PASS calls) vs (GIAB truth VCF), restricted
to the GIAB high-confidence BED via `-R`, produces four VCFs:
  0000.vcf  records private to our calls   -> false positives
  0001.vcf  records private to the truth   -> false negatives
  0002.vcf  our calls also present in truth -> true positives (call side)
  0003.vcf  truth records also in our calls -> true positives (truth side)

0002 and 0003 counts can differ slightly at multi-allelic / complex indel
sites where the two callers represent the same underlying variant
differently — this is the same representation-matching problem that
Illumina's hap.py exists to solve properly. Using bcftools isec instead of
hap.py keeps the dependency footprint light (hap.py's is notoriously
fragile to install) at the cost of that small amount of precision on
complex sites; precision uses the call-side count (0002) as the TP
numerator and recall uses the truth-side count (0003), which is the
standard way to define both metrics from isec output without needing a
one-to-one variant matching step.
"""
import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def classify_variant_type(ref: str, alt: str) -> str:
    """SNP if every allele (REF and each comma-separated ALT) is a single
    base; anything else (insertion, deletion, MNP) counts as an indel."""
    alleles = [ref] + alt.split(",")
    if all(len(a) == 1 for a in alleles):
        return "SNP"
    return "INDEL"


def count_by_type(vcf_path: Path) -> dict:
    counts = {"SNP": 0, "INDEL": 0}
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            ref, alt = fields[3], fields[4]
            counts[classify_variant_type(ref, alt)] += 1
    return counts


def precision_recall_f1(tp: int, fp: int, fn: int) -> tuple:
    precision = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    recall = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    if precision + recall > 0 and not (pd.isna(precision) or pd.isna(recall)):
        f1 = 2 * precision * recall / (precision + recall)
    else:
        f1 = float("nan")
    return precision, recall, f1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("isec_dir", type=Path, help="bcftools isec output directory")
    parser.add_argument("--sample-name", default="sample")
    parser.add_argument("--out-csv", type=Path, required=True)
    parser.add_argument("--out-plot", type=Path, required=True)
    args = parser.parse_args()

    fp_counts = count_by_type(args.isec_dir / "0000.vcf")
    fn_counts = count_by_type(args.isec_dir / "0001.vcf")
    tp_call_counts = count_by_type(args.isec_dir / "0002.vcf")
    tp_truth_counts = count_by_type(args.isec_dir / "0003.vcf")

    rows = []
    for vtype in ("SNP", "INDEL"):
        tp_call = tp_call_counts[vtype]
        tp_truth = tp_truth_counts[vtype]
        fp = fp_counts[vtype]
        fn = fn_counts[vtype]
        precision, recall, f1 = precision_recall_f1(tp_call, fp, fn)
        rows.append(
            {
                "variant_type": vtype,
                "true_positives_call": tp_call,
                "true_positives_truth": tp_truth,
                "false_positives": fp,
                "false_negatives": fn,
                "precision": round(precision, 4),
                "recall": round(recall, 4),
                "f1": round(f1, 4),
            }
        )

    # Combined ALL row lets the README quote one headline number while the
    # per-type rows show whether SNP or indel calling is the weaker spot.
    total_tp_call = sum(r["true_positives_call"] for r in rows)
    total_tp_truth = sum(r["true_positives_truth"] for r in rows)
    total_fp = sum(r["false_positives"] for r in rows)
    total_fn = sum(r["false_negatives"] for r in rows)
    precision, recall, f1 = precision_recall_f1(total_tp_call, total_fp, total_fn)
    rows.append(
        {
            "variant_type": "ALL",
            "true_positives_call": total_tp_call,
            "true_positives_truth": total_tp_truth,
            "false_positives": total_fp,
            "false_negatives": total_fn,
            "precision": round(precision, 4),
            "recall": round(recall, 4),
            "f1": round(f1, 4),
        }
    )

    df = pd.DataFrame(rows)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out_csv, index=False)
    print(df.to_string(index=False))

    plot_df = df[df["variant_type"] != "ALL"].set_index("variant_type")
    ax = plot_df[["precision", "recall", "f1"]].plot(
        kind="bar", figsize=(6, 4), ylim=(0, 1.05), rot=0,
        color=["#4C72B0", "#DD8452", "#55A868"],
    )
    ax.set_title(f"{args.sample_name} concordance vs. GIAB truth set")
    ax.set_ylabel("score")
    ax.legend(loc="lower right")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()
    args.out_plot.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(args.out_plot, dpi=150)
    print(f"Wrote {args.out_csv} and {args.out_plot}", file=sys.stderr)


if __name__ == "__main__":
    main()
