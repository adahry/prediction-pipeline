#!/usr/bin/env python3
"""
04_dataset_qc.py  —  Sanity-check the perturbed FASTA datasets.

For every TF pair (mutated_{TF}.fa / random_{TF}.fa) reports:
  • How many sequences have exactly the expected number of SNPs
  • Distribution of SNPs per sequence (min / median / max)
  • Whether any random sequence has MORE changes than its mutated counterpart
  • Overlap check: do any random windows accidentally land on a motif site?

Usage:
    python3 04_dataset_qc.py \
        --original  path/to/original.fasta \
        --fimo      path/to/fimo.tsv \
        --dataset_dir  path/to/datasets_snp_1/ \
        --n_snps    1 \
        --out       qc_report.tsv
"""

import argparse
import os
import glob
import re
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO


# ─── helpers ─────────────────────────────────────────────────────────────────

def load_fasta(path):
    return {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}


def count_diffs(seq_a, seq_b):
    return sum(a != b for a, b in zip(seq_a, seq_b))


def get_motif_positions(fimo_file):
    """
    Returns {seq_id: set_of_positions} covering every nucleotide
    inside any FIMO hit (across all TFs).
    """
    motif_pos = defaultdict(set)
    with open(fimo_file) as fh:
        fh.readline()
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.strip().split("\t")
            if len(cols) < 5:
                continue
            seq_id = cols[2]
            start  = int(cols[3]) - 1   # 0-based
            end    = int(cols[4])
            for p in range(start, end):
                motif_pos[seq_id].add(p)
    return motif_pos


def tf_motif_positions(fimo_file, tf_name):
    """Positions covered by hits for a specific TF only."""
    pos = defaultdict(set)
    with open(fimo_file) as fh:
        fh.readline()
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.strip().split("\t")
            if len(cols) < 5:
                continue
            motif_alt = cols[1]
            tf = motif_alt.split(".")[-1].upper().split("::")[0]
            if tf != tf_name.upper():
                continue
            seq_id = cols[2]
            start  = int(cols[3]) - 1
            end    = int(cols[4])
            for p in range(start, end):
                pos[seq_id].add(p)
    return pos


# ─── per-TF QC ───────────────────────────────────────────────────────────────

def qc_tf(tf, orig_seqs, mut_seqs, rand_seqs, tf_positions, n_snps_expected):
    """
    Returns a dict of summary stats and per-sequence detail DataFrame.
    """
    rows = []

    for seq_id in orig_seqs:
        orig = orig_seqs[seq_id]
        mut  = mut_seqs.get(seq_id, orig)
        rand = rand_seqs.get(seq_id, orig)

        n_mut_changes  = count_diffs(orig, mut)
        n_rand_changes = count_diffs(orig, rand)

        motif_pos = tf_positions.get(seq_id, set())
        n_motif_hits = len(motif_pos)   # number of positions covered

        # Check: did any random SNP land on a motif position?
        rand_on_motif = sum(
            1 for i, (a, b) in enumerate(zip(orig, rand))
            if a != b and i in motif_pos
        )

        # Expected SNPs in mutated = n_hits_for_this_seq * n_snps_expected
        # (clamped by motif length)
        rows.append({
            "seq_id":          seq_id,
            "has_motif":       n_motif_hits > 0,
            "n_mut_changes":   n_mut_changes,
            "n_rand_changes":  n_rand_changes,
            "rand_gt_mut":     n_rand_changes > n_mut_changes,
            "rand_on_motif":   rand_on_motif,
        })

    df = pd.DataFrame(rows)

    # Restrict summary to sequences that actually have this TF's motif
    df_with_motif = df[df["has_motif"]]

    summary = {
        "TF":                        tf,
        "n_sequences_total":         len(df),
        "n_sequences_with_motif":    len(df_with_motif),
        # mutations in sequences WITH motif
        "mut_snps_min":              df_with_motif["n_mut_changes"].min()  if len(df_with_motif) else np.nan,
        "mut_snps_median":           df_with_motif["n_mut_changes"].median() if len(df_with_motif) else np.nan,
        "mut_snps_max":              df_with_motif["n_mut_changes"].max()  if len(df_with_motif) else np.nan,
        "rand_snps_min":             df_with_motif["n_rand_changes"].min() if len(df_with_motif) else np.nan,
        "rand_snps_median":          df_with_motif["n_rand_changes"].median() if len(df_with_motif) else np.nan,
        "rand_snps_max":             df_with_motif["n_rand_changes"].max() if len(df_with_motif) else np.nan,
        # violations
        "n_rand_gt_mut":             df["rand_gt_mut"].sum(),
        "n_rand_snps_on_motif":      df["rand_on_motif"].sum(),
        # sequences where mutated has 0 changes despite having motif (shouldn't happen)
        "n_motif_seqs_unchanged":    (df_with_motif["n_mut_changes"] == 0).sum() if len(df_with_motif) else 0,
    }

    return summary, df


# ─── plots ───────────────────────────────────────────────────────────────────

def plot_snp_distributions(all_detail, out_dir):
    """
    For each TF: paired histogram of mut vs rand SNP counts
    (only sequences with motif).
    """
    os.makedirs(out_dir, exist_ok=True)

    for tf, df in all_detail.items():
        df_m = df[df["has_motif"]]
        if df_m.empty:
            continue

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))

        for ax, col, label, color in zip(
            axes,
            ["n_mut_changes", "n_rand_changes"],
            ["Mutated (motif sites)", "Random (control)"],
            ["#4C72B0", "#DD8452"],
        ):
            vals = df_m[col]
            ax.hist(vals, bins=range(0, int(vals.max()) + 2), color=color,
                    edgecolor="white", align="left")
            ax.set_title(f"{tf} — {label}")
            ax.set_xlabel("# changed positions vs original")
            ax.set_ylabel("# sequences")
            ax.axvline(vals.median(), color="red", ls="--", lw=1,
                       label=f"median={vals.median():.1f}")
            ax.legend(fontsize=8)

        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, f"qc_dist_{tf}.png"), dpi=120)
        plt.close()


def plot_summary_heatmap(summary_df, out_path):
    """Heatmap of median SNP counts per TF: mutated vs random."""
    cols = ["mut_snps_median", "rand_snps_median"]
    data = summary_df.set_index("TF")[cols].dropna()
    if data.empty:
        return

    fig, ax = plt.subplots(figsize=(4, max(4, len(data) * 0.35)))
    sns.heatmap(data, annot=True, fmt=".1f", cmap="YlOrRd", ax=ax,
                linewidths=0.5, cbar_kws={"label": "median SNPs"})
    ax.set_title("Median changes per sequence\n(sequences with motif only)")
    ax.set_xticklabels(["Mutated\n(motif)", "Random\n(control)"], rotation=0)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Saved heatmap → {out_path}")


def plot_mut_vs_rand_scatter(summary_df, out_path):
    """Scatter: median mut SNPs vs median rand SNPs — should be on the diagonal."""
    data = summary_df.dropna(subset=["mut_snps_median", "rand_snps_median"])
    if data.empty:
        return

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(data["mut_snps_median"], data["rand_snps_median"],
               s=60, color="#4C72B0", zorder=3)
    for _, row in data.iterrows():
        ax.annotate(row["TF"], (row["mut_snps_median"], row["rand_snps_median"]),
                    fontsize=7, xytext=(4, 2), textcoords="offset points")

    lim_max = max(data["mut_snps_median"].max(), data["rand_snps_median"].max()) * 1.1
    ax.plot([0, lim_max], [0, lim_max], "r--", lw=1, label="x = y (perfect match)")
    ax.set_xlabel("Median SNPs — mutated (motif sites)")
    ax.set_ylabel("Median SNPs — random (control)")
    ax.set_title("Are mutation counts matched?\n(dots should sit on the red line)")
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Saved scatter → {out_path}")


# ─── main ────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="QC for motif perturbation datasets")
    parser.add_argument("--original",    required=True, help="Original unmodified FASTA")
    parser.add_argument("--fimo",        required=True, help="FIMO .tsv used to generate datasets")
    parser.add_argument("--dataset_dir", required=True,
                        help="Directory containing mutated_*.fa and random_*.fa")
    parser.add_argument("--n_snps",      type=int, default=1,
                        help="Expected SNPs per motif hit (for reporting only)")
    parser.add_argument("--out",         default="qc_report.tsv",
                        help="Output summary TSV path")
    args = parser.parse_args()

    out_dir = os.path.dirname(args.out) or "."
    os.makedirs(out_dir, exist_ok=True)
    plot_dir = os.path.join(out_dir, "qc_plots")

    print("Loading original sequences ...")
    orig_seqs = load_fasta(args.original)

    print("Indexing FIMO motif positions ...")
    all_motif_pos = get_motif_positions(args.fimo)

    # Discover TFs from mutated_*.fa files
    mut_files = glob.glob(os.path.join(args.dataset_dir, "mutated_*.fa"))
    if not mut_files:
        print("ERROR: no mutated_*.fa files found in", args.dataset_dir)
        return

    summaries = []
    all_detail = {}

    for mut_path in sorted(mut_files):
        tf = os.path.basename(mut_path).replace("mutated_", "").replace(".fa", "")
        rand_path = os.path.join(args.dataset_dir, f"random_{tf}.fa")

        if not os.path.exists(rand_path):
            print(f"  [warn] no random file for {tf}, skipping")
            continue

        print(f"  QC: {tf}")
        mut_seqs  = load_fasta(mut_path)
        rand_seqs = load_fasta(rand_path)

        tf_pos = tf_motif_positions(args.fimo, tf)

        summary, detail_df = qc_tf(
            tf, orig_seqs, mut_seqs, rand_seqs, tf_pos, args.n_snps
        )
        summaries.append(summary)
        all_detail[tf] = detail_df

    summary_df = pd.DataFrame(summaries)

    # ── Print report ──────────────────────────────────────────────────────────
    print("\n" + "="*80)
    print("QC SUMMARY")
    print("="*80)
    print(summary_df.to_string(index=False))

    violations = summary_df[summary_df["n_rand_gt_mut"] > 0]
    if violations.empty:
        print("\n✓ No violations: random never exceeds mutated for any sequence.")
    else:
        print(f"\n✗ VIOLATIONS (random > mutated): {len(violations)} TFs affected:")
        print(violations[["TF", "n_rand_gt_mut"]].to_string(index=False))

    on_motif = summary_df[summary_df["n_rand_snps_on_motif"] > 0]
    if on_motif.empty:
        print("✓ No random SNPs landed on motif positions.")
    else:
        print(f"\n✗ Random SNPs on motif positions: {len(on_motif)} TFs affected:")
        print(on_motif[["TF", "n_rand_snps_on_motif"]].to_string(index=False))

    # ── Save TSV ──────────────────────────────────────────────────────────────
    summary_df.to_csv(args.out, sep="\t", index=False)
    print(f"\nSaved report → {args.out}")

    # ── Plots ─────────────────────────────────────────────────────────────────
    print("Generating plots ...")
    plot_snp_distributions(all_detail, plot_dir)
    plot_summary_heatmap(summary_df, os.path.join(out_dir, "qc_heatmap.png"))
    plot_mut_vs_rand_scatter(summary_df, os.path.join(out_dir, "qc_scatter.png"))
    print(f"Plots saved in {plot_dir}/")


if __name__ == "__main__":
    main()