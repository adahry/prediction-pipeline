# ─────────────────────────────────────────────────────────────────────────────
# 03_analyse_predictions.py
#
# Compare motif-perturbed predictions vs matched-random controls.
# Handles:
#   • Single strategy (shuffle / snp_N)  →  one combined boxplot + stats table
#   • SNP-scan tree                      →  dosage-response plot per TF
# ─────────────────────────────────────────────────────────────────────────────

import argparse
import glob
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests


# ─── Helpers ─────────────────────────────────────────────────────────────────

def load_csv(path, value_col):
    """Read a seq_id,avg_prediction CSV and return a Series indexed by seq_id."""
    df = pd.read_csv(path)
    df.columns = ["seq_id", value_col]
    return df.set_index("seq_id")[value_col]


def load_baseline(path):
    return load_csv(path, "baseline").to_frame()


def load_pred_dir(pred_dir, prefix):
    out = {}
    for f in glob.glob(os.path.join(pred_dir, f"pred_{prefix}_*.csv")):
        tf = os.path.basename(f).replace(f"pred_{prefix}_", "").replace(".csv", "")
        out[tf] = load_csv(f, "pred")
    return out


def compute_stats(df_base, mut_preds, rand_preds, tf_to_seqs=None):
    """
    For each TF compare delta_motif vs delta_random.
    Returns (plot_df, stats_df).
    """
    all_rows, stats_rows = [], []

    for tf in sorted(mut_preds):
        if tf not in rand_preds:
            continue

        merged = (
            df_base
            .join(mut_preds[tf].rename("mutated"))
            .join(rand_preds[tf].rename("random"))
            .dropna()
        )

        # Restrict to sequences that actually contain this TF motif
        # (seq_id is the index, not a column, after set_index in load_baseline)
        if tf_to_seqs and tf in tf_to_seqs:
            merged = merged[merged.index.isin(tf_to_seqs[tf])]

        if len(merged) < 5:
            continue

        merged["delta_motif"]  = merged["baseline"] - merged["mutated"]
        merged["delta_random"] = merged["baseline"] - merged["random"]

        for kind, col in [("motif", "delta_motif"), ("random", "delta_random")]:
            all_rows.append(
                pd.DataFrame({"TF": tf, "delta": merged[col], "type": kind})
            )

        dm = merged["delta_motif"].values
        dr = merged["delta_random"].values

        try:
            _, pval = wilcoxon(dm, dr)
        except Exception:
            pval = 1.0

        diff   = dm - dr
        effect = np.mean(diff) / np.std(diff, ddof=1) if np.std(diff, ddof=1) > 0 else 0.0

        stats_rows.append({
            "TF": tf,
            "n": len(merged),
            "mean_delta_motif":  np.mean(dm),
            "mean_delta_random": np.mean(dr),
            "p_value":     pval,
            "effect_size": effect,
        })

    plot_df  = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()
    stats_df = pd.DataFrame(stats_rows)

    if not stats_df.empty:
        reject, padj, _, _ = multipletests(stats_df["p_value"], method="fdr_bh")
        stats_df["p_adj"]      = padj
        stats_df["significant"] = reject

    return plot_df, stats_df


# ─── Plots ────────────────────────────────────────────────────────────────────

def _draw_boxplot(plot_df, stats_df, title, out_path):
    """Core drawing logic for a subset of TFs."""
    tfs_sorted = sorted(plot_df["TF"].unique())
    fig, ax = plt.subplots(figsize=(max(12, len(tfs_sorted) * 0.9), 6))
    sns.boxplot(data=plot_df, x="TF", y="delta", hue="type",
                order=tfs_sorted,
                palette={"motif": "#4C72B0", "random": "#DD8452"},
                fliersize=2, ax=ax)
    ax.axhline(0, color="black", lw=1, ls="--")
    '''
    for i, tf in enumerate(tfs_sorted):
        row = stats_df[stats_df["TF"] == tf]
        if row.empty:
            continue
        padj = row["p_adj"].values[0]
        if   padj < 0.001: star = "***"
        elif padj < 0.01:  star = "**"
        elif padj < 0.05:  star = "*"
        else:              star = ""
        if star:
            y_max = plot_df[plot_df["TF"] == tf]["delta"].max()
            ax.text(i, y_max + 0.03, star, ha="center", fontsize=10, color="red")
    '''
    ax.set_title(title)
    ax.set_ylabel("Δ prediction (baseline − mutated)")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=45)
    plt.ylim(-1, 1)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Saved plot → {out_path}")


def plot_comparison(plot_df, stats_df, title, out_path):
    """
    Three plots saved automatically:
      out_path                  — all TFs
      *_significant.png         — TFs with p_adj < 0.05
      *_nonsignificant.png      — remaining TFs
    """
    if plot_df.empty:
        print(f"  [warn] nothing to plot for {title}")
        return

    base, ext = os.path.splitext(out_path)

    _draw_boxplot(plot_df, stats_df, title, out_path)

    if stats_df.empty or "p_adj" not in stats_df.columns:
        return

    sig_tfs  = set(stats_df[stats_df["p_adj"] <  0.05]["TF"])
    nsig_tfs = set(stats_df[stats_df["p_adj"] >= 0.05]["TF"])

    if sig_tfs:
        _draw_boxplot(plot_df[plot_df["TF"].isin(sig_tfs)], stats_df,
                      f"{title} — significant (p_adj < 0.05)",
                      f"{base}_significant{ext}")
    else:
        print("  [info] no significant TFs (p_adj < 0.05) to plot")

    if nsig_tfs:
        _draw_boxplot(plot_df[plot_df["TF"].isin(nsig_tfs)], stats_df,
                      f"{title} — non-significant",
                      f"{base}_nonsignificant{ext}")


def plot_snp_dosage(snp_stats, out_path):
    """
    Line plot: effect size (or mean delta) vs SNP count, one line per TF.
    snp_stats: {snp_count (int): stats_df}
    """
    rows = []
    for n, sdf in sorted(snp_stats.items()):
        for _, r in sdf.iterrows():
            rows.append({"n_snps": n, "TF": r["TF"], "effect_size": r["effect_size"],
                         "mean_delta_motif": r["mean_delta_motif"]})
    df = pd.DataFrame(rows)
    if df.empty:
        print("  [warn] no data for dosage plot")
        return

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for ax, col, ylabel in zip(
        axes,
        ["effect_size", "mean_delta_motif"],
        ["Cohen's d (motif vs random)", "Mean Δ prediction (motif)"],
    ):
        for tf, sub in df.groupby("TF"):
            ax.plot(sub["n_snps"], sub[col], marker="o", label=tf)
        ax.axhline(0, color="black", lw=1, ls="--")
        ax.set_xlabel("Number of SNPs per motif site")
        ax.set_ylabel(ylabel)
        ax.set_title(ylabel)
        ax.legend(fontsize=7, ncol=2)

    plt.suptitle("SNP dosage-response")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"  Saved dosage plot → {out_path}")


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Analyse motif perturbation predictions")
    parser.add_argument("--baseline",       required=True, help="Baseline predictions TSV/CSV")
    parser.add_argument("--pred_dir",       required=True,
                        help="Dir with pred_mutated_*.csv and pred_random_*.csv "
                             "(or top-level dir containing snp_N/ subdirs for a dosage scan)")
    parser.add_argument("--output_dir",     required=True, help="Where to save plots and tables")
    parser.add_argument("--resume",      action="store_true",
                        help="Skip output files that already exist")
    parser.add_argument("--fimo",           default=None,
                        help="FIMO .tsv (optional, restricts stats to sequences with motif)")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Load baseline
    df_base = load_baseline(args.baseline)

    # Optional: FIMO motif membership
    tf_to_seqs = None
    if args.fimo:
        import re
        tf_to_seqs = {}
        with open(args.fimo) as fh:
            fh.readline()
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.strip().split("\t")
                if len(cols) < 6:
                    continue
                motif_alt = cols[1]
                seq_id    = cols[2]
                tf = motif_alt.split(".")[-1].upper().split("::")[0]
                tf_to_seqs.setdefault(tf, set()).add(seq_id)

    # ── Detect layout ──────────────────────────────────────────────────────
    snp_subdirs = sorted(glob.glob(os.path.join(args.pred_dir, "snp_*")))

    if snp_subdirs:
        # ── SNP scan mode ──────────────────────────────────────────────────
        print("Detected SNP-scan layout. Running dosage analysis ...")
        snp_stats = {}
        for sub in snp_subdirs:
            n = int(os.path.basename(sub).replace("snp_", ""))
            stats_csv = os.path.join(args.output_dir, f"stats_snp_{n}.csv")
            plot_png  = os.path.join(args.output_dir, f"boxplot_snp_{n}.png")
            if args.resume and os.path.exists(stats_csv) and os.path.exists(plot_png):
                print(f"  [skip] snp_{n} analysis already exists")
                # still load stats for dosage plot
                snp_stats[n] = pd.read_csv(stats_csv)
                continue
            mut_preds  = load_pred_dir(sub, "mutated")
            rand_preds = load_pred_dir(sub, "random")
            _, stats_df = compute_stats(df_base, mut_preds, rand_preds, tf_to_seqs)
            snp_stats[n] = stats_df
            stats_df.to_csv(stats_csv, index=False)

            # Per-count boxplot
            plot_df, _ = compute_stats(df_base, mut_preds, rand_preds, tf_to_seqs)
            plot_comparison(
                plot_df, stats_df,
                title=f"SNP={n}: motif vs random",
                out_path=os.path.join(args.output_dir, f"boxplot_snp_{n}.png"),
            )

        plot_snp_dosage(snp_stats, os.path.join(args.output_dir, "dosage_response.png"))

    else:
        # ── Single strategy mode ───────────────────────────────────────────
        print("Processing single strategy prediction dir ...")
        mut_preds  = load_pred_dir(args.pred_dir, "mutated")
        rand_preds = load_pred_dir(args.pred_dir, "random")

        stats_csv = os.path.join(args.output_dir, "stats.csv")
        plot_png  = os.path.join(args.output_dir, "boxplot_comparison.png")
        if args.resume and os.path.exists(stats_csv) and os.path.exists(plot_png):
            print("  [skip] analysis outputs already exist")
            return

        plot_df, stats_df = compute_stats(df_base, mut_preds, rand_preds, tf_to_seqs)

        if stats_df.empty:
            print("No statistics generated.")

            stats_df = pd.DataFrame(columns=[
                "TF",
                "n",
                "mean_delta_motif",
                "mean_delta_random",
                "p_value",
                "effect_size",
                "p_adj",
                "significant",
            ])

        stats_df.to_csv(stats_csv, index=False)

        print(stats_df.sort_values("effect_size", ascending=False).to_string(index=False))
        plot_comparison(
            plot_df, stats_df,
            title="TF motif perturbation vs matched random",
            out_path=os.path.join(args.output_dir, "boxplot_comparison.png"),
        )

    print("Analysis complete.")


if __name__ == "__main__":
    main()