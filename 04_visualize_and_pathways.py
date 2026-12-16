import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import gseapy as gp

RESULTS_DIR = "results"
PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def collapse_to_genes(csv_path: str) -> pd.DataFrame:
    """Collapses RefSeq transcript isoforms down to unique human Gene Symbols."""
    df = pd.read_csv(csv_path)
    df = df.dropna(subset=["Symbol", "log2FoldChange", "padj"]).copy()
    df = df.sort_values("padj", ascending=True).drop_duplicates(subset=["Symbol"], keep="first")
    df["neg_log10_padj"] = -np.log10(np.clip(df["padj"], 1e-300, 1.0))
    return df


def annotate_repelled(ax, df, x_col, y_col, label_col="Symbol", y_pad=0.45, x_shift=0.35):
    """
    Places gene labels with simple vertical repulsion and alternating sides
    to prevent text collisions without requiring extra packages.
    """
    placed = []
    # Sort top-to-bottom so highest points claim top slots first
    sorted_df = df.sort_values(y_col, ascending=False)

    for idx, (_, row) in enumerate(sorted_df.iterrows()):
        x, y = float(row[x_col]), float(row[y_col])
        # Default label direction: push away from the center/crowded spine
        side = 1 if x >= 0 else -1
        tx = x + side * x_shift
        ty = y + 0.15

        # Nudge away if too close to an already-placed label
        for _ in range(12):
            conflict = any(
                abs(tx - px) < 0.95 and abs(ty - py) < y_pad
                for px, py in placed
            )
            if not conflict:
                break
            # Alternate flipping side or shifting vertically
            if side == 1 and x < 3.0 and (tx > x):
                tx = x - x_shift * 1.15
                side = -1
            else:
                ty -= y_pad * 0.85

        placed.append((tx, ty))
        ha = "left" if tx >= x else "right"

        ax.annotate(
            row[label_col],
            xy=(x, y),
            xytext=(tx, ty),
            fontsize=8.5,
            fontweight="bold",
            color="#1A202C",
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color="#718096", lw=0.7, alpha=0.75),
        )


def plot_volcano(sal_df: pd.DataFrame, out_path: str):
    """Generates a polished Volcano Plot for SAL vs. Control."""
    up = sal_df[(sal_df["padj"] < PADJ_CUTOFF) & (sal_df["log2FoldChange"] >= LFC_CUTOFF)]
    down = sal_df[(sal_df["padj"] < PADJ_CUTOFF) & (sal_df["log2FoldChange"] <= -LFC_CUTOFF)]
    ns = sal_df.drop(up.index.union(down.index))

    fig, ax = plt.subplots(figsize=(10.5, 7), dpi=300)

    ax.scatter(ns["log2FoldChange"], ns["neg_log10_padj"],
               c="#B0B8C1", alpha=0.45, s=14, edgecolors="none", label=f"Not Significant ({len(ns):,})")
    ax.scatter(up["log2FoldChange"], up["neg_log10_padj"],
               c="#D9483B", alpha=0.85, s=28, edgecolors="white", linewidth=0.3,
               label=f"Upregulated ({len(up):,})")
    ax.scatter(down["log2FoldChange"], down["neg_log10_padj"],
               c="#2B6CB0", alpha=0.85, s=28, edgecolors="white", linewidth=0.3,
               label=f"Downregulated ({len(down):,})")

    ax.axhline(-np.log10(PADJ_CUTOFF), color="#4A5568", linestyle="--", linewidth=1, alpha=0.7)
    ax.axvline(LFC_CUTOFF, color="#4A5568", linestyle="--", linewidth=1, alpha=0.7)
    ax.axvline(-LFC_CUTOFF, color="#4A5568", linestyle="--", linewidth=1, alpha=0.7)

    # Extra x-axis padding so left/right labels (like CAMK2N1 and SLC2A3) never clip
    ax.set_xlim(sal_df["log2FoldChange"].min() - 1.0, sal_df["log2FoldChange"].max() + 0.9)
    ax.set_ylim(-0.4, sal_df["neg_log10_padj"].max() + 1.0)

    top_up = up.sort_values("padj").head(8)
    top_down = down.sort_values("padj").head(4)
    to_label = pd.concat([top_up, top_down])
    if "FKBP5" in up["Symbol"].values and "FKBP5" not in to_label["Symbol"].values:
        to_label = pd.concat([to_label, up[up["Symbol"] == "FKBP5"]])

    annotate_repelled(ax, to_label, "log2FoldChange", "neg_log10_padj", y_pad=0.65, x_shift=0.32)

    fig.suptitle(
        "Supraphysiological Androgen Overload (SAL vs. Control)\n"
        "Differential Gene Expression Volcano Plot (GSE162711)",
        fontsize=13, fontweight="bold", y=0.97,
    )
    ax.set_xlabel(r"$\log_2$ Fold Change (SAL / Control)", fontsize=11)
    ax.set_ylabel(r"$-\log_{10}(\mathrm{Adjusted\ } p\mathrm{-value})$", fontsize=11)
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, loc="upper left")
    ax.grid(True, linestyle=":", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0, 1, 0.91])
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"[*] Saved Volcano Plot to: {out_path}")


def plot_divergence(sal_df: pd.DataFrame, lal_df: pd.DataFrame, out_plot: str, out_csv: str):
    """Tweak A: Compares Low Physiological Dose (LAL) vs. Steroid Overload (SAL)."""
    merged = pd.merge(
        sal_df[["Symbol", "Gene_Name", "log2FoldChange", "padj"]],
        lal_df[["Symbol", "log2FoldChange", "padj"]],
        on="Symbol",
        suffixes=("_SAL", "_LAL"),
    )
    merged["Divergence_Score"] = merged["log2FoldChange_SAL"] - merged["log2FoldChange_LAL"]
    merged["Abs_Divergence"] = merged["Divergence_Score"].abs()
    merged = merged.sort_values("Abs_Divergence", ascending=False)
    merged.to_csv(out_csv, index=False)
    print(f"[*] Saved Divergence Table to: {out_csv}")

    sal_only = merged[(merged["padj_SAL"] < PADJ_CUTOFF) & (merged["log2FoldChange_SAL"].abs() >= LFC_CUTOFF)]
    background = merged.drop(sal_only.index)

    fig, ax = plt.subplots(figsize=(9.5, 7.2), dpi=300)

    ax.scatter(background["log2FoldChange_LAL"], background["log2FoldChange_SAL"],
               c="#CBD5E0", alpha=0.4, s=14, edgecolors="none", label="Unchanged / Shared Baseline")
    ax.scatter(sal_only["log2FoldChange_LAL"], sal_only["log2FoldChange_SAL"],
               c="#805AD5", alpha=0.85, s=30, edgecolors="white", linewidth=0.3,
               label=f"Supraphysiological-Only Dysregulation ({len(sal_only):,} genes)")

    lims = [
        min(merged["log2FoldChange_LAL"].min(), merged["log2FoldChange_SAL"].min()) - 0.5,
        max(merged["log2FoldChange_LAL"].max(), merged["log2FoldChange_SAL"].max()) + 0.5,
    ]
    ax.plot(lims, lims, "--", color="#4A5568", linewidth=1, alpha=0.7, label="Identity Line (SAL = LAL)")
    ax.axhline(0, color="#A0AEC0", linewidth=0.8, alpha=0.6)
    ax.axvline(0, color="#A0AEC0", linewidth=0.8, alpha=0.6)

    # Label top 8 divergent hits + FKBP5, staggered cleanly left & right
    top_div = sal_only.sort_values("Abs_Divergence", ascending=False).head(8)
    if "FKBP5" in sal_only["Symbol"].values and "FKBP5" not in top_div["Symbol"].values:
        top_div = pd.concat([top_div, sal_only[sal_only["Symbol"] == "FKBP5"]])

    annotate_repelled(ax, top_div, "log2FoldChange_LAL", "log2FoldChange_SAL", y_pad=0.42, x_shift=0.55)

    fig.suptitle(
        "Dose Divergence Analysis: Low Physiological (LAL) vs. Steroid Overload (SAL)\n"
        "Isolating Supraphysiological Off-Target Gene Hijacking",
        fontsize=12.5, fontweight="bold", y=0.97,
    )
    ax.set_xlabel(r"Low Androgen Dose ($\log_2$FC: LAL vs. Control)", fontsize=11)
    ax.set_ylabel(r"Supraphysiological Steroid Overload ($\log_2$FC: SAL vs. Control)", fontsize=11)
    # Place legend in the open lower-right quadrant so it never covers top genes
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, loc="lower right")
    ax.grid(True, linestyle=":", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0, 1, 0.91])
    plt.savefig(out_plot, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"[*] Saved Divergence Plot to: {out_plot}")
    return merged


def run_pathway_enrichment(sal_df: pd.DataFrame, out_plot: str, out_csv: str):
    """
    Queries Enrichr against MSigDB Hallmark (50 curated human pathways) and KEGG
    using direction-specific upregulated genes for sharper statistical power.
    """
    up_genes = sal_df[
        (sal_df["padj"] < PADJ_CUTOFF) & (sal_df["log2FoldChange"] >= LFC_CUTOFF)
    ]["Symbol"].tolist()

    print(f"[*] Running Hallmark + KEGG pathway enrichment on {len(up_genes)} upregulated genes...")
    enr = gp.enrichr(
        gene_list=up_genes,
        gene_sets=["MSigDB_Hallmark_2020", "KEGG_2021_Human"],
        organism="human",
        outdir=None,
    )

    res = enr.results.copy()
    res = res.sort_values("Adjusted P-value", ascending=True)
    res.to_csv(out_csv, index=False)
    print(f"[*] Saved full enrichment results to: {out_csv}")

    top_paths = res.head(12).copy()
    top_paths["neg_log10_padj"] = -np.log10(np.clip(top_paths["Adjusted P-value"], 1e-300, 1.0))
    top_paths["Source"] = top_paths["Gene_set"].map({
        "MSigDB_Hallmark_2020": "Hallmark",
        "KEGG_2021_Human": "KEGG",
    })
    top_paths["Label"] = top_paths["Term"] + " [" + top_paths["Source"] + "]"
    top_paths = top_paths.iloc[::-1]

    fig, ax = plt.subplots(figsize=(11, 6.5), dpi=300)
    colors = ["#2B6CB0" if src == "Hallmark" else "#319795" for src in top_paths["Source"]]
    bars = ax.barh(top_paths["Label"], top_paths["neg_log10_padj"], color=colors, alpha=0.9)

    sig_line = -np.log10(0.05)
    ax.axvline(sig_line, color="#E53E3E", linestyle="--", linewidth=1.2)

    max_x = max(top_paths["neg_log10_padj"].max(), sig_line)
    for bar, overlap in zip(bars, top_paths["Overlap"]):
        ax.text(
            bar.get_width() + max_x * 0.015,
            bar.get_y() + bar.get_height() / 2,
            f"{overlap} genes",
            va="center",
            fontsize=8.5,
            color="#2D3748",
        )

    legend_handles = [
        Patch(facecolor="#2B6CB0", label="MSigDB Hallmark"),
        Patch(facecolor="#319795", label="KEGG Pathway"),
        Line2D([0], [0], color="#E53E3E", linestyle="--", lw=1.2, label="padj = 0.05 threshold"),
    ]
    ax.legend(handles=legend_handles, loc="lower right", frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle(
        "Top Biological Pathways Activated by Supraphysiological Androgen (SAL)\n"
        "MSigDB Hallmark & KEGG Enrichment (Upregulated Genes, GSE162711)",
        fontsize=12.5, fontweight="bold", y=0.98,
    )
    ax.set_xlabel(r"$-\log_{10}(\mathrm{Adjusted\ } p\mathrm{-value})$", fontsize=11)
    ax.grid(True, axis="x", linestyle=":", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, max_x * 1.24)

    plt.tight_layout(rect=[0, 0, 1, 0.90])
    plt.savefig(out_plot, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"[*] Saved Pathway Enrichment Plot to: {out_plot}")

    print("\n" + "=" * 85)
    print("TOP 10 ACTIVATED PATHWAYS (MSigDB HALLMARK & KEGG)")
    print("=" * 85)
    cols = ["Gene_set", "Term", "Overlap", "Adjusted P-value", "Genes"]
    print(res[cols].head(10).to_string(index=False))


if __name__ == "__main__":
    sal_df = collapse_to_genes(os.path.join(RESULTS_DIR, "GSE162711_SAL_vs_Control.csv"))
    lal_df = collapse_to_genes(os.path.join(RESULTS_DIR, "GSE162711_LAL_vs_Control.csv"))

    print(f"[*] Collapsed to {len(sal_df):,} unique human genes for visualization & enrichment.")

    plot_volcano(sal_df, os.path.join(RESULTS_DIR, "01_volcano_SAL_vs_Control.png"))
    plot_divergence(
        sal_df,
        lal_df,
        os.path.join(RESULTS_DIR, "02_divergence_SAL_vs_LAL.png"),
        os.path.join(RESULTS_DIR, "GSE162711_divergence_table.csv"),
    )
    run_pathway_enrichment(
        sal_df,
        os.path.join(RESULTS_DIR, "03_pathway_enrichment.png"),
        os.path.join(RESULTS_DIR, "GSE162711_enriched_pathways.csv"),
    )
