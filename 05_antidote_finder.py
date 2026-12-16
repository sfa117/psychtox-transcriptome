import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import gseapy as gp

RESULTS_DIR = "results"
INPUT_CSV = os.path.join(RESULTS_DIR, "GSE162711_SAL_vs_Control.csv")
LINCS_LIBRARY = "LINCS_L1000_Chem_Pert_Consensus_Sigs"
PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0


def load_directional_genes(csv_path: str):
    """
    Loads PyDESeq2 results, collapses transcript isoforms to unique human Gene Symbols,
    and splits significant hits into Upregulated and Downregulated gene lists.
    """
    df = pd.read_csv(csv_path)
    df = df.dropna(subset=["Symbol", "log2FoldChange", "padj"]).copy()
    df = df.sort_values("padj", ascending=True).drop_duplicates(subset=["Symbol"], keep="first")

    up_genes = (
        df[(df["padj"] < PADJ_CUTOFF) & (df["log2FoldChange"] >= LFC_CUTOFF)]["Symbol"]
        .astype(str).str.strip().str.upper().tolist()
    )
    down_genes = (
        df[(df["padj"] < PADJ_CUTOFF) & (df["log2FoldChange"] <= -LFC_CUTOFF)]["Symbol"]
        .astype(str).str.strip().str.upper().tolist()
    )
    return up_genes, down_genes


def parse_lincs_term(term: str):
    """Splits Enrichr LINCS consensus term (e.g., 'Bicalutamide Down') into (Compound, Direction)."""
    match = re.match(r"^(.*?)\s+(Up|Down)$", str(term).strip(), flags=re.IGNORECASE)
    if match:
        return match.group(1).strip(), match.group(2).capitalize()
    return str(term).strip(), "Unknown"


def query_lincs(gene_list: list, label: str) -> pd.DataFrame:
    """Queries Enrichr against the LINCS L1000 Chemical Perturbation Consensus library."""
    print(f"[*] Querying {LINCS_LIBRARY} with {len(gene_list)} {label} genes...")
    enr = gp.enrichr(
        gene_list=gene_list,
        gene_sets=[LINCS_LIBRARY],
        organism="human",
        outdir=None,
    )
    res = enr.results.copy()
    parsed = res["Term"].apply(parse_lincs_term)
    res["Compound"] = [p[0] for p in parsed]
    res["Direction"] = [p[1] for p in parsed]
    res["neg_log10_padj"] = -np.log10(np.clip(res["Adjusted P-value"], 1e-300, 1.0))
    return res


def merge_bidirectional(arm_up: pd.DataFrame, arm_down: pd.DataFrame, score_col: str) -> pd.DataFrame:
    """Combines enrichment from the SAL-Up arm and SAL-Down arm into a Bidirectional Score."""
    keep_cols = ["Compound", "Overlap", "Adjusted P-value", "Combined Score", "neg_log10_padj", "Genes"]

    a1 = arm_up[keep_cols].sort_values("Adjusted P-value").drop_duplicates("Compound")
    a2 = arm_down[keep_cols].sort_values("Adjusted P-value").drop_duplicates("Compound")

    merged = pd.merge(a1, a2, on="Compound", how="outer", suffixes=("_UpArm", "_DownArm"))

    merged["neg_log10_padj_UpArm"] = merged["neg_log10_padj_UpArm"].fillna(0.0)
    merged["neg_log10_padj_DownArm"] = merged["neg_log10_padj_DownArm"].fillna(0.0)
    merged["Adjusted P-value_UpArm"] = merged["Adjusted P-value_UpArm"].fillna(1.0)
    merged["Adjusted P-value_DownArm"] = merged["Adjusted P-value_DownArm"].fillna(1.0)
    merged["Combined Score_UpArm"] = merged["Combined Score_UpArm"].fillna(0.0)
    merged["Combined Score_DownArm"] = merged["Combined Score_DownArm"].fillna(0.0)
    merged["Overlap_UpArm"] = merged["Overlap_UpArm"].fillna("0/0")
    merged["Overlap_DownArm"] = merged["Overlap_DownArm"].fillna("0/0")
    merged["Genes_UpArm"] = merged["Genes_UpArm"].fillna("")
    merged["Genes_DownArm"] = merged["Genes_DownArm"].fillna("")

    merged[score_col] = merged["neg_log10_padj_UpArm"] + merged["neg_log10_padj_DownArm"]
    merged["Total_Combined_Score"] = merged["Combined Score_UpArm"] + merged["Combined Score_DownArm"]
    merged["Best_padj"] = np.minimum(merged["Adjusted P-value_UpArm"], merged["Adjusted P-value_DownArm"])

    def count_hits(row):
        g1 = [g for g in str(row["Genes_UpArm"]).split(";") if g]
        g2 = [g for g in str(row["Genes_DownArm"]).split(";") if g]
        return len(set(g1 + g2))

    merged["Total_Genes_Hit"] = merged.apply(count_hits, axis=1)

    # Filter out unannotated high-throughput library serial codes (e.g., BRD-K..., SA-440968, L-2167, KU-C103904N)
    merged["Is_Named_Drug"] = ~merged["Compound"].str.contains(
        r"^(?:BRD-|LSM-|NCGC|MLS|CHEMBL|STOCK|ZINC|[A-Z]{1,3}-[A-Z]?\d)",
        case=True,
        regex=True,
        na=False,
    )

    return merged


def plot_antidotes_and_mimickers(rev_df: pd.DataFrame, mim_df: pd.DataFrame, out_path: str):
    """Generates a clean side-by-side bar chart with a shared header legend (no text overlap)."""
    rev_named = rev_df[rev_df["Is_Named_Drug"]].head(10)
    if len(rev_named) < 5:
        rev_named = rev_df.head(10)

    mim_named = mim_df[mim_df["Is_Named_Drug"]].head(10)
    if len(mim_named) < 5:
        mim_named = mim_df.head(10)

    rev_plot = rev_named.iloc[::-1]
    mim_plot = mim_named.iloc[::-1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.8), dpi=300)
    sig_line = -np.log10(0.05)

    # --- Panel 1: Reversal Candidates (Antidotes) ---
    bars1 = ax1.barh(rev_plot["Compound"], rev_plot["Reversal_Score"], color="#2B6CB0", alpha=0.9)
    ax1.axvline(sig_line, color="#E53E3E", linestyle="--", linewidth=1.2)
    max_x1 = max(rev_plot["Reversal_Score"].max(), sig_line)
    for bar, n_genes in zip(bars1, rev_plot["Total_Genes_Hit"]):
        ax1.text(
            bar.get_width() + max_x1 * 0.02,
            bar.get_y() + bar.get_height() / 2,
            f"{n_genes} genes",
            va="center",
            fontsize=8.5,
            color="#2D3748",
        )
    ax1.set_title("Top Candidate Reversal Drugs ('Antidotes')\nOpposes Steroid-Overload Gene Signature",
                  fontsize=11.5, fontweight="bold", pad=10, color="#1A365D")
    ax1.set_xlabel(r"Bidirectional Reversal Score ($-\log_{10} p_{\mathrm{adj}}$)", fontsize=10.5)
    ax1.set_xlim(0, max_x1 * 1.25)
    ax1.grid(True, axis="x", linestyle=":", alpha=0.4)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel 2: Signature Mimickers (Positive Control) ---
    bars2 = ax2.barh(mim_plot["Compound"], mim_plot["Mimicker_Score"], color="#D9483B", alpha=0.88)
    ax2.axvline(sig_line, color="#E53E3E", linestyle="--", linewidth=1.2)
    max_x2 = max(mim_plot["Mimicker_Score"].max(), sig_line)
    for bar, n_genes in zip(bars2, mim_plot["Total_Genes_Hit"]):
        ax2.text(
            bar.get_width() + max_x2 * 0.02,
            bar.get_y() + bar.get_height() / 2,
            f"{n_genes} genes",
            va="center",
            fontsize=8.5,
            color="#2D3748",
        )
    ax2.set_title("Top Signature Mimickers (Positive Control)\nMirrors Steroid-Overload Gene Signature",
                  fontsize=11.5, fontweight="bold", pad=10, color="#742A2A")
    ax2.set_xlabel(r"Bidirectional Mimicker Score ($-\log_{10} p_{\mathrm{adj}}$)", fontsize=10.5)
    ax2.set_xlim(0, max_x2 * 1.25)
    ax2.grid(True, axis="x", linestyle=":", alpha=0.4)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Shared legend positioned cleanly between the main title and the two panels
    legend_handles = [
        Patch(facecolor="#2B6CB0", label="Reversal Candidate (Opposes Signature)"),
        Patch(facecolor="#D9483B", label="Signature Mimicker (Mirrors Signature)"),
        Line2D([0], [0], color="#E53E3E", linestyle="--", lw=1.2, label="padj = 0.05 threshold"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.90),
        ncol=3,
        frameon=True,
        facecolor="white",
        framealpha=0.95,
        fontsize=9.5,
    )

    fig.suptitle(
        "LINCS L1000 Drug Connectivity Analysis: Supraphysiological Androgen Overload (GSE162711)\n"
        "Automated Drug-Reversal Screening vs. Signature Mimicker Validation",
        fontsize=13, fontweight="bold", y=0.99,
    )

    plt.tight_layout(rect=[0, 0, 1, 0.84])
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"[*] Saved Drug Connectivity Plot to: {out_path}")


if __name__ == "__main__":
    up_genes, down_genes = load_directional_genes(INPUT_CSV)
    print(f"[*] Loaded signature: {len(up_genes)} Upregulated | {len(down_genes)} Downregulated unique genes.")

    up_res = query_lincs(up_genes, "SAL-Upregulated")
    down_res = query_lincs(down_genes, "SAL-Downregulated")

    rev_raw = merge_bidirectional(
        up_res[up_res["Direction"] == "Down"],
        down_res[down_res["Direction"] == "Up"],
        score_col="Reversal_Score",
    )
    mim_raw = merge_bidirectional(
        up_res[up_res["Direction"] == "Up"],
        down_res[down_res["Direction"] == "Down"],
        score_col="Mimicker_Score",
    )

    mim_lookup = mim_raw.set_index("Compound")["Mimicker_Score"].to_dict()
    rev_lookup = rev_raw.set_index("Compound")["Reversal_Score"].to_dict()

    rev_raw["Opposite_Mimicker_Score"] = rev_raw["Compound"].map(mim_lookup).fillna(0.0)
    rev_raw["Net_Reversal_Score"] = rev_raw["Reversal_Score"] - rev_raw["Opposite_Mimicker_Score"]

    mim_raw["Opposite_Reversal_Score"] = mim_raw["Compound"].map(rev_lookup).fillna(0.0)
    mim_raw["Net_Mimicker_Score"] = mim_raw["Mimicker_Score"] - mim_raw["Opposite_Reversal_Score"]

    rev_final = (
        rev_raw[rev_raw["Net_Reversal_Score"] > 0]
        .sort_values(["Reversal_Score", "Total_Combined_Score"], ascending=False)
        .reset_index(drop=True)
    )
    mim_final = (
        mim_raw[mim_raw["Net_Mimicker_Score"] > 0]
        .sort_values(["Mimicker_Score", "Total_Combined_Score"], ascending=False)
        .reset_index(drop=True)
    )

    rev_csv = os.path.join(RESULTS_DIR, "GSE162711_antidote_candidates.csv")
    mim_csv = os.path.join(RESULTS_DIR, "GSE162711_mimicker_compounds.csv")
    rev_final.to_csv(rev_csv, index=False)
    mim_final.to_csv(mim_csv, index=False)
    print(f"[*] Saved full Reversal Candidates table to: {rev_csv}")
    print(f"[*] Saved full Mimicker Compounds table to:  {mim_csv}")

    plot_path = os.path.join(RESULTS_DIR, "04_antidote_vs_mimicker.png")
    plot_antidotes_and_mimickers(rev_final, mim_final, plot_path)

    print("\n" + "=" * 95)
    print("TOP 10 NAMED CANDIDATE REVERSAL DRUGS ('ANTIDOTES' — OPPOSES STEROID OVERLOAD)")
    print("=" * 95)
    rev_cols = ["Compound", "Reversal_Score", "Best_padj", "Total_Genes_Hit", "Genes_UpArm"]
    print(rev_final[rev_final["Is_Named_Drug"]][rev_cols].head(10).to_string(index=False))

    print("\n" + "=" * 95)
    print("TOP 10 NAMED SIGNATURE MIMICKERS (POSITIVE CONTROL — MIRRORS STEROID OVERLOAD)")
    print("=" * 95)
    mim_cols = ["Compound", "Mimicker_Score", "Best_padj", "Total_Genes_Hit", "Genes_UpArm"]
    print(mim_final[mim_final["Is_Named_Drug"]][mim_cols].head(10).to_string(index=False))
