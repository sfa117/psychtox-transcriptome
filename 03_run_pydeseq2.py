import os
import requests
import urllib3
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)


def parse_sample_metadata(sample_names):
    """Builds the sample metadata table (cell_line and condition) from column names."""
    records = []
    for name in sample_names:
        cell_line = "C42" if name.startswith("C42") else "LNCAP"
        if "_SAL_" in name:
            condition = "SAL"
        elif "_LAL_" in name:
            condition = "LAL"
        else:
            condition = "Control"
        records.append({
            "sample": name,
            "cell_line": cell_line,
            "condition": condition,
        })
    return pd.DataFrame(records).set_index("sample")


def map_refseq_to_symbols(transcript_ids, cache_path="data/refseq_to_symbol.csv"):
    """
    Translates NCBI RefSeq IDs (e.g., NM_000019) into human Gene Symbols and names
    using the MyGene.info REST API, caching the result locally.
    """
    if os.path.exists(cache_path):
        print(f"[*] Loading cached gene symbol map from {cache_path}...")
        cached_df = pd.read_csv(cache_path, index_col="Transcript_ID")
        missing = [tid for tid in transcript_ids if tid not in cached_df.index]
        if not missing:
            return cached_df

    print(f"[*] Translating {len(transcript_ids):,} RefSeq IDs to Human Gene Symbols via MyGene.info...")
    mapping = {}
    batch_size = 1000
    total_batches = (len(transcript_ids) + batch_size - 1) // batch_size

    for i in range(0, len(transcript_ids), batch_size):
        batch = list(transcript_ids[i : i + batch_size])
        batch_num = (i // batch_size) + 1
        print(f"    -> Batch {batch_num}/{total_batches}...", end="\r")

        payload = {
            "q": batch,
            "scopes": "refseq",
            "fields": "symbol,name",
            "species": "human",
        }
        resp = requests.post(
            "https://mygene.info/v3/query",
            json=payload,
            verify=False,
            timeout=60,
        )
        resp.raise_for_status()

        for item in resp.json():
            query_id = item.get("query")
            if query_id and query_id not in mapping and "symbol" in item:
                mapping[query_id] = {
                    "Symbol": item.get("symbol", ""),
                    "Gene_Name": item.get("name", ""),
                }

    print()  # newline after progress indicator
    map_df = pd.DataFrame.from_dict(mapping, orient="index")
    map_df.index.name = "Transcript_ID"
    map_df.to_csv(cache_path)
    print(f"[*] Cached {len(map_df):,} mapped gene symbols to {cache_path}")
    return map_df


def run_differential_expression(
    counts_path="data/GSE162711_master_counts.csv",
    results_dir="results",
):
    os.makedirs(results_dir, exist_ok=True)

    # 1. Load master count matrix (Transcripts x Samples)
    print(f"[*] Loading master count matrix from {counts_path}...")
    counts = pd.read_csv(counts_path, index_col=0).astype(int)
    if counts.index.duplicated().any():
        counts = counts.groupby(level=0).sum()

    # 2. Pre-filter silent/ultra-low transcripts (>= 10 reads in at least 2 samples)
    before_n = counts.shape[0]
    keep_mask = (counts >= 10).sum(axis=1) >= 2
    counts_filtered = counts.loc[keep_mask]
    print(f"[*] Filtered transcripts: {before_n:,} -> {counts_filtered.shape[0]:,} active transcripts kept.")

    # 3. Transpose for PyDESeq2 (PyDESeq2 requires Samples as rows, Transcripts as columns)
    counts_T = counts_filtered.T
    metadata = parse_sample_metadata(counts_T.index)

    print("\n[*] Experimental Design Metadata:")
    print(metadata.to_string())

    # 4. Fit multi-factor PyDESeq2 model (~cell_line + condition)
    print("\n[*] Fitting PyDESeq2 negative binomial model (this takes ~15-30 seconds)...")
    inference = DefaultInference(n_cpus=4)
    dds = DeseqDataSet(
        counts=counts_T,
        metadata=metadata,
        design="~cell_line + condition",
        refit_cooks=True,
        inference=inference,
        quiet=True,
    )
    dds.deseq2()
    print("[*] Model fit complete! Extracting statistical contrasts...")

    # 5. Fetch RefSeq -> Human Gene Symbol lookup table for all active transcripts
    symbol_map = map_refseq_to_symbols(counts_filtered.index.tolist())

    # 6. Extract BOTH contrasts from the same fitted model
    contrasts = {
        "SAL_vs_Control": ["condition", "SAL", "Control"],
        "LAL_vs_Control": ["condition", "LAL", "Control"],
    }

    summary_tables = {}
    for label, contrast in contrasts.items():
        print(f"\n[*] Running Wald test for: {label}...")
        stat_res = DeseqStats(dds, contrast=contrast, inference=inference, quiet=True)
        stat_res.summary()

        res_df = stat_res.results_df.copy()
        res_df.index.name = "Transcript_ID"

        # Attach readable Gene Symbols and full descriptions
        res_df = symbol_map.join(res_df, how="right")
        res_df = res_df.sort_values(by="padj", ascending=True)

        out_path = os.path.join(results_dir, f"GSE162711_{label}.csv")
        res_df.to_csv(out_path)
        print(f"[*] Saved full results to: {out_path}")
        summary_tables[label] = res_df

    return summary_tables


if __name__ == "__main__":
    results = run_differential_expression()

    print("\n" + "=" * 75)
    print("DIFFERENTIAL EXPRESSION SUMMARY (padj < 0.05 & |log2FoldChange| >= 1.0)")
    print("=" * 75)

    for label, df in results.items():
        sig = df[(df["padj"] < 0.05) & (df["log2FoldChange"].abs() >= 1.0)]
        up = sig[sig["log2FoldChange"] > 0]
        down = sig[sig["log2FoldChange"] < 0]
        print(
            f"  {label:<16} | Total Significant: {len(sig):>5,}  "
            f"(Upregulated: {len(up):>4,} | Downregulated: {len(down):>4,})"
        )

    print("\n" + "=" * 75)
    print("TOP 15 GENES ALTERED BY SUPRAPHYSIOLOGICAL ANDROGEN (SAL vs. Control)")
    print("=" * 75)
    sal_df = results["SAL_vs_Control"].dropna(subset=["Symbol", "padj"])
    top_sal = sal_df[sal_df["log2FoldChange"].abs() >= 1.0].head(15)
    cols_to_show = ["Symbol", "baseMean", "log2FoldChange", "padj", "Gene_Name"]
    print(top_sal[cols_to_show].to_string())
