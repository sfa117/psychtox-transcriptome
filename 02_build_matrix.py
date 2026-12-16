import os
import pandas as pd
import GEOparse

def build_master_matrix(gse_id: str, data_dir: str = "data"):
    """
    Reads locally cached GEO metadata and merges all individual sample
    count files (.txt.gz) into one master count matrix CSV.
    """
    soft_path = os.path.join(data_dir, f"{gse_id}_family.soft.gz")
    print(f"[*] Loading local metadata from {soft_path}...")
    gse = GEOparse.get_GEO(filepath=soft_path, silent=True)

    # Map GSM IDs (e.g., GSM4957751) to human-readable titles (e.g., C42_AKTI_rep1)
    sample_map = {
        gsm_name: gsm.metadata.get("title", [gsm_name])[0]
        for gsm_name, gsm in gse.gsms.items()
    }

    print("[*] Merging individual sample count files...")
    series_list = []
    all_files = os.listdir(data_dir)

    for gsm_id, title in sample_map.items():
        match = next((f for f in all_files if f.startswith(gsm_id) and f.endswith(".txt.gz")), None)
        if match:
            file_path = os.path.join(data_dir, match)
            df_sample = pd.read_csv(
                file_path,
                compression="gzip",
                sep="\t",
                header=None,
                index_col=0
            )
            series = df_sample.iloc[:, 0]
            series.name = title
            series_list.append(series)

    # Combine all columns, replace missing counts with 0, and enforce integers for PyDESeq2
    master_counts = pd.concat(series_list, axis=1).fillna(0).astype(int)
    master_counts.index.name = "Transcript_ID"

    # Save master matrix to CSV for the PyDESeq2 step
    output_path = os.path.join(data_dir, f"{gse_id}_master_counts.csv")
    master_counts.to_csv(output_path)
    print(f"[*] Saved master count matrix to: {output_path}")

    return master_counts

if __name__ == "__main__":
    master_counts = build_master_matrix("GSE162711")

    print("\n" + "=" * 65)
    print(f"MASTER COUNT MATRIX READY: {master_counts.shape[0]:,} transcripts x {master_counts.shape[1]} samples")
    print("=" * 65)
    print("\nColumns (Samples):")
    for col in master_counts.columns:
        print(f"  - {col}")

    print("\nPreview (First 10 rows, first 6 columns):")
    print(master_counts.iloc[:10, :6].to_string())
