import os
import ssl
import tarfile
import urllib3
import requests
import pandas as pd
import GEOparse

ssl._create_default_https_context = ssl._create_unverified_context
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

HEADERS = {
    "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) BioinformaticsStudent/2.0"
}

def fetch_ncbi_rnaseq(gse_id: str, data_dir: str = "data"):
    """
    Robust fetcher: Automatically discovers and downloads the author-uploaded 
    supplementary count matrix from NCBI GEO for any GSE study.
    """
    os.makedirs(data_dir, exist_ok=True)
    
    # 1. Fetch metadata using GEOparse to get sample titles and supplement file names
    print(f"[*] Querying NCBI GEO metadata for {gse_id}...")
    gse = GEOparse.get_GEO(geo=gse_id, destdir=data_dir, silent=True)
    
    # Extract sample title mapping (GSM ID -> Treatment Title like DMSO vs SAL)
    sample_map = {}
    for gsm_name, gsm in gse.gsms.items():
        sample_map[gsm_name] = gsm.metadata.get("title", [gsm_name])[0]

    # 2. Construct direct FTP URL for supplementary files
    prefix = gse_id[:-3] + "nnn"
    suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse_id}/suppl/"
    
    tar_filename = f"{gse_id}_RAW.tar"
    tar_path = os.path.join(data_dir, tar_filename)
    
    if not os.path.exists(tar_path):
        print(f"[*] Downloading supplementary archive for {gse_id} from NCBI FTP...")
        tar_url = f"{suppl_url}{tar_filename}"
        
        response = requests.get(tar_url, headers=HEADERS, stream=True, verify=False, timeout=60)
        if response.status_code == 200:
            with open(tar_path, "wb") as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
            print("[*] Extracting raw files...")
            with tarfile.open(tar_path, "r") as tar:
                tar.extractall(path=data_dir)
        else:
            raise RuntimeError(f"Could not automatically locate supplementary archive for {gse_id} at {tar_url}.")

    # 3. Locate the extracted count matrix inside the data folder
    extracted_files = os.listdir(data_dir)
    print(f"[*] Files found in data directory: {extracted_files}")
    
    count_file = next((f for f in extracted_files if f.endswith(('.txt', '.tsv', '.csv', '.txt.gz', '.tsv.gz'))), None)
    if not count_file:
        raise FileNotFoundError("Could not find an unzipped count matrix in the extracted files.")
        
    full_count_path = os.path.join(data_dir, count_file)
    print(f"[*] Parsing count matrix: {count_file}")
    
    sep = "\t" if count_file.endswith(('.tsv', '.txt', '.txt.gz', '.tsv.gz')) else ","
    counts_df = pd.read_csv(full_count_path, sep=sep, index_col=0)
    
    return counts_df, sample_map

if __name__ == "__main__":
    TARGET_GSE = "GSE162711"
    
    counts_df, sample_map = fetch_ncbi_rnaseq(TARGET_GSE)
    
    print("\n" + "="*65)
    print(f"EXPERIMENTAL SAMPLES FOUND IN {TARGET_GSE}:")
    print("="*65)
    for gsm_id, title in sample_map.items():
        print(f"  {gsm_id}  -->  {title}")
        
    print("\n" + "="*65)
    print("PREVIEW: RAW COUNT MATRIX (First 5 Rows & Columns)")
    print("="*65)
    print(counts_df.iloc[:5, :6].to_string())
