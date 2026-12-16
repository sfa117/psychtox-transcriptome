# PsychTox-Transcriptome

**A modular, drug-agnostic Python RNA-seq differential expression, dose-divergence, and LINCS L1000 drug-repurposing pipeline, applied to supraphysiological androgen overload.**

## Background & Motivation

Unregulated fitness supplements sold under "research use only" loopholes are not legally required to undergo pre-market analytical testing under DSHEA. Inspired by a documented federal adulteration case in which consumers unknowingly ingested pure anabolic steroids mislabeled as selective peptides/SARMs, resulting in severe insomnia, mania, and steroid-induced psychosis, this project models the transcriptional consequences of crossing from physiological androgen signaling into supraphysiological steroid overload.

Although showcased on human androgen dose-response data (**NCBI GEO: `GSE162711`**), the ingestion, modeling, divergence-scoring, and drug-connectivity modules are **compound-agnostic** and can benchmark any human RNA-seq perturbation study from NCBI GEO.

## Pipeline Architecture

```
NCBI GEO (FTP / SOFT metadata)
        |
01_fetch_and_inspect.py    Automated GEO metadata & FTP archive fetcher
        |
02_build_matrix.py         Merge 17 sample files -> 73,436 x 17 count matrix
        |
03_run_pydeseq2.py         Pre-filter to 12,065 active transcripts
                           PyDESeq2 multi-factor model (~cell_line + condition)
                           RefSeq -> gene symbol mapping via MyGene.info REST API
        |
04_visualize_and_pathways.py
                           Isoform collapsing to 10,643 unique genes
                           Volcano plot, dose-divergence scoring
                           Hallmark / KEGG pathway enrichment (gseapy / Enrichr)
        |
05_antidote_finder.py      Bidirectional LINCS L1000 connectivity screen
                           (5,400+ compounds: reversal candidates vs mimickers)
```

## Key Findings

### 1. A dose-threshold explosion

At low physiological androgen (LAL), **zero** transcripts passed significance (padj < 0.05, |log2FC| >= 1.0). At supraphysiological androgen (SAL), **262 transcripts** did, collapsing to **250 unique genes (199 up, 51 down)** out of 10,643 tested. Top hits include:

- **FKBP5** log2FC +2.82, padj 1.30e-09 (~7x up): HPA/glucocorticoid stress-axis gene with links to mania
- **SLC2A3 / GLUT3** log2FC +5.42, padj 4.24e-12 (~43x up): glucose transport
- **SAT1** +2.93 and **SMS** +2.86: polyamine metabolism
- **ACSL3** +2.54: lipid synthesis
- **MMP16** -2.32, padj 2.40e-09 (~5x down)

![Volcano plot, SAL vs Control](results/01_volcano_SAL_vs_Control.png)

### 2. Dose divergence

Divergence Score = log2FC_SAL - log2FC_LAL. The 250 significant genes stack vertically at LAL log2FC ~ 0, far off the y = x diagonal (labeled: EMP1, SLC2A3, ORM1, ORM2, NDRG1, ATP1A2, FKBP5), showing the supraphysiological signature is qualitatively new, not a scaled-up version of the physiological one.

![Dose divergence, SAL vs LAL](results/02_divergence_SAL_vs_LAL.png)

### 3. Pathway enrichment

Directional enrichment on the 199 upregulated genes (MSigDB Hallmark 2020 + KEGG 2021 Human, via gseapy/Enrichr):

- **Hallmark Androgen Response:** 29/100 genes, padj = 2.77e-33 (FKBP5, SAT1, NDRG1, ACSL3, MAF, SMS, PTPN21)
- Notch Signaling padj = 0.051; KRAS Signaling Up padj = 0.051
- TNF-alpha via NF-kB padj = 0.092 (SLC2A3, SAT1)
- Estrogen Response Early/Late padj = 0.092 (FKBP5)

![Pathway enrichment](results/03_pathway_enrichment.png)

### 4. LINCS L1000 antidote screen

The 199 up / 51 down signature was queried bidirectionally against the Enrichr LINCS_L1000_Chem_Pert_Consensus_Sigs library (5,400+ compounds). Reversal score = SAL-Up intersect Drug-Down plus SAL-Down intersect Drug-Up; same-direction matches are reported separately as mimickers (positive control). Top named reversal candidates, surfaced without any psychiatric priors:

- **Imipramine** (padj 2.29e-04, 17 genes; opposes SAT1, NDRG1, ATP1A2, HERC5, SOCS2)
- **Ro-04-5595** (padj 2.29e-04, 16 genes; NR2B NMDA antagonist; ORM1, ATP1A2, SAT1)
- **Fluperlapine** (padj 3.44e-04, 15 genes; atypical antipsychotic opposing FKBP5, SAT1, EMP1, HERC5)
- **Carteolol** (padj 3.44e-04, 14 genes; beta-blocker; SAT1, SMS, NDRG1, ATP1A2, MAF)

![Antidote candidates vs mimickers](results/04_antidote_vs_mimicker.png)

## Methodological Limitations

- **In-vitro proxy:** C42/LNCaP prostate cell lines, not CNS neurons; neuropsychiatric interpretation is hypothesis-generating only.
- **ADMET/toxicity filtering needed:** top raw hits include known toxins (Antimycin-A, Trichloroethylene) that a safety/BBB filter would remove.
- **LINCS consensus averaging:** signatures average mostly androgen-receptor-negative cell lines, so downstream metabolic/epigenetic stress genes dominate the connectivity signal.
- **Data hygiene:** 17 unbalanced samples (missing `LNCAP_AKTI_LAL_rep1`); an upstream filename typo (ATKI vs AKTI) is reconciled via SOFT metadata parsing.

## Tech Stack

Python 3.12, PyDESeq2, pandas, NumPy; GEOparse, MyGene.info REST API, gseapy (Enrichr, Hallmark, KEGG, LINCS L1000); matplotlib, seaborn.

## Quickstart

```bash
git clone https://github.com/sfa117/psychtox-transcriptome.git
cd psychtox-transcriptome
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
python3 01_fetch_and_inspect.py
python3 02_build_matrix.py
python3 03_run_pydeseq2.py
python3 04_visualize_and_pathways.py
python3 05_antidote_finder.py
```

All generated CSV tables and 300-DPI figures are saved automatically into `results/`.
