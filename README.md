# CyanoGene

**Integrative transcriptomic prioritization of NfsR-associated genes in *Anabaena* PCC 7120**

Computational research portfolio by **Sana Tat** · December 2026

[Research report (PDF)](docs/CyanoGene_Research_Report.pdf) · [Methods and results](docs/REPORT.md) · [Candidate shortlist](results/candidate_shortlist.tsv) · [Data sources](docs/DATA_SOURCES.md)

## Overview

CyanoGene investigates which poorly characterized genes show reproducible-direction expression differences associated with NfsR deficiency and additional evidence from a nitrogen-deprivation time course and published FOX model rankings. It integrates processed RNA-seq counts, statistical modeling, functional annotation, protein database evidence and comparison with published machine-learning scores.

This is an exploratory computational portfolio, not a peer-reviewed publication or a new machine-learning model. It does not claim experimental validation, direct NfsR targets, or discovery of novel gene functions.

## Key findings

| Result | Observed value |
|---|---:|
| Input gene features | 6,147 |
| DESeq2 modeled features | 5,604 |
| Adjusted p < 0.05 | 318 |
| Adjusted p < 0.05 and absolute estimated log2FC >= 1 | 316 |
| Poorly annotated candidates | 81 |
| Priority A (descriptive) | 56 |
| Priority A with contextual nitrogen-deprivation response | 15 |
| Priority A context candidates in both FOX top deciles | 5 |

Five loci, **asr1405, alr2517, asl1262, alr4329 and alr3078**, were in the top decile of both FOX scoring variants among the 15 selected context-responsive candidates. The FOX ranking scores do not establish biological function or calibrated probabilities.

### Selected analysis figures

![Volcano plot from the completed DESeq2 run](figures/volcano.png)

*Differential expression, NfsR-deficient mutant versus wild type, both under combined-nitrogen deprivation. The absolute estimated effect-size threshold is descriptive.*

![VST PCA from the completed DESeq2 run](figures/vst_pca.png)

*Variance-stabilized expression PCA, four biological samples.*

[All analysis figures](figures/) · [Full scientific report](docs/CyanoGene_Research_Report.pdf)

## Workflow

```mermaid
flowchart TD
    A[GSE321668 processed counts] --> B[QC and exploratory PCA]
    B --> C[DESeq2 differential expression]
    C --> D[KEGG and RefSeq annotation]
    D --> E[Descriptive candidate ranking]
    F[GSE26633 time course] --> G[Contextual expression comparison]
    E --> G
    G --> H[UniProt and protein cross-references]
    H --> I[Comparison with published FOX rankings]
    J[Published FOX table] --> I
```

## Reproduce the analysis

The individual phases were executed on Linux Mint 22.3, Python 3.12, R 4.3.3 and DESeq2 1.42.0. The wrapper runs the same phase commands; a fresh end-to-end run of this packaged repository has not been independently verified. The original Python package versions are documented in `requirements-observed.txt`.

On Linux Mint / Ubuntu:

```bash
sudo apt update
sudo apt install -y python3-venv r-base r-bioc-deseq2
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash run_all.sh
```

The pipeline downloads public source data from NCBI, KEGG, Springer, UniProt and the FOX public repository. Network access is required; databases and upstream files can change. Some services may impose academic-use or other conditions; consult [data sources](docs/DATA_SOURCES.md). Keep the local source files and compare their SHA-256 hashes with `provenance/` for reproducibility. The generated `cyanogene*_results` directories and logs are intentionally ignored by Git.

For a quick local syntax check (no data downloads):

```bash
python -m compileall -q cyanogene_phase*.py
bash -n run_all.sh
Rscript -e 'invisible(parse(file="cyanogene_phase2.R"))'
```

## Repository layout

```text
cyanogene_phase1.py       # Download counts, QC, exploratory PCA
cyanogene_phase2.R        # DESeq2
cyanogene_phase3_v2.py    # Reference annotation and functional groups
cyanogene_phase4.py       # Candidate ranking
cyanogene_phase5.py       # Nitrogen-deprivation time course
cyanogene_phase6.py       # Protein database evidence
cyanogene_phase7.py       # Published FOX model comparison
run_all.sh               # Sequential execution, both FOX variants
figures/                 # Original plots from the completed run
docs/                    # Report, methods and source information
results/                 # Compact candidate shortlist
provenance/              # Run summaries and recorded hashes
```

## Scientific limitations

Two discovery biological replicates per group; one sample per time point in the context study; different perturbations and baselines; no direct replication of the NfsR contrast; FOX uses GSE26633, so its agreement is not independent validation. The pipeline uses processed counts rather than raw reads and does not establish direct regulation or nitrogen-fixation function. Missing annotation is not proof of novelty.

## Citation and data use

See [CITATION.cff](CITATION.cff) for the portfolio citation and [DATA_SOURCES.md](docs/DATA_SOURCES.md) for the original studies and data providers. No raw third-party data or full database exports are bundled. A code license has not yet been selected by the author; do not assume an open-source license or permission to redistribute external data. See [NOTICE.md](NOTICE.md).
