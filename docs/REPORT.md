# CyanoGene
## Integrative transcriptomic prioritization of NfsR-associated genes in *Anabaena* PCC 7120

**Sana Tat — Computational research portfolio | December 2026**

### Abstract
This exploratory computational project reanalyzed a public RNA-seq dataset comparing an NfsR-deficient mutant with wild-type *Anabaena* PCC 7120 after combined-nitrogen deprivation (GSE321668). Following count filtering, 5,604 of 6,147 input features were modeled using DESeq2. Of 318 genes with adjusted p-values below 0.05, 316 also exhibited an absolute estimated log2 fold change of at least one. Functional annotation and replicate-level descriptive ranking identified 81 poorly characterized candidates, including 56 high-priority candidates. A separate nitrogen-deprivation time course (GSE26633) provided contextual expression evidence for 27 candidates, including 15 high-priority candidates. All 81 candidates mapped uniquely to UniProt records; 73 had InterPro or Pfam cross-references. All 15 context-responsive high-priority candidates matched a published FOX model table, and five were in the top decile under both position-aware and position-free scoring. The workflow generates testable hypotheses rather than identifying confirmed direct targets or novel nitrogen-fixation genes.

### 1. Research question
Which poorly characterized genes show consistent expression differences associated with NfsR deletion, and which have supporting nitrogen-deprivation expression patterns and published functional-ranking evidence?

### 2. Data and methods
- **Discovery:** GEO GSE321668, two wild-type and two mutant biological replicates, 24 h after combined-nitrogen deprivation. Input: author-supplied gene-count table, not raw sequencing reads. Exploratory QC: library sizes, detected features, log2(CPM+1), Pearson correlations and PCA.
- **Differential expression:** DESeq2 1.42.0, design `~condition`, mutant versus wild type. Retain features with at least 10 counts in at least two samples; estimate size factors and dispersions, fit negative-binomial models and obtain BH-adjusted p-values. Candidate criterion: adjusted p-value <0.05 and absolute estimated log2 fold change >=1. This is a descriptive effect-size filter, not a formal minimum-effect hypothesis test.
- **Annotation:** compare RefSeq and KEGG locus mapping; select KEGG `ana` because it achieves higher unique mapping coverage. Keyword-based functional groups are descriptive and overlapping, not pathway enrichment tests.
- **Candidate ranking:** prioritize poorly annotated genes using direction agreement across four cross-group sample pairs, effect size and uncertainty; rank within tier by FDR and weakest directional pair. Pairwise comparisons are dependent and reuse discovery samples.
- **Context:** extract chromosome RPKM from GSE26633 publication supplement at 0, 6, 12 and 21 h. The four selected columns matched eight published anchor values per time point. Define late response using |log2((RPKM21+0.5)/(RPKM0+0.5))| >=1 and maximum endpoint RPKM >=2. No inferential test: one sample per time point.
- **Protein evidence:** exact ordered locus tags in UniProt taxon 103690, release 2026_04 (4 November 2026); retrieve sequences and existing family/domain cross-references. No new domain prediction or structure prediction was performed.
- **Published comparison:** match legacy identifiers to `Annotation` in the FOX public app table, compare `prob_ensemble_with_position` and `prob_ensemble_mean_no_position`; calculate descending rank and within-table percentile from usable unique loci. No machine-learning model was trained in this project.

### 3. Results
| Metric | Observed result |
|---|---:|
| Input genes | 6,147 |
| Discovery genes modeled | 5,604 |
| FDR <0.05 | 318 |
| FDR <0.05 and absolute estimated log2FC >=1 | 316 (142 up, 174 down) |
| KEGG unique matches | 5,447 / 5,604 (97.2%) |
| Mapped differential candidates | 309 / 316 |
| Poorly characterized candidates | 81 |
| High-priority tier A | 56 |
| Tier B | 25 |
| Context dataset matches | 65 / 81 |
| Context-responsive candidates | 27 (20 late induced, 7 late repressed) |
| Context-responsive tier A | 15 (12 same direction, 3 opposite) |
| Unique UniProt mapping / valid sequences | 81 / 81 |
| Existing InterPro or Pfam links | 73 / 81 |
| FOX matches, all candidates | 58 / 81 |
| FOX matches, context-responsive tier A | 15 / 15 |
| Top decile, position-aware / position-free | 5 / 15; 6 / 15 |
| Top decile under both models | 5 / 15 |

Within-group Pearson correlations were 0.9540 (WT) and 0.9548 (mutant). The first two exploratory PCs explained 85.24% of variance; the first two VST PCs explained 84.303%. Library counts ranged from 2,913,724 to 9,817,233. The largest descriptive module response was light harvesting: 23 of 58 modeled members met the down-regulation candidate criteria. Several nitrogenase genes had large negative estimated effects but did not pass FDR <0.05 in this reanalysis. This does not establish absence of an effect.

### 4. Shortlist and interpretation
All five genes below fell in the top decile of both FOX scoring variants. The sixth gene, all0935, was in the top decile only without position. Scores and ranks are relative to the public table, not calibrated probabilities.

| Locus | NfsR mutant log2FC | Nitrogen deprivation log2 ratio, 21h | FOX rank with position | FOX rank without position | Interpretation |
|---|---:|---:|---:|---:|---|
| asr1405 | -2.257 | +2.793 | 59 | 52 | Opposite direction; highest FOX rank of selected candidates |
| alr2517 | -2.585 | +2.903 | 141 | 126 | Opposite direction; no returned InterPro/Pfam link; previously reported in transcriptional studies |
| asl1262 | +1.602 | +2.057 | 272 | 166 | Same direction; no returned InterPro/Pfam link |
| alr4329 | +1.276 | +1.187 | 183 | 243 | Same direction; annotated anti-sigma factor antagonist, not an entirely uncharacterized protein |
| alr3078 | -2.427 | +2.652 | 364 | 252 | Opposite direction; existing protein family links |
| all0935 | +1.544 | +1.140 | 553 | 318 | Same direction; top decile only without position |

The opposite-direction patterns motivate questions about whether the mutant fails to mount part of the normal nitrogen-deprivation response. This is a hypothesis, not a direct-target or mechanistic conclusion. The two contrasts have different baselines, and differences may reflect heterocyst differentiation state or other indirect effects.

### 5. Limitations and next steps
Two discovery replicates per group limit inference; the separate time course has no replicate-based inference and lacks an NfsR perturbation. FOX incorporated GSE26633, so agreement with FOX is not independent validation. The public FOX table is a subset and unmatched candidates cannot be classified as novel. No returned domain cross-reference is not evidence of a novel protein. The workflow uses processed gene counts and does not establish raw-read QC, alignments, causal regulation, nitrogen-fixation phenotypes, or experimental validation. The next computational step would be a separately replicated perturbation dataset, broader literature curation and sensitivity analyses. Any biological follow-up requires appropriate experimental validation.

### 6. Reproducibility and sources
Scripts and explicit command-line arguments are provided in this portfolio. The numerical results were checked against the completed local run. Original analysis figures are included in the repository, and a PDF report with selected figures is available in `docs/`. Full third-party input caches and detailed derived tables are intentionally not redistributed. No journal publication or experimental discovery is claimed.

1. NCBI GEO, [GSE321668](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE321668). Discovery data; see associated publication and sample metadata.
2. Flaherty et al. (2011). Directional RNA deep sequencing sheds new light on the transcriptional response of *Anabaena* sp. strain PCC 7120 to combined-nitrogen deprivation. *BMC Genomics*, 12, 332. [DOI](https://doi.org/10.1186/1471-2164-12-332); [GSE26633](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26633).
3. Predicting FOX gene candidates for oxic nitrogen fixation using multi-omic machine learning and comparative bioinformatics (2026). *Scientific Reports*. [DOI](https://doi.org/10.1038/s41598-026-41873-w); [public comparison table](https://github.com/jamesyoung93/FoxGenesApp).
4. Love, Huber and Anders (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. [DOI](https://doi.org/10.1186/s13059-014-0550-8).
5. [KEGG organism ana](https://www.kegg.jp/kegg-bin/show_organism?org=ana); [UniProt taxon 103690](https://www.uniprot.org/taxonomy/103690).
