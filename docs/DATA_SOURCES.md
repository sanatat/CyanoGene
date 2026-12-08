# Data sources and provenance

| Resource | Role | Reference |
|---|---|---|
| GEO GSE321668 | Discovery processed counts | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE321668) |
| NCBI RefSeq GCF_000009705.1 | Reference annotation | [NCBI assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000009705.1/) |
| KEGG ana | Functional annotation | [KEGG organism](https://www.kegg.jp/kegg-bin/show_organism?org=ana) |
| GEO GSE26633 / article supplement | Context time course | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26633), [Flaherty et al., 2011](https://doi.org/10.1186/1471-2164-12-332) |
| UniProt taxon 103690 | Protein annotations and cross-references | [UniProt](https://www.uniprot.org/taxonomy/103690), [terms](https://www.uniprot.org/help/license) |
| FOX public app | Published candidate comparison | [Study](https://doi.org/10.1038/s41598-026-41873-w), [repository](https://github.com/jamesyoung93/FoxGenesApp) |
| DESeq2 | Statistical analysis | [Love et al., 2014](https://doi.org/10.1186/s13059-014-0550-8) |

Raw count tables, genome files, KEGG/UniProt exports, the original Excel supplement, FOX CSV, complete derived annotation tables and protein sequences are not included. Retrieve them from the original sources using the pipeline, subject to applicable terms. The repository includes original analysis plots, aggregate numerical findings and a small derived shortlist with source attribution. This is not a legal review of reuse permissions. Review source terms before public release, particularly for any derived figures or rankings. Do not attach upstream input caches to public releases.

See `../provenance/` for the actual observed run summaries, input URLs, checksums and database release metadata. These record the completed run, not a guarantee that current downloads are identical.
