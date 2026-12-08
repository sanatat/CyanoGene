#!/usr/bin/env python3
"""CyanoGene phase 1: download and QC GEO GSE321668 processed RNA-seq counts."""
import argparse, hashlib, json, re, shutil, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE321nnn/GSE321668/suppl/GSE321668_Raw_counts.tsv.gz'
NAME = 'GSE321668_Raw_counts.tsv.gz'
SAMPLES = [('WT_rep1','GSM9549391','WT'), ('WT_rep2','GSM9549392','WT'), ('2283_rep1','GSM9549393','delta_nfsR'), ('2283_rep2','GSM9549394','delta_nfsR')]

def norm(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', type=Path, help='Local GEO TSV/TSV.GZ (skip download)')
    ap.add_argument('--out', type=Path, default=Path('cyanogene_results'))
    ap.add_argument('--columns', nargs=4, metavar=('WT1','WT2','KO1','KO2'), help='Explicit count headers in verified sample order')
    ap.add_argument('--gene-column', help='Explicit gene ID header if not first column')
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    p = a.input or a.out / NAME
    if not p.exists() and not a.input:
        tmp = p.with_suffix('.part')
        print('Downloading:', URL, flush=True)
        try:
            with urllib.request.urlopen(URL, timeout=60) as r, tmp.open('wb') as f:
                shutil.copyfileobj(r, f)
            with tmp.open('rb') as f:
                if f.read(2) != b'\x1f\x8b': raise ValueError('Download is not gzip')
            tmp.replace(p)
        finally:
            tmp.unlink(missing_ok=True)
    df = pd.read_csv(p, sep='\t', comment='#', compression='infer')
    print('Input shape:', df.shape, '\nHeaders:', list(df.columns), flush=True)
    if a.columns:
        cols = a.columns
        if len(set(cols)) != 4 or not set(cols).issubset(df.columns):
            raise SystemExit('Invalid explicit sample headers.')
    else:
        cols = []
        for library, gsm, _ in SAMPLES:
            hits = [c for c in df.columns if norm(c) in {norm(library), norm(gsm)}]
            if len(hits) != 1:
                raise SystemExit(f'Cannot uniquely map {library}/{gsm}. Inspect the printed headers; rerun with --columns WT1 WT2 KO1 KO2 only after verifying their identities.')
            cols.append(hits[0])
    gene_col = a.gene_column or df.columns[0]
    if gene_col in cols or gene_col not in df.columns: raise SystemExit('Specify correct --gene-column.')
    gene = df[gene_col].astype('string').str.strip()
    if gene.isna().any() or gene.eq('').any() or gene.duplicated().any(): raise SystemExit('Missing or duplicate gene IDs; review input.')
    x = df[cols].apply(pd.to_numeric, errors='raise').to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x < 0).any() or not np.equal(x, np.floor(x)).all(): raise SystemExit('Expected finite, nonnegative integer raw counts.')
    counts = pd.DataFrame(x.astype('int64'), index=pd.Index(gene, name='gene_id'), columns=[s[0] for s in SAMPLES])
    totals = counts.sum(axis=0)
    if (totals <= 0).any(): raise SystemExit('Empty library detected.')
    cpm = counts.div(totals, axis=1) * 1e6
    keep = (cpm >= 1).sum(axis=1) >= 2
    if keep.sum() < 3: raise SystemExit('Too few expressed genes for QC.')
    logcpm = np.log2(cpm.loc[keep] + 1)
    corr = logcpm.corr(method='pearson')
    mat = logcpm.T.to_numpy(copy=True); mat -= mat.mean(axis=0)
    u,s,v = np.linalg.svd(mat, full_matrices=False)
    coords = u[:, :2]*s[:2]; explained = 100*s**2/(s**2).sum()
    metadata = pd.DataFrame(SAMPLES, columns=['sample','geo_id','condition']).set_index('sample')
    metadata['source_column'] = cols
    metadata.to_csv(a.out/'samples.tsv', sep='\t')
    counts.to_csv(a.out/'counts.tsv', sep='\t')
    qc = pd.DataFrame({'library_counts':totals,'detected_genes':(counts>0).sum(),'zero_fraction':(counts==0).mean()})
    qc.to_csv(a.out/'sample_qc.tsv', sep='\t')
    corr.to_csv(a.out/'sample_correlations.tsv', sep='\t')
    pd.DataFrame(coords, index=counts.columns, columns=['PC1','PC2']).to_csv(a.out/'pca_scores.tsv', sep='\t')
    fc = pd.DataFrame({'WT_mean_CPM':cpm.iloc[:,:2].mean(axis=1),'KO_mean_CPM':cpm.iloc[:,2:].mean(axis=1)})
    fc['exploratory_log2FC_KO_vs_WT'] = np.log2((fc.KO_mean_CPM+1)/(fc.WT_mean_CPM+1))
    fc['passes_CPM_filter'] = keep
    fc.sort_values('exploratory_log2FC_KO_vs_WT').to_csv(a.out/'exploratory_fold_changes.tsv', sep='\t')
    fig, ax = plt.subplots(figsize=(6,5))
    for i,(sample,_,condition) in enumerate(SAMPLES):
        ax.scatter(*coords[i], marker='o' if condition=='WT' else '^', s=65)
        ax.annotate(sample, coords[i], xytext=(4,4), textcoords='offset points')
    ax.set(xlabel=f'PC1 ({explained[0]:.1f}%)', ylabel=f'PC2 ({explained[1]:.1f}%)', title='GSE321668 — exploratory PCA'); ax.margins(.25); fig.tight_layout(); fig.savefig(a.out/'pca.png',dpi=160); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,5)); im=ax.imshow(corr,vmin=-1,vmax=1,cmap='coolwarm'); ax.set_xticks(range(4),counts.columns,rotation=45,ha='right'); ax.set_yticks(range(4),counts.columns)
    for i in range(4):
        for j in range(4): ax.text(j,i,f'{corr.iloc[i,j]:.3f}',ha='center',va='center')
    fig.colorbar(im,ax=ax); fig.tight_layout(); fig.savefig(a.out/'correlation.png',dpi=160); plt.close(fig)
    summary={'accession':'GSE321668','input':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'genes_total':len(counts),'genes_retained_cpm_filter':int(keep.sum()),'samples':4,'sample_counts':{k:int(v) for k,v in totals.items()},'pca_variance_percent':[float(x) for x in explained[:2]],'normalization':'CPM + log2(CPM+1), exploratory only','limitations':'Two replicates per group; no statistical significance or causal gene claims from exploratory fold changes.'}
    (a.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(qc.to_string()); print('\nSample correlations:\n',corr.round(4).to_string()); print('\n',json.dumps(summary,indent=2)); print('QC completed:',a.out)

if __name__=='__main__': main()
