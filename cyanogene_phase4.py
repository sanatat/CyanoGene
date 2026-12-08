#!/usr/bin/env python3
"""CyanoGene phase 4: transparent candidate prioritization, not independent validation."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

WT=['WT_rep1','WT_rep2']; KO=['2283_rep1','2283_rep2']

def read(path,required):
    df=pd.read_csv(path,sep='\t',dtype={'gene_id':str})
    missing=set(required)-set(df.columns)
    if missing: raise ValueError(f'{path}: missing columns {missing}')
    if df.gene_id.isna().any() or df.gene_id.duplicated().any(): raise ValueError(f'{path}: missing/duplicate gene IDs')
    return df

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--phase2',default='cyanogene_phase2_results')
    p.add_argument('--phase3',default='cyanogene_phase3_results')
    p.add_argument('--out',default='cyanogene_phase4_results')
    a=p.parse_args(); p2=Path(a.phase2); p3=Path(a.phase3); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    ann_path=p3/'annotated_all.tsv'; norm_path=p2/'normalized_counts.tsv'
    ann=read(ann_path,['gene_id','locus_tag','mapping_status','product','padj','baseMean','log2FoldChange','lfcSE','candidate_direction'])
    norm=read(norm_path,['gene_id']+WT+KO)
    if set(ann.gene_id)!=set(norm.gene_id): raise ValueError('Phase 2 and phase 3 gene sets differ')
    for c in WT+KO:
        norm[c]=pd.to_numeric(norm[c],errors='raise')
    if not np.isfinite(norm[WT+KO].to_numpy()).all() or (norm[WT+KO]<0).any().any(): raise ValueError('Invalid normalized counts')
    for c in ['padj','baseMean','log2FoldChange','lfcSE']:
        ann[c]=pd.to_numeric(ann[c],errors='raise')
    matched=ann.mapping_status.eq('matched')
    locus=ann.locus_tag.fillna('').str.strip().str.casefold()
    dup=set(locus[matched & locus.ne('')][locus[matched & locus.ne('')].duplicated(keep=False)])
    ann['unique_locus']=matched & locus.ne('') & ~locus.isin(dup)
    cand=ann[ann.padj.lt(.05) & ann.log2FoldChange.abs().ge(1)].copy()
    unknown=cand[cand.mapping_status.eq('matched') & cand['product'].fillna('').str.contains(r'hypothetical protein|uncharacterized protein|unknown function',case=False,regex=True)].copy()
    df=unknown.merge(norm[['gene_id']+WT+KO],on='gene_id',validate='one_to_one')
    sign=np.sign(df.log2FoldChange.to_numpy()); pair_cols=[]
    # All four contrasts use a +1 pseudocount; these are descriptive, dependent comparisons.
    for k in KO:
        for w in WT:
            col=f'pair_log2_{k}_vs_{w}'
            df[col]=np.log2((df[k]+1)/(df[w]+1)); pair_cols.append(col)
    signed=df[pair_cols].to_numpy()*sign[:,None]
    df['direction_agreement_n']=np.sum(signed>0,axis=1)
    df['worst_directional_pair_log2FC']=np.min(signed,axis=1)
    df['nominal_directional_wald_lower95']=df.log2FoldChange.abs()-1.96*df.lfcSE
    df['WT_mean_normalized']=df[WT].mean(axis=1); df['KO_mean_normalized']=df[KO].mean(axis=1)
    df['max_group_mean_normalized']=df[['WT_mean_normalized','KO_mean_normalized']].max(axis=1)
    # Prespecified descriptive rule; not a new significance test.
    df['priority']='C_review'
    ok=df.unique_locus & df.direction_agreement_n.eq(4)
    df.loc[ok,'priority']='B_consistent'
    df.loc[ok & df.worst_directional_pair_log2FC.ge(1) & df.nominal_directional_wald_lower95.gt(0),'priority']='A_robust_descriptive'
    df['abs_log2FC']=df.log2FoldChange.abs()
    df=df.sort_values(['priority','padj','worst_directional_pair_log2FC','gene_id'],ascending=[True,True,False,True],na_position='last').reset_index(drop=True)
    df.insert(0,'rank',np.arange(1,len(df)+1))
    shortlist=df[df.priority.eq('A_robust_descriptive')].copy()
    def save(x,name): x.to_csv(out/name,sep='\t',index=False,na_rep='NA')
    save(df,'ranked_unknown_candidates.tsv'); save(shortlist,'priority_A_candidates.tsv'); save(df.head(20),'top20_candidates.tsv')
    save(ann[matched & locus.isin(dup)],'duplicate_locus_review.tsv')
    cols=['rank','gene_id','locus_tag','product','priority','log2FoldChange','padj','direction_agreement_n','worst_directional_pair_log2FC']
    top=df.head(20)
    if not top.empty:
        fig,ax=plt.subplots(figsize=(9,max(4,len(top)*.32)))
        y=np.arange(len(top)); ax.barh(y,top.log2FoldChange,label='DESeq2 estimate',alpha=.7)
        ax.scatter(top.worst_directional_pair_log2FC*np.sign(top.log2FoldChange),y,color='black',s=20,label='Weakest directional pair')
        ax.set_yticks(y,top.gene_id); ax.invert_yaxis(); ax.axvline(0,color='gray',lw=.8); ax.set_xlabel('log2 fold change (KO / WT)'); ax.legend(); fig.tight_layout(); fig.savefig(out/'top20_effect_robustness.png',dpi=180); plt.close(fig)
    summary={'all_candidates':len(cand),'unknown_candidates':len(df),'priority_A':len(shortlist),'priority_B':int(df.priority.eq('B_consistent').sum()),'priority_C':int(df.priority.eq('C_review').sum()),'unknown_candidates_with_4_of_4_direction_agreement':int(df.direction_agreement_n.eq(4).sum()),'duplicate_reference_loci_in_model':len(dup),'rank_rule':'priority tier, ascending DESeq2 FDR, descending weakest directional pair, gene ID','input_sha256':{str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in [ann_path,norm_path]},'limitations':'Same four samples as discovery; pairwise comparisons are dependent and not independent validation. Priority A is descriptive, not a formal minimum-effect test. Nominal Wald interval is not multiplicity adjusted. Annotation keywords do not establish novelty or gene function.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2)); print('\nTop candidates:\n',top[cols].to_string(index=False)); print('\nPhase 4 completed:',out)
if __name__=='__main__': main()
