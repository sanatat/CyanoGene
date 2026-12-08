#!/usr/bin/env python3
"""Compare CyanoGene candidates with published FOX rankings; descriptive only."""
import argparse, hashlib, json, re
from pathlib import Path
from urllib.request import Request, urlopen
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

URL='https://raw.githubusercontent.com/jamesyoung93/FoxGenesApp/main/FOX_unknown_app_table_cleaned.csv'
LOCUS=r'(?:all|alr|asl|asr)\d{4,5}'
LITERATURE=[
 ('alr2517','2015','10.3390/life5010587','Reported differential expression in SigC study; not a newly discovered gene.'),
 ('alr2517','2011','10.1186/1471-2164-12-332','Within reported patB/all2512–alr2524 nitrogen-responsive genomic region; region-level evidence, not a direct functional test.'),
 ('alr4329','2023','10.1111/1462-2920.16434','Reported as anti-sigma factor antagonist in Zur perturbation study.'),
 ('alr4329','2025','10.1016/j.celrep.2025.116435','Expression change reported with qRT-PCR support in DevH/NtcA study.'),
]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(s): return re.sub(r'[^a-z0-9]','',str(s).lower())
def load_fox(path, locus_col=None, score_col=None):
    t=pd.read_csv(path,low_memory=False)
    print('FOX columns:', list(t.columns))
    if locus_col is None:
        cols=[c for c in t.columns if norm(c) in ('annotation','locus','locustag','geneid','gene','orderedlocustag')]
        valid=[c for c in cols if t[c].astype(str).str.strip().str.fullmatch(LOCUS,case=False).sum()>0]
        if not valid: raise ValueError('Cannot identify exact locus column; use --locus-column with printed header')
        locus_col=max(valid,key=lambda c:t[c].astype(str).str.strip().str.fullmatch(LOCUS,case=False).sum())
    if score_col is None:
        for name in ('pfox','foxprobability','enspred'):
            cols=[c for c in t.columns if norm(c)==name]
            if len(cols)==1: score_col=cols[0]; break
    if score_col is None: raise ValueError('Cannot identify published score column; use --score-column')
    loci=t[locus_col].astype(str).str.strip().str.lower()
    scores=pd.to_numeric(t[score_col],errors='coerce')
    valid=loci.str.fullmatch(LOCUS)&scores.between(0,1)
    x=pd.DataFrame({'locus_tag':loci[valid], 'published_pFOX':scores[valid]})
    conflicts=x.groupby('locus_tag').published_pFOX.nunique(); bad=set(conflicts[conflicts>1].index)
    x=x[~x.locus_tag.isin(bad)].drop_duplicates('locus_tag').copy()
    if x.empty: raise ValueError('No usable exact locus/score records')
    x['published_rank']=x.published_pFOX.rank(ascending=False,method='min').astype(int)
    x['published_percentile']=x.published_pFOX.rank(pct=True,method='average')*100
    return x,bad,locus_col,score_col

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='cyanogene_phase6_results/protein_evidence_all.tsv')
    p.add_argument('--output',default='cyanogene_phase7_results')
    p.add_argument('--fox-csv'); p.add_argument('--locus-column'); p.add_argument('--score-column'); p.add_argument('--refresh',action='store_true'); a=p.parse_args()
    src=Path(a.input); out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
    ref=Path(a.fox_csv) if a.fox_csv else out/'FOX_unknown_app_table_cleaned.csv'
    if not a.fox_csv and (a.refresh or not ref.exists()):
        print('Downloading:',URL,flush=True)
        with urlopen(Request(URL,headers={'User-Agent':'CyanoGene academic analysis'}),timeout=90) as r: data=r.read()
        if not data or data.lstrip().startswith(b'<'): raise ValueError('Unexpected download content')
        tmp=ref.with_suffix('.tmp'); tmp.write_bytes(data); tmp.replace(ref)
    f,bad,lc,sc=load_fox(ref,a.locus_column,a.score_column)
    c=pd.read_csv(src,sep='\t'); c['locus_tag']=c.locus_tag.astype(str).str.strip().str.lower()
    if not c.locus_tag.str.fullmatch(LOCUS).all() or c.locus_tag.duplicated().any(): raise ValueError('Candidate locus tags invalid or duplicated')
    d=c.merge(f,on='locus_tag',how='left',validate='one_to_one')
    d['fox_status']='not_in_published_usable_table'; d.loc[d.published_pFOX.notna(),'fox_status']='matched'; d.loc[d.locus_tag.isin(bad),'fox_status']='conflicting_published_scores'
    d['fox_top_decile']=d.published_percentile.ge(90).where(d.published_pFOX.notna())
    lit=pd.DataFrame(LITERATURE,columns=['locus_tag','year','doi','evidence_note']); lit.to_csv(out/'manual_literature_evidence.tsv',sep='\t',index=False)
    d['manual_literature_note']=d.locus_tag.map(lit.groupby('locus_tag').evidence_note.agg(' | '.join)).fillna('Not manually assessed; no novelty inference')
    short=d[d.followup_group.isin(['A_same_context','A_opposite_context'])].copy()
    d.to_csv(out/'fox_comparison_all.tsv',sep='\t',index=False,na_rep='NA'); short.to_csv(out/'fox_comparison_priority_A.tsv',sep='\t',index=False,na_rep='NA')
    matched=d[d.fox_status.eq('matched')]; sm=short[short.fox_status.eq('matched')]
    fig,ax=plt.subplots(figsize=(8,5)); ax.scatter(matched.log2FoldChange,matched.published_pFOX,alpha=.6,label='Matched candidates'); ax.scatter(sm.log2FoldChange,sm.published_pFOX,marker='x',label='Priority A context-responsive'); ax.axvline(0,linewidth=.8); ax.set(xlabel='NfsR deletion log2 fold change',ylabel='Published pFOX ranking score',ylim=(-.02,1.02)); ax.legend(); fig.tight_layout(); fig.savefig(out/'fox_score_comparison.png',dpi=180); plt.close(fig)
    summary={'source':URL,'publication_doi':'10.1038/s41598-026-41873-w','source_sha256':sha(ref),'input_sha256':sha(src),'source_locus_column':lc,'source_score_column':sc,'usable_published_loci':len(f),'conflicting_published_loci':len(bad),'candidates':len(d),'matched':len(matched),'priority_A_context_candidates':len(short),'priority_A_context_matched':len(sm),'matched_top_decile':int(matched.published_percentile.ge(90).sum()),'priority_A_context_top_decile':int(sm.published_percentile.ge(90).sum()),'limitations':'Published FOX scores are ranking scores, not calibrated probabilities or experimental validation. The FOX model also uses GSE26633; overlap is not independent validation. Public app table is a subset; absence does not imply novelty or low score. Literature notes are selective, not systematic. Percentiles are relative to usable unique rows in this table.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary,indent=2)); print(short[['locus_tag','followup_group','published_pFOX','published_rank','fox_status']].to_string(index=False)); print('Phase 7 completed:',out)
if __name__=='__main__': main()
