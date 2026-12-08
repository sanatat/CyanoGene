#!/usr/bin/env python3
"""Independent nitrogen-step-down context (GSE26633), chromosome only, descriptive."""
import argparse, hashlib, json, re, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

URL='https://static-content.springer.com/esm/art%3A10.1186%2F1471-2164-12-332/MediaObjects/12864_2011_3464_MOESM1_ESM.XLS'
TIMES=[0,6,12,21]
ANCHORS={'all1455':[.89,.77,6.51,1940.13], 'all1454':[0,.04,.42,108.34], 'all1440':[.11,0,.89,242.20], 'alr5355':[.12,.26,.39,5.83], 'alr5354':[.24,.22,.08,7.09], 'alr5351':[.04,.05,.63,21.05], 'alr2835':[0,.03,18.84,5.85], 'alr3698':[0,.15,6.84,2.78], 'all4496':[5.27,5.68,12.80,10.79]}
PAT=r'(?:all|alr|asl|asr)\d{4}'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def get_file(path):
    if path.exists(): return
    path.parent.mkdir(parents=True,exist_ok=True)
    req=urllib.request.Request(URL,headers={'User-Agent':'Mozilla/5.0'})
    tmp=path.with_suffix('.part')
    with urllib.request.urlopen(req,timeout=60) as r: tmp.write_bytes(r.read())
    if not tmp.read_bytes().startswith(b'\xd0\xcf\x11\xe0'):
        tmp.unlink(); raise ValueError('Download is not a legacy XLS workbook; download Additional file 1 manually from the article.')
    tmp.replace(path)
def identify(sheets):
    hits=[]
    for name,raw in sheets.items():
        for j in range(raw.shape[1]):
            ids=raw.iloc[:,j].astype(str).str.strip().str.lower()
            if ids.str.fullmatch(PAT).sum()<100: continue
            rows={g:np.flatnonzero(ids.eq(g).to_numpy()) for g in ANCHORS}
            rows={g:int(ix[0]) for g,ix in rows.items() if len(ix)==1}
            if len(rows)<6: continue
            numeric=raw.apply(pd.to_numeric,errors='coerce').to_numpy(dtype=float)
            cols=[]; checks=[]
            for t in range(4):
                scores=[]
                for k in range(raw.shape[1]):
                    observed=np.array([numeric[i,k] for i in rows.values()]); expected=np.array([ANCHORS[g][t] for g in rows]);
                    scores.append(int(np.isclose(observed,expected,atol=.025,rtol=.005).sum()))
                best=max(scores); choices=[k for k,s in enumerate(scores) if s==best]
                if best<max(5,len(rows)-2) or len(choices)!=1: break
                cols.append(choices[0]); checks.append(best)
            if len(cols)==4 and len(set(cols))==4: hits.append((name,j,cols,checks,len(rows)))
    if len(hits)!=1: raise ValueError(f'Could not uniquely confirm expression columns from published Table 1: {hits}. See workbook_preview.txt; do not guess column mapping.')
    return hits[0]
def extract(raw,j,cols):
    ids=raw.iloc[:,j].astype(str).str.strip().str.lower()
    dat=pd.DataFrame({'locus_tag':ids})
    for t,k in zip(TIMES,cols): dat[f'RPKM_{t}h']=pd.to_numeric(raw.iloc[:,k],errors='coerce')
    dat=dat[ids.str.fullmatch(PAT)].copy()
    dup=dat.locus_tag.duplicated(keep=False)
    duplicated=dat[dup].copy(); dat=dat[~dup].copy()
    v=dat[[f'RPKM_{t}h' for t in TIMES]]
    dat=dat[np.isfinite(v).all(axis=1)&v.ge(0).all(axis=1)].copy()
    if len(dat)<4000: raise ValueError(f'Unexpectedly few usable chromosome loci: {len(dat)}')
    return dat,duplicated

def integrate(cand,dat):
    cand=cand.copy(); cand['locus_tag']=cand.locus_tag.str.strip().str.lower()
    if cand.locus_tag.isna().any() or cand.locus_tag.duplicated().any(): raise ValueError('Invalid candidate loci')
    x=cand.merge(dat,on='locus_tag',how='left',validate='one_to_one',indicator=True)
    x['context_status']='not_covered_or_unusable'; matched=x['_merge'].eq('both')
    x.loc[matched,'context_status']='no_large_change'
    for t in TIMES[1:]:
        x[f'context_log2FC_{t}h']=np.log2((x[f'RPKM_{t}h']+0.5)/(x['RPKM_0h']+0.5))
    late=x['context_log2FC_21h']; enough=x[['RPKM_0h','RPKM_21h']].max(axis=1).ge(2)
    x.loc[matched & ~enough,'context_status']='low_expression_at_0_and_21h'
    x.loc[matched & enough & late.ge(1),'context_status']='late_induced'
    x.loc[matched & enough & late.le(-1),'context_status']='late_repressed'
    x['direction_relation']='not_assessed'
    strong=x.context_status.isin(['late_induced','late_repressed'])
    x.loc[strong,'direction_relation']=np.where(np.sign(x.loc[strong,'log2FoldChange'])==np.sign(late[strong]),'same_direction','opposite_direction')
    return x.drop(columns='_merge')
def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--phase4',default='cyanogene_phase4_results/ranked_unknown_candidates.tsv'); p.add_argument('--xls',default='cyanogene_phase5_results/Chromosome.xls'); p.add_argument('--out',default='cyanogene_phase5_results'); a=p.parse_args()
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True); path=Path(a.xls); get_file(path)
    sheets=pd.read_excel(path,sheet_name=None,header=None,engine='xlrd')
    (out/'workbook_preview.txt').write_text('\n\n'.join(str(n)+'\n'+r.head(12).to_string(index=False,header=True) for n,r in sheets.items()))
    name,j,cols,checks,nanchors=identify(sheets); print('Verified sheet and zero-based columns:',name,j,cols,'Table 1 anchor matches:',checks,'of',nanchors)
    dat,dup=extract(sheets[name],j,cols)
    dat.to_csv(out/'chromosome_rpkm.tsv',sep='\t',index=False); dup.to_csv(out/'duplicate_reference_rows.tsv',sep='\t',index=False)
    cand=pd.read_csv(a.phase4,sep='\t',dtype={'locus_tag':str}); x=integrate(cand,dat)
    x.to_csv(out/'candidate_timecourse.tsv',sep='\t',index=False,na_rep='NA')
    top=x[x.context_status.isin(['late_induced','late_repressed'])].sort_values('rank'); top.to_csv(out/'context_responsive_candidates.tsv',sep='\t',index=False,na_rep='NA')
    # All matched candidates, not only responders, shown in original discovery order.
    z=x[x.context_status.ne('not_covered_or_unusable')].sort_values('rank')
    if len(z):
        fig,ax=plt.subplots(figsize=(7,max(4,len(z)*.19)))
        vals=z[[f'context_log2FC_{t}h' for t in TIMES[1:]]].to_numpy(); lim=max(1,np.nanmax(np.abs(vals)))
        im=ax.imshow(vals,aspect='auto',cmap='RdBu_r',vmin=-lim,vmax=lim); ax.set_xticks(range(3),['6h','12h','21h']); ax.set_yticks(range(len(z)),z.locus_tag,fontsize=7); fig.colorbar(im,ax=ax,label='log2 RPKM ratio (+0.5) vs 0h'); fig.tight_layout(); fig.savefig(out/'timecourse_heatmap.png',dpi=170); plt.close(fig)
    summary={'accession':'GSE26633','source':URL,'xls_sha256':sha(path),'phase4_sha256':sha(Path(a.phase4)),'scope':'chromosome only; plasmids not evaluated','reference_loci':len(dat),'duplicate_reference_rows':len(dup),'candidates':len(x),'matched':len(z),'status_counts':x.context_status.value_counts().to_dict(),'priority_A_status_counts':x[x.priority.eq('A_robust_descriptive')].context_status.value_counts().to_dict(),'direction_relation':x.direction_relation.value_counts().to_dict(),'rule':'21h vs 0h absolute log2 ratio >= 1 using +0.5 RPKM, max endpoint RPKM >= 2; descriptive','limitations':'Different perturbations, one sample per time point, no inferential test or direct NfsR replication. Not proof of function. Unmatched loci not classified as nonresponsive.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary,indent=2)); print(top[['rank','locus_tag','priority','log2FoldChange','context_log2FC_21h','context_status','direction_relation']].head(20).to_string(index=False)); print('Phase 5 completed:',out)
if __name__=='__main__': main()
