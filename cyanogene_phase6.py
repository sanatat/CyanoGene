#!/usr/bin/env python3
"""CyanoGene phase 6: exact-locus UniProt evidence audit; no functional claims."""
import argparse, csv, hashlib, json, re, time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import pandas as pd

FIELDS = ['accession','reviewed','protein_name','gene_oln','organism_id','length','protein_existence','xref_interpro','xref_pfam','xref_alphafolddb','xref_pdb','go_id','sequence']
URL = 'https://rest.uniprot.org/uniprotkb/stream?' + urlencode({'query':'organism_id:103690','format':'tsv','fields':','.join(FIELDS)})
TAXID='103690'
LOCUS=re.compile(r'(?i)\b(?:all|alr|asl|asr)\d{4,5}\b')

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def fetch(path):
    for attempt in range(3):
        try:
            print('Downloading UniProt PCC 7120:', URL, flush=True)
            with urlopen(Request(URL,headers={'User-Agent':'CyanoGene/1.0 academic analysis','Accept':'text/tab-separated-values'}),timeout=120) as response:
                data=response.read()
                meta={'url':URL,'release':response.headers.get('X-UniProt-Release'),'release_date':response.headers.get('X-UniProt-Release-Date')}
            if not data.startswith(b'Entry\t'): raise ValueError('Unexpected UniProt response')
            tmp=path.with_suffix('.tmp'); tmp.write_bytes(data); tmp.replace(path)
            path.with_suffix('.meta.json').write_text(json.dumps(meta,indent=2)+'\n'); return
        except Exception as e:
            if attempt==2: raise
            print('Download retry:',e,flush=True); time.sleep(2**attempt)

def parse(path):
    index={}; n=0
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,delimiter='\t'); headers=next(reader)
        if len(headers)!=len(FIELDS) or headers[0]!='Entry' or 'ordered locus' not in headers[3].lower() or 'sequence' not in headers[-1].lower():
            raise ValueError(f'Unexpected UniProt headers: {headers}')
        for row in reader:
            if not row: continue
            if len(row)!=len(FIELDS): raise ValueError('Malformed UniProt TSV record')
            d=dict(zip(FIELDS,row)); n+=1
            if d['organism_id']!=TAXID: continue
            for locus in set(x.lower() for x in LOCUS.findall(d['gene_oln'])):
                index.setdefault(locus,{})[d['accession']]=d
    if not index: raise ValueError('No exact PCC 7120 locus tags found')
    return index,n

def audit(cand,index):
    required={'rank','locus_tag','priority','log2FoldChange','padj','context_status','direction_relation','context_log2FC_21h'}
    if not required.issubset(cand): raise ValueError(f'Missing columns: {required-set(cand.columns)}')
    if cand.locus_tag.isna().any() or cand.locus_tag.str.lower().duplicated().any(): raise ValueError('Missing or duplicate candidate loci')
    rows=[]; fasta=[]
    for _,r in cand.sort_values('rank').iterrows():
        locus=r.locus_tag.strip().lower(); hits=list(index.get(locus,{}).values()); d=r.to_dict()
        responsive=r.context_status in ('late_induced','late_repressed')
        a=r.priority=='A_robust_descriptive'
        d['followup_group']=('A_opposite_context' if r.direction_relation=='opposite_direction' else 'A_same_context' if r.direction_relation=='same_direction' else 'A_context_unresolved') if a else ('B_context_responsive' if responsive else 'B_context_unresolved')
        d['uniprot_mapping']='unique' if len(hits)==1 else 'ambiguous' if hits else 'not_found'
        d['uniprot_accessions']=';'.join(sorted(x['accession'] for x in hits))
        for k in FIELDS[1:-1]: d['uniprot_'+k]=''
        d['domain_evidence']='not_assessed'; d['sequence_valid']=False
        if len(hits)==1:
            x=hits[0]
            for k in FIELDS[1:-1]: d['uniprot_'+k]=x[k]
            d['domain_evidence']='database_family_or_domain_link' if x['xref_interpro'] or x['xref_pfam'] else 'no_InterPro_or_Pfam_link_returned'
            seq=x['sequence'].strip().upper()
            valid=bool(re.fullmatch('[ACDEFGHIKLMNPQRSTVWYBXZJUO]+',seq)) and x['length'].isdigit() and len(seq)==int(x['length'])
            d['sequence_valid']=valid
            if valid: fasta.append((f'{locus}|{x["accession"]}',seq))
        rows.append(d)
    return pd.DataFrame(rows),fasta

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',default='cyanogene_phase5_results/candidate_timecourse.tsv')
    p.add_argument('--output',default='cyanogene_phase6_results')
    p.add_argument('--uniprot-tsv',default=None,help='Optional predownloaded TSV using the same field order')
    p.add_argument('--refresh',action='store_true'); a=p.parse_args()
    src=Path(a.input); out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
    ref=Path(a.uniprot_tsv) if a.uniprot_tsv else out/'uniprot_pcc7120.tsv'
    if a.uniprot_tsv is None and (a.refresh or not ref.exists()): fetch(ref)
    index,n=parse(ref)
    cand=pd.read_csv(src,sep='\t',dtype={'locus_tag':str})
    df,fasta=audit(cand,index)
    if df.empty: raise ValueError('No candidates in input')
    def save(x,name): x.to_csv(out/name,sep='\t',index=False,na_rep='NA')
    save(df,'protein_evidence_all.tsv')
    shortlist=df[df.followup_group.isin(['A_opposite_context','A_same_context'])].copy()
    save(shortlist,'priority_A_context_candidates.tsv')
    save(df[df.uniprot_mapping.ne('unique')],'mapping_review.tsv')
    with (out/'candidate_proteins.fasta').open('w') as f:
        for name,seq in fasta:
            f.write('>'+name+'\n'+'\n'.join(seq[i:i+60] for i in range(0,len(seq),60))+'\n')
    meta=ref.with_suffix('.meta.json')
    summary={'taxid':TAXID,'source':URL,'release_metadata':json.loads(meta.read_text()) if meta.exists() else None,'reference_records':n,'reference_exact_loci':len(index),'candidates':len(df),'mapping':df.uniprot_mapping.value_counts().to_dict(),'domain_evidence':df.domain_evidence.value_counts().to_dict(),'valid_protein_sequences':len(fasta),'followup_groups':df.followup_group.value_counts().to_dict(),'input_sha256':sha(src),'reference_sha256':sha(ref),'limitations':'Exact ordered locus tags only; database cross-references are not new domain predictions or experimental evidence. No link is not evidence of no domain or novelty. Context groups compare different perturbations; not causal or direct replication. No structure prediction performed.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    print('\nPriority A context candidates:')
    print(shortlist[['locus_tag','followup_group','uniprot_mapping','uniprot_accessions','uniprot_protein_name','uniprot_xref_interpro','uniprot_xref_pfam']].to_string(index=False))
    print('Phase 6 completed:',out)

if __name__=='__main__': main()
