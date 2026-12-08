#!/usr/bin/env python3
"""CyanoGene phase 3: reference annotation and descriptive functional modules."""
import argparse, gzip, hashlib, json, re, urllib.request
from pathlib import Path
from collections import defaultdict
import pandas as pd
from Bio import SeqIO
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ASSEMBLY = 'GCF_000009705.1_ASM970v1'
URL = f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/705/{ASSEMBLY}/{ASSEMBLY}_genomic.gbff.gz'
KEGG_URL = 'https://rest.kegg.jp/list/ana'
MARKERS = {'Nitrogen fixation': 'nifH nifD nifK nifB nifE nifN nifS nifU nifV nifX nifW nifZ fdxH',
           'Heterocyst development': 'hetR hetP hetN hetZ patS patA hetC hepA hglE',
           'Nitrogen regulation': 'ntcA glnA glnB nfsR nfsS sigC sigE',
           'Light harvesting': 'pecA pecB pecC pecE pecF cpcA cpcB cpcC apcA apcB psaK',
           'Respiration and hydrogenase': 'coxA coxB coxC hupL hupS'}
# Explicit published aliases only; no guessed gene IDs.
ALIASES = {'nfsr':'all2283','nfss':'all2284'}

def norm(x): return str(x).strip().casefold()
def download(path, url=URL, compressed=True):
    if not path.exists():
        tmp = path.with_suffix(path.suffix + '.part')
        print('Downloading:', url, flush=True)
        req=urllib.request.Request(url, headers={'User-Agent':'CyanoGene/1.0 academic RNA-seq analysis'})
        with urllib.request.urlopen(req,timeout=120) as response, tmp.open('wb') as out:
            while chunk := response.read(1024*1024): out.write(chunk)
        if compressed:
            with gzip.open(tmp,'rb') as f: f.read(1)
        elif not tmp.stat().st_size:
            raise ValueError('Empty download')
        tmp.replace(path)

def annotation(path):
    records={}; index=defaultdict(set)
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as handle:
        for rec in SeqIO.parse(handle,'genbank'):
            for ft in rec.features:
                if ft.type not in {'gene','CDS','tRNA','rRNA','ncRNA','tmRNA','misc_RNA'}: continue
                q=ft.qualifiers
                tags=q.get('locus_tag',[])+q.get('old_locus_tag',[])
                if not tags:
                    tags=[g for g in q.get('gene',[]) if re.fullmatch(r'a[ls][lr]\d{4,}(?:[-_]\d+)?',g,re.I)]
                if not tags: continue
                tag=tags[0]; key=norm(tag)
                row=records.setdefault(key,{'locus_tag':tag,'gene_symbol':'','product':'','replicon':rec.id})
                for field,qual in [('gene_symbol','gene'),('product','product')]:
                    if q.get(qual): row[field]=q[qual][0]
                for value in tags+q.get('gene',[])+q.get('gene_synonym',[]):
                    for alias in re.split(r'[;,]',value):
                        if alias.strip(): index[norm(alias)].add(key)
    for alias,tag in ALIASES.items():
        targets=index.get(tag,set())
        if targets: index[alias].update(targets)
    if not records: raise ValueError('No reference locus tags found')
    return records,index

def annotation_kegg(path):
    records={}; index=defaultdict(set)
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            cols=line.rstrip('\n').split('\t')
            if len(cols)<2 or not cols[0].startswith('ana:'): continue
            tag=cols[0].split(':',1)[1]; key=norm(tag)
            # KEGG genome list may contain four columns (ID, type, position, definition)
            # or the older two-column format. Symbols are parsed only before a semicolon.
            definition=cols[-1].strip(); symbol=''; product=definition
            if '; ' in definition:
                first,rest=definition.split('; ',1)
                if all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]*',x.strip()) for x in first.split(',')):
                    symbol=first; product=rest
            records[key]={'locus_tag':tag,'gene_symbol':symbol.split(',')[0].strip(),'product':product,'replicon':''}
            index[key].add(key)
            for alias in symbol.split(','):
                if alias.strip(): index[norm(alias)].add(key)
    for alias,tag in ALIASES.items():
        if tag in records: index[alias].add(tag)
    if not records: raise ValueError('No ana gene entries in KEGG response')
    return records,index

def choose_reference(out, explicit, genes):
    if explicit:
        ref=Path(explicit); records,index=annotation(ref)
        return ref,records,index,'user_supplied_reference',str(ref)
    candidates=[]
    for ref, url, reader, compressed, source in [
        (out/(ASSEMBLY+'_genomic.gbff.gz'),URL,annotation,True,ASSEMBLY),
        (out/'kegg_ana_genes.tsv',KEGG_URL,annotation_kegg,False,'KEGG ana')]:
        try:
            download(ref,url,compressed); records,index=reader(ref)
            coverage=sum(match(g,records,index)['mapping_status']=='matched' for g in genes)/len(genes)
            print(f'{source}: {len(records)} loci; unique mapping {coverage:.1%}',flush=True)
            candidates.append((coverage,ref,records,index,source,url))
            if coverage>=.90: break
        except Exception as exc:
            print(f'{source}: {type(exc).__name__}: {exc}',flush=True)
    if not candidates:
        raise RuntimeError('Neither RefSeq nor KEGG could be parsed; check download and network.')
    coverage,ref,records,index,source,url=max(candidates,key=lambda x:x[0])
    if coverage<.80:
        raise RuntimeError(f'Best unique mapping only {coverage:.1%}; refusing low-coverage functional analysis.')
    return ref,records,index,source,url

def match(value, records, index):
    key=norm(value)
    hits={key} if key in records else index.get(key,set())
    if len(hits)==1: return dict(records[next(iter(hits))],mapping_status='matched')
    return {'locus_tag':'','gene_symbol':'','product':'','replicon':'','mapping_status':'ambiguous' if hits else 'unmapped'}

def modules(row):
    names={norm(row['gene_id']),norm(row['gene_symbol']),norm(row['locus_tag'])}
    names.update(a for a,t in ALIASES.items() if t in names)
    product=norm(row['product'])
    result=[]
    for group,markers in MARKERS.items():
        if names.intersection(map(norm,markers.split())): result.append(group)
    rules={'Nitrogen fixation':r'nitrogenase|heterocyst.specific ferredoxin',
           'Heterocyst development':r'heterocyst.*(envelope|glycolipid|differentiation|polysaccharide)',
           'Nitrogen regulation':r'nitrogen regulatory protein|glutamine synthetase',
           'Light harvesting':r'phycobilisome|phycoerythrocyanin|phycocyanin|allophycocyanin|photosystem',
           'Respiration and hydrogenase':r'hydrogenase|cytochrome c oxidase'}
    for group,rule in rules.items():
        if re.search(rule,product) and group not in result: result.append(group)
    return '; '.join(result) or 'Unassigned'

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',default='cyanogene_phase2_results/deseq2_all.tsv'); ap.add_argument('--out',default='cyanogene_phase3_results'); ap.add_argument('--gbff',default=None); a=ap.parse_args()
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    df=pd.read_csv(a.input,sep='\t',dtype={'gene_id':str})
    required={'gene_id','padj','log2FoldChange','baseMean'}
    if not required.issubset(df.columns) or df.gene_id.isna().any() or df.gene_id.duplicated().any(): raise ValueError('Invalid DESeq2 input')
    ref,records,index,source,source_url=choose_reference(out,a.gbff,df.gene_id.tolist())
    print('Selected annotation:',source,flush=True)
    print('Reference annotated loci:',len(records),flush=True)
    mapped=pd.DataFrame([match(g,records,index) for g in df.gene_id])
    df=pd.concat([df,mapped],axis=1)
    df['module']=df.apply(modules,axis=1)
    df['fold_change_KO_over_WT']=2.0**df.log2FoldChange
    df['candidate_direction']='other'
    df.loc[(df.padj<.05)&(df.log2FoldChange>=1),'candidate_direction']='up'
    df.loc[(df.padj<.05)&(df.log2FoldChange<=-1),'candidate_direction']='down'
    df=df.sort_values(['padj','gene_id'],na_position='last')
    cand=df[df.candidate_direction!='other'].copy()
    def save(table,name): table.to_csv(out/name,sep='\t',index=False,na_rep='NA')
    save(df,'annotated_all.tsv'); save(cand,'annotated_candidates.tsv')
    save(df[df.mapping_status!='matched'],'unmapped_or_ambiguous.tsv')
    markers=[]
    for group,genes in MARKERS.items():
        for gene in genes.split():
            target=match(gene,records,index)['locus_tag']
            # Multiple distinct input genes remain separate, not silently collapsed.
            exact=df[df.gene_id.map(norm)==norm(gene)]
            hits=exact if len(exact) else df[(df.locus_tag.map(norm)==norm(target))] if target else df[df.gene_symbol.map(norm)==norm(gene)]
            if hits.empty: markers.append({'marker':gene,'module':group,'status':'not_found_in_model'})
            else:
                for _,r in hits.iterrows():
                    markers.append({'marker':gene,'module':group,'status':'multiple_matches' if len(hits)>1 else 'found','gene_id':r.gene_id,'locus_tag':r.locus_tag,'product':r['product'],'log2FoldChange':r.log2FoldChange,'padj':r.padj,'candidate_direction':r.candidate_direction})
    mt=pd.DataFrame(markers); save(mt,'marker_results.tsv')
    summary=[]
    for group in MARKERS:
        subset=df[df.module.str.split('; ').map(lambda xs: group in xs)]
        summary.append({'module':group,'modelled':len(subset),'up':int((subset.candidate_direction=='up').sum()),'down':int((subset.candidate_direction=='down').sum())})
    ms=pd.DataFrame(summary); save(ms,'module_summary.tsv')
    unknown=cand[(cand.mapping_status=='matched') & cand['product'].str.contains(r'hypothetical protein|uncharacterized protein|unknown function',case=False,regex=True)]
    save(unknown,'uncharacterized_candidates.tsv')
    fig,ax=plt.subplots(figsize=(9,5)); ax.barh(ms.module,ms.up,label='Up'); ax.barh(ms.module,-ms.down,label='Down'); ax.axvline(0,color='black',lw=.8); ax.set_xlabel('Number of candidate genes (descriptive; modules may overlap)'); ax.legend(); fig.tight_layout(); fig.savefig(out/'module_directions.png',dpi=180); plt.close(fig)
    summary={'assembly':ASSEMBLY if source==ASSEMBLY else None,'annotation_source':source,'source':source_url,'reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),'modelled':len(df),'FDR_lt_0.05':int((df.padj<.05).sum()),'candidates':len(cand),'mapping_all':df.mapping_status.value_counts().to_dict(),'mapping_candidates':cand.mapping_status.value_counts().to_dict(),'uncharacterized_candidates':len(unknown),'limitations':'Descriptive symbol/product keyword modules, not formal enrichment. Overlapping modules; ambiguous mappings not assigned. Two replicates per group; no independent validation.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2)); print('\nModule counts:\n',ms.to_string(index=False)); print('\nMarkers:\n',mt.to_string(index=False)); print('\nPhase 3 completed:',out)
if __name__=='__main__': main()
