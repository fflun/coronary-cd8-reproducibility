"""Resolve source aliases by stable Entrez IDs; never choose by expression."""
import csv,json
from pathlib import Path
root=Path(__file__).resolve().parents[2];run=root/'results/HUMAN_GSE159677_UP32_READINESS_01_v1';tab=root/'results/tables'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
up=rd(run/'UP32_source_members.csv');source=rd(run/'source_symbol_entrez_map.csv');features=rd(run/'source_feature_symbols.csv')
f=[r['gene_symbol'] for r in features];fs=set(f)
ncbi=json.loads((run/'sources/ncbi_missing_valid29_gene_summary.json').read_text())
extra=json.loads((run/'sources/ncbi_missing6_summary.json').read_text())['result']
rows=[]
for r in up:
    g=r['source_id'];sr=[x for x in source if x['gene_symbol']==g];assert len(sr)==1
    eid=sr[0]['gene_entrez'];rec=ncbi['result'].get(eid);resolved_eid=eid;searchroute=False
    if eid=='NA':
        hits=json.loads((run/'sources'/('ncbi_search_'+g+'.json')).read_text())['esearchresult']['idlist']
        active=[extra[i] for i in hits if extra[i]['status']=='' and extra[i]['organism']['taxid']==9606]
        if len(active)==1:rec=active[0];resolved_eid=rec['uid'];searchroute=True
    mapped='';route='';official='';candidates=[]
    if f.count(g)==1:mapped=g;route='EXACT_UNIQUE_SYMBOL'
    elif rec:
        assert rec['organism']['taxid']==9606 and rec['uid']==resolved_eid
        official=rec['nomenclaturesymbol'] or rec['name']
        aliases=[x.strip() for x in rec['otheraliases'].split(',') if x.strip()]
        candidates=sorted((set(aliases)|{official,rec['name']})&fs)
        if official in fs and f.count(official)==1:mapped=official;route='NCBI_EXACT_OLD_NAME_SEARCH_UNIQUE_ACTIVE_GENE' if searchroute else 'SOURCE_ENTREZ_TO_NCBI_OFFICIAL_SYMBOL'
        elif len(candidates)==1 and f.count(candidates[0])==1:mapped=candidates[0];route='SOURCE_ENTREZ_TO_UNIQUE_NCBI_ALIAS_IN_OBJECT'
        else:route='NO_UNIQUE_OBJECT_FEATURE_FOR_VERIFIED_GENE'
    else:route='SOURCE_ENTREZ_MISSING_UNRESOLVED'
    rows.append(dict(source_order=r['source_order'],source_symbol=g,source_entrez=eid,resolved_entrez=resolved_eid,mapped_symbol=mapped,official_symbol=official,route=route,object_candidates=';'.join(candidates),source_url=('https://www.ncbi.nlm.nih.gov/gene/'+resolved_eid) if rec else '',measured=bool(mapped)))
with (tab/'HUMAN-GSE159677-UP32-READINESS-01_v1_alias_mapping.csv').open('w',newline='',encoding='utf-8-sig') as o:
    w=csv.DictWriter(o,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
mapped=[r['mapped_symbol'] for r in rows if r['mapped_symbol']]
duplicates={g:[r['source_symbol'] for r in rows if r['mapped_symbol']==g] for g in set(mapped) if mapped.count(g)>1}
assert duplicates=={'SEMA4D':['C9orf164','SEMA4D']},'Unexpected many-to-one mapping'
summary=dict(n_source=250,mapped_entries=len(mapped),unique_features=len(set(mapped)),unresolved=[r for r in rows if not r['mapped_symbol']],duplicate=duplicates,recovered=[(r['source_symbol'],r['mapped_symbol']) for r in rows if r['mapped_symbol'] and r['mapped_symbol']!=r['source_symbol']],ncbi_request_issue='First query included six NA source IDs and returned partial valid results; preserved. Corrected valid29 query has no error. Six separate exact old-name queries resolve one active human record each after retired records excluded; not inferred from expression.')
(run/'alias_resolution.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
