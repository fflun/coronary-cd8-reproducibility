"""Prediction-blind, exact unique HGNC same-gene name adaptation lock."""
from pathlib import Path
import json,hashlib,datetime,collections
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
hp=RUN/'sources/hgnc_complete_set.json';obj=json.loads(hp.read_text(encoding='utf-8'));docs=obj['response']['docs']
catalog=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/RNA_feature_catalog.csv'
genes=pd.read_csv(catalog).iloc[:,0].tolist();assert len(genes)==len(set(genes))==13777
targets='ARMH1 BEX3 BMERB1 CARS1 CCL3L1 CEMIP2 CRYBG1 CXCL13 GNG4 GPR15 GPR25 H1-10 H1-2 H1-3 H1-4 H2AC11 H2AC6 H2AJ H2AZ1 H4C3 H4C6 IL2 KIR2DL3 KIR3DL1 KLRC3 MIDEAS PPP1R2C RIPOR2 RYR2 TENT5C WARS1 WHRN ZBED2 ZNF80'.split();assert len(targets)==34 and not set(targets)&set(genes)
approved={d['symbol']:d for d in docs if d.get('status')=='Approved'};byid={d['hgnc_id']:d for d in approved.values()};index=collections.defaultdict(set)
for d in approved.values():
 for g in [d['symbol']]+d.get('prev_symbol',[])+d.get('alias_symbol',[]):index[g].add(d['hgnc_id'])
rows=[];rename={}
for target in targets:
 ids={approved[target]['hgnc_id']} if target in approved else index[target]
 d=byid[next(iter(ids))] if len(ids)==1 else None
 matches=sorted((set([d['symbol']]+d.get('prev_symbol',[])+d.get('alias_symbol',[]))&set(genes))) if d else []
 unique=[g for g in matches if index[g]=={d['hgnc_id']}]
 action='RENAME_SAME_GENE' if len(matches)==1 and unique==matches else 'NOT_ADAPTED'
 if action=='RENAME_SAME_GENE':rename[matches[0]]=target
 rows.append(dict(reference_symbol=target,HGNC_ID=d['hgnc_id'] if d else 'UNKNOWN',approved_symbol=d['symbol'] if d else 'UNKNOWN',ensembl_gene_id=d.get('ensembl_gene_id','UNKNOWN') if d else 'UNKNOWN',previous_symbols=';'.join(d.get('prev_symbol',[])) if d else '',alias_symbols=';'.join(d.get('alias_symbol',[])) if d else '',project_exact_matches=';'.join(matches),globally_unique_matches=';'.join(unique),source_symbol=matches[0] if action=='RENAME_SAME_GENE' else '',action=action,reason='One official same-gene unique row; target absent' if action=='RENAME_SAME_GENE' else 'No unique resolvable source row or conflicting official synonyms; unchanged',upstream_absence_reason='UNKNOWN; no ancestor object reads',official_url='https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/'+d['hgnc_id'] if d else 'https://hgnc.genenames.org/',source_sha256=hashlib.sha256(hp.read_bytes()).hexdigest()))
assert len(rename.values())==len(set(rename.values()))
new=[rename.get(g,g) for g in genes];assert len(set(new))==13777
pd.DataFrame(rows).to_csv(RUN/'preflight/gene_name_adaptation_lock.csv',index=False)
pd.DataFrame({'original_feature':genes,'adapted_feature':new}).to_csv(RUN/'preflight/full_feature_names_lock.csv',index=False)
with (RUN/'preflight/gene_name_adaptation_lock.json').open('x',encoding='utf-8') as f:json.dump(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),predictions_read=False,hgnc_sha256=hashlib.sha256(hp.read_bytes()).hexdigest(),rename=rename,features=13777,unique=True,rule='official unique same gene only; no row merge/value changes; unresolved retained',full_feature_csv_sha256=hashlib.sha256((RUN/'preflight/full_feature_names_lock.csv').read_bytes()).hexdigest()),f,indent=2)
print(pd.DataFrame(rows)[['reference_symbol','source_symbol','action']].to_string(index=False))
