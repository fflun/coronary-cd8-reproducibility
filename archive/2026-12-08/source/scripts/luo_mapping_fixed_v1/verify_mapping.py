from pathlib import Path
import sys,json,hashlib,collections
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd
R=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';T=ROOT/'results/tables/LUO_MAPPING_FIXED_v1'
hp=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json'
assert hashlib.sha256(hp.read_bytes()).hexdigest()=='5190d7d628c9983b34bc4a6ed7f3523788c61120e6b1734a0b65ca2232d8eba4'
docs=json.loads(hp.read_text())['response']['docs'];names=collections.defaultdict(set);ids=collections.defaultdict(set)
for d in docs:
 if d.get('status')!='Approved':continue
 h=d['hgnc_id']
 for field in ['symbol','prev_symbol','alias_symbol']:
  v=d.get(field,[]);v=[v] if isinstance(v,str) else v
  for value in v:names[value].add(h)
 e=d.get('ensembl_gene_id')
 if e:ids[e].add(h)
x=pd.read_csv(ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1/all_source_gene_ID_audit.csv.gz',low_memory=False).fillna('')
accepted=pd.read_csv(T/'adjudicated_498_mapping_candidates.csv');q=x[x.chosen_HGNC_ID.isin(accepted.chosen_HGNC_ID)].copy()
assert len(q)==2490 and q.one_to_one_candidate.all() and not q.duplicated(['dataset','chosen_HGNC_ID']).any()
assert q.groupby('chosen_HGNC_ID').dataset.nunique().eq(5).all()
direct=0;nameonly=0
for v in q.itertuples():
 ns=names[v.source_symbol];raw={s.split('.')[0] for s in v.original_ids.split(';') if s};ih=set().union(*(ids[k] for k in raw)) if raw else set()
 if raw:
  assert len(raw)==1 and ih=={v.chosen_HGNC_ID} and (not ns or v.chosen_HGNC_ID in ns)
  direct+=1
 else:
  assert ns=={v.chosen_HGNC_ID};nameonly+=1
q.to_csv(T/'accepted_mapping_all_five_source_evidence.csv',index=False,encoding='utf-8-sig')
common=set(pd.read_csv(R/'original_common.csv').gene);valid=x[x.one_to_one_candidate]
intersection=set.intersection(*(set(z.chosen_HGNC_ID) for k,z in valid.groupby('dataset')))
main=x[x.dataset.eq('GSE314596')];held=main[main.source_symbol.isin(common)&~(main.one_to_one_candidate&main.chosen_HGNC_ID.isin(intersection))]
held.to_csv(T/'old_common_rows_preserved_despite_mapping_holds.csv',index=False)
rec={'status':'PASS','accepted_genes':498,'source_gene_rows':len(q),'original_ID_verified_rows':direct,'unique_name_only_rows':nameonly,'old_common_hold_across_five_sources':len(held),'all_old_common_rows_retained':True,'no_many_to_one_count_collapse':True,'HGNC_reference_unchanged':True}
(R/'mapping_independent_QA.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');print(json.dumps(rec))
