from pathlib import Path
import json,hashlib,shutil,collections,datetime
import pandas as pd
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (D/'receipts/NAME_PROVENANCE.json').exists(),'Initialization already complete'
D.mkdir(exist_ok=True)
for n in ['inputs','tables','reports','figures','receipts','code','administrative_before']:(D/n).mkdir(exist_ok=True)
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(R/n,D/'administrative_before'/n)
save(D/'receipts/AUTHORIZATION.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),user='开始下发任务执行',source_thread='01a14ab6-71eb-7374-b8cf-81837632b02c',sentinel='Sentinel_fa0f11c38388819196dd1499b660abdc',scope='Five approved same-gene pairs only; conserved counts; fixed R2 reclustering; stratified entry/reference review; conditional frozen AB readiness; no DE/GSEA',sole_server_executor=True))
hp=R/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json';docs=json.loads(hp.read_text(encoding='utf-8'))['response']['docs'];approved={x['symbol']:x for x in docs if x.get('status')=='Approved'};byid={x['hgnc_id']:x for x in approved.values()};index=collections.defaultdict(set)
for d in approved.values():
 for g in [d['symbol']]+d.get('prev_symbol',[])+d.get('alias_symbol',[]):index[g].add(d['hgnc_id'])
hgnc_hash=sha(hp)
pairs=[('GNB2L1','RACK1'),('ATP5E','ATP5F1E'),('ATP5L','ATP5MG'),('FYB','FYB1'),('GLTSCR2','NOP53')]
genes=(B/'R2/remote/extract/genes.txt').read_text().splitlines();assert len(genes)==len(set(genes))==23858
rename=dict(pairs);rows=[]
for i,g in enumerate(genes,1):
 ids={approved[g]['hgnc_id']} if g in approved else index[g];d=byid[next(iter(ids))] if len(ids)==1 else None
 action='UNCHANGED_CURRENT_SYMBOL' if g in approved else 'UNRESOLVED_PRESERVED' if not d else 'MAPPED_IN_LEDGER_ONLY_PRESERVED'
 if g in rename:
  target=approved[rename[g]];assert g not in approved and ids=={target['hgnc_id']} and g in target.get('prev_symbol',[])
  action='APPROVED_PAIR_SOURCE_PENDING_COUNTS_CHECK'
 if g in rename.values():action='APPROVED_PAIR_TARGET_PENDING_COUNTS_CHECK'
 rows.append(dict(original_row_1based=i,original_symbol=g,HGNC_ID=d['hgnc_id'] if d else 'UNKNOWN',approved_symbol=d['symbol'] if d else 'UNKNOWN',ensembl_id=d.get('ensembl_gene_id','UNKNOWN') if d else 'UNKNOWN',basis='CURRENT_SYMBOL_PRECEDENCE' if g in approved else 'UNIQUE_PREVIOUS' if d and g in d.get('prev_symbol',[]) else 'UNIQUE_ALIAS' if d else 'UNRESOLVED_OR_AMBIGUOUS',candidate_ids=';'.join(sorted(index[g])),conflict='ALIAS_COLLISION_OVERRIDDEN_BY_CURRENT_SYMBOL' if g in approved and len(index[g])>1 else 'AMBIGUOUS' if len(ids)>1 else '',action=action,planned_symbol=rename.get(g,g),source_sha256=hgnc_hash))
ledger=pd.DataFrame(rows);ledger.to_csv(D/'inputs/full_feature_ledger.csv',index=False)
new=list(dict.fromkeys(rename.get(g,g) for g in genes));assert len(new)==23853
ledger['new_row_1based']=[new.index(rename.get(g,g))+1 for g in genes];ledger.to_csv(D/'inputs/full_feature_ledger.csv',index=False)
merge=[]
for old,newname in pairs:
 d=approved[newname];merge.append(dict(old=old,new=newname,old_row=genes.index(old)+1,new_row=genes.index(newname)+1,HGNC_ID=d['hgnc_id'],ensembl=d.get('ensembl_gene_id'),evidence='Official prev_symbol; current symbol precedence; count validation still required',record_modified=d.get('date_modified'),source_sha256=hgnc_hash))
save(D/'inputs/merge_pairs.json',merge)
spec=json.loads((B/'R2/code/original_HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json').read_text(encoding='utf-8-sig'));score=spec['memory8']+spec['effector4']+spec['cytotoxic4']
defs=pd.read_csv(R/'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_gene_coverage_v1.csv');print(defs.columns.tolist())
panel=pd.read_csv(B/'R2/remote/cd8/marker_panel.csv')
deff=defs[defs.family=='definition_25'];gene_col='source_symbol';definition=deff[gene_col].drop_duplicates().tolist();assert len(definition)==25
impact=[]
for family,gs in [('definition_25',definition),('actual_score_16',score),('lineage_memory_all_panels',panel.gene.unique())]:
 for g in gs:impact.append(dict(family=family,gene=g,present=g in genes,in_approved_merge=g in set(rename)|set(rename.values()),action='UNCHANGED_COUNTS_NAME_AND_NORMALIZATION_DENOMINATOR' if g not in set(rename)|set(rename.values()) else 'IMPACT_REVIEW_REQUIRED'))
pd.DataFrame(impact).to_csv(D/'tables/marker_mapping_impact.csv',index=False);assert not any(x['in_approved_merge'] for x in impact)
cfg=json.loads((B/'R2/inputs/CONFIG.json').read_text(encoding='utf-8'));cfg.update(phase='R3',authorization='Explicit five-pair correction and fixed R2 reannotation; conditional AB readiness; no DE/GSEA',source_gene_count=23858,merged_gene_count=23853,merge_pairs=pairs)
save(D/'inputs/CONFIG.json',cfg)
for p in (B/'R2/inputs').glob('published*'):shutil.copy2(p,D/'inputs'/p.name)
provenance=[]
for rel in ['scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_names.py','scripts/governance/HUMAN_CD8_REFERENCE_MAP_01_name_review_v1.py','scripts/gse196943_r2_cluster.py','scripts/gse196943_r2_prepare_ab.py']:
 p=R/rel;shutil.copy2(p,D/'code'/('original_'+p.name));provenance.append(dict(path=rel,sha256=sha(p)))
save(D/'receipts/NAME_PROVENANCE.json',dict(source=str(hp.relative_to(R)),sha256=sha(hp),cache_mtime=datetime.datetime.fromtimestamp(hp.stat().st_mtime).isoformat(),catalog_records=len(docs),version='Existing frozen HGNC cache; no release date embedded; record modification dates retained',code=provenance,adaptation='Reuse approved/byid/alias index and independent uniqueness logic; NEW bounded integer row summation, not present in original rename-only code',technical_note='Initial ad hoc HGNC inspection hit Windows default GBK decode; explicit UTF-8 corrected before initialization; no scientific changes'))
# Adapt transport only; never invoke the old task initializer.
src=(R/'scripts/gse196943_r2_control.py').read_text(encoding='utf-8');src=src.replace("D=B/'R2'","D=B/'R3'").replace("_v1/R2'","_v1/R3'")
start=src.index("if sys.argv[1]=='init':");end=src.index("elif sys.argv[1]=='stage':")
src=src[:start]+"if sys.argv[1]=='stage':"+src[end+len("elif sys.argv[1]=='stage':"):];src=src.replace("'gse196943_r2_'","'gse196943_r3_'").replace('R2 already exists','R3 already exists')
(R/'scripts/gse196943_r3_control.py').write_text(src,encoding='utf-8')
print('R3 initialized: full ledger 23858; five pairs; 25+16+lineage markers unchanged')
