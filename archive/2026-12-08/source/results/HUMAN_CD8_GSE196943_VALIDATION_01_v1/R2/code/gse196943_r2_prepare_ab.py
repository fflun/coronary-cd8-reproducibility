from pathlib import Path
import ast,json,hashlib,math,csv,sys
import numpy as np,pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R2'
src=R/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py';text=src.read_text(encoding='utf-8');tree=ast.parse(text)
names=['z_scores','assign_layers','independent_labels'];nodes=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names]
spec=json.loads((R/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json').read_text(encoding='utf-8-sig'))
core='import numpy as np\nimport pandas as pd\nimport math\nSPEC='+repr(spec)+'\nGENES=SPEC["memory8"]+SPEC["effector4"]+SPEC["cytotoxic4"]\nLAYERS=["A","B","C","U"]\n\n'+'\n\n'.join(ast.get_source_segment(text,x) for x in nodes)+'\n'
out=D/'code/frozen_ab_core.py';out.write_text(core,encoding='utf-8');newtree=ast.parse(core)
newnodes=[x for x in newtree.body if isinstance(x,ast.FunctionDef)];assert [ast.dump(x,include_attributes=False) for x in nodes]==[ast.dump(x,include_attributes=False) for x in newnodes]
env={};exec(compile(core,str(out),'exec'),env);genes=env['GENES'];rng=np.random.default_rng(20261019)
raw=pd.DataFrame(rng.poisson(rng.uniform(.2,5,(240,16))),columns=genes);expr=np.log1p(raw.div(raw.sum(axis=1)+100,axis=0)*10000);patients=np.repeat(list('ABCD'),60)
scores,mu,sd,q=env['assign_layers'](expr,raw,patients);scalar=env['independent_labels'](expr,raw,patients)
assert np.array_equal(scores.layer.to_numpy(),scalar);assert (q.n_entry==60).all();assert len(scores)==240
receipt=dict(status='FROZEN_AB_SYNTHETIC_PASS',source=str(src.relative_to(R)),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),functions=names,AST_identity=True,synthetic_n=240,scalar_vector_all_equal=True,baseline='all accepted conventional CD8 cells across retained patients, cell-weighted ddof1',patient_quantiles='all accepted entry within patient, type7; not memory subset',research_AB_starts=0)
(D/'receipts/AB_PREFLIGHT.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
with (B/'R1/tables/all_original_cells_annotation_ledger.csv').open(encoding='utf-8') as f:rows=list(csv.DictReader(f))
for x in rows:
 x['R2_context_enter']=x['atlas_join_status']=='EXACT_JOIN';x['R2_CD8_candidate_enter']=x['R2_context_enter'] and x['atlas_level2']=='CD8 T cell';x['R2_reason']='EXACT_PUBLISHED_MEMBER_'+('BROAD_CD8_CANDIDATE' if x['R2_CD8_candidate_enter'] else 'LINEAGE_CONTEXT') if x['R2_context_enter'] else x['atlas_join_status'];x['final_conventional_CD8']='PENDING_EVIDENCE';x['final_memory_reference']='PENDING_EVIDENCE'
with (D/'tables/input_entry_exclusion_ledger.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
assert sum(x['R2_context_enter'] for x in rows)==21991 and sum(x['R2_CD8_candidate_enter'] for x in rows)==9380
