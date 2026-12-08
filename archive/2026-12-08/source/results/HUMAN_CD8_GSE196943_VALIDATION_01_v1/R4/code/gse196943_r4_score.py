"""One frozen-rule call on predeclared full accepted entry; no DE/GSEA."""
from pathlib import Path
import json,hashlib,ast,datetime,sys
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';P=B/'R3';D=B/'R4'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(n,x):(D/'receipts'/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
lock=json.loads((D/'receipts/ENTRY_FREEZE.json').read_text(encoding='utf-8'))
assert lock['entry_resolved_for_bounded_RNA_scope'] and not lock['AB_previously_started']
assert not (D/'receipts/AB_START.json').exists(),'Already started; inspect receipts and reuse existing scores, never repeat automatically'
assert sha(D/'tables/cell_adjudication.csv')==lock['membership_sha256'] and sha(D/'reports/ANNOTATION_CRITERIA.md')==lock['criteria_sha256'] and sha(D/'reports/ADJUDICATION.md')==lock['adjudication_sha256']
source=D/'code/frozen_ab_core.py';old=ast.parse((D/'code/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py').read_text(encoding='utf-8'));new=ast.parse(source.read_text(encoding='utf-8'));names=['z_scores','assign_layers','independent_labels']
assert {x.name:ast.dump(x,include_attributes=False) for x in old.body if isinstance(x,ast.FunctionDef) and x.name in names}=={x.name:ast.dump(x,include_attributes=False) for x in new.body if isinstance(x,ast.FunctionDef)}
env={};exec(compile(source.read_text(encoding='utf-8'),str(source),'exec'),env);gs=env['GENES']
prior=json.loads((D/'code/AB_PREFLIGHT.json').read_text(encoding='utf-8'));assert prior['AST_identity'] and prior['scalar_vector_all_equal']
# New join interface only: keyed reordering preserves full-library denominators and selection.
syn=pd.DataFrame(dict(cell_key=['b','a','c'],UMI=[100,200,300],include=[True,False,True])).set_index('cell_key');synraw=pd.DataFrame(dict(cell_key=['a','b','c'],TCF7=[2,3,4])).set_index('cell_key');assert synraw.loc[syn[syn.include].index,'TCF7'].tolist()==[3,4]
save('SCORING_INTERFACE_PREFLIGHT.json',dict(status='PASS',source_AST_identity=True,prior_synthetic_receipt_sha256=sha(D/'code/AB_PREFLIGHT.json'),new_keyed_join_synthetic=True,Python=sys.version,numpy=np.__version__,pandas=pd.__version__,real_AB_started=False))
allm=pd.read_csv(D/'tables/cell_adjudication.csv').set_index('cell_key');m=allm[allm.entry_included];assert len(m)==8571 and m.index.is_unique
raw=pd.read_csv(P/'remote/cd8/marker_counts.csv.gz').set_index('cell_key').loc[m.index,gs];expr=pd.read_csv(P/'remote/cd8/marker_logdata.csv.gz').set_index('cell_key').loc[m.index,gs]
err=float(np.max(np.abs(np.log1p(raw.to_numpy()/m.nCount_RNA.to_numpy()[:,None]*10000)-expr.to_numpy())));assert err<1e-12
save('AB_START.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),membership_sha256=lock['membership_sha256'],entry=8571,patients=sorted(m.patient.unique()),source_function_sha256=sha(source),full_gene_normalization_max_error=err,reference_used_for_standardization=False))
s,mu,sd,q=env['assign_layers'](expr,raw,m.patient.to_numpy())
result=m.join(s.drop(columns='patient_unit'));result.to_csv(D/'tables/frozen_AB_members.csv.gz');q.to_csv(D/'tables/patient_full_entry_quantiles.csv',index=False);pd.DataFrame(dict(gene=gs,mean=mu.to_numpy(),sd_ddof1=sd.to_numpy())).to_csv(D/'tables/full_entry_standardization.csv',index=False)
scalar=env['independent_labels'](expr,raw,m.patient.to_numpy());match=np.array_equal(s.layer.to_numpy(),scalar)
save('AB_SCALAR_CHECK.json',dict(all_equal=match,n=len(s),different=int(np.sum(s.layer.to_numpy()!=scalar))));assert match,'Inspect saved scores; no repeat score call'
rows=[]
for p in list('ABCDEFGHIJKL'):
 a=result[result.patient==p];allp=allm[allm.patient==p];counts=a.layer.value_counts();knownref=a[a.reference_included];refcounts=knownref.layer.value_counts()
 rows.append(dict(patient=p,entry=len(a),identity_excluded=int(allp.identity_decision.eq('EXCLUDE').sum()),identity_pending=int(allp.identity_decision.eq('PENDING').sum()),A=int(counts.get('A',0)),B=int(counts.get('B',0)),A_plus_B=int(counts.get('A',0)+counts.get('B',0)),C=int(counts.get('C',0)),U=int(counts.get('U',0)),all_entry_AB_at_least5=bool(counts.get('A',0)+counts.get('B',0)>=5) if len(a) else 'NA_NO_ENTRY',reference_members_confirmed=int(len(knownref)),reference_members_pending=int(allp.reference_decision.eq('PENDING').sum()),formal_candidate_AB='NA_REFERENCE_NOT_FROZEN' if len(a) else 'NA_NO_SOURCE_ENTRY',formal_reference_CU='NA_REFERENCE_NOT_FROZEN' if len(a) else 'NA_NO_SOURCE_ENTRY',formal_pair_eligible='NA_NOT_EVALUABLE',reason='MEMBERSHIP_EVIDENCE_INSUFFICIENT_NOT_A_TESTED_PATIENT_COUNT_FAILURE' if len(a) else 'H_I_SOURCE_ANNOTATION_ABSENT'))
cover=pd.DataFrame(rows);cover.to_csv(D/'tables/patient_AB_and_pair_readiness.csv',index=False,encoding='utf-8-sig')
save('AB_COMPLETE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='AB_ENTRY_COUNTS_COMPLETE_REFERENCE_NOT_ESTABLISHED',real_AB_runs=1,entry=8571,patients=10,layer_counts={k:int(v) for k,v in s.layer.value_counts().to_dict().items()},all_entry_AB_ge5_patients=int(sum(x is True for x in cover.all_entry_AB_at_least5)),reference_include=0,formal_pairs=None,formal_design_df=None,formal_readiness='NOT_READY_MEMBER_EVIDENCE',minimum_candidate=5,minimum_reference=10,minimum_pairs=6,minimum_df=5,scalar_vector_identical=True,all_entry_cell_weighted_ddof1=True,patient_quantiles_all_entry_type7=True,reference_subset_normalization=False,edgeR_runs=0,GSEA_runs=0))
print((D/'receipts/AB_COMPLETE.json').read_text(encoding='utf-8'))
