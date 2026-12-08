"""Original frozen rule functions, extracted unchanged; no DE/background substitution."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import ast,json,math,sys,hashlib
import numpy as np,pandas as pd
from g314596_control import RUN,sha,put
REC=RUN/'recovery01';EXP=REC/'full_input_export_v2';OUT=REC/'rule_transfer'
receipt=json.loads((EXP/'input_export_receipt.json').read_text());assert receipt['status']=='INPUT_EXPORT_PASS'
OUT.mkdir(exist_ok=False)
source=RUN/'code/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py'
tree=ast.parse(source.read_text(encoding='utf-8-sig'))
names=['z_scores','assign_layers','independent_labels'];nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
assert len(nodes)==3
SPEC=json.loads((RUN/'inputs/rule_spec.json').read_text());GENES=SPEC['memory8']+SPEC['effector4']+SPEC['cytotoxic4'];LAYERS=['A','B','C','U']
env=dict(np=np,pd=pd,math=math,SPEC=SPEC,GENES=GENES,LAYERS=LAYERS)
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(source),'exec'),env)
# Synthetic input exercises original functions and independent scalar implementation.
rng=np.random.default_rng(20261011);toy=pd.DataFrame(rng.poisson(1.5,(80,16)),columns=GENES)
toy.loc[:15,SPEC['memory8']]=8;toy.loc[:15,SPEC['terminal2']]=0
toy.loc[16:31,SPEC['memory8']]=0;toy.loc[16:31,SPEC['effector4']+SPEC['cytotoxic4']]=8
te=np.log1p(toy*10000/(toy.sum(axis=1).to_numpy()[:,None]+1000));pts=np.repeat(['toy1','toy2'],40)
tl,_,_,_=env['assign_layers'](te,toy,pts)
assert set(tl.layer)==set(LAYERS) and np.array_equal(tl.layer,env['independent_labels'](te,toy,pts))
put(OUT/'environment_receipt.json',dict(status='PASS',real_expression_read=False,python=sys.version,numpy=np.__version__,pandas=pd.__version__,original_source_sha256=sha(source),extracted_functions=names,function_AST_changed=False,all_four_synthetic_branches=True,scalar_vector_agreement=True))
raw=pd.read_csv(EXP/'rule_gene_raw_counts.csv.gz').set_index('cell_key')
cells=pd.read_csv(EXP/'full_entry_metadata.csv');clinical=pd.read_csv(RUN/'tables/cell_clinical_overlay.csv',low_memory=False).set_index('cell_key')
assert list(raw.index)==list(cells.cell_key) and list(raw.columns)==GENES and len(raw)==13330
raw=raw.reset_index(drop=True);assert np.isfinite(raw.to_numpy()).all() and (raw.to_numpy()>=0).all()
expr=np.log1p(raw.mul(10000).div(cells.full_gene_UMI.astype(float),axis=0))
scores,mu,sd,q=env['assign_layers'](expr,raw,cells.patient_unit)
ind=env['independent_labels'](expr,raw,cells.patient_unit)
assert np.array_equal(scores.layer.to_numpy(),ind)
joined=pd.concat([cells,scores.drop(columns='patient_unit')],axis=1)
joined['HF_etiology']=clinical.loc[cells.cell_key,'HF etiology'].to_numpy()
joined['external_label']=joined.layer+'_transfer_v1';joined['is_AB']=joined.layer.isin(['A','B'])
joined['frozen_naive_Tcm_like_annotation']=joined.cd8_broad_annotation_reviewed_v1=='naive_Tcm_like'
joined['model_background_status']='PENDING_EXPLICIT_ADAPTATION_NO_DE'
joined.to_csv(OUT/'cell_rule_sidecar.csv',index=False,encoding='utf-8-sig')
q.to_csv(OUT/'patient_thresholds.csv',index=False)
pd.DataFrame({'gene':GENES,'mean_log1p_CP10K':mu.values,'sd_ddof1':sd.values,'n_baseline':len(cells)}).to_csv(OUT/'gene_standardization.csv',index=False)
coverage=[]
for scope,sub in [('ALL_FROZEN_CD8_DESCRIPTIVE',joined),('FROZEN_CLUSTER6_PROPOSED_BACKGROUND_ONLY',joined[joined.frozen_naive_Tcm_like_annotation])]:
 for unit,d in sub.groupby('patient_unit',sort=True):
  z=d.layer.value_counts().reindex(LAYERS,fill_value=0);ab=int(z.A+z.B);cu=int(z.C+z.U)
  coverage.append(dict(scope=scope,patient_unit=unit,sampleID=d.sampleID.iloc[0],HF_etiology=d.HF_etiology.iloc[0],n_cells=len(d),A=int(z.A),B=int(z.B),C=int(z.C),U=int(z.U),AB=ab,CU=cu,AB_fraction=ab/len(d),original_5_10_coverage=(ab>=5 and cu>=10),model_executed=False))
pd.DataFrame(coverage).to_csv(OUT/'patient_layer_coverage.csv',index=False)
put(OUT/'receipt.json',dict(status='RULE_TRANSFER_COMPLETE_BACKGROUND_MODEL_NOT_STARTED',entry_cells=len(joined),samples=joined.sampleID.nunique(),patient_units=joined.patient_unit.nunique(),layers={k:int(v) for k,v in joined.layer.value_counts().items()},baseline='ALL_13330_FROZEN_GSE314596_CD8_CELL_WEIGHTED',normalization='ln(1+10000*raw/full_33538_gene_UMI)',quantiles='within_patient_all_entry_linear_type7',source_functions_sha256=sha(source),scalar_QA_n=13330,scalar_QA_mismatch=0,AB_thresholds_changed=False,DE_runs=0,fgsea_runs=0,original_input_SHA256=receipt['source_SHA256_pre']))
print((OUT/'receipt.json').read_text())
