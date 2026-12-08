from pathlib import Path
import csv,json,gzip,hashlib,datetime
ROOT=Path(__file__).resolve().parents[1];W=ROOT/'reports/audit/HUMAN_CD8_PROJECT_AUDIT_20261018_v1'
W.mkdir(parents=True,exist_ok=False)
for d in ['code','tables','receipts']: (W/d).mkdir()
put=lambda p,x:p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
put(W/'receipts/AUTHORIZATION.json',dict(task='read-only project audit after IFN completion',user_message='Sentinel_c781efd8fa348191807e21c5997ba1dc',further_exploration='Sentinel_e216bc5cacb48191a55f3729c7053ac6',code_constraint='Sentinel_9d1161f271e48191a7b98284bbc9acb2',no_scientific_reanalysis=True,time=datetime.datetime.now(datetime.timezone.utc).isoformat()))
targets={
'protein':['inputs/cells.csv','inputs/definition.csv','tables/cell_backgrounds.csv.gz','tables/patient_group_counts.csv','tables/selected_thresholds.csv','tables/TR_Tcm_library_QC.csv','tables/TR_Tcm_depth_library_QC.csv','tables/TR_Tcm_all_genes.csv'],
'clinical':['tables/donor_analysis_input.csv','tables/all_48_tests_with_BH.csv'],
'regression':['tables/all_24_indicator_effects.csv','tables/model_diagnostics.csv'],
'pauli':['tables/all_8_tests_with_BH.csv','tables/patient_endpoints.csv'],
'dpt':['remote/analysis/k15/root2/all2698_dpt.csv','remote/analysis/six_combination_candidate_summary.csv','inputs/cells.csv']}
roots={'protein':'HUMAN_CD8_PROTEIN_BACKGROUND_01_v1','clinical':'HUMAN_GSE314596_CLINICAL_01_v1','regression':'HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1','pauli':'HUMAN_PAULI_CLINICAL_01_v1/run01','dpt':'HUMAN_CD8_PAGA_DPT_01_v1'}
out=[]
for k,paths in targets.items():
 for rel in paths:
  p=ROOT/'results'/roots[k]/rel
  opener=gzip.open if p.suffix=='.gz' else open
  with opener(p,'rt',encoding='utf-8-sig',newline='') as f:
   r=csv.DictReader(f);first=next(r);n=1+sum(1 for _ in r)
  out.append(dict(domain=k,path=p.relative_to(ROOT).as_posix(),rows=n,columns=list(first),first=first))
put(W/'receipts/SCHEMAS.json',out)
print(json.dumps(out,ensure_ascii=False,indent=2))
