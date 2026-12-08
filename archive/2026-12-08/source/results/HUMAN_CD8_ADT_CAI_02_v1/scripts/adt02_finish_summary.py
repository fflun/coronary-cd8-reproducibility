from pathlib import Path
import json,pandas as pd
run=Path('C:/Users/CYZ20/Documents/单细胞测序/results/HUMAN_CD8_ADT_CAI_02_v1');td=run/'tables';c=json.loads((run/'config.json').read_text(encoding='utf-8'))
p=dict(c['old_programs']);p.update({'D_'+k:v for k,v in c['discovery_programs'].items()})
pd.DataFrame([dict(program1=a,program2=b,n_intersection=len(set(x)&set(y)),genes=';'.join(sorted(set(x)&set(y))),jaccard=len(set(x)&set(y))/len(set(x)|set(y))) for a,x in p.items() for b,y in p.items()]).to_csv(td/'program_overlap.csv',index=False)
st=pd.read_csv(td/'cell_Wilcoxon_all_comparisons.csv');ps=pd.read_csv(td/'patient_paired_t_all_comparisons.csv');tt=pd.read_csv(td/'thresholds_qualified.csv')
r=dict(status='SUMMARY_COMPLETE',n_cells=len(pd.read_csv(td/'cell_values_scores.csv.gz')),n_labels=len(pd.read_csv(td/'cell_labels_all_schemes.csv.gz')),n_cell_tests=len(st),n_finite_cell_tests=int(st.p.notna().sum()),n_patient_tests=len(ps),n_finite_patient_tests=int(ps.p.notna().sum()),n_unconverged_threshold_rows=int((~tt.converged).sum()),repair='Original R summary completed statistics but syntax error in final overlap export; fixed script and resumed only overlap/final receipt from saved tables; no scientific rerun')
(run/'summary_complete.json').write_text(json.dumps(r,indent=2),encoding='utf-8');print(json.dumps(r))
print(tt.groupby(['method','marker']).agg(rows=('marker','size'),converged=('converged','sum'),usable=('usable_model_gate','sum')).to_string())
