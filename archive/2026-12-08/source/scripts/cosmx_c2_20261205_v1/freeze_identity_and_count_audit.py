"""Freeze evidence-based identity decision before regional outcome computation."""
from preflight_and_prepare import ROOT,RUN,TAB,dump
import json
import pandas as pd
import numpy as np
decision={
 'status':'UNRESOLVED_C2_CORRESPONDENCE',
 'confirmed_C2_clusters':[],
 'empty_list_means':'No cluster can yet be certified as the frozen C2 equivalent; not evidence that zero C2 cells are present.',
 'diagnostic_candidate_cluster':'0',
 'diagnostic_selection_basis':'Highest TCF7 detection with CCR7/SELL/CD44 expression, selected without anatomical labels',
 'query_cluster_namespace':'CosMx primary clusters only, unrelated to reference cluster numbering',
 'support':['Cluster 0 has highest TCF7/CCR7/SELL/CD44 detection and supportive IL7R',
            'TCF7-positive cells and cells coexpressing other core markers are present'],
 'not_support':['Cluster 0 also has higher NKG7/GZMB/PRF1 detection and relative expression than remaining strict CD8 entries, unlike frozen C2 contrast',
                'Reference vs query logFC correlation over 66 shared genes is 0.054 (excluding four definition genes: -0.002); this is descriptive, not a classification cutoff',
                'Cluster 1 is rich in ACTA2/TAGLN/COL1A1 signals; cluster 2 has lower detection depth; these cannot be relabeled to create a low-effector target',
                'Five prespecified sensitivity branches do not yield a clear consistently aligned C2 cluster'],
 'next_scope':'Recount frozen early-like regional baseline and diagnostic cluster-0 comparisons. Do not report them as confirmed stem-like/C2 regional effects.',
 'review_time_local':'2026-12-05',
 'region_statistics_not_yet_computed':True,
 'limitations':['No ADT/TCR; targeted panel lacks LEF1/TRAC/TRDC',
                'Strict CD8 entry has potential dropout and segmentation ambiguity; retained unchanged',
                'Three donors have 369/43/8 strict cells; primary identity analysis uses all sections of severe donor only']}
assert not (RUN/'identity_decision.json').exists()
dump(RUN/'identity_decision.json',decision)
rows=[]
for name in ['Severe_S496626','Moderate_S496624','Mild_S496622']:
 p=next((ROOT/'results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/downloads'/name).glob('*exprMat_file.csv.gz'))
 controls=pd.read_csv(p,usecols=['fov','cell_ID','NegativeAdd'])
 controls['cell_key']=[f'{name}_f{int(f)}_c{int(c)}' for f,c in zip(controls.fov,controls.cell_ID)]
 controls=controls.set_index('cell_key')
 x=pd.read_csv(RUN/'inputs'/f'{name}_T_context_counts.csv.gz').set_index('cell_key')
 md=pd.read_csv(RUN/'inputs'/f'{name}_blind_metadata.csv').set_index('cell_key').loc[x.index]
 delta=md.nCount_RNA-x.sum(axis=1)
 matched=bool((delta==controls.loc[x.index,'NegativeAdd']).all())
 assert matched
 rows.append({'sample':name,'T_context_QC_cells':len(x),'all_delta_equals_NegativeAdd':matched,
   'delta_min':int(delta.min()),'delta_max':int(delta.max()),'delta_sum':int(delta.sum()),
   'interpretation':'Published metadata nCount_RNA includes NegativeAdd control. QC kept metadata unchanged; new normalization uses biological probes only.'})
dump(RUN/'count_totals_control_resolution.json',rows)
print(json.dumps(rows,ensure_ascii=False,indent=2))
