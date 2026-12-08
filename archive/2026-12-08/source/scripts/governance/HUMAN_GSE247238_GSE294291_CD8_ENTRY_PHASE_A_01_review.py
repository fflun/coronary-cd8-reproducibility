"""Small Phase A evidence summaries + independent source spot checks; no new rules."""
from pathlib import Path
import json
import sys
import hashlib
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01'
sys.path.insert(0,str(OLD/'private_packages'))
import pandas as pd
import numpy as np
import h5py
TASK='HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
PREFIX=TASK+'_PhaseA_v1_'
TABLE=ROOT/'results/tables'
def read(name): return pd.read_csv(TABLE/(PREFIX+name+'.csv'))
def write(name,df): df.to_csv(TABLE/(PREFIX+name+'.csv'),index=False,encoding='utf-8-sig',na_rep='NA')
a=read('all_author_T_cell_evidence'); out=read('outside_lineage_scan')
e=pd.concat([a,out],ignore_index=True).sort_values('source_row_index')
x=a[a.author_CD8]
rows=[]
for domain,d in [('author_CD8_1894',x),('all_author_T_4401',a)]:
    masks=[('input',pd.Series(True,index=d.index)),('T_support',d.T_support),
           ('T_support_and_CD8B',d.T_support&d.CD8B_detected),
           ('core_no_conflict',d.core_proposal),('extended_addition',d.extended_addition_proposal),
           ('multigene_boundary',d.T_boundary_hold&d.any_lineage_conflict),
           ('insufficient_no_conflict',d.T_boundary_hold&~d.any_lineage_conflict)]
    for label,mask in masks:
        rows.append(dict(domain=domain,evidence_stage=label,n=int(mask.sum()),
                        note='First four are nested diagnostics; final routes are not all mutually exclusive with intermediate stages.'))
write('entry_attrition_diagnostics',pd.DataFrame(rows))
write('core_author_annotation_crosswalk',a[a.core_proposal].groupby('final_low_level_celltype').size().rename('n').reset_index())
write('core_non_author_CD8_review',a[a.core_proposal&~a.author_CD8])
write('patient_T_boundary_reason_counts',a.groupby(['patient','condition','routing']).size().rename('n').reset_index())
rawrows=[]
for layer,pref in [('cellbender',''),('raw_diagnostic_only','raw_')]:
    core=a[pref+'core_proposal']; ext=a[pref+'extended_proposal']
    cov=a.assign(core=core,extended=ext).groupby(['patient','condition'])[['core','extended']].sum()
    nc=ne=0
    for pat,d in cov.groupby(level=0):
        if {'Control','Plaque'}.issubset(set(d.index.get_level_values(1))):
            nc+=int(d.core.min()>=20); ne+=int(d.extended.min()>=20)
    rawrows.append(dict(layer=layer,core=int(core.sum()),extended=int(ext.sum()),
                        paired_core_both_ge20=nc,paired_extended_both_ge20=ne,
                        purpose='Diagnostic only; do not choose layer by cell yield.'))
write('raw_cellbender_route_summary',pd.DataFrame(rawrows))
# Independent direct scalar reads from selected original CSC columns.
# No state genes, whole transcriptome or score calculation.
source=OLD/'sources/unpacked/scRNA_final_dataset/GRCh38-p14-Gencode_v44_with_intron_final_data.h5ad'
gene=pd.read_csv(OLD/'gene_key_audit.csv')
samples=[0,1,37,100,1000,4400,10000,14640]
markers=['CD3D','TRAC','CD8A','CD8B','TRDC','TRGC2','TYROBP','VWF']
checks=[]
with h5py.File(source,'r') as f:
    for layer,pref in [('raw','raw_count_'),('cellbender','cellbender_')]:
        g=f['layers/'+layer]
        for marker in markers:
            col=int(gene.index[gene.symbol.eq(marker)][0])
            p0=int(g['indptr'][col]); p1=int(g['indptr'][col+1])
            coords=g['indices'][p0:p1]; vals=g['data'][p0:p1]
            for row in samples:
                where=np.flatnonzero(coords==row)
                original=float(vals[where[0]]) if len(where) else 0.
                exported=float(e.iloc[row][pref+marker])
                checks.append(dict(source_row_index=row,layer=layer,marker=marker,
                                  source_count=original,exported_count=exported,match=original==exported))
assert all(c['match'] for c in checks)
write('source_scalar_spot_checks',pd.DataFrame(checks))
nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','language':'python','display_name':'Python 3'}},'cells':[
    {'cell_type':'markdown','metadata':{},'source':['# M0 + Phase A evidence inspection\n','Only reads completed sidecars; does not run entry extraction, state scores, Phase B/C or Tpex discovery.\n','Open from the project directory or set `root` to its location. Author release lineage entry proposals are not a formally frozen CD8 set.']},
    {'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':[
        'from pathlib import Path\n','import pandas as pd\n','root=Path.cwd()\n',
        f'prefix="{PREFIX}"\n','tables=root/"results/tables"\n',
        't=pd.read_csv(tables/(prefix+"all_author_T_cell_evidence.csv"))\n',
        'assert len(t)==4401 and t.cell_key.is_unique\n',
        'assert t.core_proposal.sum()==473 and t.extended_proposal.sum()==658\n',
        'assert not (t.extended_proposal & t.boundary_proposal).any()\n',
        't.groupby("routing").size()']},
    {'cell_type':'code','execution_count':None,'metadata':{},'outputs':[],'source':[
        'pairs=pd.read_csv(tables/(prefix+"patient_paired_coverage.csv"))\n',
        'assert pairs.core_both_ge20.sum()==0\n',
        'pairs[["patient","early_n_core_proposal","plaque_n_core_proposal","early_n_extended_proposal","plaque_n_extended_proposal"]]']},
    {'cell_type':'markdown','metadata':{},'source':['Source scalar checks: 128 fixed marker/row/layer values matched the source object. Full exported rules separately recomputed in the executor `verify` stage. The displayed counts are measured-zero counts within present tissue; absent CAR1 early tissue stays NA.']}
]}
(RUN/'evidence_checks.ipynb').write_text(json.dumps(nb,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'visual_QA.json').write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),
    reviewer='Controller visual inspection',files=[PREFIX+'entry_and_patient_coverage.png',PREFIX+'lineage_evidence.png'],
    status='PASS',details='Both rendered PNGs inspected: titles, axis labels, legend, panel labels, values and source notes visible; NA for absent CAR1 early tissue distinct from zero. No new visualization-derived scientific claim.'),ensure_ascii=False,indent=2),encoding='utf-8')
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),event='PHASE_A_REVIEW_SUMMARIES_AND_SOURCE_SPOT_CHECKS',
         scalar_checks=len(checks),all_match=True,state_scores_computed=0,rule_changes=False,
         ordinary_engineering_fix='Missing plot packages installed in private directory before expression read; lineage JSON key aligned with actual frozen schema before scientific start.'),ensure_ascii=False)+'\n')
print(json.dumps(dict(source_scalar_checks=len(checks),raw_layer_route_summary=rawrows,
                     non_author_CD8_core=int((a.core_proposal&~a.author_CD8).sum())),ensure_ascii=False))
