from pathlib import Path
import json,hashlib,math
import numpy as np,pandas as pd
from g314596_control import RUN,sha,put
A=RUN/'analysis01';R=A/'remote';I=A/'inputs';T=A/'tables';cfg=json.loads((A/'design_freeze.json').read_text());checks=[]
def ck(name,value,detail=''):
 checks.append(dict(check=name,passed=bool(value),detail=str(detail)))
 if not value:raise AssertionError(name+': '+str(detail))
def close(a,b,tol=1e-9):return np.allclose(a,b,atol=tol,rtol=tol,equal_nan=True)
def bh(p,n=None):
 p=np.asarray(p,float);out=np.full(len(p),np.nan);idx=np.flatnonzero(np.isfinite(p));order=idx[np.argsort(p[idx],kind='stable')];m=len(idx) if n is None else n
 out[order]=np.minimum(1,np.minimum.accumulate((p[order]*m/np.arange(1,len(order)+1))[::-1])[::-1]);return out
for v in cfg['staged']:ck('staged:'+v['path'],sha(A/v['path'])==v['sha256'])
for v in cfg['protected_inputs']:ck('protected:'+v['path'],sha(Path(v['path']))==v['sha256'])
ck('exit_zero',json.loads((R/'exit.json').read_text())['exit']==0)
ck('all_branches_complete',json.loads((R/'completion_receipt.json').read_text())['DE_fits']==21)
ck('actual_driver_equal',sha(A/'code/g314596_analysis.R')==sha(R/'code/g314596_analysis.R'))
members=pd.read_csv(I/'branch_members.csv');cells=pd.read_csv(I/'cells.csv').set_index('cell_key');bs=pd.read_csv(I/'branch_status.csv').set_index('branch')
raw=pd.read_csv(RUN/'recovery01/full_input_export_v2/rule_gene_raw_counts.csv.gz').set_index('cell_key')
bg=cells[cells.frozen_naive_Tcm_like_annotation]
primary_pts=[];u_pts=[]
for pt,d in bg.groupby('patient_unit'):
 n=d.layer.isin(['A','B']).sum();ref=d.layer.isin(['C','U']).sum();u=(d.layer=='U').sum()
 if n>=5 and ref>=10:primary_pts.append(pt)
 if n>=5 and u>=10:u_pts.append(pt)
ck('primary_16',len(primary_pts)==16);ck('U_11',len(u_pts)==11)
sets=json.loads((I/'gene_sets41.json').read_text());defs=set(pd.read_csv(I/'definition.csv').gene);core=set(pd.read_csv(I/'core17.csv').pathway)
allres=pd.read_csv(R/'programs/all_branches_all41.csv');ck('861_rows',len(allres)==861)
ledger=pd.read_csv(R/'de/primary_filter_ledger.csv').set_index('feature_id');mainpb=pd.read_csv(R/'pseudobulk/P16_full_counts.csv.gz').set_index('feature')
cutoff=10/np.median(mainpb.sum(axis=0))*1e6;above=((mainpb/mainpb.sum(axis=0))*1e6>=cutoff).sum(axis=1)
mask=(above>=14.2-1e-14)&(mainpb.sum(axis=1)>=15-1e-14)
ck('33538_gene_primary_filter',np.array_equal(mask,ledger.loc[mask.index,'keep']))
ck('1170_filter',mask.sum()==1170)
rule_errors=[];summary=[];esmax=0;lcmax=0
for branch in cfg['branches']:
 m=members[members.branch==branch];mkeys=set(m.cell_key);d=cells.loc[m.cell_key]
 ck(branch+':unique_cells',len(mkeys)==len(m))
 ck(branch+':cluster6_only',(d.cd8_partition_reviewed_v1==6).all())
 pts=u_pts if branch.startswith('U11') or branch=='P_sameU' else primary_pts
 if branch.startswith('LOO_'):
  omit=branch[4:];pts=[pt for pt in pts if not (bg[bg.patient_unit==pt].sampleID==omit).any()]
 expected=[]
 for pt in pts:
  sub=bg[bg.patient_unit==pt];ref=sub[sub.layer.isin(['U'] if branch.startswith('U11') else ['C','U'])];can=sub[sub.layer.isin(['A','B'])]
  if branch.endswith('_depth'):
   for field in ['full_gene_UMI','full_nFeature']:can=can[np.log1p(can[field]).between(np.log1p(ref[field]).min(),np.log1p(ref[field]).max())]
  expected+=list(ref.index)+list(can.index)
 ck(branch+':independent_membership',mkeys==set(expected))
 lib=pd.read_csv(R/f'de/{branch}/library_QC.csv');design=pd.read_csv(R/f'de/{branch}/design_matrix.csv').set_index('library')
 ck(branch+':design_rank',np.linalg.matrix_rank(design.to_numpy())==len(pts)+1)
 ck(branch+':coefficient_direction',np.array_equal(design['candidate_statuscandidate'],(lib.arm=='candidate').astype(int)))
 c16=pd.read_csv(R/f'pseudobulk/{branch}_rule16_counts.csv').set_index('feature');mx=0
 for l,g in m.groupby('library',sort=False):
  independent=raw.loc[g.cell_key].sum();mx=max(mx,float(np.abs(c16[l]-independent.reindex(c16.index)).max()))
  lr=lib[lib.library==l].iloc[0];ck(branch+':library_UMI:'+l,lr.total_UMI==cells.loc[g.cell_key,'full_gene_UMI'].sum())
 rule_errors.append(dict(branch=branch,max_integer_error=mx,libraries=len(lib),genes=16));ck(branch+':raw_rule16_aggregation',mx==0)
 ck(branch+':TMM_geomean_one',abs(np.log(lib['norm.factors']).mean())<1e-12)
 de=pd.read_csv(R/f'de/{branch}/fixed853_effects.csv');ev=de[de.estimable];ck(branch+':fixed853',len(de)==853)
 ck(branch+':BH853',close(de.FDR_fixed853,bh(de.PValue,n=853)))
 ck(branch+':no_definition_endpoints',not(set(de.source_symbol)&defs))
 rank=pd.read_csv(R/f'programs/{branch}/rank_input.csv');expected_rank=ev.sort_values(['logFC','source_feature_id'],ascending=[False,True],kind='stable')
 ck(branch+':rank_complete_order',list(rank.source_feature_id)==list(expected_rank.source_feature_id))
 ck(branch+':rank_values',close(rank.logFC,expected_rank.logFC))
 lc=pd.read_csv(R/f'de/{branch}/target_logCPM.csv').set_index('target_feature_id');delta=pd.read_csv(R/f'de/{branch}/patient_deltas.csv').set_index('source_feature_id')
 for pt in pts:
  dl=lib[lib.patient_unit==pt];ca=dl.loc[dl.arm=='candidate','library'].iloc[0];re=dl.loc[dl.arm=='reference','library'].iloc[0]
  v=lc.loc[ev.target_feature_ids,ca].to_numpy()-lc.loc[ev.target_feature_ids,re].to_numpy();ck(branch+':paired_logCPM_delta:'+pt,close(v,delta.loc[ev.source_feature_id,pt]))
 if branch=='P16':
  filtered=mainpb.loc[mask];ck('P16_filtered_library_sizes',close(filtered.sum(axis=0).reindex(lib.library),lib['lib.size']))
  eff=lib.set_index('library').effective_library.reindex(filtered.columns);prior=2*eff/eff.mean()
  independent=np.log2((filtered+prior)/(eff+2*prior)*1e6)
  err=float(np.abs(independent.loc[lc.index,lc.columns]-lc).max().max());lcmax=max(lcmax,err);ck('P16_independent_prior2_logCPM',err<1e-10,err)
 g=pd.read_csv(R/f'programs/{branch}/all41.csv');ck(branch+':41_complete',set(g.pathway)==set(sets) and len(g)==41)
 ck(branch+':dual_BH_all',close(g.padj_all,bh(g.pval)))
 q=np.full(len(g),np.nan);idx=g.core17.to_numpy();q[idx]=bh(g.loc[idx,'pval']);ck(branch+':dual_BH_primary',close(g.padj_discovery17,q))
 ck(branch+':core17_fixed',set(g.loc[g.core17,'pathway'])==core)
 le=pd.read_csv(R/f'programs/{branch}/leading_edge.csv');names=rank.source_symbol.to_numpy();scores=rank.logFC.to_numpy()
 for _,r in g.iterrows():
  hit=np.isin(names,sets[r.pathway]);size=int(hit.sum());ck(branch+':size:'+r.pathway,size==r['size'])
  if not r.eligible:
   ck(branch+':NA:'+r.pathway,pd.isna(r.NES) and pd.isna(r.pval));continue
  walk=np.cumsum(np.where(hit,np.abs(scores)/np.abs(scores[hit]).sum(),-1/(len(scores)-size)))
  peak=int(np.argmax(walk));trough=int(np.argmin(walk));es=walk[peak] if walk[peak]>-walk[trough] else walk[trough]
  err=abs(es-r.ES);esmax=max(esmax,err);ck(branch+':independent_ES:'+r.pathway,err<1e-10,err)
  lead=set(names[hit & ((np.arange(len(names))<=peak) if es>0 else (np.arange(len(names))>trough))])
  ck(branch+':independent_leading_edge:'+r.pathway,lead==set(le[le.pathway==r.pathway].gene))
  qv=r.padj_discovery17 if r.core17 else r.padj_all
  grade=('OPPOSITE_DIRECTION' if not r.same_direction else ('PRIMARY_SUPPORT' if r.core17 else 'SUPPLEMENTARY_SUPPORT') if qv<.05 else 'SAME_DIRECTION_EXPLORATORY' if qv<.25 or r.pval<.05 else 'DIRECTION_ONLY')
  ck(branch+':grade:'+r.pathway,grade==r.evidence_grade)
 summary.append(dict(branch=branch,patients=len(pts),candidate=int(bs.loc[branch,'candidate']),reference=int(bs.loc[branch,'reference']),estimable=len(ev),fixed19_estimable=int(ev.fixed19.sum()),fixed19_FDR05=int(((ev.FDR_fixed853<.05)&ev.fixed19).sum()),all_tested=int(g.eligible.sum()),core_tested=int((g.eligible&g.core17).sum()),core_same=int(g.loc[g.core17,'same_direction'].eq(True).sum()),primary_support=int((g.evidence_grade=='PRIMARY_SUPPORT').sum()),primary_exploratory=int(((g.evidence_grade=='SAME_DIRECTION_EXPLORATORY')&g.core17).sum()),core_direction_only=int(((g.evidence_grade=='DIRECTION_ONLY')&g.core17).sum()),all_same=int(g.same_direction.eq(True).sum())))
pd.DataFrame(summary).to_csv(T/'branch_summary.csv',index=False)
pd.DataFrame(rule_errors).to_csv(T/'independent_rule16_pseudobulk_check.csv',index=False)
pd.DataFrame(checks).to_csv(T/'independent_checks.csv',index=False)
put(A/'verification_receipt.json',dict(status='PASS',checks=len(checks),independent_ES_max_error=esmax,independent_primary_logCPM_max_error=lcmax,branches=21,scope='Independent membership, raw16 integer aggregation, all-gene primary filtering, design direction/rank, logCPM/deltas, BH853/dualBH, rank, ES, leading-edge, grades and source hashes. No second edgeR fit or permutation rerun; same analyst, independent arithmetic implementation.'))
print(pd.DataFrame(summary).to_string(index=False));print('CHECKS',len(checks),'ES_MAX',esmax,'LOGCPM_MAX',lcmax)
