"""Output verification and descriptive packaging only; no enrichment rerun or DE."""
from pathlib import Path
import json,hashlib,shutil,itertools,sys
sys.path.append(str(Path(__file__).resolve().parents[2]/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1'
TABLE=OUT/'checks/ssh10_analysis_receipt/remote/analysis/tables';DER=OUT/'review';DER.mkdir(exist_ok=True)
FIG=ROOT/'results/figures';PREFIX='HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(name,ok,detail=''):
 checks.append(dict(check=name,PASS=bool(ok),detail=detail))
 pd.DataFrame(checks).to_csv(DER/'independent_checks.csv',index=False)
 assert ok,(name,detail)
cfg=json.loads((OUT/'design_freeze.json').read_text(encoding='utf8'))
for x in cfg['protected_inputs']:ck('protected_'+x['path'],sha(ROOT/x['path'])==x['sha256'])
d=pd.read_csv(TABLE/'gene_detection_and_rank_audit.csv');rank=pd.read_csv(TABLE/'rank_input.csv');cells=pd.read_csv(TABLE/'analysis_cells_610.csv');binary=pd.read_csv(TABLE/'detection_binary_853x610.csv').set_index('feature_id')
ck('binary_exact_cells',list(binary.columns)==list(cells.cell_key))
ck('binary_range',set(np.unique(binary.values))=={0,1})
ck('143_467',sum(cells.analysis_status=='Candidate')==143 and sum(cells.analysis_status=='Reference')==467)
for side in ['Candidate','Reference']:
 counts=binary.loc[d.feature_id,cells.loc[cells.analysis_status==side,'cell_key']].sum(axis=1).to_numpy()
 ck(side+'_853_detection',np.array_equal(counts,d[side.lower()+'_detected'].to_numpy()))
ck('detection_filter',np.array_equal(d.detection_pass,(d.candidate_detected/143>=.1)|(d.reference_detected/467>=.1)))
de=pd.read_csv(OUT/'inputs/de.csv').set_index('feature_id')
ck('unchanged_signed_log2FC',np.allclose(rank.logFC,de.loc[rank.feature_id,'logFC'],rtol=0,atol=1e-12))
ck('853_nondef',len(rank)==853 and not de.loc[rank.feature_id,'selection_or_previously_described'].any())
ck('rank_order',rank.feature_id.tolist()==rank.sort_values(['logFC','feature_id'],ascending=[False,True]).feature_id.tolist())
sets=json.loads((OUT/'inputs/gene_sets41.json').read_text());res=pd.read_csv(TABLE/'fgsea41_complete_results.csv');lead=pd.read_csv(TABLE/'leading_edge_genes.csv')
ck('all41',set(sets)==set(res.pathway) and len(res)==41)
tested=res[res.eligible].copy();p=tested.pval.to_numpy();o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
ck('independent_BH',np.allclose(q,tested.FDR,atol=1e-12,rtol=0))
ck('unavailable_is_NA',res.loc[~res.eligible,['ES','NES','pval','FDR']].isna().all().all())
values=rank.logFC.to_numpy();genes=rank.submitted_symbol.to_numpy();esrows=[]
for _,r in tested.iterrows():
 hit=np.isin(genes,sets[r.pathway]);w=np.abs(values)*hit
 steps=w/w.sum()-(~hit)/(~hit).sum();running=np.cumsum(steps)
 es=running.max() if running.max()>-running.min() else running.min()
 ck('ES_'+r.pathway,abs(es-r.ES)<1e-10)
 ck('size_'+r.pathway,int(hit.sum())==r['size'])
 lg=set(lead.loc[lead.pathway==r.pathway,'gene']);ck('leading_members_'+r.pathway,lg.issubset(set(genes[hit])))
 esrows.append(dict(pathway=r.pathway,independent_ES=es,fgsea_ES=r.ES,error=es-r.ES))
pd.DataFrame(esrows).to_csv(DER/'independent_ES.csv',index=False)
bypt=pd.read_csv(TABLE/'patient_gene_detection.csv')
for (pt,side),v in bypt.groupby(['patient','status']):
 cc=cells.loc[(cells.patient_unit_id==pt)&(cells.analysis_status==side),'cell_key']
 ck('per_patient_detection_'+pt+'_'+side,np.array_equal(binary.loc[v.feature_id,cc].sum(axis=1).to_numpy(),v.n_detected.to_numpy()) and (v.n_cells==len(cc)).all())
# Exact-term alignment only; different releases are explicitly not equivalent.
oldroot=ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01/enrichment'
old=pd.concat([pd.read_csv(oldroot/'main'/db/'results_with_BH.csv') for db in ['Hallmark','Reactome','GO_BP']],ignore_index=True)
old=old[['term','NES','BH_FDR','database','family_n','covered_n']].rename(columns={'term':'pathway','NES':'old_NES','BH_FDR':'old_FDR','database':'old_database','family_n':'old_BH_family_n','covered_n':'old_covered_n'})
comparison=res.merge(old,on='pathway',how='outer',validate='one_to_one')
comparison['comparison_scope']='Exact names only; releases/rank/coverage/test and BH families differ; no NES ratio'
comparison.to_csv(DER/'old_new_exact_name_comparison.csv',index=False)
contrib=[]
for _,r in tested.iterrows():
 z=lead[lead.pathway==r.pathway];rib=z.gene.str.match(r'^(RPL|RPS)')
 contrib.append(dict(pathway=r.pathway,NES=r.NES,FDR=r.FDR,size=r['size'],whole_set_n=r.whole_set_n,leading_n=len(z),report19_leading_n=int(z.report19.sum()),ribosomal_leading_n=int(rib.sum()),leading_genes=';'.join(z.gene),report19_leading_genes=';'.join(z.loc[z.report19,'gene'])))
pd.DataFrame(contrib).to_csv(DER/'leading_edge_contribution_summary.csv',index=False)
# Export requested machine-readable scientific tables, without workbook embellishment.
for p in list(TABLE.glob('*.csv'))+list(DER.glob('*.csv'))+[OUT/'gene_set_mapping_audit.csv']:
 dest=ROOT/'results/tables'/f'{PREFIX}_{p.stem}_v1.csv'
 if dest.exists():ck('no_overwrite_'+dest.name,sha(dest)==sha(p))
 else:shutil.copy2(p,dest)
# Static all-set figure: report all sets, including untestable NA.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(12.8,13.5));fig.subplots_adjust(left=.45,right=.85,top=.94,bottom=.10)
for i,(_,r) in enumerate(res.iterrows()):
 if not r.eligible:ax.text(0,i,'NA',ha='center',va='center',color='#666666',fontsize=8)
 else:
  col='#285F86' if r.NES<0 else '#BD6C29';mark='o' if r.FDR<.05 else ('D' if r.FDR<.25 else 'x')
  ax.scatter(r.NES,i,s=34,color=col,marker=mark)
 ax.text(2.45,i,f"{int(r['size'])}/{int(r.whole_set_n)}",va='center',fontsize=8)
ax.axvline(0,color='#888888',lw=.7);ax.set_xlim(-2.4,2.35);ax.set_yticks(range(len(res)),res.pathway);ax.invert_yaxis();ax.set_xlabel('NES: negative = reference-side; positive = candidate-side')
ax.set_title('GSE253903: fixed 41-set program analysis\n7 paired patients; 143 candidate / 467 reference cells',loc='left',fontsize=12,pad=16)
fig.text(.87,.95,'Rank / full set',fontsize=9)
fig.text(.45,.045,'Circle: FDR < 0.05; diamond: 0.05–0.25 exploratory; x: not reaching report line.\nNA: <5 covered genes. Sizes 5–9: low coverage. One BH family (36 tests).\nfgseaSimple 1.36.2; 10,000 permutations; frozen log2FC; MSigDB 7.5.1 + Cai Data 5.',fontsize=8)
for ext in ['png','pdf']:fig.savefig(FIG/f'{PREFIX}_all41_v1.{ext}',dpi=200)
plt.close(fig)
# Full gene-set leading-edge overlap, no new statistics.
sig=res.loc[res.FDR<.05,'pathway'].tolist();gsets={p:set(lead.loc[lead.pathway==p,'gene']) for p in sig};mat=np.array([[len(gsets[a]&gsets[b])/len(gsets[a]|gsets[b]) for b in sig] for a in sig])
fig,ax=plt.subplots(figsize=(11,10));im=ax.imshow(mat,cmap='Blues',vmin=0,vmax=1);ax.set_xticks(range(len(sig)),sig,rotation=90,fontsize=8);ax.set_yticks(range(len(sig)),sig,fontsize=8);fig.colorbar(im,ax=ax,label='Leading-edge Jaccard overlap');ax.set_title('Significant sets share contributing genes\nOverlapping sets are not independent biological confirmations',fontsize=11);fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(FIG/f'{PREFIX}_leading_edge_overlap_v1.{ext}',dpi=200)
plt.close(fig)
summary={'checks':len(checks),'all_pass':all(x['PASS'] for x in checks),'input_genes':len(d),'rank_genes':len(rank),'sets':len(res),'tested':len(tested),'significant':int((res.FDR<.05).sum()),'trend':int(((res.FDR>=.05)&(res.FDR<.25)).sum()),'low_coverage_significant':int(((res.FDR<.05)&(res['size']<10)).sum())}
(DER/'review_receipt.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary));print(pd.DataFrame(contrib).query('FDR<0.05').to_string(index=False))
