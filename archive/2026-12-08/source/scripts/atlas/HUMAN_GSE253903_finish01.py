"""Read completed feasibility evidence; no new expression, identity or clinical analysis."""
import base64,csv,gzip,hashlib,json,shutil,sys
from pathlib import Path
import pandas as pd
import numpy as np
import HUMAN_GSE253903_resume01 as r
t=r.t; ROOT=t.ROOT; RUN=r.RUN
PREFIX='HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01'
TAB=ROOT/'results/tables'; FIG=ROOT/'results/figures'

def collect_large():
 payload='rootpath='+repr(t.REMOTE)+'\n'+r'''
import json,gzip,base64,hashlib,os,time
from pathlib import Path
root=Path(rootpath); w=root/'coarse';final=root/'coarse_finalize01'
assert json.loads((w/'exit.json').read_text())['exit']==1
assert json.loads((final/'exit.json').read_text())['exit']==0
assert json.loads((final/'receipt.json').read_text())['status']=='COARSE_FEASIBILITY_EXECUTION_COMPLETE'
p=w/'barcode_coarse_annotation.csv';b=p.read_bytes();z=gzip.compress(b,compresslevel=6,mtime=0)
print(json.dumps(dict(source=str(p),source_bytes=len(b),source_sha256=hashlib.sha256(b).hexdigest(),gz_bytes=len(z),gz_sha256=hashlib.sha256(z).hexdigest(),data=base64.b64encode(z).decode())))
'''
 x=json.loads(t.request('ssh40_large_metadata_collect',payload));b=base64.b64decode(x.pop('data'))
 assert hashlib.sha256(b).hexdigest()==x['gz_sha256'];raw=gzip.decompress(b)
 assert hashlib.sha256(raw).hexdigest()==x['source_sha256']
 p=RUN/'remote/coarse/barcode_coarse_annotation.csv.gz';p.parent.mkdir(exist_ok=True,parents=True)
 with p.open('xb') as f:f.write(b)
 t.save(RUN/'large_metadata_transport.json',x);print(json.dumps(x,indent=2))

def read(p):return pd.read_csv(p,true_values=['TRUE','True'],false_values=['FALSE','False'],keep_default_na=True)
def export(df,name):
 p=TAB/(PREFIX+'_'+name+'_v2.csv');assert not p.exists();df.to_csv(p,index=False,na_rep='NA')
 return p

def summarize():
 w=RUN/'remote/coarse'; q=RUN/'remote/qc'
 md=read(w/'barcode_coarse_annotation.csv.gz');s=read(w/'sample_CD8_coverage.csv')
 design=read(r.BASE/'remote/prepare/sample_design.csv');inp=read(q/'sample_input_qc_summary.csv')
 qc=pd.concat([read(q/g/'barcode_qc.csv') for g in design.gsm],ignore_index=True)
 checks=[]
 def check(k,c):checks.append(dict(check=k,pass_check=bool(c)))
 check('12_gsms_match_source_design',set(s.gsm)==set(design.gsm) and len(s)==12)
 check('input_barcode_unique',qc.cell_key.is_unique)
 check('QC_barcode_unique',md.cell_key.is_unique)
 check('QC_barcode_set_closure',set(md.cell_key)==set(qc.loc[qc.basic_qc_pass,'cell_key']))
 check('input_counts_sum',len(qc)==int(s.input_barcodes.sum()))
 check('QC_counts_sum',len(md)==int(s.basic_qc_keep.sum()))
 check('all_scrublet_evaluated',inp.scrublet_status.eq('PASS').all() and md.doublet_prediction.notna().all())
 check('CD8_subset_T',(~md.provisional_CD8 | md.provisional_T).all())
 check('CD8_no_mixed_gamma_dual',(~md.loc[md.provisional_CD8,['cross_lineage_flag','gamma_delta_boundary','CD4_CD8_dual_flag']]).all().all())
 check('CD8_excludes_predicted_doublets',not md.loc[md.provisional_CD8,'doublet_prediction'].any())
 for field in ['provisional_T','provisional_CD8','provisional_T_before_doublet','provisional_CD8_before_doublet']:
  target={'provisional_T_before_doublet':'T_before_doublet','provisional_CD8_before_doublet':'CD8_before_doublet'}.get(field,field)
  x=md.groupby('gsm')[field].sum().reindex(s.gsm).to_numpy()
  check('per_sample_'+field+'_closure',np.array_equal(x,s[target].to_numpy()))
 for gsm in design.gsm:
  x=read(q/gsm/'marker_availability.csv');check(gsm+'_canonical_markers_exact',x.status.eq('EXACT_UNIQUE').all())
 check('source_symptom_match',s.symptom.tolist()==design.set_index('gsm').loc[s.gsm,'symptom'].tolist())
 qa=pd.DataFrame(checks);export(qa,'completion_QA');assert qa.pass_check.all(),qa.loc[~qa.pass_check]
 out=s.merge(design[['gsm','file_prefix','clinical_patient_id','biological_unit_basis','pooling','technical_replicate','processing_date']],on='gsm',validate='one_to_one')
 out['input_level']='PUBLIC_PROCESSED_INTEGER_COUNTS_NOT_UNFILTERED_DROPLETS'
 out['annotation_status']='PROVISIONAL_FEASIBILITY_ONLY'
 out['clinical_comparison_authorized']=False
 out['CD8_share_all_samples']=out.provisional_CD8/out.provisional_CD8.sum()
 export(out,'input_CD8_coverage')
 export(read(w/'symptom_coverage_descriptive_ONLY.csv'),'symptom_coverage_descriptive_ONLY')
 losses=qc.groupby(['gsm','qc_reason'],dropna=False).size().rename('n_cells').reset_index()
 losses['count_type']='EXCLUSIVE_COMBINED_REASON';export(losses,'QC_loss_reasons')
 f=md.loc[md.provisional_CD8].copy()
 groups=[]
 for k,x in f.groupby('feasibility_cluster'):
  counts=x.gsm.value_counts();groups.append(dict(cluster=k,n_CD8=len(x),n_source_samples=x.gsm.nunique(),max_sample=counts.index[0],max_sample_fraction=counts.iloc[0]/len(x),T_multi_gene_fraction=(x.t_genes_detected>=2).mean(),CD8B_detection=(x.count_CD8B>0).mean(),CD8A_detection=(x.count_CD8A>0).mean(),low_gamma_flag=x.gamma_delta_low_signal.sum(),NK_associated_flag=x.NK_associated_flag.sum(),median_nFeature=x.nFeature.median(),median_MT=x.percent_mt.median()))
 export(pd.DataFrame(groups),'CD8_cluster_review')
 boundary=md.groupby(['gsm','coarse_identity','final_eligibility'],dropna=False).size().rename('n_cells').reset_index();export(boundary,'boundary_inventory')
 totals={k:int(s[k].sum()) for k in ['input_barcodes','basic_qc_keep','basic_qc_loss','predicted_doublets','predicted_singlets','T_before_doublet','CD8_before_doublet','provisional_T','provisional_CD8','other_T_CD8_unresolved','T_cross_lineage_uncertain','T_single_marker_outside_T_cluster','gamma_delta_boundary_T','CD8_low_gamma_signal','CD8_NK_associated_flag','CD8_mt_gt20_flag']}
 totals.update(n_source_samples=12,CD8_min=int(s.provisional_CD8.min()),CD8_max=int(s.provisional_CD8.max()),CD8_median=float(s.provisional_CD8.median()),max_sample_share=float(s.provisional_CD8.max()/s.provisional_CD8.sum()),top3_share=float(s.provisional_CD8.nlargest(3).sum()/s.provisional_CD8.sum()),all_CD8_multiT_fraction=float((f.t_genes_detected>=2).mean()),all_CD8_CD8B_detection=float((f.count_CD8B>0).mean()),all_CD8_median_nFeature=float(f.nFeature.median()),all_CD8_median_mt=float(f.percent_mt.median()),all_CD8_min_nFeature=int(f.nFeature.min()),qa_checks=len(qa))
 t.save(RUN/'reviewed_descriptive_totals.json',totals)
 for name in ['sample_CD8_coverage.png','canonical_lineage_dotplot.png','coarse_PCA_lineage.png']:
  dest=FIG/(PREFIX+'_'+name);assert not dest.exists();shutil.copy2(w/name,dest)
 print(json.dumps(totals,indent=2));print(out[['author_sample','symptom','basic_qc_keep','provisional_T','provisional_CD8','CD8_over_T']].to_string(index=False));print(pd.DataFrame(groups).to_string(index=False))

def qc_plots():
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 q=RUN/'remote/qc';design=read(r.BASE/'remote/prepare/sample_design.csv');inp=read(q/'sample_input_qc_summary.csv').set_index('gsm')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
 fig,axes=plt.subplots(3,4,figsize=(12,8),sharex=True,layout='constrained')
 for ax,row in zip(axes.flat,design.itertuples()):
  h=read(q/row.gsm/'scrublet_histogram.csv');mid=(h.bin_left+h.bin_right)/2
  ax.plot(mid,h.observed/h.observed.sum(),label='Observed',color='#287D8E');ax.plot(mid,h.simulated/h.simulated.sum(),label='Simulated',color='#C07135')
  ax.axvline(inp.loc[row.gsm,'scrublet_threshold'],color='#555555',ls='--',lw=1,label='Automatic threshold')
  ax.set_title(row.author_sample);ax.set_xlabel('Scrublet score');ax.set_ylabel('Fraction within distribution')
 handles,labels=axes.flat[0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=3,frameon=False)
 fig.suptitle('GSE253903: per-library doublet diagnostics (fixed prior 0.06)')
 # v2 fixes a title/legend overlap only; retain the first render for audit.
 dest=FIG/(PREFIX+'_scrublet_diagnostics_v2.png');assert not dest.exists();fig.savefig(dest,dpi=220,bbox_inches='tight');plt.close(fig)
 if (FIG/(PREFIX+'_QC_distributions.png')).exists():
  print('Scrublet diagnostic layout-only v2 written; prior QC plot retained.');return
 fig,axes=plt.subplots(1,3,figsize=(14,4),layout='constrained')
 for ax,col,title in zip(axes,['nFeature','nCount','percent_mt'],['Detected genes','UMI counts','Mitochondrial (%)']):
  series=[read(q/g/'barcode_qc.csv')[col].to_numpy() for g in design.gsm]
  ax.boxplot(series,tick_labels=design.author_sample,showfliers=False)
  if col in ['nFeature','nCount']:ax.set_yscale('log')
  ax.set_title(title);ax.tick_params(axis='x',rotation=90)
  ax.set_xlabel('Submitted source sample')
 fig.suptitle('GSE253903 submitted cells: QC distributions before this task\'s exclusions')
 dest=FIG/(PREFIX+'_QC_distributions.png');assert not dest.exists();fig.savefig(dest,dpi=220,bbox_inches='tight');plt.close(fig)
 print('Two descriptive QC plots written; no scores/thresholds recalculated.')

def remote_inventory():
 payload='rootpath='+repr(t.REMOTE)+'\n'+r'''
import json,hashlib,os,time
from pathlib import Path
root=Path(rootpath);entries=[];processes=[]
assert json.loads((root/'coarse_finalize01/receipt.json').read_text())['scientific_recompute'] is False
for phase in ['manual_input01','qc','coarse','coarse_finalize01']:
 w=root/phase
 expected_exit=1 if phase=='coarse' else 0
 assert json.loads((w/'exit.json').read_text())['exit']==expected_exit
 for p in sorted(w.rglob('*')):
  if p.is_file() and '__pycache__' not in p.parts:
   with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
   entries.append(dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=h))
for w in root.iterdir():
 p=w/'pid.json'
 if not p.is_file():continue
 pid=json.loads(p.read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
 cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
 processes.append(dict(phase=w.name,pid=pid,task_running=str(w) in cmd,exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None))
assert not any(x['task_running'] for x in processes)
print(json.dumps(dict(time=time.time(),host=os.uname().nodename,entries=entries,processes=processes,all_task_processes_stopped=True)))
'''
 x=json.loads(t.request('ssh49_remote_final_inventory',payload));t.save(RUN/'remote_completed_manifest.json',x)
 pairs=[]
 for e in x['entries']:
  p=RUN/'remote'/e['path']
  if p.is_file():
   good=p.stat().st_size==e['bytes'] and t.sha(p)==e['sha256']
   pairs.append(dict(path=e['path'],matches=good));assert good,e['path']
 t.save(RUN/'server_local_output_closure.json',pairs)
 print(json.dumps(dict(remote_artifacts=len(x['entries']),local_pairs=len(pairs),all_match=all(y['matches'] for y in pairs),all_task_processes_stopped=x['all_task_processes_stopped'],rds=[e for e in x['entries'] if e['path'].endswith('.rds')]),indent=2))

def health():
 payload='rootpath='+repr(t.REMOTE)+'\n'+r'''
import json,os,subprocess,time
from pathlib import Path
w=Path(rootpath)/'coarse';pid=json.loads((w/'pid.json').read_text())['pid']
p=subprocess.run(['ps','-p',str(pid),'-o','pid=,etime=,time=,pcpu=,rss=,nlwp=,stat=,args='],capture_output=True,text=True)
print(json.dumps(dict(time=time.time(),process=p.stdout,ps_exit=p.returncode,load=os.getloadavg(),exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None)))
'''
 x=json.loads(t.request('ssh45_coarse_resources',payload));t.save(RUN/'coarse_resources.json',x);print(json.dumps(x,indent=2))

if __name__=='__main__':
 {'collect_large':collect_large,'summarize':summarize,'qc_plots':qc_plots,'remote_inventory':remote_inventory,'health':health}[sys.argv[1]]()
