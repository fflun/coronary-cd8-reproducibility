"""Frozen eight-cell within-unit descriptive ADT comparison, no inference or new extraction."""
import os
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import csv,json,statistics,hashlib,math,datetime,sys,collections,traceback,ctypes
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01'
COV=ROOT/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
DATA=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
FREEZE=ROOT/'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_authorization_freeze_v1.json'
MARKERS='CD8A CD4 CD45RA CD45RO CCR7 SELL IL7R CD27 CD28 PDCD1 TIGIT LAG3 HAVCR2 CTLA4 TNFRSF9 KLRD1 KLRF1 NCAM1 SLAMF6'.split()
VIEWS=['N','M','A','SAME_FROZEN_CLUSTER']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def load(p):return list(rows(p))
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(n,x):
 p=RUN/n;assert not p.exists(),str(p);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def write(n,data):
 data=list(data);assert data,n;keys=list(dict.fromkeys(k for r in data for k in r));p=RUN/n;assert not p.exists(),n
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows({k:('NA' if r.get(k) is None else r.get(k,'NA')) for k in keys} for r in data)
def median(a):return statistics.median(a) if a else None
def peak_memory():
 class PM(ctypes.Structure):
  _fields_=[('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)]+[(k,ctypes.c_size_t) for k in ['PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage']]
 p=PM();p.cb=ctypes.sizeof(p);kernel=ctypes.WinDLL('kernel32');kernel.GetCurrentProcess.restype=ctypes.c_void_p
 api=ctypes.WinDLL('psapi');api.GetProcessMemoryInfo.argtypes=[ctypes.c_void_p,ctypes.POINTER(PM),ctypes.c_ulong]
 assert api.GetProcessMemoryInfo(kernel.GetCurrentProcess(),ctypes.byref(p),p.cb)
 assert p.PeakWorkingSetSize<=2*1024**3,'Memory budget exceeded'
 return p.PeakWorkingSetSize
def main():
 assert not RUN.exists(),'Existing run must be preserved'
 for sub in ['tables','figures','logs']:(RUN/sub).mkdir(parents=True,exist_ok=True)
 dump('logs/start.json',{'pid':os.getpid(),'utc':now(),'worker':1,'threads':1,'memory_budget_bytes':2*1024**3,'SSH':0,'readRDS':0})
 freeze=js(FREEZE);pre=[]
 for x in freeze['inputs']:
  p=Path(x['path']);h=sha(p);ok=h==x['sha256'] and p.stat().st_size==x['bytes'];pre.append(dict(x,observed_sha256=h,unchanged=ok))
 dump('logs/input_pre.json',{'inputs':pre,'authorization_freeze_path':str(FREEZE),'authorization_freeze_sha256':sha(FREEZE),'script_path':str(Path(__file__).resolve()),'script_sha256':sha(Path(__file__).resolve()),'utc':now()})
 assert len(pre)==19 and all(x['unchanged'] for x in pre)
 old={x['path']:x for x in js(COV/'output_manifest_v2.json')['files']}
 for x in pre:
  p=Path(x['path'])
  if p.parent==COV and p.name in old:assert x['sha256']==old[p.name]['sha256']
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 import numpy as np
 # Only synthetic fixtures before scientific records: includes empty/overlap/CSV and export.
 toy={'even':median([4,2])==3,'odd':median([8,2,3])==3,'singleton':median([7])==7,'empty_is_NA':median([]) is None,'roles_overlap_no_duplicate':len(set(['a','a','b']))==2,'zero_preserved':median([0,0])==0}
 assert all(toy.values())
 fig,ax=plt.subplots(figsize=(2,2));ax.plot([0,1],[0,1]);fig.savefig(RUN/'logs/toy_export.png');plt.close(fig)
 assert (RUN/'logs/toy_export.png').read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
 dump('logs/preflight.json',{'status':'PASS','checks':toy,'export_png':True,'python':sys.version,'executable':sys.executable,'matplotlib_version':matplotlib.__version__,'numpy_version':np.__version__,'matplotlib_path':matplotlib.__file__,'statistics_path':statistics.__file__,'research_values_read_before_toy':False,'peak_RSS_bytes':peak_memory(),'utc':now()})
 print('PREFLIGHT_PASS',flush=True)
 trace=load(COV/'cell_coverage_trace.csv');targets={r['barcode']:r for r in trace if r['coverage_status']=='EXISTING_VALUES_19_BOTH_LAYERS'};all18={r['barcode'] for r in trace}
 assert len(targets)==8 and {r['cell_label'] for r in targets.values()}=={'C03','C04','C06','C08','C09','C10','C14','C15'}
 refs={r['barcode']:r for r in rows(COV/'reference_barcode_index.csv') if r['legacy_membership']=='neither'}
 assert len(refs)==1952 and not set(refs)&all18
 original={r['barcode']:r for r in rows(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')}
 assert len(original)==16323 and all(original[b]['legacy_membership']=='neither' for b in refs)
 assert all(original[b]['author_label']=='CD8.TPEX' and original[b]['legacy_membership']=='neither' for b in targets)
 write('tables/target_index.csv',targets.values());write('tables/reference_index.csv',refs.values())
 wanted=set(targets)|set(refs);values={};raw=[]
 for kind in ['counts','data']:
  p=DATA/f'protein_{kind}_long.csv'
  for line,r in enumerate(rows(p),2):
   if r['barcode'] not in wanted:continue
   assert r['requested_marker'] in MARKERS and r['layer_kind']==kind
   key=(r['barcode'],r['requested_marker'],kind);assert key not in values
   value=float(r['value']) if r['availability_status'] in ['OBSERVED_ZERO','OBSERVED_NONZERO'] else None
   assert value is None or math.isfinite(value)
   values[key]=value;raw.append(dict(r,source_path=str(p),source_csv_row=line,value_role='TARGET' if r['barcode'] in targets else 'BACKGROUND_NEITHER'))
 assert len(raw)==1960*19*2 and all(v is not None for v in values.values())
 known={(r['barcode'],r['requested_marker'],r['layer_kind']):r for r in rows(COV/'existing_8cell_values_audit.csv')}
 assert len(known)==304
 for r in raw:
  if r['barcode'] in targets:
   k=(r['barcode'],r['requested_marker'],r['layer_kind']);assert all(r[col]==known[k][col] for col in ['value','source_feature','source_unit','source_barcode','layer','availability_status'])
 write('tables/existing_values_trace.csv',raw)
 write('tables/counts_context.csv',[r for r in raw if r['layer_kind']=='counts' and r['barcode'] in targets])
 viewrefs={};viewtrace=[];expect={'C03':[23,111,347,172],'C06':[23,111,347,172],'C09':[23,111,347,172],'C14':[23,111,347,50],'C04':[11,43,147,65],'C08':[51,310,335,56],'C10':[1,38,110,66],'C15':[9,68,340,101]}
 for b,t in targets.items():
  for i,view in enumerate(VIEWS):
   chosen=sorted(k for k,r in refs.items() if r['dataset']==t['dataset'] and r['source_unit']==t['source_unit'] and (r['frozen_cluster']==t['cluster'] if view=='SAME_FROZEN_CLUSTER' else r['old_'+view+'_eligible']=='True'))
   assert len(chosen)==expect[t['cell_label']][i]
   key=t['cell_label']+'::'+view;viewrefs[key]=chosen
   viewtrace.append(dict(trace_id=key,cell_label=t['cell_label'],target_barcode=b,source_unit=t['source_unit'],target_cluster=t['cluster'],view=view,reference_n=len(chosen),reference_barcodes=';'.join(chosen),reference_status='CASE_REFERENCE' if len(chosen)==1 else 'AVAILABLE' if chosen else 'NA_NO_REFERENCE',role_basis='Original candidate-specific overlapping proxy roles; not independent controls'))
 write('tables/comparison_reference_trace.csv',viewtrace)
 overlaps=[];composition=[]
 for unit in sorted({t['source_unit'] for t in targets.values()}):
  part={b:r for b,r in refs.items() if r['source_unit']==unit};sets={v:{b for b,r in part.items() if r['old_'+v+'_eligible']=='True'} for v in VIEWS[:3]}
  overlaps.append(dict(source_unit=unit,unique_neither=len(part),N=len(sets['N']),M=len(sets['M']),A=len(sets['A']),N_M=len(sets['N']&sets['M']),N_A=len(sets['N']&sets['A']),M_A=len(sets['M']&sets['A']),all_three=len(sets['N']&sets['M']&sets['A']),target_cells=sum(t['source_unit']==unit for t in targets.values())))
  for c in map(str,range(11)):composition.append(dict(source_unit=unit,frozen_cluster=c,n=sum(r['frozen_cluster']==c for r in part.values()),denominator=len(part)))
 write('tables/role_overlap.csv',overlaps);write('tables/background_cluster_composition.csv',composition)
 effects=[]
 for tr in viewtrace:
  for marker in MARKERS:
   b=tr['target_barcode'];vv=[values[(k,marker,'data')] for k in viewrefs[tr['trace_id']] if values[(k,marker,'data')] is not None];med=median(vv);cv=values[(b,marker,'data')]
   effects.append(dict(cell_label=tr['cell_label'],barcode=b,source_unit=tr['source_unit'],cluster=tr['target_cluster'],marker=marker,view=tr['view'],trace_id=tr['trace_id'],cell_CLR=cv,reference_n=len(vv),reference_median_CLR=med,delta_CLR=cv-med if med is not None and cv is not None else None,reference_status=tr['reference_status'],missing_reason='NONE' if vv and cv is not None else 'NO_VALID_REFERENCE' if not vv else 'TARGET_TECHNICAL_NA',scale='EXISTING_CLR_MARGIN2_NOT_DSB'))
 assert len(effects)==608 and len({(r['cell_label'],r['marker'],r['view']) for r in effects})==608
 # Independent numpy median checks of every exported delta, not a new estimator.
 for r in effects:
  a=np.array([values[(b,r['marker'],'data')] for b in viewrefs[r['trace_id']]],dtype=float)
  assert math.isclose(float(np.median(a)),r['reference_median_CLR'],abs_tol=1e-12,rel_tol=0)
  assert math.isclose(r['cell_CLR']-float(np.median(a)),r['delta_CLR'],abs_tol=1e-12,rel_tol=0)
 write('tables/cell_marker_view_deltas.csv',effects)
 units=[];across=[]
 for marker in MARKERS:
  for view in VIEWS:
   us=[]
   for unit in sorted({t['source_unit'] for t in targets.values()}):
    rr=[r for r in effects if r['marker']==marker and r['view']==view and r['source_unit']==unit];x=median([r['delta_CLR'] for r in rr if r['delta_CLR'] is not None]);us.append(x)
    units.append(dict(marker=marker,view=view,source_unit=unit,target_n=len(rr),unit_median_delta=x,interpretation='Nested targets summarized once per working unit; not verified donor'))
   aa=[x for x in us if x is not None];across.append(dict(marker=marker,view=view,unit_n=len(aa),median_of_unit_medians=median(aa),min=min(aa) if aa else None,max=max(aa) if aa else None,positive_units=sum(x>0 for x in aa),negative_units=sum(x<0 for x in aa),zero_units=sum(x==0 for x in aa),interpretation='Equal-unit descriptive only; signs not identity gate or biological replication'))
 write('tables/unit_descriptive_deltas.csv',units);write('tables/equal_unit_summary.csv',across)
 dump('logs/numeric_complete.json',{'status':'NUMERIC_COMPLETE_PENDING_VISUAL_AND_NARRATIVE_QA','targets':8,'background':1952,'markers':19,'views':4,'delta_rows':608,'raw_rows':len(raw),'target_original_values':304,'source_units':5,'NA_delta_rows':sum(r['delta_CLR'] is None for r in effects),'case_reference_rows':sum(r['reference_status']=='CASE_REFERENCE' for r in effects),'independent_median_delta_checks':608,'peak_RSS_bytes':peak_memory(),'utc':now()})
 print('NUMERIC_COMPLETE_608',flush=True)
 # Two frozen displays, no ranking/z-score or new embedding.
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 ids=['C03','C06','C09','C14','C04','C08','C10','C15'];byid={r['cell_label']:b for b,r in targets.items()}
 matrix=np.array([[values[(byid[c],m,'data')] for m in MARKERS] for c in ids])
 fig,ax=plt.subplots(figsize=(15,7));im=ax.imshow(matrix,cmap='viridis',vmin=0,aspect='auto')
 ax.set_xticks(range(19),MARKERS,rotation=45,ha='right');ax.set_yticks(range(8),[f'{c} | {targets[byid[c]]["source_unit"]} | C{targets[byid[c]]["cluster"]}' for c in ids]);ax.set_title('GSE314596: 8 reference-label cells, existing CLR (not z-score)')
 for i in range(8):
  for j in range(19):ax.text(j,i,f'{matrix[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if matrix[i,j]<matrix.max()*.48 else 'black')
 for boundary in [3.5,4.5,5.5,6.5]:ax.axhline(boundary,color='white',lw=2)
 fig.colorbar(im,ax=ax,label='Existing ADT data: CLR margin2')
 fig.text(.02,.01,'HUMAN-REFERENCE18-ADT-DESCRIBE-01 v1 | sample43: 4 nested cells, not 4 donors. Antibody scales are not cross-protein abundance.',fontsize=9)
 fig.tight_layout(rect=(0,.055,1,1));fig.savefig(RUN/'figures/01_eight_cell_CLR.png',dpi=180);plt.close(fig)
 show=['PDCD1','SLAMF6','CD45RO','CCR7'];uu=['sample43','sample18','WashU1','sample23','sample20'];fig,axs=plt.subplots(4,5,figsize=(17,12),sharey='row')
 shapes=['o','s','D','^'];colors=['#0072B2','#D55E00','#CC79A7','#009E73']
 plotpoints=[]
 for j,unit in enumerate(uu):
  bg=sorted(b for b,r in refs.items() if r['source_unit']==unit);tt=[c for c in ids if targets[byid[c]]['source_unit']==unit]
  for i,m in enumerate(show):
   ax=axs[i,j]
   xx=[(int(hashlib.sha256(b.encode()).hexdigest()[:8],16)/(2**32-1)-.5)*.45 for b in bg];yy=[values[(b,m,'data')] for b in bg]
   ax.scatter(xx,yy,s=7,color='#888888',alpha=.35,linewidths=0)
   for b,x,y in zip(bg,xx,yy):plotpoints.append(dict(barcode=b,cell_label='BACKGROUND',source_unit=unit,marker=m,x_display_only=x,original_CLR=y))
   for k,c in enumerate(tt):
    x=.42+k*.22;y=values[(byid[c],m,'data')];ax.scatter([x],[y],s=48,marker=shapes[k],color=colors[k],edgecolors='black',linewidths=.5,zorder=4);ax.annotate(c,(x,y),xytext=(0,7),textcoords='offset points',ha='center',fontsize=8)
    plotpoints.append(dict(barcode=byid[c],cell_label=c,source_unit=unit,marker=m,x_display_only=x,original_CLR=y))
   ax.set_xlim(-.4,1.22);ax.set_xticks([0,.72],['background','target']);ax.grid(axis='y',alpha=.15)
   if i==0:ax.set_title(f'{unit}\nbackground n={len(bg)}, target n={len(tt)}')
   if j==0:ax.set_ylabel(m+' | existing CLR')
 for row in axs:
  lo,hi=row[0].get_ylim()
  for ax in row:ax.set_ylim(min(0,lo),hi+(hi-lo)*.1)
 fig.suptitle('Same-unit neither background; fixed four proteins; all 8 target cells shown',fontsize=14)
 fig.text(.02,.012,'HUMAN-REFERENCE18-ADT-DESCRIBE-01 v1 | GSE314596, 5 working units, not verified donors. Y-scale shared within protein, different between proteins.\nX offsets only separate points (deterministic barcode hash); no sampling/ranking. Background excludes all18, original127 and473. No positivity threshold.',fontsize=9)
 fig.tight_layout(rect=(0,.065,1,.965));fig.savefig(RUN/'figures/02_same_unit_background.png',dpi=180);plt.close(fig)
 write('tables/figure02_point_trace.csv',plotpoints)
 write('tables/figure01_CLR_matrix.csv',[dict(cell_label=c,source_unit=targets[byid[c]]['source_unit'],**{m:values[(byid[c],m,'data')] for m in MARKERS}) for c in ids])
 post=[dict(path=x['path'],sha256=sha(Path(x['path'])),bytes=Path(x['path']).stat().st_size,unchanged=sha(Path(x['path']))==x['sha256']) for x in pre]
 assert all(x['unchanged'] for x in post);dump('logs/input_post.json',{'inputs':post,'authorization_freeze_sha256':sha(FREEZE),'utc':now()})
 dump('logs/worker_complete.json',{'status':'NUMERIC_AND_FIGURES_COMPLETE_PENDING_VISUAL_NARRATIVE_DELIVERY','pid':os.getpid(),'utc':now(),'peak_RSS_bytes':peak_memory(),'RDS_reads':0,'SSH_calls':0,'new_extraction':0,'new_normalization':0})
 print('WORKER_COMPLETE_PENDING_VISUAL_NARRATIVE',flush=True)
if __name__=='__main__':
 try:main()
 except Exception:
  if (RUN/'logs').exists():(RUN/'logs/error.log').write_text(traceback.format_exc(),encoding='utf-8')
  raise
