"""Independent arithmetic/route QA and static deliverables; never reads matrices."""
import csv,json,hashlib,collections,math,sys,datetime
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image,ImageOps,ImageDraw
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01'
RUN=ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
REMOTE=RUN/'remote_final';SUM=RUN/'summary';TABLE=ROOT/'results/tables';FIG=ROOT/'results/figures'
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def wc(p,rows):
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def tf(x):assert x in ('True','False');return x=='True'
def drawsave(fig,name):
 fig.text(.01,.015,'GSE309462 | 12 source libraries | independent QC v1 | descriptive counts, no clinical test',fontsize=8,color='#555555')
 fig.tight_layout(rect=(0,.045,1,.98));fig.savefig(FIG/f'{TASK}_{name}_v1.png',dpi=200);plt.close(fig)
def run():
 assert load(REMOTE/'science_exit.json')['exit']==0;assert load(RUN/'delivery_verification.json')['remote_local_bytes_and_sha_identical']
 SUM.mkdir(exist_ok=False);checks=[];allkeys=set();coverage=[];routes=[];doublets=[];depth=[];quality=[];cross=[];core=[];extended=[];boundary=[]
 prior=ROOT/'results/HUMAN_GSE309462_MINIMAL_CD8_COVERAGE_01_v1'
 group={r['sample']:r['clinical_group'] for r in rd(prior/'patient_cd8_state_coverage.csv')}
 def test(name,condition,note=''):
  assert condition,(name,note);checks.append(dict(test=name,status='PASS',note=note))
 for i in range(1,13):
  sample=f'Sample{i}';d=REMOTE/'outputs'/sample;r=load(d/'complete.json');rows=rd(d/'cell_entry_evidence.csv');old=rd(prior/'patients'/sample/'cell_panel_evidence.csv');keycounts=collections.Counter();old_n=collections.Counter()
  test(sample+'_nrows',len(rows)==len(old)==r['n_released'])
  for row,orig in zip(rows,old):
   testkey=row['canonical_cell_key'];assert testkey not in allkeys;allkeys.add(testkey)
   assert testkey==orig['GSM']+'::'+orig['barcode']
   assert all(row[k]==v for k,v in orig.items()),'Original row fields changed'
   q=tf(row['technical_evaluable']);assert q==(int(row['nFeature'])>=200 and int(row['total_UMI'])>=500 and float(row['MT_percent'])<=20)
   call=None if row['doublet_native_call']=='NA' else tf(row['doublet_native_call'])
   if not q:expected='QC_NOT_ELIGIBLE'
   elif not tf(row['CD8_preboundary']):expected='T_OTHER_OR_UNRESOLVED' if tf(row['T_supported']) else 'OTHER_OR_UNRESOLVED'
   elif row['coherent_conflicts']!='NONE' or row['old_entry']=='CD4_CD8A_AMBIGUITY_HOLD' or call is True:expected='CD8_BOUNDARY'
   elif call is None:expected='CD8_EXTENDED_ONLY'
   elif row['old_entry']=='CD8B_SUPPORTED':expected='CD8_CORE'
   else:assert row['old_entry']=='CD8A_ONLY_COMPATIBLE';expected='CD8_EXTENDED_ONLY'
   assert expected==row['entry_route_v1']
   c,e,b=(tf(row[k]) for k in ('CD8_core','CD8_extended','CD8_boundary'))
   assert c==(expected=='CD8_CORE') and e==(expected in ('CD8_CORE','CD8_EXTENDED_ONLY')) and b==(expected=='CD8_BOUNDARY')
   assert not(c and not e) and not(e and b)
   if q and row['old_entry'] in ('CD8B_SUPPORTED','CD8A_ONLY_COMPATIBLE'):old_n[row['old_entry']]+=1
   keycounts[expected]+=1
  test(sample+'_old_fields_keys_routes',True,'Every old field preserved; independent route derivation and nested/disjoint flags agree')
  for field in ('core','extended','boundary'):
   actual=[x for x in rows if tf(x['CD8_'+field])];listed=rd(d/f'CD8_{field}.csv')
   test(sample+'_'+field+'_list',set(x['canonical_cell_key'] for x in actual)==set(x['canonical_cell_key'] for x in listed))
   {'core':core,'extended':extended,'boundary':boundary}[field].extend(listed)
   cov=next(x for x in rd(d/'coverage.csv') if x['layer']==field)
   test(sample+'_'+field+'_total',int(cov['n'])==len(actual))
   for state in ('MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED'):assert int(cov[state])==sum(x['old_state']==state for x in actual)
   eligible=[x for x in actual if tf(x['doublet_evaluable'])];mem=sum(x['old_state']=='MEMORY_ONLY' for x in eligible);cyt=sum(x['old_state']=='CYTOTOXIC_ONLY' for x in eligible)
   assert mem==int(cov['evaluable_memory']) and cyt==int(cov['evaluable_cytotoxic'])
   assert tf(cov['both_ge3'])==(mem>=3 and cyt>=3) and tf(cov['both_ge5'])==(mem>=5 and cyt>=5)
   coverage.append(dict(**cov,author_clinical_group=group[sample],patient_unit_basis='paper 12 patients / 12 libraries; individual ID bridge incomplete'))
  test(sample+'_route_closure',sum(keycounts.values())==len(rows))
  routes.extend(dict(sample=sample,route=k,n=v) for k,v in sorted(keycounts.items()))
  doublets.append(dict(sample=sample,n_released=r['n_released'],n_technical=r['n_technical'],model_evaluable=r['model_evaluable'],threshold=r['threshold'] if r['threshold'] is not None else 'NA',n_neighbors=r['n_neighbors'],algorithm_risk_n=r['n_doublet_risk'] if r['n_doublet_risk'] is not None else 'NA',risk_fraction=r['n_doublet_risk']/r['n_technical'] if r['model_evaluable'] else 'NA',simulated_detectable_fraction=r['simulated_detectable_fraction'] if r['model_evaluable'] else 'NA',diagnostic_warnings=';'.join(r['model_warnings']) or 'NONE',max_RSS_GiB=r['max_RSS_GiB'],elapsed_seconds=r['elapsed_seconds'],old_B_QCpass=old_n['CD8B_SUPPORTED'],old_A_QCpass=old_n['CD8A_ONLY_COMPATIBLE']))
  depth.extend(rd(d/'depth_selection_audit.csv'));quality.extend(rd(d/'quality_by_entry.csv'));cross.extend(rd(d/'old_new_crosswalk_counts.csv'))
 test('all_barcode_closure',len(allkeys)==115554)
 test('old_B_preserved',sum(x['old_B_QCpass'] for x in doublets)==4092)
 test('old_A_preserved',sum(x['old_A_QCpass'] for x in doublets)==4828)
 test('technical_overlay_reproduced',sum(x['n_technical'] for x in doublets)==108413)
 # Frozen scientific files checked again; current administrative state is intentionally separate.
 before=load(RUN/'input_pre.json')
 post=[]
 for x in before['artifacts']:
  p=ROOT/x['path'];h=sha(p);test('protected_'+x['path'],h==x['sha256']);post.append(dict(path=x['path'],sha256=h,unchanged=True))
 for x in before['archives']:
  h=sha(ROOT/x['source_path']);test('archive_'+x['sample'],h==x['sha256']);post.append(dict(path=x['source_path'],sha256=h,unchanged=True))
 save(SUM/'input_post.json',dict(files=post,remote_staged_files_unchanged=len(load(REMOTE/'input_post.json')['files'])))
 wc(TABLE/f'{TASK}_patient_coverage_v1.csv',coverage);wc(TABLE/f'{TASK}_entry_routes_v1.csv',routes);wc(TABLE/f'{TASK}_doublet_diagnostics_v1.csv',doublets)
 wc(TABLE/f'{TASK}_depth_selection_v1.csv',depth);wc(TABLE/f'{TASK}_quality_distributions_v1.csv',quality);wc(TABLE/f'{TASK}_old_new_counts_v1.csv',cross)
 for name,data in [('CD8_core',core),('CD8_extended',extended),('CD8_boundary',boundary),('QC_checks',checks)]:wc(TABLE/f'{TASK}_{name}_v1.csv',data)
 totals={}
 for layer in ('core','extended','boundary'):
  cr=[x for x in coverage if x['layer']==layer]
  totals[layer]={field:sum(int(x[field]) for x in cr) for field in ('n','MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED','doublet_NA')}
  totals[layer]['patients_any']=sum(int(x['n'])>0 for x in cr)
  for cutoff in (3,5):
   included=[x for x in cr if tf(x[f'both_ge{cutoff}'])]
   totals[layer][f'patients_both_ge{cutoff}']=len(included)
   totals[layer][f'groups_both_ge{cutoff}']=dict(collections.Counter(x['author_clinical_group'] for x in included))
   totals[layer][f'samples_both_ge{cutoff}']=[x['sample'] for x in included]
 summary=dict(task=TASK,status='COMPLETE / ENTRY PROPOSAL READY FOR CONTROLLER REVIEW' if all(x['model_evaluable'] for x in doublets) else 'COMPLETE WITH LIMITATIONS / PARTIAL SAMPLE OR ENTRY EVALUABILITY',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),released=115554,technical_QC=108413,paper_final_QC=50707,paper_barcode_bridge='UNKNOWN',algorithm_high_risk_total=sum(x['algorithm_risk_n'] for x in doublets if isinstance(x['algorithm_risk_n'],int)),n_model_evaluable_samples=sum(x['model_evaluable'] for x in doublets),layers=totals,QA_checks=len(checks),QA_pass=len(checks),new_clinical_tests=False,HLA_effect_inspected=False,target_selected=False,core_is_independent_operational_entry_not_experimentally_confirmed=True)
 save(SUM/'summary.json',summary)
 # Explicit static figures requested by the frozen task; no new scores or models.
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 corecov=[x for x in coverage if x['layer']=='core'];x=np.arange(12)
 fig,axes=plt.subplots(1,2,figsize=(12,4.6))
 for ax,field,title,color in zip(axes,['MEMORY_ONLY','CYTOTOXIC_ONLY'],['Memory-related only','Strong cytotoxic only'],['#426B98','#BD8444']):
  vals=[int(r[field]) for r in corecov];ax.bar(x,vals,color=color);ax.set_xticks(x,[str(i) for i in range(1,13)]);ax.set(xlabel='Source sample',ylabel='Core CD8 cells',title=title)
  for j,v in enumerate(vals):ax.text(j,v,str(v),ha='center',va='bottom',fontsize=8)
  ax.axhline(5,color='#555555',ls='--',lw=.8);ax.set_ylim(0,max(vals)*1.17+1)
 drawsave(fig,'core_state_coverage')
 fig,axes=plt.subplots(1,2,figsize=(12,4.8))
 beforevals=[r['old_B_QCpass']+r['old_A_QCpass'] for r in doublets];aftercore=[int(r['n']) for r in corecov];ext=[int(r['n'])-aftercore[j] for j,r in enumerate([a for a in coverage if a['layer']=='extended'])]
 excluded=[beforevals[j]-aftercore[j]-ext[j] for j in range(12)];assert min(excluded)>=0
 axes[0].bar(x,aftercore,label='Core (B-supported)',color='#426B98');axes[0].bar(x,ext,bottom=aftercore,label='Extended-only',color='#B8CADD');axes[0].bar(x,excluded,bottom=np.array(aftercore)+ext,label='Flagged / withheld from old entry',color='#BD8444')
 axes[0].set_xticks(x,[str(i) for i in range(1,13)]);axes[0].set(xlabel='Source sample',ylabel='Cells',title='Old 8,920 provisional cells: independent QC routing');axes[0].legend(fontsize=8)
 for kind,c in [('CD8_CORE','#426B98'),('CD8_EXTENDED_ONLY','#BD8444')]:
  vals=[]
  for b in range(1,5):
   ds=[r for r in depth if int(r['quartile'])==b];den=sum(int(r['n']) for r in ds);num=sum(int(r['core'] if kind=='CD8_CORE' else r['extended']) for r in ds)
   if kind!='CD8_CORE':num-=sum(int(r['core']) for r in ds)
   vals.append(100*num/den if den else np.nan)
  axes[1].plot(range(1,5),vals,marker='o',color=c,label=kind)
 axes[1].set(xticks=[1,2,3,4],xlabel='Within-sample nFeature quartile',ylabel='% of technical-QC cells',title='Depth selection: pooled descriptive fractions');axes[1].legend(fontsize=8);axes[1].set_ylim(bottom=0)
 drawsave(fig,'entry_and_depth')
 # Contact sheet only combines existing diagnostic images, no recalculation.
 canvas=Image.new('RGB',(2400,1600),'white')
 for j in range(12):
  image=Image.open(REMOTE/f'outputs/Sample{j+1}/doublet_histogram.png').convert('RGB');image.thumbnail((800,400));canvas.paste(image,((j%3)*800,(j//3)*400))
 canvas.save(FIG/f'{TASK}_doublet_contact_sheet_v1.png')
 print(json.dumps(summary,ensure_ascii=False,indent=2))
if __name__=='__main__':run()
