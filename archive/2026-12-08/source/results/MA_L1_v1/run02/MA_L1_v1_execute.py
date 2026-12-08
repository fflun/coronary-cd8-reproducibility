"""Frozen MA-L1 raw-only executor. No RNA numeric analysis or identity calling."""
import csv,gzip,hashlib,json,math,os,shutil,socket,sys,traceback
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1')
CTL=ROOT/'results/MA_L1_v1/control'
OUT=ROOT/'results/MA_L1_v1/run02'
P='MA_L1_v1_'
def rows(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def write(name,data):
    if not data:return
    with open(OUT/(P+name), 'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def log(s):
    s=datetime.now(timezone.utc).isoformat()+' '+s
    print(s,flush=True)
    with open(OUT/(P+'active.log'),'a') as f:f.write(s+'\n')
checks=[]; inputs=[]
state=dict(completed_stages=[],matrix_structure_started=False,matrix_structure_complete=False,signal_extraction_started=False,signal_extraction_complete=False,summaries_complete=False,figures_complete=False)
def overlap_record(raw_g3,raw_g4,checkpoint_g3,checkpoint_g4):
    raw_overlap=len(raw_g3 & raw_g4)
    checkpoint_overlap=len(checkpoint_g3 & checkpoint_g4)
    check('G3 G4 RAW bare overlap retained',raw_overlap==5,str(raw_overlap))
    check('G3 G4 CHECKPOINT bare overlap retained',checkpoint_overlap==2,str(checkpoint_overlap))
    return [dict(set_name='RAW',G3_n=len(raw_g3),G4_n=len(raw_g4),intersection_n=raw_overlap,namespace='cohort+library+raw_barcode'),
            dict(set_name='CHECKPOINT',G3_n=len(checkpoint_g3),G4_n=len(checkpoint_g4),intersection_n=checkpoint_overlap,namespace='cohort+library+raw_barcode')]
def report_text(status,cause,actual):
    return ('# MA-L1 run02 executor evidence\n\n'+status+'\n\nExact exception/cause: '+(cause or 'NONE')+
            '\n\nActual execution state:\n\n'+json.dumps(actual,indent=2)+
            '\n\nStructure: '+('COMPLETED' if actual['matrix_structure_complete'] else 'NOT_EXECUTED_OR_INCOMPLETE')+
            '\nSignal: '+('EXTRACTED' if actual['signal_extraction_complete'] else 'NOT_EXECUTED_OR_INCOMPLETE')+
            '\nSignal interpretation: '+('SIGNAL QUALITY LIMITED; background/antibody specificity not established, not protein identity validation.' if actual['summaries_complete'] else 'NOT_EVALUABLE; no completed signal-quality analysis.')+
            '\n\nMatrices are hashed at M0; structure-start flag records decompression/coordinate validation. Nonwhitelist values only undergo mandatory structural domain validation then are discarded; extraction retains only authorized rows/checkpoint columns if reached. No RNA numeric analysis, RDS, HTO, human inputs, normalization, relabeling or downstream work. STATUS unchanged.\n\nWhen produced, F7 TCRgd is NOT_MEASURED, not zero. Sparse/unresolved contexts are not reliable negative controls. No direct protein validation of Wang70 or Cochain/Winkels9. Quantiles/log1p are descriptive, no positivity threshold. See tables/actual state rather than inferring planned outputs completed.\n')
def correction_fixture():
    saved=list(checks)
    raw_a=set(range(10));raw_b=set(range(5,15))
    cp_a={5,6,0};cp_b={5,6,14}
    result=overlap_record(raw_a,raw_b,cp_a,cp_b)
    assert [x['intersection_n'] for x in result]==[5,2]
    aborted=dict(state)
    try:raise RuntimeError('INTENTIONAL_FIXTURE_ABORT_BEFORE_MATRIX')
    except RuntimeError as error:
        rendered=report_text('RETURN / INPUT OR IMPLEMENTATION CONFLICT',str(error),aborted)
    assert '"matrix_structure_started": false' in rendered
    assert '"signal_extraction_started": false' in rendered
    assert 'NOT_EVALUABLE; no completed signal-quality analysis.' in rendered
    assert 'SIGNAL QUALITY LIMITED;' not in rendered
    assert 'Signal: EXTRACTED' not in rendered
    checks[:]=saved
    return [dict(test='raw5_checkpoint2_namespaced_fixture',passed=True),dict(test='intentional_abort_truthful_report_fixture',passed=True)]

def check(k,ok,detail=''):
    checks.append(dict(check=k,passed=bool(ok),detail=detail))
    if not ok:raise ValueError(k+': '+str(detail))
def inputcheck(p,expected,size=None,original=''):
    got=sha(p); n=p.stat().st_size
    inputs.append(dict(path=str(p),original_control_path=original,bytes=n,sha256=got,expected_sha256=expected,server=socket.gethostname()))
    check('input '+str(p),got==expected and (size is None or n==int(size)))
def textgz(p):
    with gzip.open(p,'rt') as f:return [x.rstrip('\r\n').split('\t') for x in f]
def stats(v):
    v=np.asarray(v,dtype=float);pos=v[v>0]
    d=dict(n_measured=len(v),zero_n=int((v==0).sum()),zero_fraction=float((v==0).mean()) if len(v) else 'NA',positive_n=len(pos),dynamic_range=float(np.ptp(v)) if len(v) else 'NA')
    for label,a in [('all',v),('positive',pos)]:
        for q in [0,.25,.5,.75,.9,.95,.99,1]:d[label+'_q'+str(q)]=float(np.quantile(a,q)) if len(a) else 'NA'
    return d
def matrix(p,lib,shape,extract=None):
    occupancy=bytearray((shape[0]*shape[1]+7)//8) if extract is None else None
    with gzip.open(p,'rt') as f:
        header=f.readline().strip()
        check(lib+' MM header',header in ['%%MatrixMarket matrix coordinate integer general','%%MatrixMarket matrix coordinate real general'])
        line=f.readline()
        while line.startswith('%'):line=f.readline()
        nr,nc,nnz=map(int,line.split());check(lib+' dimensions',(nr,nc)==shape)
        n=0
        for line in f:
            if not line.strip():continue
            a,b,c=line.split();r=int(a);col=int(b);n+=1
            if extract is None:
                if not (1<=r<=nr and 1<=col<=nc):raise ValueError(lib+' coordinate out of bounds')
                k=(r-1)*nc+col-1;byt,bit=divmod(k,8)
                if occupancy[byt] & (1<<bit):raise ValueError(lib+' duplicate coordinate')
                occupancy[byt]|=1<<bit
                # Structural domain validation only; never retain nonwhitelist values.
                v=float(c)
                if not math.isfinite(v) or v<0 or not v.is_integer():raise ValueError(lib+' invalid raw count domain')
            else:
                rim,cim,arr=extract
                if r in rim and col in cim:arr[cim[col],rim[r]]=float(c)
        check(lib+' nnz closure',n==nnz)
    return dict(library=lib,rows=nr,columns=nc,declared_nnz=nnz,observed_nnz=n,coordinate_bounds='PASS',duplicate_coordinates=0,finite_nonnegative_integer='PASS',nonwhitelist_numeric_storage=False)

def main():
    check('server identity',socket.gethostname()=='staru06-server')
    inputcheck(CTL/'MA-L1_run02_implementation_correction_authorization.md','a451e15b6eb02aeb49d9e8aa85be5904f0a84f3ff3c3d1c56b5cb428c5febfe7')
    inputcheck(CTL/'MA-L1_run02_plot_api_compatibility_addendum.md','45e75237b04995f06713a6bc3ee937a55641f546bb6ca5032ea0fcd6c4732754')
    write('correction_tests.csv',correction_fixture())
    freeze=rows(CTL/'MA-L1_task_freeze_v1.csv')
    for r in freeze:inputcheck(CTL/r['path'].replace('\\','/').split('/')[-1],r['sha256'],r['bytes'],r['path'])
    member=ROOT/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv'
    inputcheck(member,'431a2ed4d91ea269a3aa7cac0a38e45a406e95ba384f3e2a06d272608c01cd92',14810324)
    inputcheck(ROOT/'results/A1_TR1_IR2_v2_run03/delivery_review/delivery_manifest.csv','0efc9b907a41147b1d78f34b2f19128a0f95a7f2eb4d34d7e0b42a35b93e3aa0')
    manifest=rows(CTL/'MA-L1_input_manifest_v1.csv');white=rows(CTL/'MA-L1_authorized_lineage_features_v1.csv')
    check('nine raw inputs',len(manifest)==9);check('23 whitelist pairs',len(white)==23)
    for r in manifest:inputcheck(Path(r['path']),r['sha256'],r['bytes'])
    write('input_checks.csv',inputs);log('M0 source/control hashes closed');state['completed_stages'].append('M0')
    fields=['cell_key','source_barcode','dataset','accession','biological_unit','working_lineage','T_status','CD8_status']
    with open(member,newline='') as f:members=[{k:r[k] for k in fields} for r in csv.DictReader(f)]
    check('frozen counts',(len(members),sum(r['T_status']=='KEEP' for r in members),sum(r['CD8_status']=='KEEP' for r in members))==(15593,5059,1757))
    check('unique membership',len({r['cell_key'] for r in members})==15593)
    raw_sets={};libs={};cross=[];scope=[];expect={'G3':(3021,815,243,31109,7621),'G4':(2422,736,201,31109,5258),'F7':(2418,528,163,31105,5510)}
    for lib,e in expect.items():
        paths={Path(r['path']).name:Path(r['path']) for r in manifest if r['library']==lib}
        feat=textgz(paths['features.tsv.gz']);bar=[r[0] for r in textgz(paths['barcodes.tsv.gz'])]
        raw_sets[lib]=set(bar)
        check(lib+' axis lengths',(len(feat),len(bar))==e[3:]);check(lib+' unique raw barcodes',len(set(bar))==len(bar))
        w=[r for r in white if r['library']==lib]
        for r in w:
            check(lib+' exact feature '+r['feature_id'],feat[int(r['row_index_1based'])-1]==[r['feature_id'],r['feature_name'],r['feature_type']])
            scope.append(dict(**r,numeric_read='WHITELIST_CHECKPOINT_ONLY',nonwhitelist='DISCARDED; domain/coordinate structural validation only'))
        ms=[r.copy() for r in members if (r['accession']=='GSE251907' and r['source_barcode'].startswith(lib+'_')) or (lib=='F7' and r['accession']=='GSE182950')]
        check(lib+' checkpoint/T/CD8 counts',(len(ms),sum(r['T_status']=='KEEP' for r in ms),sum(r['CD8_status']=='KEEP' for r in ms))==e[:3])
        index={b:i+1 for i,b in enumerate(bar)}
        for r in ms:
            raw=r['source_barcode'][3:] if lib in ['G3','G4'] else r['source_barcode']
            check(lib+' barcode membership '+r['cell_key'],raw in index and bool(raw))
            check(lib+' CD8 subset T '+r['cell_key'],r['CD8_status']!='KEEP' or r['T_status']=='KEEP')
            r.update(library=lib,raw_barcode=raw,raw_column_1based=index[raw],join_key=r['dataset']+'|'+lib+'|'+raw)
        check(lib+' unique join',len({r['join_key'] for r in ms})==len(ms))
        libs[lib]=(paths,ms,w,e);cross+=ms
    overlaps=overlap_record(raw_sets['G3'],raw_sets['G4'],set(r['raw_barcode'] for r in libs['G3'][1]),set(r['raw_barcode'] for r in libs['G4'][1]))
    write('barcode_overlap_sets.csv',overlaps)
    check('7861 crosswalk',len(cross)==7861)
    write('barcode_crosswalk.csv',cross);write('feature_read_scope.csv',scope);log('M1 barcode closure complete');state['completed_stages'].append('M1')
    structural=[]
    for lib,(paths,ms,w,e) in libs.items():
        state['matrix_structure_started']=True
        log('M2 structural scan '+lib);structural.append(matrix(paths['matrix.mtx.gz'],lib,e[3:]));write('matrix_structure_qc.csv',structural)
    state['matrix_structure_complete']=True;state['completed_stages'].append('M2_STRUCTURE')
    log('M2 all three structural scans closed; now extracting whitelist/checkpoint only')
    signals=[];contexts=[];limits=[];arrays={};features=['CD3','CD8a','CD4','NK11','TCRgd','CD19','CD11b','Ly6G']
    rawpath=OUT/(P+'authorized_raw_lineage_counts.csv.gz')
    state['signal_extraction_started']=True
    with gzip.open(rawpath,'wt',newline='') as f:
        writer=csv.writer(f);writer.writerow(['cell_key','library','feature_id','raw_count','measurement_status'])
        for lib,(paths,ms,w,e) in libs.items():
            arr=np.zeros((len(ms),len(w)));rim={int(r['row_index_1based']):i for i,r in enumerate(w)};cim={r['raw_column_1based']:i for i,r in enumerate(ms)}
            matrix(paths['matrix.mtx.gz'],lib,e[3:],(rim,cim,arr));by={r['feature_id']:arr[:,i] for i,r in enumerate(w)};arrays[lib]=by
            for feature in features:
                if feature not in by:
                    for r in ms:writer.writerow([r['cell_key'],lib,feature,'NA','NOT_MEASURED'])
                    limits.append(dict(library=lib,feature=feature,limitation='NOT_MEASURED',detail='No authorized matching feature; not zero'));continue
                v=by[feature];signals.append(dict(library=lib,feature=feature,**stats(v)))
                for r,count in zip(ms,v):writer.writerow([r['cell_key'],lib,feature,int(count),'MEASURED_ZERO_TECHNICAL' if count==0 else 'MEASURED_RAW_COUNT'])
                for field in ['working_lineage','T_status','CD8_status']:
                    for group in sorted({r[field] for r in ms}):
                        selected=np.array([r[field]==group for r in ms]);reliable=field!='working_lineage' or group not in ['unresolved_or_nonT','Other_T']
                        status='SPARSE/NOT_EVALUABLE' if selected.sum()<20 or not reliable else 'DESCRIPTIVE_ONLY'
                        contexts.append(dict(library=lib,feature=feature,context_field=field,context=group,interpretation=status,**stats(v[selected])))
                reason='Background and antibody specificity not established; RNA contexts not independent validation'
                if np.ptp(v)==0:reason+='; CONSTANT_RAW_SIGNAL'
                limits.append(dict(library=lib,feature=feature,limitation='SIGNAL QUALITY LIMITED',detail=reason))
    state['signal_extraction_complete']=True;state['completed_stages'].append('M2_EXTRACTION')
    write('signal_summary.csv',signals);write('lineage_context_summary.csv',contexts);write('unresolved_signal_limitations.csv',limits)
    state['summaries_complete']=True;state['completed_stages'].extend(['M3','M4_TABLES'])
    fig,axes=plt.subplots(3,1,figsize=(13,12),constrained_layout=True)
    for ax,(lib,by) in zip(axes,arrays.items()):
        names=list(by);ax.boxplot([np.log1p(by[k]) for k in names],labels=names,showfliers=False);ax.set_title(lib+' | all frozen checkpoint cells');ax.set_ylabel('log1p(raw ADT count)')
    fig.suptitle('RNA-defined contexts / raw ADT / diagnostic only\nGSE251907 G3/G4; GSE182950 F7 | MA-L1 v1 | box: Q1/median/Q3, whiskers 1.5 IQR');fig.savefig(OUT/(P+'counts_distribution.png'),dpi=150);plt.close(fig)
    fig,axes=plt.subplots(3,1,figsize=(15,15),constrained_layout=True)
    for ax,(lib,by) in zip(axes,arrays.items()):
        ms=libs[lib][1];groups=sorted({r['working_lineage'] for r in ms});names=list(by)
        med=np.array([[np.median(np.log1p(by[k][[r['working_lineage']==g for r in ms]])) for k in names] for g in groups])
        im=ax.imshow(med,aspect='auto',vmin=0);ax.set_xticks(range(len(names)),names);ax.set_yticks(range(len(groups)),[g+' n='+str(sum(r['working_lineage']==g for r in ms)) for g in groups]);ax.set_title(lib+' | unresolved/Other_T are not verified negative controls');fig.colorbar(im,ax=ax,label='median log1p(raw count)')
    fig.suptitle('RNA-defined contexts / raw ADT / diagnostic only\nGSE251907 G3/G4; GSE182950 F7 | MA-L1 v1 | sparse n<20 not evaluable');fig.savefig(OUT/(P+'lineage_context.png'),dpi=150);plt.close(fig)
    state['figures_complete']=True;state['completed_stages'].append('M4_FIGURES')
    log('M3/M4 summaries and diagnostic figures complete')

if __name__=='__main__':
    if OUT.exists():raise SystemExit('RETURN: run02 already exists; no overwrite')
    OUT.mkdir(parents=True)
    status='RETURN / INPUT OR IMPLEMENTATION CONFLICT';cause=''
    try:
        shutil.copy2(__file__,OUT/(P+'execute.py'));log('START; new exclusive run02; no prior run resumed')
        main();status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'
    except Exception as error:
        cause=type(error).__name__+': '+str(error)
        log(traceback.format_exc())
    finally:
        post=[]
        for r in inputs:
            p=Path(r['path']);h=sha(p);post.append(dict(path=str(p),pre_sha256=r['sha256'],post_sha256=h,unchanged=h==r['sha256']))
        if any(not r['unchanged'] for r in post):status='RETURN / INPUT OR IMPLEMENTATION CONFLICT'
        write('input_pre_post.csv',post);write('qc_checks.csv',checks);write('input_checks.csv',inputs)
        (OUT/(P+'executor_evidence.md')).write_text(report_text(status,cause,state),encoding='utf-8')
        write('actual_read_scope.csv',[state | dict(exception=cause,RDS_read=False,RNA_numeric_analysis=False,human_input_read=False)])
        log(status);shutil.copy2(OUT/(P+'active.log'),OUT/(P+'sealed.log'))
        manifest=[]
        for p in sorted(OUT.iterdir()):
            if p.name==P+'output_manifest.csv':continue
            n='NA'
            if p.suffix=='.csv':n=len(rows(p))
            elif p.name.endswith('.csv.gz'):
                with gzip.open(p,'rt') as f:n=sum(1 for _ in f)-1
            manifest.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p),rows=n))
        write('output_manifest.csv',manifest)
    sys.exit(0 if status.startswith('EXECUTION COMPLETE') else 1)
