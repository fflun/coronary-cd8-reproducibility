"""Frozen small-table within-unit contrasts. No scores, thresholds or membership recalculated."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import csv,json,hashlib,itertools,sys,traceback
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run01';T=RUN/'tables'
PARTS=['BROAD_NOT_CONTEXT_SELECTED','CONTEXT_NOT_JOINT','JOINT_WORKING'];GENES=['Cd44','Cd69','Nr4a1','Ifng','Bcl2','Il7r','Id2','Eomes'];QC=[]
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p,sep=','):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def write(name,rows,fields=None):
    rows=list(rows);fields=fields or list(dict.fromkeys(k for r in rows for k in r))
    with (T/name).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in rows:w.writerow({k:'NA' if v is None else json.dumps(v,ensure_ascii=False,sort_keys=True) if isinstance(v,(list,dict)) else v for k,v in r.items()})
def ck(n,v):QC.append(dict(check=n,passed=bool(v)));assert v,n
def log(s):
    with (RUN/'logs/active.log').open('a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' '+s+'\n')
def tr(x):return True if str(x).upper() in ['TRUE','1'] else False if str(x).upper() in ['FALSE','0'] else None
def AND(*x):return False if False in x else None if None in x else True
def OR(*x):return True if True in x else None if None in x else False
def NOT(x):return None if x is None else not x
def number(x):
    try:v=float(x);return v if np.isfinite(v) else None
    except (ValueError,TypeError):return None
def role(r):
    b=lambda k:tr(r[k])
    return dict(N=AND(b('naive_Tcm_high'),NOT(b('checkpoint_context_high'))),M=AND(OR(b('memory_support_high'),b('GZMK_associated_high')),NOT(b('checkpoint_context_high')),NOT(b('activation_context_high')),NOT(b('IEG_stress_high'))),A=AND(b('activation_context_high'),OR(b('memory_preservation_high'),b('memory_support_high'),b('GZMK_associated_high'))))
def stats(vals):
    a=np.asarray([v for v in vals if v is not None],dtype=float)
    if not len(a):return dict(n_measured=0,median=None,q25=None,q75=None,IQR=None)
    q=np.quantile(a,[.25,.5,.75],method='linear');return dict(n_measured=len(a),median=float(q[1]),q25=float(q[0]),q75=float(q[2]),IQR=float(q[2]-q[0]))
def main():
    RUN.mkdir(parents=True,exist_ok=False)
    for d in ['tables','logs','figures']:(RUN/d).mkdir()
    log('User explicitly authorized MA-ID-TPEX-COMPETE-01; local1worker internal1thread; no duplicate local process observed; no network/server/new RNA/ADT/TCR.')
    freeze=ROOT/'results/tables/MA-ID-TPEX-COMPETE-01_task_freeze_v1.json';f=json.loads(freeze.read_text());mf=ROOT/f['manifest_path'];ck('manifest freeze',sha(mf)==f['manifest_sha256']);ck('taskbook freeze',sha(ROOT/f['taskbook_path'])==f['taskbook_sha256'])
    pre=[]
    for r in read(mf):
        p=ROOT/r['path'];h=sha(p);n=p.stat().st_size;ck('frozen '+r['path'],h==r['sha256'] and n==int(r['bytes']));pre.append(dict(path=str(p),bytes=n,sha256=h,role=r['role']))
    for p in [freeze,mf,ROOT/'STATUS.md']:pre.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p),role='CONTROL_SNAPSHOT'))
    write('input_pre.csv',pre)
    flags=read(ROOT/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv');scores=read(ROOT/'results/MA_S1_v1/run01/tables/cell_program_scores.csv');layer=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv');shadow=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv')
    index=lambda rs:{r['cell_key']:r for r in rs};fm=index(flags);sc=index(scores);lm=index(layer);sh=index(shadow)
    ck('1757 exact four-table keys',len(flags)==len(scores)==len(layer)==len(shadow)==1757 and len(fm)==len(sc)==len(lm)==len(sh)==1757 and set(fm)==set(sc)==set(lm)==set(sh))
    ck('8clusters29units70flags',len({r['cluster'] for r in flags})==8 and len({r['registered_unit'] for r in flags})==29 and sum(tr(r['Wang70']) is True for r in flags)==70)
    L2={k for k,r in lm.items() if tr(r['L2_memory_preserving_exploratory']) is True};L3={k for k,r in lm.items() if tr(r['L3_memory_checkpoint_context']) is True};J={k for k,r in fm.items() if tr(r['joint_flag']) is True}
    ck('31515 13 nested',len(L2)==315 and len(L3)==15 and len(J)==13 and J<=L3<=L2 and J=={k for k,r in lm.items() if tr(r['old_joint_unchanged']) is True})
    hold={k for k,r in lm.items() if r['lineage_review']=='ENTRY_CONFLICT_REVIEW_HOLD'};ck('95 hold305entryclear114unmeasured',len(hold)==95 and len(L2-hold)==305 and sum(tr(lm[k]['L2_gdt_unmeasured']) is True for k in L2-hold)==114)
    adt=read(ROOT/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables/cell_role_prelock.csv');am=index(adt);ck('607 ADT existing roles',len(am)==607)
    cells=[]
    for k,r in sorted(fm.items()):
        ck('source tuple '+k,(r['cohort'],r['registered_unit'],r['tissue'],r['cluster'])==(sc[k]['cohort'],sc[k]['registered_unit'],sc[k]['tissue'],sc[k]['cluster'])==(lm[k]['cohort'],lm[k]['unit'],lm[k]['tissue'],lm[k]['cluster']))
        ck('shadow entry '+k,(k in hold)==(sh[k]['upstream_shadow_CD8']=='HOLD'))
        vr=role(r)
        if k in am:ck('ADT roles '+k,all(vr[v]==tr(am[k]['view_'+v]) for v in vr) and (k in hold)==tr(am[k]['entry_conflict']))
        part='JOINT_WORKING' if k in J else 'CONTEXT_NOT_JOINT' if k in L3 else 'BROAD_NOT_CONTEXT_SELECTED' if k in L2 else 'OUTSIDE_L2'
        lib=am[k]['library'] if r['cohort']=='Lavillegrand2024' else 'NOT_SPLIT'
        cells.append(dict(**r,partition=part,in_L2=k in L2,in_L3=k in L3,entry_review_hold=k in hold,library=lib,**{'view_'+v:x for v,x in vr.items()},gdT_score_corrected=sh[k]['gdT_score_corrected'],gdT_detect_corrected=sh[k]['gdT_detect_corrected'],gdT_features_present=sh[k]['features_present'],joint_reviewed_overlay=lm[k]['joint_reviewed_overlay']))
    cm=index(cells);partcounts=Counter(r['partition'] for r in cells);ck('3002 13partition',all(partcounts[k]==n for k,n in zip(PARTS,[300,2,13])))
    write('membership_partition_closure.csv',[dict(partition=p,n=len(cc),entry_hold=sum(r['entry_review_hold'] for r in cc),main_entry_clear=sum(not r['entry_review_hold'] for r in cc),old_Wang70=sum(tr(r['Wang70']) is True for r in cc),membership_changed=False,original9HOLD='INHERITED_NOT_ADDED; exact9IDs not re-read outside scoped inputs') for p in PARTS+['OUTSIDE_L2'] for cc in [[r for r in cells if r['partition']==p]]])
    write('cell_role_partition_prelock.csv',cells)
    overlay=[]
    for r in cells:overlay.append({**{k:r[k] for k in ['cell_key','cohort','registered_unit','tissue','cluster','partition','entry_review_hold','joint_reviewed_overlay','gdT_features_present']},'lineage_flags':{k:r[k] for k in ['NK_boundary_high','innate_like_boundary_high','myeloid_boundary_high','CD4_Treg_boundary_high','Wang70']},'technical_context':{k:r[k] for k in ['original_mixed','original_ambient']},'state_not_deletion':{k:r[k] for k in ['activation_context_high','IFN_response_high','IEG_stress_high','cycling_high']},'old_gdt_high_not_authoritative':r['gdT_boundary_high'],'corrected_gdt_high':sh[r['cell_key']]['gdT_high_corrected']})
    write('lineage_vs_state_overlay.csv',overlay)
    programs=read(ROOT/'results/tables/MA-S1_mouse_programs_v1.tsv','\t');pg={r['program']:set(r['genes'].split(';')) for r in programs};pan={(r['cohort'],r['program']):tr(r['interpretable']) for r in read(ROOT/'results/MA_S1_v1/run01/tables/panel_interpretability.csv')}
    # Stream marker export but retain ONLY eight authorized genes and original measurement flags.
    genes={}
    with (ROOT/'results/MA_S1_v1/run01/tables/cell_marker_evidence.csv').open(encoding='utf-8-sig',newline='') as out:
        for r in csv.DictReader(out):
            if r['gene'] not in GENES:continue
            key=(r['cell_key'],r['gene']);ck('unique selected gene '+str(key),key not in genes);genes[key]=r
    ck('eight gene universe',len(genes)==1757*8 and {k[0] for k in genes}==set(fm))
    cov=read(ROOT/'results/MA_S1_v1/run01/tables/native_feature_program_coverage.csv');gc={}
    for r in cov:
        if r['gene'] in GENES:
            key=(r['cohort'],r['gene']);val=tr(r['feature_present']);ck('coverage consistent '+str(key),key not in gc or gc[key]==val);gc[key]=val
    for (key,g),r in genes.items():ck('gene measured '+key+g,tr(r['measured'])==gc[(fm[key]['cohort'],g)])
    feats=[(p,'program','score') for p in pg]+[(g,'gene',metric) for g in GENES for metric in ['raw_count','display_log1p']]+[(d,'depth','value') for d in ['nCount_native','nFeature_native']]
    value={};detect={}
    for c in cells:
        key=c['cell_key'];co=c['cohort']
        for name,kind,metric in feats:
            if kind=='program':
                if name=='gdT_boundary':ok=number(sh[key]['features_present'])==3;v=number(sh[key]['gdT_score_corrected']) if ok else None;d=number(sh[key]['gdT_detect_corrected']) if ok else None
                else:ok=pan[(co,name)] is True;v=number(sc[key][name+'_score']) if ok else None;d=number(sc[key][name+'_detect_n']) if ok else None
                detection=None if d is None else d>=2
            elif kind=='gene':
                r=genes[(key,name)];ok=tr(r['measured']) is True;v=number(r[metric]) if ok else None;d=number(r['raw_count']) if ok else None;detection=None if d is None else d>0
            else:v=number(sc[key][name]);detection=None
            value[(key,name,metric)]=v;detect[(key,name,metric)]=detection
    # Definition dependence includes BOTH negative partitioning and reference exclusion of whole315.
    deps=[];di={};refprog={'N':{'naive_Tcm','checkpoint_context'},'M':{'memory_support','GZMK_associated','checkpoint_context','activation_context','IEG_stress'},'A':{'activation_context','memory_preservation','memory_support','GZMK_associated'}}
    targetprog={p:{'memory_preservation','checkpoint_context'}|({'terminal_exhaustion','cytotoxic'} if p!='BROAD_NOT_CONTEXT_SELECTED' else set()) for p in PARTS}
    for part in PARTS:
        for ref in ['N','M','A']:
            tp=targetprog[part];rp=refprog[ref]|{'memory_preservation'};tg=set.union(*(pg[p] for p in tp));rg=set.union(*(pg[p] for p in rp));entrygenes=pg['gdT_boundary']|{'Tcrg-C1','Tcrg-C2'}
            for name,kind,metric in feats:
                fg=pg[name] if kind=='program' else {name} if kind=='gene' else set();over=fg&(tg|rg|entrygenes);dependent=bool(over) or name in tp|rp
                e=dict(contrast=part+'_vs_'+ref,target_partition=part,reference=ref,feature=name,kind=kind,metric=metric,target_program_dependencies=sorted(tp),reference_program_dependencies=sorted(rp),target_rule_genes=sorted(tg),reference_rule_genes=sorted(rg),entry_overlay_rule_genes=sorted(entrygenes),shared_or_direct_genes=sorted(over),negative_conditions_included=True,reference_excludes_whole315=True,evidence_level='DEFINITION_ASSOCIATED' if dependent else 'SAME_RNA_SUPPLEMENTARY',interpretation_scope='TECHNICAL_DEPTH' if kind=='depth' else 'LINEAGE_FLOOR_ONLY' if name in ['T_lineage','CD8_support','gdT_boundary','NK_boundary','innate_like_boundary','myeloid_boundary','CD4_Treg_boundary'] else 'STATE_DESCRIPTION_ONLY',independent_source_identity_support=False)
                deps.append(e);di[(part,ref,name,metric)]=e
    write('definition_dependency_ledger.csv',deps)
    log('M0 keys/roles/partitions/dependencies locked; no thresholds rescored; beginning fixed grouping only')
    groups=defaultdict(list)
    for r in cells:groups[(r['cohort'],r['registered_unit'],r['tissue'],'ALL','UNIT')].append(r)
    for r in cells:
        if r['cohort']=='Lavillegrand2024':groups[(r['cohort'],r['registered_unit'],r['tissue'],r['library'],'LIBRARY')].append(r)
    availability=[];contrasts=[];members=[];inter=[]
    def summary(rs,name,metric):
        s=stats([value[(r['cell_key'],name,metric)] for r in rs]);ds=[detect[(r['cell_key'],name,metric)] for r in rs];ds=[d for d in ds if d is not None];s.update(n_detection_measured=len(ds),detection_fraction=sum(ds)/len(ds) if ds else None);return s
    for (co,unit,tissue,lib,mode),group in sorted(groups.items()):
        for cluster in ['ALL']+list(map(str,range(8))):
            cc=[r for r in group if (cluster=='ALL' or r['cluster']==cluster) and not r['entry_review_hold']]
            refs={v:[r for r in cc if not r['in_L2'] and r['view_'+v] is True] for v in ['N','M','A']}
            for a,b in itertools.combinations(['N','M','A'],2):inter.append(dict(cohort=co,unit=unit,tissue=tissue,library=lib,mode=mode,cluster=cluster,views=a+'&'+b,n_overlap=len({r['cell_key'] for r in refs[a]}&{r['cell_key'] for r in refs[b]}),n_query_unknown=sum(AND(r['view_'+a],r['view_'+b]) is None for r in cc if not r['in_L2'])))
            ssref={(v,n,m):summary(refs[v],n,m) for v in refs for n,k,m in feats}
            for part in PARTS:
                target=[r for r in cc if r['partition']==part];st={(n,m):summary(target,n,m) for n,k,m in feats}
                for ref in ['N','M','A']:
                    rr=refs[ref];base=dict(cohort=co,unit=unit,tissue=tissue,library=lib,mode=mode,cluster=cluster,contrast=part+'_vs_'+ref,target_partition=part,reference=ref,n_target=len(target),n_reference=len(rr))
                    status='NOT_EVALUABLE_NO_TARGET' if not target else 'NOT_EVALUABLE_NO_REFERENCE' if not rr else 'SINGLE_CELL_CASE' if min(len(target),len(rr))==1 else 'DESCRIPTIVE_ONLY'
                    availability.append(dict(**base,status=status,n_ref_role_unknown=sum(r['view_'+ref] is None for r in cc if not r['in_L2']),target_cluster_counts=dict(Counter(r['cluster'] for r in target)),reference_cluster_counts=dict(Counter(r['cluster'] for r in rr))))
                    if cluster=='ALL':
                        for role,rs in [('target',target),('reference',rr)]:members.extend(dict(**base,role=role,cell_key=r['cell_key'],cell_cluster=r['cluster']) for r in rs)
                    for name,kind,metric in feats:
                        a=st[(name,metric)];b=ssref[(ref,name,metric)];diff=a['median']-b['median'] if a['median'] is not None and b['median'] is not None else None;d=di[(part,ref,name,metric)]
                        contrasts.append(dict(**base,feature=name,kind=kind,metric=metric,**{'target_'+k:v for k,v in a.items()},**{'reference_'+k:v for k,v in b.items()},median_difference=diff,status=status if diff is not None or status.startswith('NOT_') else 'NOT_EVALUABLE_MEASUREMENT',evidence_level=d['evidence_level'],interpretation_scope=d['interpretation_scope']))
    write('reference_roles_overlap_and_availability.csv',availability);write('reference_view_intersections.csv',inter);write('comparison_membership.csv',members);write('unit_competing_state_contrasts.csv',contrasts)
    write('execution_QC.csv',QC)
    log('M1/M2 completed; all nine fixed comparisons including samecluster NA; no ADT/TCR recomputation')
    print(json.dumps(dict(partitions=partcounts,entry_clear_parts=Counter(r['partition'] for r in cells if not r['entry_review_hold']),strata=len(groups),contrast_rows=len(contrasts),available_UNIT=sum(r['mode']=='UNIT' and r['cluster']=='ALL' and not r['status'].startswith('NOT_') for r in availability))))
if __name__=='__main__':
    try:main()
    except Exception:
        if RUN.exists():
            with (RUN/'logs/error.log').open('a',encoding='utf-8') as f:traceback.print_exc(file=f)
        raise
