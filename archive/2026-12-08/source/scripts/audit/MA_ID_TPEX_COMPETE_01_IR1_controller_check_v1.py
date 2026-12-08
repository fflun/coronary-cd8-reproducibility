"""Read-only bounded validation of existing run02 artifacts; no analysis rerun."""
import csv, json, hashlib, math, statistics
from pathlib import Path
from collections import Counter, defaultdict

ROOT=Path(__file__).resolve().parents[2]
T=ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run02/tables'
checks=[]
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def ck(name,ok):checks.append({'check':name,'pass':bool(ok)})
def num(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def eq(a,b):return a is None and b is None or a is not None and b is not None and math.isclose(a,b,abs_tol=1e-10,rel_tol=1e-9)
def truth(x):return {'true':True,'false':False}.get(str(x).lower())
def both(*v):return False if any(x is False for x in v) else True if all(x is True for x in v) else None
def either(*v):return True if any(x is True for x in v) else False if all(x is False for x in v) else None
def inv(v):return None if v is None else not v
def roles(r):
    b=lambda k:truth(r[k])
    return {'N':both(b('naive_Tcm_high'),inv(b('checkpoint_context_high'))),
      'M':both(either(b('memory_support_high'),b('GZMK_associated_high')),inv(b('checkpoint_context_high')),inv(b('activation_context_high')),inv(b('IEG_stress_high'))),
      'A':both(b('activation_context_high'),either(b('memory_preservation_high'),b('memory_support_high'),b('GZMK_associated_high')))}

manifest=read(T/'output_manifest.csv')
for r in manifest:
    p=Path(r['path']);ck('output:'+p.name,p.stat().st_size==int(r['bytes']) and digest(p)==r['sha256'])
for name in ['input_pre_post.csv','run01_preservation_pre_post.csv']:
    for r in read(T/name):
        p=Path(r['path']);ck(name+':'+str(p),r['sha256_pre']==r['sha256_post']==digest(p) and int(r['bytes_pre'])==int(r['bytes_post'])==p.stat().st_size)
flags={r['cell_key']:r for r in read(ROOT/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv')}
cells=read(T/'cell_role_partition_prelock.csv');cm={r['cell_key']:r for r in cells}
ck('1757 unique source keys',len(cells)==len(cm)==1757 and set(cm)==set(flags))
ck('all frozen role functions',all(all(truth(r['view_'+v]) is x for v,x in roles(flags[k]).items()) for k,r in cm.items()))
ck('8clusters29units70',len({r['cluster'] for r in cells})==8 and len({r['registered_unit'] for r in cells})==29 and sum(truth(r['Wang70']) is True for r in cells)==70)
parts=Counter(r['partition'] for r in cells)
ck('300 2 13 partition',parts=={'BROAD_NOT_CONTEXT_SELECTED':300,'CONTEXT_NOT_JOINT':2,'JOINT_WORKING':13,'OUTSIDE_L2':1442})
ck('95 hold',sum(truth(r['entry_review_hold']) is True for r in cells)==95)
av=read(T/'reference_roles_overlap_and_availability.csv')
main=[r for r in av if r['mode']=='UNIT' and r['cluster']=='ALL']
coverage={c:sum(int(r['n_target'])>0 and int(r['n_reference'])>0 for r in main if r['contrast']==c) for c in sorted({r['contrast'] for r in main})}
ck('261 unit comparisons95 evaluable',len(main)==261 and len(coverage)==9 and sum(coverage.values())==95)
membership=read(T/'comparison_membership.csv')
for role in ['target','reference']:
    rr=[r for r in membership if r['role']==role]
    ck('membership source and exclusion '+role,all(
      cm[r['cell_key']]['cohort']==r['cohort'] and cm[r['cell_key']]['registered_unit']==r['unit'] and cm[r['cell_key']]['tissue']==r['tissue']
      and truth(cm[r['cell_key']]['entry_review_hold']) is False
      and (cm[r['cell_key']]['partition']==r['target_partition'] if role=='target' else truth(cm[r['cell_key']]['in_L2']) is False and truth(cm[r['cell_key']]['view_'+r['reference']]) is True)
      for r in rr))
rows=read(T/'unit_competing_state_contrasts.csv')
ck('160380 rows',len(rows)==160380)
ck('missing sides give NA',all(num(r['median_difference']) is None for r in rows if int(r['n_target'])==0 or int(r['n_reference'])==0))
ck('all saved median differences',all(eq(num(r['median_difference']),None if num(r['target_median']) is None or num(r['reference_median']) is None else num(r['target_median'])-num(r['reference_median'])) for r in rows))
scores={r['cell_key']:r for r in read(ROOT/'results/MA_S1_v1/run01/tables/cell_program_scores.csv')}
shadow={r['cell_key']:r for r in read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv')}
panel={(r['cohort'],r['program']):truth(r['interpretable']) for r in read(ROOT/'results/MA_S1_v1/run01/tables/panel_interpretability.csv')}
genes={}
with (ROOT/'results/MA_S1_v1/run01/tables/cell_marker_evidence.csv').open(encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f):
        if r['gene']=='Ifng':genes[(r['cell_key'],r['gene'])]=r
selected={}
# Fixed limited probes, not selecting by direction: first row per cohort/part/feature/cluster-mode.
for r in rows:
    if r['mode']!='UNIT' or r['feature'] not in ['IFN_response','gdT_boundary','Ifng','nCount_native'] or r['metric']=='display_log1p':continue
    if int(r['n_target'])==0 or int(r['n_reference'])==0:continue
    key=(r['cohort'],r['target_partition'],r['feature'],r['cluster']=='ALL')
    selected.setdefault(key,r)
probes=[]
for r in selected.values():
    cc=[c for c in cells if c['cohort']==r['cohort'] and c['registered_unit']==r['unit'] and c['tissue']==r['tissue'] and (r['cluster']=='ALL' or c['cluster']==r['cluster']) and truth(c['entry_review_hold']) is False]
    target=[c for c in cc if c['partition']==r['target_partition']]
    ref=[c for c in cc if truth(c['in_L2']) is False and truth(c['view_'+r['reference']]) is True]
    def value(c):
        k=c['cell_key'];g=r['feature']
        if g=='Ifng':
            z=genes[k,g];return num(z['raw_count']) if truth(z['measured']) is True else None
        if g=='nCount_native':return num(scores[k][g])
        if g=='gdT_boundary':return num(shadow[k]['gdT_score_corrected']) if num(shadow[k]['features_present'])==3 else None
        return num(scores[k][g+'_score']) if panel[c['cohort'],g] is True else None
    for label,group in [('target',target),('reference',ref)]:
        vals=sorted(v for c in group if (v:=value(c)) is not None)
        def q(p):
            if not vals:return None
            pos=(len(vals)-1)*p;i=int(pos);return vals[i]+(vals[min(i+1,len(vals)-1)]-vals[i])*(pos-i)
        ck('raw probe '+str(tuple(r[x] for x in ['cohort','unit','contrast','cluster','feature']))+label,int(r['n_'+label])==len(group) and int(r[label+'_n_measured'])==len(vals) and eq(num(r[label+'_median']),q(.5)) and eq(num(r[label+'_q25']),q(.25)) and eq(num(r[label+'_q75']),q(.75)))
    probes.append({k:r[k] for k in ['cohort','unit','contrast','cluster','feature']})
keynames=['cohort','unit','tissue','library','mode','contrast','feature','kind','metric']
key=lambda r:tuple(r[k] for k in keynames)
group=defaultdict(list)
for r in rows:
    if r['cluster']!='ALL' and num(r['median_difference']) is not None:group[key(r)].append(num(r['median_difference']))
cons=read(T/'source_cluster_consistency.csv')
ck('samecluster equal median complete',all(eq(num(r['equal_cluster_difference_median']),statistics.median(group[key(r)]) if group[key(r)] else None) for r in cons))
deps=read(T/'definition_dependency_ledger.csv')
ck('dependency 324 unique',len(deps)==len({(r['contrast'],r['feature'],r['metric']) for r in deps})==324)
ck('joint terminal cyto markeddependent',all(r['evidence_level']=='DEFINITION_ASSOCIATED' for r in deps if r['target_partition']=='JOINT_WORKING' and r['feature'] in ['terminal_exhaustion','cytotoxic']))
ck('M activation IEG dependent',all(r['evidence_level']=='DEFINITION_ASSOCIATED' for r in deps if r['reference']=='M' and r['feature'] in ['activation_context','IEG_stress']))
ck('N naive dependent',all(r['evidence_level']=='DEFINITION_ASSOCIATED' for r in deps if r['reference']=='N' and r['feature']=='naive_Tcm'))
ck('new modalities all NA',all(r['status']=='NOT_EVALUATED_THIS_CONTRAST' and num(r['exact_new_partition_effect']) is None for r in read(T/'existing_multimodal_linkage.csv')))
summary={'task':'MA-ID-TPEX-COMPETE-01-IR1 Controller independent bounded audit','new_analysis':False,'checks':checks,'pass':all(r['pass'] for r in checks),'coverage':coverage,'numeric_probes':probes,'input_record_count':len(read(T/'input_pre_post.csv')),'run01_preservation_record_count':len(read(T/'run01_preservation_pre_post.csv')),'output_manifest_count':len(manifest),'unit_feature_composition_flags':dict(Counter(r['composition_status'] for r in cons if r['mode']=='UNIT')),'note':'Signs and composition flags are sensitivity descriptors, not causal proof or independent biological tests.'}
dest=ROOT/'results/tables/MA-ID-TPEX-COMPETE-01-IR1_controller_checks_v1.json'
with dest.open('x',encoding='utf-8') as f:json.dump(summary,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in summary.items() if k not in ['checks','numeric_probes']},ensure_ascii=False))
print('CHECKS',len(checks),'RAW_PROBES',len(probes),'FAILURES',json.dumps([r for r in checks if not r['pass']],ensure_ascii=False))
