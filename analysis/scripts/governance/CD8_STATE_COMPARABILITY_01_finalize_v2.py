"""Bounded local packaging correction; retain run01 and all accepted sources."""
import os
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
import json, hashlib, shutil, time, traceback
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01'
OUT = RUN/'final02'
REPORT = ROOT/'reports/CD8-STATE-COMPARABILITY-01_executor_evidence_v2.md'
STATUS = 'EXECUTION COMPLETE / DESCRIPTIVE COMPARABILITY PACKAGE / AWAITING CONTROLLER REVIEW'
INPUTS = {}; QC = []
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def rel(p):return p.relative_to(ROOT).as_posix()
def use(p):
    p=Path(p);p=p if p.is_absolute() else ROOT/p
    INPUTS.setdefault(rel(p),{'path':rel(p),'bytes':p.stat().st_size,'sha256':sha(p)})
    return p
def read(p):return pd.read_csv(use(p),encoding='utf-8-sig',keep_default_na=False,low_memory=False)
def obj(p):return json.loads(use(p).read_text(encoding='utf-8-sig'))
def j(x):return json.dumps(x,ensure_ascii=False)
def write(x,p):x.to_csv(OUT/p,index=False,encoding='utf-8-sig',na_rep='NA')
def dump(x,p):
    with (OUT/p).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,default=str)
def ck(name,a,b):
    QC.append({'check':name,'actual':str(a),'expected':str(b),'status':'PASS' if a==b else 'FAIL'})
    assert a==b,(name,a,b)
def log(s):
    line=pd.Timestamp.now(tz='UTC').isoformat()+' '+s
    print(line,flush=True)
    with (OUT/'shared/execution.log').open('a',encoding='utf-8') as f:f.write(line+'\n')
def vc(s):return {str(k):int(v) for k,v in s.value_counts().items()}
def sample_fix(which):
    s=read(RUN/which/'sample_comparability.csv');c=read(RUN/which/'cell_key_crosswalk.csv')
    for field,col in [('original_cluster_counts_json','cluster'),('reference_label_counts_json','reference_label')]:
        lookup={key:vc(g[col]) for key,g in c.groupby('sample_key',sort=False)}
        s[field]=[j(lookup.get(key,{})) for key in s.sample_key]
        for r in s.itertuples():ck(which+' '+field+' '+r.sample_key,sum(json.loads(getattr(r,field)).values()),r.n_CD8)
    ck(which+' unique cell keys',c.cell_key.nunique(),len(c));ck(which+' unique sample keys',s.sample_key.nunique(),len(s))
    if which=='human':
        pool=s.clinical_pooling_status.eq('EXPLICIT_POOL')|s.unit_type.str.contains('pool',case=False,na=False)
        s.loc[pool,'pool_membership_knownness']='EXPLICIT_POOL; size retained; cell-to-individual NOT_RESOLVED'
        ck('SAP/ACS pool sizes',sorted(pd.to_numeric(s.loc[s.dataset.eq('GSE184073'),'pool_size']).tolist()),[3,4])
        side=read('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/score_sidecar.csv')
        ck('current Scrublet full key closure',set(side.barcode),set(c.cell_key))
        valid=side.delivered_score_available.astype(str).str.upper().eq('TRUE')
        ck('current Scrublet measured',int(valid.sum()),13330)
        ck('current Scrublet unavailable',int((~valid).sum()),2993)
        t=c[['cell_key','sample_key']].merge(side[['barcode','delivered_score_available']],left_on='cell_key',right_on='barcode',validate='one_to_one')
        t['available']=t.delivered_score_available.astype(str).str.upper().eq('TRUE')
        s['current_scrublet_measured_n']=s.sample_key.map(t.groupby('sample_key').available.sum()).fillna(0).astype(int)
        s['current_scrublet_missing_n']=s.n_CD8-s.current_scrublet_measured_n
        s['scrublet_current_source']='results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/score_sidecar.csv'
        s['scrublet_version_note']='Existing historical fields retained, not current score coverage; no score recomputation or deletion'
    write(s,which+'/sample_comparability.csv')
    return s,c
def comparison_fix(which,s,c):
    p=read(RUN/which/'proposed_comparisons.csv');rows=[]
    for idx,z in enumerate(p.to_dict('records')):
        cohortcol='dataset' if which=='human' else 'cohort_id'
        scope=z['dataset_scope' if which=='human' else 'cohort_id']
        cohorts=[x.strip() for x in scope.split(';')] if scope!='ALL' else s[cohortcol].unique().tolist()
        ss=s[s[cohortcol].isin(cohorts)].copy()
        for name in ['sample_keys_json','frozen_CD8_denominator','unit_count']:
            if name in z:z['superseded_cohort_only_'+name]=z.pop(name)
        z.update(cohort_context_total_CD8=int(ss.n_CD8.sum()),cohort_context_registered_units=len(ss),cohort_context_sample_keys_json=j(ss.sample_key.tolist()),contrast_CD8_denominator='NA',contrast_eligible_sample_keys_json='[]',contrast_registered_units='NA',contrast_positive_units='NA',contrast_groups_json='[]',state_pair_cell_n='NA',all_CD8_proportion_denominator='NA',scope_note='No new inference; original disposition unchanged')
        groups=[];kind='NOT_CONSTRUCTED_NO_VALID_TWO_GROUP_CONTRAST'
        if which=='human':
            if idx==2:groups=[('SAP',ss[ss.condition_analysis.eq('SAP')]),('ACS',ss[ss.condition_analysis.eq('ACS')])]
            elif idx in [4,5,6]:
                a,b={4:('Ctl','Athero'),5:('Ctl','CAV'),6:('Athero','CAV')}[idx]
                groups=[(a,ss[ss.condition_analysis.eq(a)]),(b,ss[ss.condition_analysis.eq(b)])]
            elif idx==7:
                groups=[('GSE131778 Atherosclerosis',ss[ss.dataset.eq('GSE131778')]),('GSE198750 Non_diseased_reference',ss[ss.dataset.eq('GSE198750')])]
                kind='CROSS_STUDY_CONFOUNDED_NOT_AUTHORIZED'
            elif idx==9:
                q=c[c.sample_key.isin(ss.sample_key)];state=q.cluster.astype(str).isin(['6','0','1'])
                z.update(all_CD8_proportion_denominator=int(ss.n_CD8.sum()),state_pair_cell_n=int(state.sum()),state_groups_json=j({'C6':int(q.cluster.astype(str).eq('6').sum()),'C0_C1':int(q.cluster.astype(str).isin(['0','1']).sum())}),state_sample_keys_json=j(sorted(q.loc[state,'sample_key'].unique().tolist())))
                kind='WITHIN_UNIT_STATE_DESCRIPTION_NOT_DISEASE_CONTRAST'
        else:
            cid=z['contrast_id']
            if cid in ['Wang_ATLO_vs_Plaque','Wang_ATLO_and_plaque_state_profiles']:
                groups=[('ATLO',ss[ss.tissue_raw.eq('ATLO')]),('Plaque',ss[ss.tissue_raw.eq('Plaque')])]
            elif '|' in z['groups']:
                groups=[(g,ss[ss.condition_analysis.eq(g)]) for g in z['groups'].split('|')]
        if len(groups)==2 and all(len(g)>0 for _,g in groups):
            keys=[key for _,g in groups for key in g.sample_key];ck(which+' contrast disjoint '+str(idx),len(keys),len(set(keys)))
            rr=[{'group':name,'registered_units':len(g),'CD8_positive_units':int((g.n_CD8>0).sum()),'CD8_n':int(g.n_CD8.sum()),'sample_keys':g.sample_key.tolist()} for name,g in groups]
            z.update(contrast_CD8_denominator=sum(r['CD8_n'] for r in rr),contrast_eligible_sample_keys_json=j(keys),contrast_registered_units=len(keys),contrast_positive_units=sum(r['CD8_positive_units'] for r in rr),contrast_groups_json=j(rr))
            if kind.startswith('NOT_CONSTRUCTED'):kind='EXISTING_DESIGN_GROUPS_DESCRIPTIVE_ONLY'
        z['contrast_scope_status']=kind;rows.append(z)
    final=pd.DataFrame(rows);write(final,which+'/proposed_comparisons.csv')
    if which=='human':ck('Ctl/Athero;Ctl/CAV;Athero/CAV exact n',final.loc[[4,5,6],'contrast_CD8_denominator'].tolist(),[39,42,15])
    else:ck('Cochain exact two-group n',final.iloc[:3].contrast_CD8_denominator.tolist(),[93,61,66])
def nodes(x):
    if isinstance(x,dict):
        if 'sha256' in x:yield x
        for v in x.values():yield from nodes(v)
    elif isinstance(x,list):
        for v in x:yield from nodes(v)
def authority_check(old):
    indexes=[ROOT/r for r in old.path if r.endswith('.json') and 'manifest' in r]
    indexes += [ROOT/'results/MA_S1_v1/run01/output_manifest.csv',ROOT/'results/MA_U1_v1/run01/MA_U1_v1_output_manifest.csv',ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/logs/output_manifest.json',ROOT/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01/output_manifest.csv']
    found={}
    selected={r:ROOT/r for r in INPUTS if r.endswith('.csv') and not r.startswith(rel(RUN))}
    for mp in indexes:
        records=list(nodes(obj(mp))) if mp.suffix=='.json' else read(mp).to_dict('records')
        for entry in records:
            raw=[str(entry.get(k,'' )).replace('\\','/') for k in ['path','relative_path','absolute_path']]
            for name,p in selected.items():
                matches=any(r and (r==name or r==p.as_posix() or (mp.parent/r).resolve()==p.resolve()) for r in raw)
                if matches:
                    good=sha(p)==entry['sha256'];ck('authority hash '+name,good,True)
                    found.setdefault(name,[]).append(rel(mp))
    rows=[]
    for name in selected:rows.append({'path':name,'authority_manifest':j(found.get(name,[])),'status':'EXACT_ACCEPTED_MANIFEST_HASH' if name in found else 'REPORT_BOUND_SOURCE_PREPOST_ONLY'})
    write(pd.DataFrame(rows),'shared/selected_authority_hash_checks.csv')
def validate(which,s,c):
    n=16323 if which=='human' else 1757;ck(which+' cell n',len(c),n)
    a=read(OUT/which/'cluster_by_sample.csv');b=read(OUT/which/'cluster_by_reference_label.csv')
    ck(which+' sample marginal total',int(a.n.sum()),n);ck(which+' reference marginal total',int(b.n.sum()),n)
    for key,g in c.groupby('sample_key'):ck(which+' independent sample marginal '+key,int(a.loc[a.sample_key.eq(key),'n'].sum()),len(g))
    for cl,g in c.groupby('cluster'):
        ck(which+' independent cluster marginal '+str(cl),int(b.loc[b.cluster.eq(cl),'n'].sum()),len(g))
        for lab,k in g.groupby('reference_label'):ck(which+' cluster/reference '+str(cl)+lab,int(b.loc[b.cluster.eq(cl)&b.reference_label.eq(lab),'n'].sum()),len(k))
    for row in s[s.n_CD8.eq(0)].to_dict('records'):
        for k,v in row.items():
            if k.startswith('proportion_'):ck('zero denominator '+row['sample_key']+' '+k,v,'NA')
    ck(which+' registered skeleton',len(s),54 if which=='human' else 29)
    overview=read(OUT/which/'all_cluster_state_overview.csv');ck(which+' all clusters',len(overview),11 if which=='human' else 8)
    ck(which+' no overview n loss',int(overview.n_CD8.sum()),n)
def main():
    OUT.mkdir(exist_ok=False);(OUT/'shared').mkdir();start=time.time();log('START bounded final02 packaging PID='+str(os.getpid()))
    try:
        for failure in (RUN/'final02_attempt01').rglob('*'):
            if failure.is_file():use(failure)
        log('Retained final02_attempt01: boolean CSV import accessor fixed with explicit string conversion; no scientific calculation was started')
        old=read(RUN/'shared/source_manifest.csv');oldmanifest=obj(RUN/'shared/output_manifest.json')
        for r in oldmanifest['files']:ck('original output preserved '+r['path'],sha(use(ROOT/r['path'])),r['sha256'])
        for r in old.to_dict('records'):
            p=use(r['path'])
            if p.name not in ['PROJECT_CURRENT.md','AGENTS.md']:ck('original scientific input preserved '+r['path'],sha(p),r['sha256'])
        for which in ['human','mouse']:
            (OUT/which).mkdir()
            for p in (RUN/which).iterdir():
                if p.is_file():shutil.copy2(use(p),OUT/which/p.name)
        use('reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md').read_text(encoding='utf-8-sig')
        hs,hc=sample_fix('human');ms,mc=sample_fix('mouse')
        comparison_fix('human',hs,hc);comparison_fix('mouse',ms,mc)
        ann=read('results/MA_S1_v1/run01/tables/working_annotation_decisions.csv');ov=read(OUT/'mouse/all_cluster_state_overview.csv')
        ck('Mouse annotation keys',set(ann.cluster),set(ov.cluster));ck('Mouse annotation unique',ann.cluster.nunique(),8)
        ov['descriptive_summary_zh']=ov.original_working_annotation
        ov['original_working_annotation']=ov.cluster.map(ann.set_index('cluster').working_annotation)
        ov['original_working_annotation_source']='results/MA_S1_v1/run01/tables/working_annotation_decisions.csv; cluster exact key; original provisional wording, accepted descriptive only'
        write(ov,'mouse/all_cluster_state_overview.csv')
        validate('human',read(OUT/'human/sample_comparability.csv'),hc);validate('mouse',read(OUT/'mouse/sample_comparability.csv'),mc)
        # Existing concise summaries remain count-identical; append final-version corrections.
        note='\n\n## final02 版本说明\n本目录为最终描述版本，原run01保留。比较表已区分cohort背景、两侧实际条件/组织子集及状态对比cell数；无有效双组时分母NA。sample内cluster/reference计数逐键闭合。所有建议未执行。\n'
        for which in ['human','mouse']:
            p=OUT/which/'concise_results_zh.md'
            with p.open('a',encoding='utf-8') as f:f.write(note)
        use(Path(__file__))
        authority_check(old)
        issues=[{'issue':'pool unit spelling mismatch','repair':'Use accepted EXPLICIT_POOL and pool type; retain SAP4 ACS3; individual membership unresolved'}, {'issue':'cohort denominator presented as contrast n','repair':'Separate cohort totals and exact group keys/CD8/registered/positive unit counts; NA for unconstructed comparisons'}, {'issue':'manual summary in original annotation field','repair':'Exact cluster join to MA-S1 working_annotation_decisions; summary separate'}, {'issue':'pandas dict apply expands to multiindex','repair':'Explicit per-sample dictionary construction; verify both totals per sample'}, {'issue':'initial mixed dtype warning','repair':'Historical prediction_scrublet_high_gt_0_2 and prediction_scrublet_score unused; no numeric inference from these fields; final metadata import low_memory=False'}, {'issue':'Scrublet historical coverage','repair':'Current accepted exact-score sidecar counted only: 13330 measured,2993 NA; no rerun, no cell deletion'}]
        write(pd.DataFrame(issues),'shared/corrections_and_warning_log.csv')
        original=use(ROOT/'reports/CD8-STATE-COMPARABILITY-01_executor_evidence_v1.md').read_text(encoding='utf-8-sig')
        report=original+'\n\n## 最终交付版本 final02\n\n最终目录为 results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/；旧run01及v1报告保留为初次整理，不再作为修正字段的最终版本。pool size现保留SAP4/ACS3；cell到个人仍未解决。GSE317680三对分母分别39、42、15，与cohort48分开；Cochain三对分别93、61、66，与cohort110分开。状态比较同时报告全CD8比例分母和实际状态cell数，不将全cohort作state-pair n。无第二条件保持NA。\n\n样本表两个JSON计数原因pandas展开字典成为空{}，现已明确构造并逐sample复核；原长表计数未受影响。Mouse原工作注释直接连接MA-S1原表，中文摘要另列。Human当前Scrublet覆盖仅复用已验收run02：13330真实score已恢复，其余2993为NA；旧159是历史导出高分数，不是当前覆盖。未重算score或敏感性。\n\n本轮数据质量检查重点为键、join闭合、分母与来源版本。首次运行mixed-dtype警告来自未使用的历史Scrublet列，保留记录；无依据将其解释成科学异常。原运行实测耗时1.493秒；峰值RSS未记录，不声称实测内存峰值。最终本地技术修复1worker×1线程，无SSH/RDS/新评分/疾病检验。详细QC、输入前后hash、已验收manifest逐项核对范围及原版保全列于final02/shared。未在可用manifest中定位的源仅报告正式来源绑定与前后hash，不冒称全部源皆有独立manifest验收。\n\n建议下一步指令：请统筹者验收CD8-STATE-COMPARABILITY-01 final02描述证据包，决定下一轮限定比较；本执行者已停止，不启动疾病推断。\n'
        with REPORT.open('x',encoding='utf-8') as f:f.write(report)
        # Output files read during validation are deliverables, not frozen inputs.
        INPUTS.pop(rel(OUT/'mouse/all_cluster_state_overview.csv'),None)
        for key in list(INPUTS):
            if key.startswith(rel(OUT)+'/'):INPUTS.pop(key)
        post=[dict(r,post_sha256=sha(ROOT/r['path']),unchanged=sha(ROOT/r['path'])==r['sha256']) for r in INPUTS.values()]
        ck('all finalization inputs prepost unchanged',all(r['unchanged'] for r in post if Path(r['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']),True)
        dump(post,'shared/input_pre_post.json');write(pd.DataFrame(INPUTS.values()),'shared/source_manifest.csv');write(pd.DataFrame(QC),'shared/QC.csv')
        shutil.copy2(RUN/'shared/reuse_gap_inventory.csv',OUT/'shared/reuse_gap_inventory.csv')
        log('COMPLETE corrections and validation; no scientific rerun; elapsed='+str(time.time()-start))
        dump({'status':STATUS,'pid':os.getpid(),'end_utc':pd.Timestamp.now(tz='UTC').isoformat(),'elapsed_seconds':time.time()-start,'workers':1,'threads':1,'SSH':0,'RDS_reads':0,'new_scores':0,'new_mapping':0,'disease_tests':0,'peak_RSS':'NOT_RECORDED','QC_checks':len(QC)},'shared/terminal_receipt.json')
        files=[p for p in OUT.rglob('*') if p.is_file()]+[REPORT,Path(__file__),ROOT/'scripts/governance/CD8_STATE_COMPARABILITY_01_executor_v1.py',RUN/'shared/output_manifest.json']
        dump({'status':STATUS,'final_root':rel(OUT),'supersedes_derived_fields_only':rel(RUN),'original_preserved_manifest':rel(RUN/'shared/output_manifest.json'),'files':[{'path':rel(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(files)],'self_excluded':True},'shared/output_manifest.json')
    except Exception as e:
        log('ERROR '+repr(e));dump({'error':repr(e),'traceback':traceback.format_exc()},'shared/error_receipt.json');raise
if __name__=='__main__':main()
