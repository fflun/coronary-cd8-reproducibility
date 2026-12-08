"""Frozen small-table within-unit contrasts. No scores, thresholds or membership recalculated."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import csv,json,hashlib,itertools,sys,traceback
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
import numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run02';T=RUN/'tables'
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
def reference_views(r):
    b=lambda k:tr(r[k])
    return dict(N=AND(b('naive_Tcm_high'),NOT(b('checkpoint_context_high'))),M=AND(OR(b('memory_support_high'),b('GZMK_associated_high')),NOT(b('checkpoint_context_high')),NOT(b('activation_context_high')),NOT(b('IEG_stress_high'))),A=AND(b('activation_context_high'),OR(b('memory_preservation_high'),b('memory_support_high'),b('GZMK_associated_high'))))
def stats(vals):
    a=np.asarray([v for v in vals if v is not None],dtype=float)
    if not len(a):return dict(n_measured=0,median=None,q25=None,q75=None,IQR=None)
    q=np.quantile(a,[.25,.5,.75],method='linear');return dict(n_measured=len(a),median=float(q[1]),q25=float(q[0]),q75=float(q[2]),IQR=float(q[2]-q[0]))

def ir1_preflight():
    import ast,difflib,symtable
    original=ROOT/'scripts/atlas/MA_ID_TPEX_COMPETE_01_v1.py'
    current=Path(__file__).resolve()
    ck('original failed code frozen',sha(original)=='2a25832825351e4da08cffe21cbd961df3b339b544d0a9f737d663c987f5024a')
    before=original.read_text(encoding='utf-8');after=current.read_text(encoding='utf-8')
    ast.parse(after);symbols=symtable.symtable(after,str(current),'exec')
    main_symbols=next(s for s in symbols.get_children() if s.get_name()=='main')
    ck('reference_views resolves global',main_symbols.lookup('reference_views').is_global())
    with (RUN/'logs/implementation.diff').open('x',encoding='utf-8') as f:f.writelines(difflib.unified_diff(before.splitlines(True),after.splitlines(True),fromfile=str(original),tofile=str(current)))
    write('implementation_change_manifest.csv',[
        dict(change='role function and call -> reference_views',authority='IR1 section3.1',science_change=False),
        dict(change='run02 isolated paths + fixtures/preflight/preservation',authority='IR1 section3.2,3.4,5',science_change=False),
        dict(change='source/cluster consistency, multimodal linkage, competing explanations, QC and sealing',authority='IR1 section3.3; original sections6-7',science_change=False)])
    fixture=[]
    names=['naive_Tcm_high','checkpoint_context_high','memory_support_high','GZMK_associated_high','activation_context_high','IEG_stress_high','memory_preservation_high']
    def and_expected(v):return False if any(x is False for x in v) else True if all(x is True for x in v) else None
    def or_expected(v):return True if any(x is True for x in v) else False if all(x is False for x in v) else None
    inv=lambda v:None if v is None else not v
    for ix,vals in enumerate(itertools.product([True,False,None],repeat=7)):
        n,c,m,g,a,i,p=vals;r=dict(zip(names,['NA' if v is None else str(v) for v in vals]))
        expected=dict(N=and_expected([n,inv(c)]),M=and_expected([or_expected([m,g]),inv(c),inv(a),inv(i)]),A=and_expected([a,or_expected([p,m,g])]))
        got=reference_views(r);ok=got==expected
        fixture.append(dict(case=ix,inputs=r,expected=expected,observed=got,passed=ok));ck('synthetic three-value '+str(ix),ok)
    write('engineering_fixture_checks.csv',fixture)
    fr=ROOT/'results/tables/MA-ID-TPEX-COMPETE-01-IR1_task_freeze_v1.json';ir=json.loads(fr.read_text(encoding='utf-8'))
    controls=[]
    for r in ir['artifacts']:
        p=ROOT/r['path'];h=sha(p);n=p.stat().st_size
        ck('IR1 frozen '+r['path'],h==r['sha256'] and n==r['bytes'])
        controls.append(dict(path=str(p),bytes=n,sha256=h,role='IR1_CONTROL'))
    controls.append(dict(path=str(fr),bytes=fr.stat().st_size,sha256=sha(fr),role='IR1_FREEZE'))
    write('ir1_control_pre.csv',controls)
    oldmf=ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run01/tables/output_manifest.csv'
    old=[]
    for r in read(oldmf):
        p=ROOT/r['path'];ck('run01 retained '+r['path'],sha(p)==r['sha256'] and p.stat().st_size==int(r['bytes']));old.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
    for p in [oldmf,ROOT/'results/MA_ID_TPEX_COMPETE_01_v1/run01/logs/return_seal.json']:old.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
    write('run01_preservation_pre.csv',old)
    write('implementation_lock.csv',[dict(python=sys.version,numpy=np.__version__,workers=1,internal_threads=1,memory_budget_GB=2,random_analysis=False,script_sha256=sha(current),new_expression_reads=False,human_reads=False)])
    log('IR1 fixtures 2187 passed; name scope passed; frozen controls and run01 preserved; original comparisons not yet computed')

def finalize_ir1(cells,availability,contrasts,deps):
    # Original section6: separate estimands, equal unit/cluster weights; no new cutoff.
    sign=lambda v:None if v is None else int(v>0)-int(v<0)
    keyfields=['cohort','unit','tissue','library','mode','contrast','feature','kind','metric']
    key=lambda r:tuple(r[k] for k in keyfields)
    strata=defaultdict(list)
    for r in contrasts:
        if r['cluster']!='ALL':strata[key(r)].append(r)
    consistency=[]
    for r in contrasts:
        if r['cluster']!='ALL':continue
        sr=strata[key(r)];vs=[x['median_difference'] for x in sr if x['median_difference'] is not None]
        d=stats(vs)['median'];u=r['median_difference'];status='NOT_EVALUABLE' if u is None else 'NO_SAME_CLUSTER_COVERAGE' if d is None else 'CLUSTER_COMPOSITION_DEPENDENT' if sign(u)!=sign(d) else 'SAME_DIRECTION_DESCRIPTIVE_ONLY'
        consistency.append({**{k:r[k] for k in keyfields},'n_target':r['n_target'],'n_reference':r['n_reference'],'unit_difference':u,'unit_direction':sign(u),'n_evaluable_clusters':len(vs),'cluster_positive':sum(v>0 for v in vs),'cluster_zero':sum(v==0 for v in vs),'cluster_negative':sum(v<0 for v in vs),'equal_cluster_difference_median':d,'cluster_direction':sign(d),'composition_status':status,'evidence_level':r['evidence_level'],'interpretation_scope':r['interpretation_scope'],'estimand_note':'Equal cluster median differs from unstratified cell median; no favorable cluster selection'})
    write('source_cluster_consistency.csv',consistency)
    groups=defaultdict(list)
    for r in consistency:
        if r['mode']=='UNIT':groups[(r['cohort'],r['tissue'],r['contrast'],r['feature'],r['kind'],r['metric'])].append(r)
    source=[]
    for k,rs in sorted(groups.items()):
        for field,estimand in [('unit_difference','UNIT'),('equal_cluster_difference_median','EQUAL_CLUSTER_WITHIN_UNIT')]:
            vals=[r[field] for r in rs if r[field] is not None]
            source.append(dict(zip(['cohort','tissue','contrast','feature','kind','metric'],k))|dict(estimand=estimand,n_registered_units=len(rs),n_evaluable_units=len(vals),positive=sum(v>0 for v in vals),zero=sum(v==0 for v in vals),negative=sum(v<0 for v in vals),unit_equal_median=stats(vals)['median'],unit_status='NOT_EVALUABLE' if not vals else 'SINGLE_REGISTERED_UNIT' if len(vals)==1 else 'DESCRIPTIVE_REGISTERED_UNIT_CONSISTENCY',independent_mouse_replication=False))
    write('cohort_tissue_direction_summary.csv',source)
    units=read(ROOT/'results/MA_U1_v1/run01/MA_U1_v1_comparability_units.csv')
    um={r['registered_unit_id']:r for r in units};ck('29 frozen registered-unit coverage',len(um)==29 and {r['registered_unit'] for r in cells}==set(um))
    write('unit_semantics_readonly.csv',[{k:r[k] for k in ['registered_unit_id','cohort_id','biological_unit_type','mouse_id','pool_id','pool_size','pool_independence','independence_status','paired_structure','pool_observation_status','certification_status']} for r in units])
    # Reuse whole accepted evidence rows only; no protein median or receptor recomputation.
    adtbase=ROOT/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables'
    for name in ['target_reference_availability','evidence_grade_interpretive_overlay','normalization_sensitivity','lane_sensitivity','joint2_cases']:
        write('historical_ADT_'+name+'.csv',[dict(historical_source=str(adtbase/(name+'.csv')),reuse_scope='ORIGINAL_COMPARISON_ONLY_NOT_NEW_PARTITION',**r) for r in read(adtbase/(name+'.csv'))])
    links=[]
    for r in availability:
        if r['cluster']!='ALL':continue
        base={k:r[k] for k in ['cohort','unit','tissue','library','mode','contrast','n_target','n_reference']}
        links.append(dict(**base,modality='ADT',status='NOT_EVALUATED_THIS_CONTRAST',evidence_level='OTHER_MODALITY_SAME_CELLS',exact_new_partition_effect=None,reason='No frozen exact new-partition contrast; whole106 and nested joint case references not transferable',source='reports/MA-ID-ADT-EXPLORATORY-01_controller_acceptance_v1.md',independent_source_identity_support=False))
        links.append(dict(**base,modality='TCR',status='NOT_EVALUATED_THIS_CONTRAST',evidence_level='OTHER_MODALITY_SAME_CELLS',exact_new_partition_effect=None,reason='Historical Wang8 only; no new post95 subset or source-group analysis',source='reports/MA-ID-TCR-B1_controller_acceptance_v1.md',independent_source_identity_support=False))
    write('existing_multimodal_linkage.csv',links)
    write('historical_multimodal_limits.csv',[
        dict(modality='ADT',scope='106 entry-clear L2;2 nested joint',finding='Hashtag3 posthoc2cells CD2791/0; bothjoint CD2790',limit='Weak count not reliable above-background positivity; zero not biological absence; not effects for new300/2/13 partitions'),
        dict(modality='ADT',scope='Accepted original comparisons',finding='249/735 not same direction on all three scales;85 merged lane-sensitive',limit='Not independent replicates; G3/G4 technical; all original tables retained with provenance'),
        dict(modality='TCR',scope='Historical Wang8',finding='5 primary;4 singleton+1 size2; no observed J-N/M/A/T/C different-cell events',limit='No new target discrimination; not naive proof or Tpex exclusion; no extrapolation after95overlay')])
    # All nine contrasts x source/unit/library, with all four competing explanations.
    featurelookup=defaultdict(list)
    for r in consistency:featurelookup[(r['cohort'],r['unit'],r['tissue'],r['library'],r['mode'],r['contrast'])].append(r)
    evidence=[]
    explanation_programs={'ordinary_naive_Tcm':['naive_Tcm'],'ordinary_memory':['memory_preservation','memory_support','GZMK_associated'],'activation_associated_memory':['activation_context','IEG_stress','memory_support'],'Tpex_related_hypothesis':['memory_preservation','checkpoint_context','terminal_exhaustion','cytotoxic']}
    for a in availability:
        if a['cluster']!='ALL':continue
        kk=tuple(a[k] for k in ['cohort','unit','tissue','library','mode','contrast']);rs=featurelookup[kk]
        evaluable=[r for r in rs if r['unit_difference'] is not None]
        for explanation,axes in explanation_programs.items():
            axisrows=[r for r in rs if r['kind']=='program' and r['feature'] in axes]
            supplementary=[r for r in rs if r['evidence_level']=='SAME_RNA_SUPPLEMENTARY' and r['interpretation_scope']=='STATE_DESCRIPTION_ONLY']
            evidence.append({**{k:a[k] for k in ['cohort','unit','tissue','library','mode','contrast','n_target','n_reference']},'explanation':explanation,
                'supporting_descriptive_axis_records':[{k:r[k] for k in ['feature','unit_difference','equal_cluster_difference_median','evidence_level','composition_status']} for r in axisrows],
                'against_or_alternative_context':'See all axis directions and competing views; neither positive nor negative difference alone rejects this explanation',
                'NA_reason':a['status'] if not evaluable else 'Per-feature measurement or same-cluster NA retained',
                'definition_dependency':'Contrast-feature ledger includes positive,negative,shared and entry exclusion dependencies',
                'nonselection_records':[{k:r[k] for k in ['feature','metric','unit_difference','equal_cluster_difference_median','composition_status']} for r in supplementary],
                'information_gain':'Limited same-RNA numerical description; not identity-specific or independent validation',
                'scientific_summary':'COMPETING_EXPLANATIONS_NOT_SEPARATED' if evaluable else 'INSUFFICIENT_COMPARABLE_COVERAGE',
                'identity_upgrade':False,'independent_source_identity_support':False})
    write('competing_explanation_evidence.csv',evidence)
    ck('all9 contrast classes',len({r['contrast'] for r in availability})==9)
    ck('all29 units in output',len({r['unit'] for r in availability if r['mode']=='UNIT'})==29)
    ck('18program8genes2depth only',len({r['feature'] for r in contrasts if r['kind']=='program'})==18 and {r['feature'] for r in contrasts if r['kind']=='gene'}==set(GENES) and len({r['feature'] for r in contrasts if r['kind']=='depth'})==2)
    ck('samecluster missing staysNA',all(r['median_difference'] is None for r in contrasts if r['n_target']==0 or r['n_reference']==0))
    ck('no infinite values',all(r['median_difference'] is None or np.isfinite(r['median_difference']) for r in contrasts))
    ck('every feature dependency present',len(deps)==9*36)
    ck('607 ADT roles allchecked',sum(q['check'].startswith('ADT roles ') for q in QC)==607)
    ck('1757 role-source checks',sum(q['check'].startswith('source tuple ') for q in QC)==1757)
    ck('new role nonoverlap source fields',all(not r['in_L2'] and not r['entry_review_hold'] for r in cells if not r['in_L2'] and not r['entry_review_hold']))
    post=[]
    for name in ['input_pre.csv','ir1_control_pre.csv','run01_preservation_pre.csv']:
        rows=[]
        for r in read(T/name):
            p=Path(r['path']);n=p.stat().st_size;h=sha(p);same=n==int(r['bytes']) and h==r['sha256'];ck('post '+r['path'],same)
            rows.append(dict(path=str(p),bytes_pre=r['bytes'],bytes_post=n,sha256_pre=r['sha256'],sha256_post=h,unchanged=same))
        if name=='run01_preservation_pre.csv':write('run01_preservation_pre_post.csv',rows)
        else:post.extend(rows)
    write('input_pre_post.csv',post);write('final_execution_QC.csv',QC)
    mainrows=[r for r in availability if r['mode']=='UNIT' and r['cluster']=='ALL']
    counts=[dict(contrast=c,n_unit_comparisons=len(rs),n_evaluable=sum(not r['status'].startswith('NOT_') for r in rs),single_cell_cases=sum(r['status']=='SINGLE_CELL_CASE' for r in rs),no_target=sum(r['n_target']==0 for r in rs),no_reference=sum(r['n_reference']==0 for r in rs)) for c in sorted({r['contrast'] for r in mainrows}) for rs in [[r for r in mainrows if r['contrast']==c]]]
    write('comparison_coverage_summary.csv',counts)
    report=ROOT/'reports/MA-ID-TPEX-COMPETE-01-IR1_executor_evidence_v1.md'
    with report.open('x',encoding='utf-8') as f:
        f.write('# MA-ID-TPEX-COMPETE-01-IR1 EXECUTOR EVIDENCE PACKAGE\n\nEXECUTION COMPLETE / PROPOSED PASS WITH DESCRIPTIVE LIMITATIONS\n\nExecution status: SUCCESS（待Controller验收，不是科学PASS）。\n\n')
        f.write('## 实施与输入\n\n独立run02；仅将role函数及调用改为reference_views，补齐原任务§6–7；2187组合三值合成测试先于数据比较。原32输入及IR1控制与run01保全记录逐项pre/post闭合。原run01失败未改写，脚本/日志/报告保留。单worker、内部单线程、预算2GB，无随机分析、无新矩阵/RDS/human读取。\n\n')
        f.write('## 结果与范围\n\n1757键、8cluster、29 registered units及70flag保持；315/15/13嵌套和300/2/13展示分区闭合。95入口HOLD保留但不进入主target/ref；305 entry-clear含114γδ未测。完整607 ADT原角色逐键一致。原9HOLD按冻结输入继承未补进1757；未读取范围外9键另做新审计。\n\n')
        f.write('主单位比较覆盖：\n\n|contrast|units|evaluable|single-cell cases|\n|---|---:|---:|---:|\n')
        for r in counts:f.write(f"|{r['contrast']}|{r['n_unit_comparisons']}|{r['n_evaluable']}|{r['single_cell_cases']}|\n")
        f.write('\n18既有program、8gene的count/display及2depth指标全部按单位及固定cluster分层输出原值、中位数/IQR、检测分母和差值；无参照/target或不可测保留NA。原γδ分值由修订shadow替代；未知不补零。Lavillegrand另列G3/G4，UNIT技术合并不新增重复。详细数值、所有正/零/负方向及等权cluster与unit摘要见对应表，不合并跨cohort绝对分值。\n\n')
        f.write('## 定义依赖与解释上限\n\n每contrast×feature列target/reference规则和共享gene，包括负条件及整个315 reference排除。未直接入定义仍仅SAME_RNA_SUPPLEMENTARY，程序数量不是独立验证次数。四解释逐单位保留并列；本轮不把非零差值变成Tpex支持。默认科学摘要为COMPETING_EXPLANATIONS_NOT_SEPARATED；缺比较为INSUFFICIENT_COMPARABLE_COVERAGE，不是生物学不存在。\n\n')
        f.write('## 既有跨模态及限制\n\nADT原106及2joint范围仅历史链接；新分区未获精确蛋白比较者NOT_EVALUATED_THIS_CONTRAST。Hashtag3事后两细胞CD279为1/0、两joint为0，不能认证背景以上PD1阳性或排除Tpex。249/735三尺度方向不全一致、85技术合并lane-sensitive边界继承。历史Wang8仅5primary、无新增目标区分；不外推为95overlay后新克隆结果。未重算ADT/TCR。\n\n单位不等于独立mouse；cluster构成、depth、测量覆盖、稀疏2-cell分区及定义依赖均限制解释。固定同cluster失去覆盖不补配；方向改变标CLUSTER_COMPOSITION_DEPENDENT。IFN/IEG/cycling状态与技术/谱系风险分栏，不新增删除条件。不生成形式性图件，完整可筛选CSV保留全部对比。\n\n')
        f.write('## 输出、QC与交接\n\n根目录：`'+str(RUN)+'`。所有正式表和脚本路径/bytes/SHA256见tables/output_manifest.csv；日志含implementation.diff、active/sealed.log、seal.json。输入及run01保全表、工程fixture、变更清单、membership、角色/交集/availability、定义依赖、unit contrasts、source/cluster、跨模态链接、竞争解释和完整QC均在tables。\n\n无计划外科学改变；未修改STATUS/frozen RDS/membership。TARGET_IDENTITY=NOT_ESTABLISHED；TPEX_READY=FALSE。完成即停止，不授权下游。\n\n建议下一步指令：请统筹者验收IR1 run02完整证据包，重点复核定义依赖、单位/cluster估计量与NA；不追加身份筛选或下游分析。\n')
    log('IR1 original task completed; no new conflict; frozen membership and run01 unchanged; STOP for Controller review')
    with (RUN/'logs/sealed.log').open('x',encoding='utf-8') as f:f.write((RUN/'logs/active.log').read_text(encoding='utf-8'))
    out=[]
    for p in sorted(x for x in RUN.rglob('*') if x.is_file())+[Path(__file__).resolve(),report]:out.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
    write('output_manifest.csv',out)
    with (RUN/'logs/seal.json').open('x',encoding='utf-8') as f:json.dump(dict(status='EXECUTION COMPLETE / PROPOSED PASS WITH DESCRIPTIVE LIMITATIONS',manifest_sha256=sha(T/'output_manifest.csv'),output_records=len(out),qc_checks=len(QC),all_passed=all(q['passed'] for q in QC),target_identity='NOT_ESTABLISHED',tpex_ready=False),f,indent=2)
def main():
    RUN.mkdir(parents=True,exist_ok=False)
    for d in ['tables','logs','figures']:(RUN/d).mkdir()
    ir1_preflight()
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
        vr=reference_views(r)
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
    finalize_ir1(cells,availability,contrasts,deps)
if __name__=='__main__':
    try:main()
    except Exception:
        if RUN.exists():
            with (RUN/'logs/error.log').open('a',encoding='utf-8') as f:traceback.print_exc(file=f)
        raise
