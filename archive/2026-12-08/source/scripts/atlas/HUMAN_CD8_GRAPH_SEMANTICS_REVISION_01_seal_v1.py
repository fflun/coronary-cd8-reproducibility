"""Seal existing evidence only. No network, RDS reads or scientific estimation."""
import csv,json,os
from pathlib import Path
from HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_transport_v1 import ROOT,RUN,sha,save,log,now
from HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_finish_v1 import verify

def main():
    assert not (RUN/'manifest.json').exists(), 'Already sealed; do not overwrite'
    rows=[]
    def row(item,status,code,predicate,observation,limit):
        rows.append(dict(item=item,status=status,code_dependency=code,predicate=predicate,observation=observation,limitation=limit))
    row('历史图方法文字','需要局部修订','scripts/atlas/07_cd8_only_atlas.R:264,298','graph.name=cd8_snn; graph passed to FindClusters','保存图实际为NN；基线11群严格等价；同邻居SNN影子15群','类别3新增敏感性，不证明NN错误或SNN更真')
    row('正式成员数量与原值','可原样保留','frozen_sets_tracking.csv; remote/science/components_pre.json','exact barcode joins; frozen file hashes','16323/127/473/18/6保留；原RDS整文件hash未变','只保留既有值和成员，不保留全部生物学解释')
    row('原群marker和broad annotation','需要局部修订','scripts/atlas/07_cd8_only_atlas.R:306,541-545; scripts/atlas/07_cd8_only_TR1.R:23,78,111','FindAllMarkers by original Idents; reviewed cluster marker input','全部11群交叉表保留；C0/C1最大片段1680/2917及1217/2596','未运行新marker或新annotation；影子群不能继承整群名称')
    row('C2/C4 unresolved背景','需要局部修订','scripts/atlas/07_cd8_only_TR1.R; cluster_crosswalk.csv','original cluster-specific reviewed evidence','C2到S2 1646/2583，另714到S1；C4到S4 1322/1747；6细胞主片段保留','unresolved不因转移自动解除；不升级身份')
    row('C6 naive/Tcm背景','需要局部修订','scripts/atlas/08_cd8_state01.R:533-536; scripts/atlas/09_cd8_identity01.R:241-263,360-367','cluster6 & frozen naive rule used as reference','C6到S6 1172/1501，200到S10；S10 GSE314596 240/245','来源集中不等于疾病效应；不重选reference')
    row('逐细胞既有程序数值','可原样保留','scripts/atlas/08_cd8_state01.R:235,281-290,306','gene percentile over frozen 16323; colMeans program; not cluster grouping','原score侧表hash相同；仅原/影子/source分组汇总','同RNA描述，不是独立功能验证；群级概括须另评估')
    row('候选cluster-dependent解释','需要局部修订','scripts/atlas/09_cd8_identity01.R:241-263,360-367; scripts/atlas/10_cd8_target01.R:228-231,245-288','reference_naive=cluster6 & rule; frozen working-class branch; !reference_naive','127跨12影子群，473逐键保留；定义依赖原群比较背景','不执行候选重定义；不会产出替代127/473')
    row('影子下重新定义候选会得到什么','当前无法判定','scripts/atlas/10_cd8_target01.R:272-288','would require rerun of identity/target predicates','本轮未执行','需另授权科学设计，不能把换群当成员改变')
    row('C8主要cycling片段','可原样保留','existing_evidence_shadow_summary.csv; cluster_crosswalk.csv','existing cycling score; C8 intersection S9','254/257到S9，cycling中位数约0.827；参考C16在S9','仅该片段描述；其余3细胞到S2，不声称全部257邻域不变')
    row('C9/C10稀有群完整性解释','需要局部修订','cluster_crosswalk.csv; existing_evidence_shadow_summary.csv','all original n<300 rows; existing IFN score','C9 222/251到S11；C10 167/189到S12；其余29/22逐键保留','主体保留不等于稀有成员背景全不变')
    row('当前TR1 same-cluster匹配稳健性','需要局部修订','scripts/atlas/18_b1_match_tr1_targeted_revision.R:279,305-311,397-402,503','stratum=dataset||unit||cluster; same-stratum reference pool','630配对329同影子群/301分离；49/60 strata至少一条分离','未重匹配、未剔除；保留126候选及原配对')
    row('BIOLOGY实际v1匹配继承','需要局部修订','scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R:14-15,75-91,199-204; scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_summary_v1.R:12,23,49','run02 staged v1 primary_1to5; final summary consumes run05 effects/pairs','v1 630配对328同影子群/302分离；与TR1共享575对，各55对独有','版本分别报告；不把v1当当前TR1，也不替换BIOLOGY已用输入')
    row('匹配功能效应大小与方向','当前无法判定','scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R:132,199-204','stratum effect then unit aggregation','仅原pair标签叠加，未重新估计效应','配对分离比例不能推断功能效应失效或不变')
    row('原参考标签及支持值','可原样保留','results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/resume01/version01/scripts/science.R:83-96','query RNA and explicit reference projection, not old cluster labels','author_predictions冻结hash一致；18标签/其中6完全保留','标签不是身份概率；邻域解释可变，不自动重映射')
    row('Tpex身份/参考竞争/DoubletFinder/患者连接','当前无法判定','reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01/issue_register.csv','out of this graph sensitivity scope','仅列后续依赖；未展开','需独立授权和证据；不能由ARI/UMAP/单marker裁决')
    with (RUN/'downstream_impact.csv').open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    verify()
    pre=json.loads((RUN/'local_input_pre.json').read_text())
    inputs=[];seen=set()
    for r in pre['files']:
        p=ROOT/r['path'];h=sha(p);assert h==r['sha256'] and p.stat().st_size==r['bytes']
        inputs.append(dict(path=r['path'],pre_sha256=r['sha256'],post_sha256=h,bytes=p.stat().st_size,pre_evidence='local_input_pre.json',unchanged=True));seen.add(p.resolve())
    events=[json.loads(s) for s in (RUN/'execution.jsonl').read_text(encoding='utf-8').splitlines()]
    for e in events:
        if e['event'] not in ['EXTRA_INPUT','M3_INPUT','EMBEDDING_EXCEPTION_AUTHORIZED']:continue
        p=ROOT/e['path']
        if p.resolve() in seen:continue
        assert sha(p)==e['sha256'],str(p)
        inputs.append(dict(path=p.relative_to(ROOT).as_posix(),pre_sha256=e['sha256'],post_sha256=sha(p),bytes=p.stat().st_size,pre_evidence='execution.jsonl '+e['time'],unchanged=True));seen.add(p.resolve())
    freeze=ROOT/'results/tables/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_task_freeze_v1.json'
    assert sha(freeze)==pre['freeze_sha256']
    save(RUN/'input_integrity_post.json',dict(time=now(),inputs=inputs,task_freeze_sha256=sha(freeze),source_RDS_reads_total=2,remote_pre='remote/science/source_pre.json',remote_post='remote/embedding/embedding_receipt.json',final_runtime='runtime_final_receipt.json',component_pre='remote/science/components_pre.json',component_post='Whole file SHA unchanged; embedding separately rechecked; no second full in-memory component hash pass'))
    codes=['08_cd8_state01.R','09_cd8_identity01.R','10_cd8_target01.R','18_b1_match_tr1_targeted_revision.R','HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R','HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_summary_v1.R','HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_core_v1.R']
    deps=[ROOT/'scripts/atlas'/n for n in codes]
    deps.append(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/resume01/version01/scripts/science.R')
    def info(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
    save(RUN/'dependency_code_delivery_hashes.json',dict(time=now(),scope='hash observed at delivery; not claimed pre/post from run start',files=[info(p) for p in deps]))
    save(RUN/'local_recovery_receipt.json',dict(evidence_source='exec tool receipts and executor observation; not raw stderr capture',attempts=[dict(pid=9432,exit_code=1,cause='v1 role predicate used on TR1 schema; empty selection assertion before match output',repair='explicit version-specific frozen role/ratio predicates'),dict(pid=47560,exit_code=1,cause='existing-output text comparison CRLF/LF',repair='normalize text newline for equality only; preserve numerical files'),dict(pid=27704,exit_code=0,cause=None)],original_science_failure='remote/science/stderr.log or stderr.txt as archived; command-slot length assertion; preserved exact sources',recovery='saved NN checkpoint; exact cd8_harmony command; no repeated clustering',presentation='drafts preserved; footer and source-stack readability repairs only'))
    log('EXECUTION_COMPLETE',status='EXECUTION COMPLETE / SHADOW COMPARISON / AWAITING INDEPENDENT REVIEW',pid=os.getpid(),checks=40,local_inputs_unchanged=len(inputs),figures=4,source_RDS_reads_total=2,controller_pass=False,stopped=True)
    # Failure output and figure drafts are archived separately, not final scientific outputs.
    def archived(p):
        rel=p.relative_to(RUN).as_posix()
        return rel.startswith('visual_QA_drafts/') or (rel.startswith('remote/science/') and p.name in ['stdout.log','stderr.log','stdout.txt','stderr.txt','exit.json','start.json'])
    files=[p for p in RUN.rglob('*') if p.is_file()]
    save(RUN/'preserved_history_manifest.json',dict(scope='failure/draft audit history, not final scientific outputs',files=[info(p) for p in files if archived(p)]))
    files=[p for p in RUN.rglob('*') if p.is_file() and not archived(p)]
    scripts=sorted((ROOT/'scripts/atlas').glob('HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_*'))
    scripts=[p for p in scripts if p.is_file()]
    save(RUN/'manifest.json',dict(task='HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01',time=now(),status='EXECUTION COMPLETE / SHADOW COMPARISON / AWAITING INDEPENDENT REVIEW',scope='Independent shadow only; originals unchanged',files=[info(p) for p in sorted(files)],scripts=[info(p) for p in scripts],excluded='manifest self; archived failures/drafts listed separately in preserved_history_manifest.json',controller_pass=False))
    manifest=json.loads((RUN/'manifest.json').read_text())
    for r in manifest['files']+manifest['scripts']:assert sha(ROOT/r['path'])==r['sha256']
    print(json.dumps(dict(manifest_sha256=sha(RUN/'manifest.json'),files=len(manifest['files']),scripts=len(manifest['scripts']),inputs=len(inputs),status=manifest['status']),ensure_ascii=False))

if __name__=='__main__':main()
