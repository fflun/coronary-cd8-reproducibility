"""Exact six-cell reuse of accepted RNA, clinical, mapping, and ADT sidecars."""
import csv,gzip,json,hashlib,os,sys,time,shutil
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
R=Path(__file__).resolve().parents[2];B=R/'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01'
D='results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/'
M='results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/'
IDS=['C01','C02','C11','C12','C13','C16'];SOURCES={};QC=[]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def use(s):
    p=Path(s);p=p if p.is_absolute() else R/p;k=p.relative_to(R).as_posix()
    SOURCES.setdefault(k,dict(path=k,bytes=p.stat().st_size,sha256=sha(p)));return p
def rows(s):
    p=use(s);op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def rd(s):return list(rows(s))
def obj(s):return json.loads(use(s).read_text(encoding='utf-8-sig'))
def wr(r,name):
    if (B/name).exists():
        with (B/name).open(encoding='utf-8-sig',newline='') as f:assert list(csv.DictReader(f))==r
        return
    with (B/name).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def dump(x,name):
    with (B/name).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def log(s,**kw):
    r=dict(utc=datetime.now(timezone.utc).isoformat(),event=s,**kw)
    with (B/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
    print(json.dumps(r,ensure_ascii=False),flush=True)
def ck(n,a,b):
    QC.append(dict(check=n,actual=str(a),expected=str(b),status='PASS' if a==b else 'FAIL'));assert a==b,(n,a,b)
def select(s,keys,key='barcode'):
    data=[r for r in rows(s) if r[key] in keys];ck('exact selected keys '+s,set(r[key] for r in data),set(keys));return data
def extract():
    resume='--resume' in sys.argv
    B.mkdir(parents=True,exist_ok=resume);log('RESUME_TECHNICAL_VALIDATION' if resume else 'START',pid=os.getpid(),workers=1,threads=1,python=sys.version,RDS_reads=0,network=0)
    if resume:log('RETAINED_FAILURE',original_pid=16976,exit_code=1,error='Historical AGENTS hash compared to current admin file; incorrect authority validation scope',repair='Only selected scientific CSV sidecars checked against historical manifest; current admin snapshot remains distinct. Existing six-cell exports retained and exact-compared')
    ck('task hash',sha(use('reports/tasks/HUMAN-REFERENCE6-DESCRIBE-01_executor_task_v1.md')),'8ad5ec21a95a02c79d60c3d14684f18dd923969926cf314ce3a01a7995b91b0f')
    for p in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:use(p)
    if not (B/'PROJECT_CURRENT_at_start.md').exists():shutil.copy2(R/'PROJECT_CURRENT.md',B/'PROJECT_CURRENT_at_start.md')
    for title in ['HUMAN-REFERENCE18-DISTRIBUTION-01','HUMAN-CLINICAL-METADATA-TRACE-01','HUMAN-CD8-REFERENCE-MAP-01','HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1','HUMAN-REFERENCE18-ADT-COVERAGE-01']:
        use('reports/'+title+'_controller_acceptance_v1.md').read_text(encoding='utf-8-sig')
    dm=obj(D+'output_manifest_final.json');ck('distribution manifest',sha(R/D/'output_manifest_final.json'),'b2fc6878e5e8a071e77dc052c855db8d95acb267806995fc29dfad6937d11fcd')
    original=rd(D+'tables/reference18_provenance.csv');p=[r for r in original if r['cell_label'] in IDS]
    ck('exact six IDs',sorted(r['cell_label'] for r in p),IDS);ck('all18 retained upstream',len(original),18)
    keys={r['barcode'] for r in p};ck('six unique barcodes',len(keys),6)
    wr(p,'provenance_six_original.csv')
    inputs=[('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv','mapping_six_original.csv'),('results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/tables/reference18_clinical_provenance.csv','clinical_six_original.csv'),('results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv','ADT_six_original.csv'),('results/tables/atlas_CD8_state01_cell_program_scores.csv','existing_program_six_original.csv'),(M+'interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz','RNA_six_original.csv'),(M+'pairs/same_cell_pair_continuous_values.csv.gz','pairs_six_original.csv')]
    for path,name in inputs:
        a=select(path,keys);wr(a,name)
        if name=='RNA_six_original.csv':
            ck('canonical accepted hash',sha(R/path),'b33a58babc03ca2c2b43bc930ab6aa02254ee7a3a2d71a8f25590035ded08b8c');ck('93 genes per six',len(a),558)
            ck('gene barcode unique',len({(r['barcode'],r['gene']) for r in a}),558)
        elif name=='pairs_six_original.csv':ck('8 pairs per six',len(a),48)
        else:ck(name+' cardinality',len(a),6)
    samples=rd('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv')
    # Retain all samples for three GSE198750 patients and the two P4 conditions; do not repeat N per cell.
    sub=[s for s in samples if s['dataset']=='GSE198750' or (s['dataset']=='GSE317680' and s['donor_id']=='P4')]
    wr(sub,'sample_context_reused.csv')
    donors=[s for s in rd(D+'tables/donor_pool_distribution.csv') if s['dataset']=='GSE198750' or (s['dataset']=='GSE317680' and s['donor_id']=='P4')]
    wr(donors,'patient_context_reused.csv')
    # Verify selected accepted artifacts only, not large objects.
    manifests=[D+'output_manifest_final.json',M+'manifest.json','results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/output_manifest.json','results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/output_manifest_v2.json','results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json','results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/shared/output_manifest.json']
    def nodes(x):
        if isinstance(x,dict):
            if 'sha256' in x:yield x
            for v in x.values():yield from nodes(v)
        elif isinstance(x,list):
            for v in x:yield from nodes(v)
    verified=set()
    for path in manifests:
        for a in nodes(obj(path)):
            for field in ['path','relative_path']:
                if field not in a:continue
                q=Path(str(a[field]));poss=[q] if q.is_absolute() else [R/q,(R/path).parent/q]
                for source in list(SOURCES):
                    if not source.endswith(('.csv','.csv.gz')):continue
                    if any(v.resolve()==(R/source).resolve() for v in poss):
                        ck('accepted artifact '+source,sha(R/source),a['sha256']);verified.add(source)
    dump({'inputs':list(SOURCES.values()),'authority_manifest_matched_paths':sorted(verified),'read_scope':'only existing sidecar CSV/gzip; source values unchanged; no scoring'},'input_pre.json')
    dump(QC,'extract_QC.json');log('EXTRACT_COMPLETE',pid=os.getpid(),six=6,RNA_rows=558,pair_rows=48,all_original_fields_preserved=True)
def finish():
    log('DESCRIPTION_START',pid=os.getpid(),scope='six existing values only')
    def local(name):
        with (B/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
    p={r['cell_label']:r for r in local('provenance_six_original.csv')}
    indexed=lambda name:{r['barcode']:r for r in local(name)}
    pred=indexed('mapping_six_original.csv');clin=indexed('clinical_six_original.csv');adt=indexed('ADT_six_original.csv');program=indexed('existing_program_six_original.csv')
    raw={(r['barcode'],r['gene']):r for r in local('RNA_six_original.csv')}
    samples={r['sample_key']:r for r in local('sample_context_reused.csv')}
    explanations={
        'C01':'原C2 unresolved/activation；GZMK2、NKG7 6、PDCD1 2；TCF7/IL7R/TOX未检出，不能拼成稳定记忆+checkpoint组合；CD3D/E/TRAC均1，CD8A/B均0不单独排除。',
        'C02':'原C2 unresolved/activation；GZMK5、NKG7 8、IL7R3、PDCD1/TOX/LEF1各1；memory/activation兼容读出并存，TCF7未检出，不足身份认证。',
        'C11':'原C2 unresolved/activation；GZMK4、NKG7 17、PDCD1/TOX各2；TCF7/IL7R/LEF1未检出；较高参考支持仍不是校准身份概率，1/6只是P4RCAD个案。',
        'C12':'原C4 unresolved/activation-metabolic；GZMK6、NKG7 5、BCL2 2；TCF7/IL7R/PDCD1/TOX未检出；保留memory/activation竞争，不填阳性。',
        'C13':'原C4 unresolved/activation-metabolic；GZMK8、NKG7 15、TOX/LEF1各1；TCF7/IL7R/PDCD1未检出；与同样本C12不完全一致，不能作为第二独立患者。',
        'C16':'原C8 cycling；TOP2A2、STMN1 24，既有cycling score0.825415；MKI670不取消原cycling背景。GZMK1/NKG7 4，次标签TEX、margin0.053596；身份不升级。'}
    result=[]
    for label in IDS:
        r=p[label];key=r['barcode'];m=pred[key];a=adt[key];cl=clin[key];s=samples[r['source_unit_key']]
        ck(label+' mapping identity',m['author_label'],'CD8.TPEX');ck(label+' membership',m['legacy_membership'],'neither');ck(label+' cluster preserved',m['cluster'],r['cluster'])
        ck(label+' ADT unavailable',a['recoverability'],'UNKNOWN_NO_AUTHORIZED_ROUTE')
        ck(label+' sample N',s['n_CD8'],r['n_CD8']);ck(label+' sample n',s['n_reference_TPEX'],r['n_reference_label18'])
        def cnt(g):return raw[(key,g)]['counts']
        result.append(dict(cell_label=label,barcode=key,dataset=r['dataset'],sample=r['sample_id'],patient_key=r['dataset']+'::'+r['donor_id'],cluster=r['cluster'],original_state=m['cd8_state_reviewed_v1'],sample_reference_label_n=r['n_reference_label18'],sample_CD8_N=r['n_CD8'],sample_n_over_N=str(int(r['n_reference_label18'])/int(r['n_CD8'])),reference_label=m['author_label'],reference_support_raw=m['author_confidence'],second_reference_label=m['top2'],margin_raw=m['margin'],RNA_counts_summary='; '.join(g+'='+cnt(g) for g in ['TCF7','CCR7','IL7R','LEF1','GZMK','NKG7','PDCD1','TOX','MKI67','TOP2A']),existing_program_values='; '.join(col+'='+program[key][col] for col in ['score_naive_Tcm','score_memory_preserving_candidate','score_activation_dysfunction_context','score_cycling']),clinical_context=r['clinical_semantics']+'; site_raw='+cl['clinical_coronary_site'],donor_evidence=r['donor_evidence'],competing_explanation=explanations[label],ADT='UNKNOWN_NO_AUTHORIZED_ROUTE; NO_EVALUABLE_PROTEIN_RESULT',legacy_membership=r['legacy_membership'],identity='NOT_UPGRADED',source_details='provenance/mapping/clinical/ADT/program_six_original.csv; RNA_six_original.csv barcode+gene; pairs_six_original.csv barcode+gene_a+gene_b'))
    ck('six rows',len(result),6);ck('patient namespaces',len({r['patient_key'] for r in result}),4)
    ck('five unique samples',len({r['dataset']+'::'+r['sample'] for r in result}),5)
    # Reuse patient aggregate including all their frozen samples, not just label-positive samples.
    patientrows=local('patient_context_reused.csv')
    for d in patientrows:
        ss=[r for r in samples.values() if r['dataset']==d['dataset'] and r['donor_id']==d['donor_id']]
        ck(d['unit_key']+' patient CD8 no duplicate N',sum(int(r['n_CD8']) for r in ss),int(d['n_CD8']))
        ck(d['unit_key']+' patient reference n',sum(int(r['n_reference_TPEX']) for r in ss),int(d['n_reference_label18']))
    wr(result,'cell_evidence.csv')
    md='# 六细胞现成证据整理\n\nEXECUTION COMPLETE / SIX-CELL EXPLORATORY EVIDENCE / AWAITING CONTROLLER REVIEW\n\n'
    md+='全6个保留，均为旧neither，与127/473不相交；CD8.TPEX只是探索性参考标签。下表数值来自已验收侧表，没有新评分或原对象读取。\n\n'
    md+='|细胞|患者（dataset命名空间）|样本 n/N|原群/状态|参考支持；次标签；margin|RNA与竞争线索|\n|---|---|---|---|---|---|\n'
    for r in result:md+='|'+ '|'.join([r['cell_label'],r['patient_key'],r['sample']+' '+r['sample_reference_label_n']+'/'+r['sample_CD8_N'],r['cluster']+'/'+r['original_state'],f"{float(r['reference_support_raw']):.4f}; {r['second_reference_label']}; {float(r['margin_raw']):.4f}",r['competing_explanation']])+'|\n'
    md+='''
## 患者及样本的相似与不一致

GSE198750五细胞来自三位有既有来源证据的终末期心衰移植患者的非病变冠脉，不是健康供体：patient1=1/641，patient2=1/1293（含无此标签的GSM5956293），patient3=3/347。C12/C13共享GSM5956298的2/170，不能把170加两次；patient3还包括GSM5956299的1/177。三个患者不是五个独立重复。C16为cycling背景，与patient2的C01及patient3的C02/C12/C13不同，不能称跨患者复制了统一状态。

GSE317680 C11为P4RCAD的1/6个案；同一P4RCA Ctl仅1个CD8、无此标签，是既有取材上下文，不作疾病富集或病例-对照检验。P4全采样来源1/7仅上下文视图，不替换P4RCAD分母。两个研究不合并为健康vs疾病，也不新确认跨研究患者独立性。

六者均有GZMK/NKG7 counts，PDCD1与TOX并非全部共同检出。TCF7/CCR7/SELL这次六者counts均0，不据dropout宣布生物学阴性或排除目标身份；也没有依据把六者都称ordinary naive/Tcm。一般memory/GZMK、activation/dysfunction-associated与cycling程序是需保留的竞争背景。C02的IL7R/LEF1及C13的LEF1不能单独证明stem/progenitor。C16 MKI670与TOP2A2/STMN1 24/旧cycling程序并列报告，不能用单marker取消原cluster状态。

## 数值和证据等级

cell_evidence.csv是6行可读摘要；完整原值保留在RNA_six_original.csv（93genes×6=558行counts/data）和pairs_six_original.csv（原8pair×6=48行），未重算检测门或组合规则。CXCL13、TRAV1-2对象feature缺失为NA，不是0。程序6行原score/hits/规则完整复制自STATE01侧表，历史候选flag只是当时规则字段，不是重新接纳成员。程序数值不等于基因表达或校准概率，未新建cutoff；同一RNA上的marker、pair、program和近邻标签不是多个独立验证。

参考来自TIL而非冠脉，缺独立activated-memory/cycling/ISG类别；所有支持度与margin均只作算法原值。全93gene原值完整附上，没有按支持Tpex程度选择六细胞。群背景是原注释，不用群均值替代个体检测。

## 蛋白、临床缺口与停点

6/6为UNKNOWN_NO_AUTHORIZED_ROUTE；没有可用的同细胞蛋白鉴别结果。原coverage中的0 available values只是可用值数量0，不是任何蛋白测量值0；不能推断实验一定未测，也不借用GSE314596另八细胞ADT。药物、取材时点、明确血管细段未闭合保持原UNKNOWN/NA；patient2_CA2、RCAD等仅保留原标识，不扩解。

本轮只做现成文件提取/整理和QC。曾把历史manifest中的AGENTS hash误用于当前行政文件，已保留原代码和退出1记录，仅修为核选用科学CSV；原导出逐字段复核后复用，无科学规则改变。另一只读M0回执核查独立完成，不参与本六细胞证据或授权。未网络/SSH/RDS/新评分/映射/蛋白差异/疾病统计/Mouse；STATUS不改，主要终点NOT_SELECTED，TARGET_IDENTITY NOT_UPGRADED。

可比性数据质量检查保护了exact barcode、缺失和共享分母。QC与来源hash见QC.csv、input_pre_post.json和output_manifest.json；预检查hash记录在技术恢复后、描述前封存，早期失败未形成完整持久化pre文件，已接受manifest核对与原值逐字段复用提供相应完整性证据，不冒称提前封存了未保存的回执。

建议下一步指令：请Controller验收此六细胞探索证据及其限制；不升级Tpex，不启动新的蛋白或疾病分析。
'''
    with (B/'concise_results_zh.md').open('x',encoding='utf-8') as f:f.write(md)
    original=obj(B/'input_pre.json');post=[]
    for r in original['inputs']:
        current=sha(R/r['path']);post.append(dict(r,post_sha256=current,unchanged=current==r['sha256']))
        if Path(r['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']:ck('input preserved '+r['path'],current,r['sha256'])
    dump(post,'input_pre_post.json');wr(json.loads((B/'extract_QC.json').read_text())+QC,'QC.csv')
    log('COMPLETE',pid=os.getpid(),cells=6,identity='NOT_UPGRADED',network=0,RDS_reads=0,new_scores=0,disease_tests=0)
    dump(dict(status='EXECUTION COMPLETE / SIX-CELL EXPLORATORY EVIDENCE / AWAITING CONTROLLER REVIEW',pid=os.getpid(),RNA_read_scope='existing CSV.gz sidecar only',identity='NOT_UPGRADED'),'terminal_receipt.json')
    files=[p for p in B.rglob('*') if p.is_file()]+[Path(__file__)]
    dump(dict(status='EXECUTION COMPLETE / SIX-CELL EXPLORATORY EVIDENCE / AWAITING CONTROLLER REVIEW',files=[dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)],self_excluded=True),'output_manifest.json')
if __name__=='__main__':
    if '--finish' in sys.argv:finish()
    else:extract()
