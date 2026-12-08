"""Bounded clinical metadata reconciliation; no expression or scientific tests."""
import os,sys,csv,json,re,hashlib,shutil,time,traceback,urllib.request,urllib.error
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01'
ORIGINAL=Path('C:/Users/CYZ20/Downloads/NIHMS2195233-supplement-Supplemental_Table_1.csv')
EXPECTED='e92e83f7256ab10e4f179107edbdf3cff3f1d1403c47ff387ce99e9348b55251'
TASK='reports/tasks/HUMAN-CLINICAL-CROSSWALK-02_executor_task_v1.md'
REPORT=ROOT/'reports/HUMAN-CLINICAL-CROSSWALK-02_executor_evidence.md'
OLD=ROOT/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01'
def utc():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def log(event,**kw):
    r=dict(utc=utc(),event=event,**kw)
    with (OUT/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
    print(json.dumps(r,ensure_ascii=False),flush=True)
def dump(x,p):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def table(rows,p,fields=None):
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def rd(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def snapshot(paths):return [dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in paths]
def stage():
    OUT.mkdir(parents=True,exist_ok=False)
    for d in ['sources','tables','logs']:(OUT/d).mkdir()
    log('START',pid=os.getpid(),workers=1,threads=1,scope='local clinical metadata; no RDS/SSH/expression',python=sys.version)
    assert ORIGINAL.stat().st_size==3397 and sha(ORIGINAL)==EXPECTED
    assert sha(ROOT/TASK)=='55a312bc6091d762eca5d65c7050548d1faf8e2cc85347537c42d8cb71679fe9'
    assert sha(ROOT/'reports/HUMAN-DISEASE-DESIGN-01_parameters_v2.md')=='abebd5bb691236e6869420a6affa0e20446fbe53f9838dc92691b531671f522b'
    files=[ORIGINAL,ROOT/TASK,ROOT/'reports/HUMAN-DISEASE-DESIGN-01_parameters_v2.md',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'AGENTS.md',ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv',ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/shared/output_manifest.json']
    files += [OLD/'tables'/x for x in ['GSE314596_26_sample_reconciliation.csv','sample_clinical_sidecar.csv','source_registry.csv']]
    files += [OLD/'sources'/x for x in ['S01.payload','S02.payload','S03_readable.txt','S03_relevant_links.json']]
    dump(snapshot(files),OUT/'logs/input_pre.json')
    shutil.copy2(ORIGINAL,OUT/'sources'/ORIGINAL.name)
    shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'sources/PROJECT_CURRENT_at_start.md')
    assert sha(OUT/'sources'/ORIGINAL.name)==EXPECTED
    dump({'original':str(ORIGINAL),'copy':str(OUT/'sources'/ORIGINAL.name),'bytes':3397,'sha256':EXPECTED,'url':'https://pmc.ncbi.nlm.nih.gov/articles/instance/13481335/bin/NIHMS2195233-supplement-Supplemental_Table_1.csv','receipt_method':'user manual download from existing official link; byte-verified local copy','independent_redownload':False},OUT/'sources/Table_S1_provenance.json')
    log('STAGING_COMPLETE',pid=os.getpid(),original_copy_equal=True)
def fetch(url,name):
    # Only exact linked author repository metadata/code; no matrices or supplements.
    assert url.startswith(('https://api.github.com/repos/jamrute/Amrute_FAP_CAD_BiTE_2025/','https://raw.githubusercontent.com/jamrute/Amrute_FAP_CAD_BiTE_2025/'))
    assert not (OUT/'logs/NETWORK_STOP.json').exists()
    attempts=[json.loads(x) for x in (OUT/'logs/execution.jsonl').read_text(encoding='utf-8').splitlines()]
    prior=[x for x in attempts if x.get('event')=='NETWORK_END' and x.get('url')==url]
    assert len(prior)<2 and not any(x.get('success') for x in prior)
    if prior:
        assert prior[-1].get('temporary')
        elapsed=(datetime.now(timezone.utc)-datetime.fromisoformat(prior[-1]['utc'])).total_seconds()
        assert elapsed>=60,'Wait 60 seconds before the single temporary retry'
    log('NETWORK_START',url=url,attempt=len(prior)+1,timeout_seconds=30,reason='Missing explicit working-ID to Table-S1 Label bridge; inspect only linked author code metadata')
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'Clinical-crosswalk-evidence/1.0','Accept':'application/vnd.github+json' if 'api.github.com' in url else 'text/plain'})
        with urllib.request.urlopen(req,timeout=30) as r:
            data=r.read(8000001);status=r.status
        assert len(data)<=8000000,'Bounded source too large'
        p=OUT/'sources'/name
        with p.open('xb') as f:f.write(data)
        log('NETWORK_END',url=url,success=True,status=status,bytes=len(data),sha256=sha(p),source=str(p),exit_code=0)
    except Exception as e:
        temporary=not isinstance(e,urllib.error.HTTPError) or e.code in [408,429,500,502,503,504]
        log('NETWORK_END',url=url,success=False,error=repr(e),temporary=temporary,exit_code=1)
        if not temporary or prior:dump({'url':url,'error':repr(e),'stop_utc':utc()},OUT/'logs/NETWORK_STOP.json')
        raise
def finish():
    log('ASSEMBLY_START',pid=os.getpid(),network_stopped=True,scope='existing metadata only')
    checks=[]
    def ck(name,a,b):
        checks.append(dict(check=name,actual=json.dumps(a,ensure_ascii=False),expected=json.dumps(b,ensure_ascii=False),status='PASS' if a==b else 'FAIL'))
        assert a==b,(name,a,b)
    samplepath=ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv'
    samples=[r for r in rd(samplepath) if r['dataset']=='GSE314596']
    recon=rd(OLD/'tables/GSE314596_26_sample_reconciliation.csv')
    clinicalside=rd(OLD/'tables/sample_clinical_sidecar.csv')
    ck('sample skeleton',len(samples),26);ck('sample unique',len({r['sample_key'] for r in samples}),26)
    ck('reconciliation exact sample keys',sorted(r['sample_key'] for r in recon),sorted(r['sample_key'] for r in samples))
    ck('existing clinical sidecar exact GSE314596 keys',sorted(r['sample_key'] for r in clinicalside if r['dataset']=='GSE314596'),sorted(r['sample_key'] for r in samples))
    ck('frozen CD8 cohort',sum(int(r['n_CD8']) for r in samples),13330)
    # Standard-library import and zero/blank/string-preservation fixture.
    ck('CSV fixture zero blank mixed string',next(csv.reader(['0,,7%,Yes (HMII),29/16'])),['0','','7%','Yes (HMII)','29/16'])
    with ORIGINAL.open(encoding='utf-8-sig',newline='') as f:raw=list(csv.reader(f))
    header=raw[1];data=raw[2:]
    ck('title present',raw[0][0].startswith('Supplementary Table 1:'),True)
    ck('actual clinical fields',len(header),34);ck('header unique',len(set(header)),34)
    ck('data rows',len(data),28);ck('all row widths',[len(r) for r in data],[34]*28)
    ck('blank clinical rows',sum(not any(r) for r in data),0)
    clinical=[dict(zip(header,r)) for r in data]
    ck('clinical labels unique',len({r['Label'] for r in clinical}),28)
    ck('blank clinical labels',sum(not r['Label'] for r in clinical),0)
    aliases=[]
    for line,r in enumerate(clinical,3):
        m=re.fullmatch(r'([^()]+?)(?:\s*\(([^()]+)\))?',r['Label'])
        assert m
        aliases.append(dict(Label_raw=r['Label'],primary_label=m.group(1).strip(),parenthetical_alias=m.group(2) or '',source_line=line,normalization='trim surrounding whitespace; parenthetical alternate retained as written, not new patient',object_ID_link='NOT_PROVIDED'))
    all_aliases=[v.casefold() for r in aliases for v in [r['primary_label'],r['parenthetical_alias']] if v]
    ck('alias collision count',len(all_aliases)-len(set(all_aliases)),0)
    raw_geo=(OLD/'sources/S02.payload').read_text(encoding='utf-8-sig')
    geo=[]
    for block in re.split(r'(?m)^\^SAMPLE = ',raw_geo)[1:]:
        accession=block.splitlines()[0].strip()
        title=re.search(r'(?m)^!Sample_title = (.+)$',block).group(1).strip()
        m=re.fullmatch(r'CITE-seq, (.+), (ADT|GEX)',title)
        assert m,(accession,title)
        geo.append(dict(GSM=accession,title=title,working_ID=m.group(1),modality=m.group(2),source='cached S02.payload; exact Sample_title',source_line=raw_geo[:raw_geo.index('^SAMPLE = '+accession)].count('\n')+1))
    ck('cached GEO records',len(geo),58);ck('cached GEO working names',len({r['working_ID'] for r in geo}),29)
    names={r['sample_id'] for r in samples};gnames={r['working_ID'] for r in geo}
    ck('object missing GEO',sorted(names-gnames),['sample10'])
    ck('GEO outside frozen object',sorted(gnames-names),['sample21','sample45','sample49','sample51'])
    ck('accepted GEO linkage object names',len(names&gnames),25)
    normalized_objects={n.strip().casefold() for n in names}
    ck('exact clinical alias to object matches',len(set(all_aliases)&normalized_objects),0)
    # Literal clinical IDs absent from this cached GEO metadata; no demographic join performed.
    tokenhits={a:len(re.findall(r'(?<![A-Za-z0-9])'+re.escape(a)+r'(?![A-Za-z0-9])',raw_geo,re.I)) for a in all_aliases}
    ck('clinical alias literal mentions in cached GEO',sum(tokenhits.values()),0)
    source_text=(OLD/'sources/S03_readable.txt').read_text(encoding='utf-8-sig')
    anchors=[]
    for line,value in enumerate(source_text.splitlines(),1):
        if any(x in value for x in ['27 human','27 coronary','27 patients','All demographic and clinical data','For all samples, the proximal','Fresh human coronary arteries','Scripts used for analysis']):
            anchors.append(dict(source='S03_readable.txt',line=line,content=value,scope='source-wide methods, not a per-object vessel or patient crosswalk'))
    result=[];indexed={r['sample_key']:r for r in recon}
    for s in samples:
        r=indexed[s['sample_key']];matched=[g for g in geo if g['working_ID']==s['sample_id']]
        for mod,col in [('GEX','geo_gex_accession'),('ADT','geo_adt_accession')]:
            values=[g['GSM'] for g in matched if g['modality']==mod]
            ck(s['sample_id']+' accepted '+mod,values,[] if r[col]=='UNRESOLVED' else [r[col]])
        row=dict(sample_key=s['sample_key'],object_working_ID_raw=s['sample_id'],object_sample_batch_raw=s['sample_batch'],n_CD8=s['n_CD8'],GEO_GEX_raw=r['geo_gex_accession'],GEO_ADT_raw=r['geo_adt_accession'],GEO_titles_json=json.dumps([g['title'] for g in matched]),GEO_source_lines_json=json.dumps([g['source_line'] for g in matched]),GEO_match_status='EXACT_SAMPLE_TITLE' if matched else 'UNRESOLVED_NO_CACHED_GEO_RECORD',object_to_GEO_cardinality='1 working ID : 1 GEX + 1 ADT modality' if matched else '1 : 0 observed cached GEO',clinical_Label_raw='NA',clinical_source_line='NA',clinical_match_status='UNRESOLVED_NO_EXPLICIT_ID_BRIDGE',object_to_clinical_cardinality='0 accepted links; not proof of absence',accepted_join_evidence='Exact object sample_id equals cached GEO Sample_title sample token; no clinical join accepted',key_normalization='object/GEO exact case-sensitive equality; clinical whitespace/case/parenthetical aliases audited only',patient_ID='NA',patient_confirmability='NOT_CONFIRMED',independent_patient_count='NA',tissue='human coronary artery',sample_vessel_segment='NA',sample_lesion_grade='NA',sample_collection_time='NA',study_collection_context='Explanted transplant hearts or DCD/DBD donors; CITE-seq methods LM/LAD/LCX; not per-sample assignment',pool_relationship='NA_NOT_DOCUMENTED',technical_relation='GEX/ADT same named sample, two modalities not independent patients' if matched else 'NA_UNRESOLVED',raw_object_HF=r['raw_HF'],raw_object_Disease=r['raw_Disease'],raw_object_Stent=r['raw_Stent'],raw_code_meaning='No direct sample-to-clinical dictionary; HF/Disease/Stent old codes not redefined',clinical_raw_fields_json='NA_NOT_LINKED',clinical_field_source='Downloaded Table S1 header line2 and unlinked rows3-30; no clinical field assigned to object',inference_limit='No patient-level independence, vessel lesion contrast, treatment timing, or endpoint selection',source_locator='sample_comparability.csv exact key; GSE314596_26_sample_reconciliation.csv; S02.payload Sample_title')
        for field in header:row['clinical_raw__'+field]='NA_NOT_LINKED'
        result.append(row)
    ck('output skeleton keys zero loss gain',sorted(r['sample_key'] for r in result),sorted(r['sample_key'] for r in samples))
    unmatched=[]
    for line,r in enumerate(clinical,3):unmatched.append(dict(r,clinical_source_line=line,object_link_status='UNMATCHED_NO_EXPLICIT_WORKING_ID_BRIDGE',matched_object_sample='NA',n_frozen_CD8='NA',independent_patient_count='NA',clinical_grain='deidentified clinical Label record, not independently certified patient',source_locator=ORIGINAL.name+':'+str(line)))
    ck('all clinical rows accounted',len(unmatched),28)
    ck('raw clinical fields roundtrip',[[r[h] for h in header] for r in unmatched],data)
    table(result,OUT/'tables/sample_clinical_crosswalk.csv')
    table(unmatched,OUT/'tables/unmatched_clinical_rows.csv')
    table(aliases,OUT/'tables/clinical_label_alias_audit.csv')
    table(geo,OUT/'tables/cached_GEO_ID_evidence.csv')
    table(anchors,OUT/'tables/cached_method_anchors.csv')
    profile=[]
    for h in header:
        vals=[r[h] for r in clinical]
        profile.append(dict(field_raw=h,nonblank_n=sum(v!='' for v in vals),blank_n=sum(v=='' for v in vals),literal_zero_n=sum(v=='0' for v in vals),distinct_raw_values_json=json.dumps(dict(Counter(vals)),ensure_ascii=False),meaning_source='Table S1 header line2; raw values, no independent codebook',scope='clinical record only; not transferred to expression samples'))
    table(profile,OUT/'tables/clinical_field_profile.csv')
    groupcounts=[]
    for field in ['HF etiology','Txp/LVAD']:
        for group,count in Counter(r[field] for r in clinical).items():groupcounts.append(dict(field=field,raw_group=group,clinical_label_records=count,independent_patients='NA',matched_object_samples=0,expression_coverage_n_CD8='NA',meaning='Supplement-only record count; no expression crosswalk; not a disease endpoint'))
    table(groupcounts,OUT/'tables/clinical_group_coverage.csv')
    table([dict(level='paper',n=27,unit='reported coronary arteries',reconciliation='Source-wide count; no exact bridge to other denominators'),dict(level='GEO',n=29,unit='named samples / 58 GEX+ADT records',reconciliation='25 object names shared; extra21/45/49/51; object sample10 absent'),dict(level='object',n=26,unit='frozen working IDs; 13330 CD8',reconciliation='No IDs changed; patient identities unconfirmed'),dict(level='Table S1',n=28,unit='clinical Label rows; 2 rows include parenthetical aliases',reconciliation='All28 unlinked to object; aliases do not add rows/patients')],OUT/'tables/cardinality_reconciliation.csv')
    recommendations=[dict(route='Same-working-unit full CD8 state description',status='仅描述',unit='26 frozen working IDs',scope='13330 CD8; reuse existing all-state evidence',requirement='No new analysis performed; independent patient inference unavailable'),dict(route='Patient clinical HF etiology or Donor/Txp context proposal',status='仍缺材料',unit='NA independent patients',scope='28 supplemental clinical records only; not plaque severity groups',requirement='Explicit object/GSM to clinical Label to patient ID and repeated specimen crosswalk'),dict(route='Coronary segment lesion disease comparison',status='仍缺材料',unit='NA',scope='No verified segment-level lesion grade or timepoint',requirement='Per-sequenced-segment lesion definition, sampling and independent-patient evidence; Controller selects endpoints before execution')]
    table(recommendations,OUT/'tables/comparability_recommendations.csv')
    report='''# HUMAN-CLINICAL-CROSSWALK-02 执行简报

EXECUTION COMPLETE / CLINICAL CROSSWALK EVIDENCE / AWAITING CONTROLLER REVIEW

## 已验证结果

用户提供原件3397 bytes，SHA256 e92e83f7256ab10e4f179107edbdf3cff3f1d1403c47ff387ce99e9348b55251；独立目录副本逐字节一致。来源为用户从既有官方链接手动下载，本轮未重新下载补表，也不声称独立验证下载链。第1行表题、第2行34字段表头、第3–30行28条临床记录；Label唯一，无空记录、无空字段名。34字段原值及空白/0/文字全部保留，未将空白填0、未纠正日期或BMI原码。

对象26 working IDs全部保留，分母13,330 CD8不变。25个ID按缓存GEO Sample_title精确对应各1 GEX+1 ADT记录；这两个模态不是独立生物重复。sample10在这份缓存GEO中仍无记录。GEO额外sample21/45/49/51不加入冻结对象。

**对象→Table S1临床Label：0个已接受关联，26个未解决；28条补表记录全部单列未匹配。** 这是缺少明确ID bridge，不是临床或蛋白阴性，更不是患者不存在。临床Label为D/T编号；T1045 (VT1045)、T1079 (VT1079)的括号别名按原文保留，不增加记录/患者。没有用行序、年龄/性别/Race/HF相似或总数相近匹配。患者ID、患者独立数、临床组表达分母保持NA。

## 取材、临床字段与边界

Table S1的HF etiology、Txp/LVAD、Stent等为临床记录字段，不能直接当测序血管段病变等级。尤其D23-01-21原HF etiology=ICM但Txp/LVAD=Donor，说明Donor背景不可直接等同无ICM/健康；不将它强配到对象任何样本。Date of Tx不自动等于测序血管采集时点；7%、Yes (HMII/HMIII)、29/16及21/19/3等异质原码保留待字典澄清，不解析为统一数值/日期。

缓存作者正文与GEO方法支持研究层面取材于移植切除心脏或DCD/DBD供心，CITE-seq描述LM/LAD/LCX，保留外膜并分配组织用于不同测量；无法逐working ID确认血管段、病理等级、患者、pool或重复关系。正文另一flash-frozen proximal LAD段落不套用于全部CITE-seq样本。临床Label唯一不等于28个已核独立患者；28临床记录、27冠脉、29 GEO名称、26对象不能靠计数差强解释。

## 有界查询与未解决项

已用缓存S02完整58条GSM字段核对；未发现补表原Label/括号别名到对象的明示连接。按任务书步骤5，仅请求论文链接作者GitHub仓库的文件树来定位ID字典；首次返回HTTP403 rate limit exceeded，立即记录NETWORK_STOP，不重试、不换入口、不连服务器。没有取得作者代码，因此不能声称作者仓库不含crosswalk。网络异常日志保留；HTTP错误正文未单独捕获，仅保留实际异常信息与工具退出证据，不伪称已保存完整响应正文。

## 可比较性建议（计划，未执行）

现成同working-unit全CD8状态描述仍可保留。新增HF/供心/Txp等临床表达组不能建立，所有临床组独立患者数和表达分母NA；补表组数仅是clinical Label记录数，见clinical_group_coverage.csv。最小剩余材料是明确的working ID/GSM→Table S1 Label→去标识patient关系，以及每测序血管段病变、取材时点/位置、重复及pool关系。不能让用户凭人口学手工对号，不能用软件可拟合替代独立性证据。

主要疾病对比、主要细胞状态终点、testing family继续NOT_SELECTED。Human16323/11群、127/473/18全部不修改；不读RDS、不评分、不做疾病统计或Mouse。本轮数据质量技能仅用于字段、ID、缺失、关系基数与来源核对，没有扩大成全链重审。

## 交付

唯一目录results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01。tables/sample_clinical_crosswalk.csv为26对象行；unmatched_clinical_rows.csv为28原临床行；另有别名核对、缓存GEO链、临床字段缺失/原值概览、临床组材料覆盖、四口径对账、有限比较建议及QC。sources保留补表原副本/来源声明与启动行政快照；logs/execution.jsonl记录唯一执行链，input pre/post与output_manifest绑定实际代码和本简报。source_registry仅使用已缓存有效来源，不将旧S04 HTML错误页当CSV。

完成后停止交Controller验收，不宣布donor freeze或disease gate PASS。

建议下一步指令：请统筹者验收本crosswalk缺口证据，决定如何取得明确ID字典；不启动疾病分析，不要求用户凭人口学猜配。
'''
    with REPORT.open('x',encoding='utf-8') as f:f.write(report)
    pre=json.loads((OUT/'logs/input_pre.json').read_text(encoding='utf-8'))
    post=[]
    for r in pre:
        now=sha(Path(r['path']));post.append(dict(r,post_sha256=now,unchanged=now==r['sha256']))
        if Path(r['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']:ck('input unchanged '+r['path'],now,r['sha256'])
    ck('copy equals original after',sha(OUT/'sources'/ORIGINAL.name),sha(ORIGINAL))
    # Verify cached source registry hashes and accepted final02 sample input entry.
    registry=rd(OLD/'tables/source_registry.csv')
    for row in registry:
        if row['source_id'] in ['S01','S02']:ck('cached source authority '+row['source_id'],sha(ROOT/row['path']),row['sha256'])
    man=json.loads((ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/shared/output_manifest.json').read_text(encoding='utf-8'))
    entries=[r for r in man['files'] if r['path']==samplepath.relative_to(ROOT).as_posix()]
    ck('accepted sample manifest entry',len(entries),1);ck('accepted sample hash',sha(samplepath),entries[0]['sha256'])
    ck('supplement reload exact raw',[[r[h] for h in header] for r in rd(OUT/'tables/unmatched_clinical_rows.csv')],data)
    table(checks,OUT/'tables/QC.csv');dump(post,OUT/'logs/input_pre_post.json')
    dump({'title_line':1,'header_line':2,'data_lines':[3,30],'physical_CSV_records':len(raw),'columns':len(header),'records':len(data),'blank_rows':0,'raw_fields_preserved':True,'accepted_clinical_joins':0,'demographic_matching_performed':False},OUT/'logs/parse_receipt.json')
    log('EXECUTION_COMPLETE',pid=os.getpid(),QC_pass=len(checks),object_rows=26,clinical_rows=28,accepted_clinical_matches=0,network_requests=1,network_stop='HTTP403',SSH=0,RDS_reads=0,disease_tests=0,endpoint='NOT_SELECTED')
    dump({'status':'EXECUTION COMPLETE / CLINICAL CROSSWALK EVIDENCE / AWAITING CONTROLLER REVIEW','pid':os.getpid(),'utc':utc(),'SSH':0,'RDS_reads':0,'disease_tests':0,'network_stop_not_execution_failure':True},OUT/'logs/terminal_receipt.json')
    files=[p for p in OUT.rglob('*') if p.is_file()]+[REPORT,Path(__file__)]
    dump({'task':'HUMAN-CLINICAL-CROSSWALK-02','status':'EXECUTION COMPLETE / CLINICAL CROSSWALK EVIDENCE / AWAITING CONTROLLER REVIEW','files':[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)],'self_excluded':True},OUT/'output_manifest.json')
if __name__=='__main__':
    if sys.argv[1]=='stage':stage()
    elif sys.argv[1]=='fetch':fetch(sys.argv[2],sys.argv[3])
    elif sys.argv[1]=='finish':finish()
