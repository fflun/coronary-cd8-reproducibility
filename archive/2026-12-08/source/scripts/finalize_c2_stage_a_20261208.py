from pathlib import Path
import json,hashlib,re,csv
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'reports/C2独立疾病验证_阶段A资格筛选_20261208_v1'
T=ROOT/'results/tables/C2_EXTERNAL_STAGE_A_20261208_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
source_evidence=[
 {'source':'GSE309462 approved patient coverage','location':'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_patient_coverage_v1.csv','claim':'12 patients, core3999, extended8735, core49-1151','kind':'existing verified project table; not author annotation'},
 {'source':'GSE253903 patient metadata review and PhaseB acceptance','location':'reports/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_controller_decision_v1.md','claim':'12 patients6+6; core2698 extended4088;27technicalruns; GSE253902other6subjects','kind':'existing primary-metadata audit'},
 {'source':'GSE289422 GEO SOFT','location':'sources/GSE289422_family.soft','claim':'44 samples29CAD15NoCAD; PBMC viableCD45+ whole cell','kind':'official metadata reused, independently recounted'},
 {'source':'Horstmann EHJ article','url':'https://academic.oup.com/eurheartj/advance-article/doi/10.1093/eurheartj/ehag553/8761390','location':'Results RNA sequencing of PBMC, first paragraph; Results scRNA first paragraphs','claim':'47 selected44afterQC; 2489averageleukocytes; not CD8 count','kind':'official published HTML reviewed2026-12-08'},
 {'source':'Koenig GSE183852','location':'sources/GSE183852_family.soft','url':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183852','claim':'7wholecell2control5DCM;38nuclei25control13DCM;45GSM','kind':'official SOFT downloaded and parsed'},
 {'source':'Koenig paper','url':'https://pubmed.ncbi.nlm.nih.gov/35959412/','location':'sources/PMC_fulltext_excerpt.json; Figure1 and Results first section','claim':'49723cells220752nuclei; abstract/results donor grouping mismatch recorded','kind':'rights-eligible PMC full-text excerpt'},
 {'source':'Chaffin paper','url':'https://pubmed.ncbi.nlm.nih.gov/35732739/','location':'sources/PMC_fulltext_excerpt.json; sources/Chaffin_methods_excerpt.json','claim':'42QCpatients11DCM15HCM16NF;592689nuclei; MAGNet/Penn; no recovered exactCD8 count','kind':'rights-eligible PMC excerpts'},
 {'source':'SCP1303 portal','location':'sources/SCP1303_portal.html','claim':'592689total; download requires sign-in','kind':'public portal HTML; no auth attempted'},
 {'source':'T-cell reanalysis of Koenig','url':'https://pubmed.ncbi.nlm.nih.gov/41453508/','location':'sources/Koenig_secondary_T_reanalysis.json','claim':'CD8 subgroups reported; exact perpatientCD8 count not recovered; not independent new cohort','kind':'secondary paper; no numerical extrapolation'},
]
(R/'来源与证据定位.json').write_text(json.dumps(source_evidence,ensure_ascii=False,indent=2),encoding='utf-8')
log='''# 执行与停点记录

2026-12-08。执行者：当前统筹对话。授权：仅阶段A及四项方案补充。

复用既有GSE309462/GSE253903患者CD8表、GSE289422官方SOFT及候选去重报告；新下载GSE183852 SOFT（4,489 bytes gz）、作者仓库树与2份小脚本/说明、SCP1303公开页面。PubMed/PMC仅文献文本。未下载任何表达矩阵或RDS/Robj，未读取真实表达层。

官方EHJ补充PDF一次HTTP403后未继续重试或绕过；SCP1303下载要求登录，未尝试绕过。所有脚本直连记录见sources/fetch_log.jsonl。未SSH，无科研服务器连接/重启任务。

合成R检查采用8个虚拟患者×2状态；只测试设计矩阵列空间、满秩与已知交互系数恢复。R启动locale警告但全部stopifnot通过；保存sessionInfo，未安装/更改包。未把本次小检查称为edgeR/GSEA完整科学环境预检。

技术勘误：读取既有摘要时发现GSE253903数字口径混淆，回到12行冻结源表与PhaseB验收，确定2698/4088；没有改旧表。GSE289422文献47→44解决了是否应再扣3的疑问。另一次寻找旧脚本目录无匹配，改读实际冻结programs_frozen.json；统计来源与方法不变。

阶段A完成后仅前置更新PROJECT_CURRENT.md并追加STATUS.md；前版本在admin_before，属于行政状态登记，不属于科学输入变更。旧项目书v1及6份明确保护的科学/方案源SHA前后相同；不声称已哈希扫描全部大型对象。

终态：WAIT_USER_COHORT_DECISION。没有创建新队列对话，没有启动阶段B/C。
'''
(R/'03_执行记录与停点.md').write_text(log,encoding='utf-8')
heading='## 2026-12-08 C2独立疾病验证：阶段A五队列资格完成，等待用户选定，B/C未启动'
entry=heading+'''

最新授权：仅阶段A资格筛选、最多5候选；交付后停下等用户拍板，再另开独立阶段B/C任务。四项补充已登记为v1.1，不覆盖原项目书或旧科学结果。

已验证：GSE309462为12人6+6全细胞颈动脉、已审定core3999（每人49–1151）；GSE253903为12人6+6、core2698（21–561）；均为现有项目CD8入口，不是新C2数量。GSE289422官方44人29CAD/15NoCAD；GSE183852仅7人为全细胞（5DCM/2对照），另38单核；SCP1303为42人592689核。后三者实际CD8数量未核；GSE183852同中心供者独立性未闭合，未认证独立重复。

首选建议（未获选定）：GSE309462，用于血管症状相关RNA延伸，不称心衰冠脉蛋白重复；GSE253903并列高资格备选。其他三队列有条件储备。独立性按研究/样本来源支持程度记录，不冒充全队列遗传去重。

已登记计划：C2−GZMK患者配对edgeR交互→GSEApy；概念公式以等价满秩patient+state+interaction编码（仅合成检查已通过）；后续10000置换/seed20261208；原冻结去定义STAT5197基因；阶段B盲法结合数量/覆盖锁定≥8或≥10，当前未选择门槛。无需用辅助P值一票否决主关联。

待验证：新C2身份/逐患者配对覆盖与疾病效应、后三队列CD8规模、部分批次及独立性。未下载表达、未读大型对象、未运行新映射/疾病统计、未创建新队列对话。新B/C真实环境预检尚未启动。

[阶段A入口](reports/C2独立疾病验证_阶段A资格筛选_20261208_v1/00_阶段A结果入口.html) · [完整资格与推荐](reports/C2独立疾病验证_阶段A资格筛选_20261208_v1/01_五队列资格表与首选建议.md) · [四项补充](reports/C2独立疾病验证_阶段A资格筛选_20261208_v1/02_四项方案补充与执行边界.md) · [QA](reports/C2独立疾病验证_阶段A资格筛选_20261208_v1/delivery_QA.json)

'''
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    p=ROOT/name;s=p.read_text(encoding='utf-8-sig')
    if heading not in s:
        p.write_text(entry+s if name=='PROJECT_CURRENT.md' else s.rstrip()+'\n\n'+entry,encoding='utf-8')
checks=[]
for p in [R/'01_五队列资格表与首选建议.md',R/'02_四项方案补充与执行边界.md',R/'00_阶段A结果入口.html']:
    s=p.read_text(encoding='utf-8');checks.append({'check':p.name+' valid_utf8_no_replacement','pass':'\ufffd' not in s})
    if p.suffix=='.html':
        for link in re.findall('href="([^"]+)"',s):checks.append({'check':'local_html_link '+link,'pass':(p.parent/link).exists()})
rows=list(csv.DictReader((T/'T01_five_cohort_qualification.csv').open(encoding='utf-8-sig')))
checks.append({'check':'exactly_five_candidates_all_required_fields','pass':len(rows)==5 and all(all(v!='' for v in r.values()) for r in rows)})
before=json.loads((R/'protected_before.json').read_text(encoding='utf-8'))
checks.append({'check':'six_protected_sources_unchanged','pass':all(sha(ROOT/p)==h for p,h in before.items())})
checks.append({'check':'stage_A_only_status','pass':all(heading in (ROOT/n).read_text(encoding='utf-8') for n in ['PROJECT_CURRENT.md','STATUS.md'])})
assert all(c['pass'] for c in checks),checks
qa=json.loads((R/'delivery_QA.json').read_text(encoding='utf-8'));qa['delivery_checks']=checks;qa['admin_updated_with_snapshots']=True
(R/'delivery_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
files=[p for p in R.rglob('*') if p.is_file() and p.name!='output_manifest.json']+list(T.glob('*'))+[ROOT/'scripts'/n for n in ['c2_external_stage_a_20261208.py','build_c2_stage_a_delivery_20261208.py','c2_stage_a_interaction_design_check_20261208.R','finalize_c2_stage_a_20261208.py']]
(R/'output_manifest.json').write_text(json.dumps([{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files],ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'checks':len(checks),'all_passed':True,'stage':'A complete; B/C not started','deliverables':len(files)},ensure_ascii=False))
