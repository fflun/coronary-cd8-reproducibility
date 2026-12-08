from pathlib import Path
import json,hashlib,datetime,py_compile
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01';REPORT=ROOT/'reports/CD127前置与空间参考映射_20261207_v1';B=REPORT/'build'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (REPORT/'交付核验.json').exists(),'Completed delivery should be reused, not repeated'
manifest=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8-sig'));checks=[]
for r in manifest:checks.append({**r,'after_sha256':sha(r['path']),'unchanged':sha(r['path'])==r['sha256']})
assert all(r['unchanged'] for r in checks),'Input drift: inspect before closure'
clinical=json.loads((B/'clinical_evidence.json').read_text(encoding='utf-8-sig'));clinical_checks=[{'path':r['path'],'unchanged':sha(r['path'])==r['sha256']} for r in clinical['files']];assert all(r['unchanged'] for r in clinical_checks)
vr=json.loads((RUN/'independent_R_verification.json').read_text(encoding='utf-8-sig'));assert vr['validation_independent_R']=={'TP':363,'FP':24,'FN':119}
deck=json.loads((B/'validation.json').read_text(encoding='utf-8-sig'));ppt=REPORT/'output/冠脉C2_CD127主结果与空间映射_20261207.pptx';assert sha(ppt)==deck['finalSha256']
renders=json.loads((B/'final_render_check.json').read_text(encoding='utf-8-sig'));assert len(renders)==25
for f in Path(__file__).parent.glob('*.py'):py_compile.compile(str(f),doraise=True)
codes=[{'path':str(p.relative_to(ROOT)),'sha256':sha(p)} for p in Path(__file__).parent.iterdir() if p.is_file()]
dump(RUN/'final_code_manifest.json',codes)
stage='''## 2026-12-07 CD127主结果前置与空间参考映射：独立交付完成

已验证：复用患者级CD127结果，独立PPT共25页（前8页主讲）；第2页主结果为C2−GZMK的CD127患者内差值在心衰组缩小，效应−0.435，P=0.023、置换P=0.032。组成、背景和C2b移入补充，未重算或改写旧临床结果。

已验证：环境合成预检后，从冻结父T/NK导出GSE314596的45,820细胞×757共有基因；原对象SHA及66个共有marker/15,973纯CD8计数一致。保留全T/NK原深度、深度匹配及冻结CD8条件映射三版。条件映射的7供者留出低深度回测精确率93.8%、召回75.3%（模拟验证集，不是空间真值）；空间重度/中度/轻度C2候选10/369、1/43、0/8。原主切片外膜B聚集区6/71，非聚集外膜0/27，斑块0/77；描述性细胞级Fisher P=0.183和0.0109。独立R计数及检验复算一致。原EarlyAny4 34/71等结果单列，未改名继承。1个候选有NK竞争反证；原UltraClean入口对应2/39、0/15、0/31，已记录。

待验证：空间候选的真实谱系/状态身份及多供体重复；CD127的独立供者关联与IL-7功能。不能把条件映射准确率当空间确认概率，也不能据未预测到推断细胞不存在。

计划：先向老师汇报CD127主线和候选定位，优先落实独立供体含外膜组织验证。未启动新队列或湿实验。所有新科学输出独立保存，正式名单/注释、旧对象、图件和旧PPT未写入。

[结果与汇报说明](reports/CD127前置与空间参考映射_20261207_v1/结果与汇报说明.md) · [方法与执行记录](reports/CD127前置与空间参考映射_20261207_v1/方法与执行记录.md) · [独立PPT](reports/CD127前置与空间参考映射_20261207_v1/output/冠脉C2_CD127主结果与空间映射_20261207.pptx) · [交付核验](reports/CD127前置与空间参考映射_20261207_v1/交付核验.json)

'''
admin=[]
for name,how in [('PROJECT_CURRENT.md','prepend'),('STATUS.md','append')]:
 p=ROOT/name;before=p.read_bytes();old=before.decode('utf-8-sig');(RUN/'source_snapshot'/('pre_delivery_'+name)).write_bytes(before)
 new=stage+old if how=='prepend' else old+'\n\n'+stage;p.write_text(new,encoding='utf-8');admin.append({'path':str(p),'before_sha256':hashlib.sha256(before).hexdigest(),'after_sha256':sha(p),'operation':how,'scientific_input_change':False})
qa={'status':'DELIVERED','date':'2026-12-07','scope':'Existing cohorts only; independent presentation and spatial reference mapping','input_checks':checks,'clinical_source_tables_unchanged':clinical_checks,'remote_source_hash_unchanged':json.loads((RUN/'inputs/export_done.json').read_text()),'independent_R':vr,'presentation':{'path':str(ppt),'sha256':sha(ppt),'bytes':ppt.stat().st_size,'slides':25,'main_slides':8,'native_charts':8,'package_and_layout_validation':'PASS','all25_candidate_slides_visually_reviewed':True,'final_render_identical_slides':sum(x['identical_to_reviewed_candidate'] for x in renders),'changed_final_render_slides':[4,10],'changed_render_review':'Axis placement differed after native chart workbook reimport; both final slides inspected, readable, no text clipping; values unchanged','native_PowerPoint_live_check':False},'scientific_limits':['conditional CD8-state assignment is not standalone lineage confirmation','single-donor regional description','reference heldout metrics are not spatial ground truth accuracy'],'administrative_updates':admin,'code_manifest':str(RUN/'final_code_manifest.json'),'new_cohorts_started':False,'formal_annotation_updated':False,'old_outputs_overwritten':False,'technical_repairs':'See methods/execution record; failed logs retained'}
dump(REPORT/'交付核验.json',qa);dump(RUN/'delivery_QA.json',qa)
print(json.dumps({'status':qa['status'],'frozen_inputs_unchanged':len(checks),'clinical_tables_unchanged':len(clinical_checks),'slides':25,'native_charts':8,'ppt_sha256':sha(ppt)},ensure_ascii=False))
