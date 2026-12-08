"""Package completed receipts only. No expression reads, models, or scientific reanalysis."""
import csv, hashlib, json, pathlib, datetime

root=pathlib.Path(__file__).resolve().parents[2]
task='HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01'
run=root/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
summary=json.loads((run/'verification_summary.json').read_text())
readiness=json.loads((run/'readiness_decision.json').read_text())
with (run/'patient_paired_coverage.csv').open(encoding='utf-8-sig') as f: pairs=list(csv.DictReader(f))

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

receipt={'schemaVersion':1,'items':[
 {'id':'patient-pairs','title':'同研究17位患者，16位有双侧组织；CD8覆盖有限但实际存在','queries':[
  {'id':'author-counts','source':{'label':'作者对象及本地覆盖核验','files':['patient_paired_coverage.csv','author_obs.csv'],
    'links':['https://zenodo.org/records/17520898','https://doi.org/10.1038/s41467-025-67679-4'],
    'filters':['CD8：作者CD8_TEM和CD8_TEFF注释之和','患者：CAR1–CAR17','组织：邻近早期病变与晚期斑块'],
    'caveats':['Control不是健康人对照，配对组织不是纵向时间点。','覆盖档位不是统计功效保证，作者注释不是新认证的CD8入口。','部分GSM来源桥接不唯一；早期病变与晚期斑块的标签来自作者细胞元数据。']},
   'rows':[{k:r[k] for k in ['patient','early_n_author_CD8','plaque_n_author_CD8','coverage_bin']} for r in pairs],
   'columns':[{'field':'patient','label':'患者'},{'field':'early_n_author_CD8','label':'早期CD8'},{'field':'plaque_n_author_CD8','label':'晚期CD8'},{'field':'coverage_bin','label':'两侧最小覆盖'}],
   'methods':[{'language':'calculation','code':'CD8 = CD8_TEM + CD8_TEFF; pair_min = min(early_CD8, plaque_CD8). Missing tissue is NA, not zero.'}]}]},
 {'id':'counts-and-boundaries','title':'原始整数UMI存在；正式状态比较仍需限定来源及方法版本','queries':[
  {'id':'layer-audit','source':{'label':'对象层与来源核验','files':['count_layer_audit.csv','qc_checks.csv','patient_tissue_GSM_bridge.csv'],
    'links':['https://zenodo.org/records/17520898','https://github.com/MendenLab/Carotid_artery_plaque'],
    'caveats':['layers/raw只覆盖作者保留的细胞与基因，不代表全部原始液滴。','对象33份组织与论文图注31份未完全解释。','论文doublet分数阈值和公开代码class过滤不同；本轮未删细胞。','没有运行差异分析、Tpex筛选、聚类或整合。']},
   'rows':[{'layer':'layers/raw','stored_nonzero':18315756,'noninteger':0},{'layer':'layers/cellbender','stored_nonzero':18062673,'noninteger':0},{'layer':'X = acosh','stored_nonzero':18062673,'noninteger':18062673}],
   'columns':['layer','stored_nonzero','noninteger']}]}]}
(run/'reviewed_sources_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')

formal=root/'results/tables'/f'{task}_readiness_decision_v1.json'
formal.write_text(json.dumps(readiness,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

# Seal existing logs after all readers have exited. Do not append to the sealed copies.
for name in ['execution.jsonl','source_code_execution.jsonl','barcode_source_execution.jsonl']:
    p=run/name; sealed=run/(name+'.sealed')
    if sealed.exists(): assert sealed.read_bytes()==p.read_bytes()
    else: sealed.write_bytes(p.read_bytes())

items=[]
paths=[p for p in run.rglob('*') if p.is_file() and not any(x in p.parts for x in ['private_packages','__pycache__'])]
paths+=list((root/'results/tables').glob(task+'_*_v1.csv'))+[formal,
 root/'reports'/f'{task}_review_v1.md',root/'reports/tasks'/f'{task}_scope_v1.md',
 root/'scripts/governance/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01.py',pathlib.Path(__file__).resolve()]
for p in sorted(set(paths)):
    if 'output_manifest' in p.name: continue
    nrows=''
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f: nrows=max(0,sum(1 for _ in csv.reader(f))-1)
    items.append(dict(path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=sha(p),data_rows=nrows))
out=root/'results/tables'/f'{task}_output_manifest_v1.csv'
with out.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','data_rows']);w.writeheader();w.writerows(items)
# Verify every emitted manifest row against the file now; source object hash already verified separately.
for r in items:
    p=root/r['path']; assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
assert all(sha(root/p)==v for p,v in json.loads((run/'existing_state_protection.json').read_text()).items() if p.endswith('.md'))
print(json.dumps({'status':'PACKAGE_COMPLETE','files_verified':len(items),'manifest_sha256':sha(out),
 'readiness':'CONDITIONALLY_READY','analysis_started':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()},ensure_ascii=False))
