"""Seal actual partial execution evidence, not scientific-completion certification."""
import csv,hashlib,json
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01'
PREFIX='HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def readj(p):return json.loads(p.read_text(encoding='utf-8'))
def writej(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
coverage=list(csv.DictReader((ROOT/'results/tables'/f'{PREFIX}_input_CD8_coverage_v1.csv').open(encoding='utf-8-sig')))
manifest=list(csv.DictReader((ROOT/'results/tables'/f'{PREFIX}_input_manifest_v1.csv').open(encoding='utf-8-sig')))
assert len(coverage)==12 and sum(int(r['barcode_file_entries']) for r in coverage)==55716
assert len(manifest)==36 and sum(r['status']=='COMPLETE_GZIP_VALID' for r in manifest)==24
assert sum(r['status']=='PARTIAL_PRESERVED' for r in manifest)==7
assert sum(r['status']=='NOT_DOWNLOADED' for r in manifest)==5
assert all(r[k]=='NA_NOT_RUN' for r in coverage for k in ['QC_retained','QC_removed','provisional_T','provisional_CD8','identity_uncertain','CD8_over_T'])
baseline=readj(RUN/'administrative_baseline.json');admin=[]
for b in baseline['files']:
    p=ROOT/b['path'];current=sha(p)
    allowed=b['path'] in ['PROJECT_CURRENT.md','STATUS.md']
    if not allowed:assert current==b['sha256']
    admin.append(dict(path=b['path'],start_sha256=b['sha256'],current_sha256=current,changed=current!=b['sha256'],scope='AUTHORIZED_NEW_TASK_NAVIGATION_AND_HISTORY_ENTRY' if allowed else 'UNCHANGED_START_CONTROL'))
old=(RUN/'STATUS.md.start_snapshot').read_text(encoding='utf-8')
new=(ROOT/'STATUS.md').read_text(encoding='utf-8')
assert new.endswith(old.split('# 项目状态\n',1)[1]),'Historical STATUS body must remain intact'
writej(RUN/'administrative_change_receipt.json',dict(time=datetime.now(timezone.utc).isoformat(),files=admin,historical_STATUS_body_preserved=True,old_scientific_RDS_not_read_or_rehashed=True))
proc=readj(RUN/'remote_final_process_check.json')
assert not any(x['task_process_still_running'] for x in proc['phases'])
lock=readj(RUN/'method_input_lock_before_expression.json')
assert sha(ROOT/'reports/tasks'/f'{PREFIX}_method_lock_v1.md')==lock['method_lock_sha256']
assert all(sha(ROOT/x['path'])==x['sha256'] for x in lock['codes'])
quality=dict(task=PREFIX,status='PARTIAL_EVIDENCE_PACKAGE_CHECKED_NOT_CD8_PASS',time=datetime.now(timezone.utc).isoformat(),sample_rows=12,barcode_entries=55716,input_manifest_rows=36,complete_small_inputs=24,partial_matrices=7,not_downloaded_matrices=5,complete_matrices=0,uncomputed_biology_kept_NA=True,method_and_planned_scientific_code_unchanged=True,no_task_process_running=True,no_biological_failure_claim=True)
writej(RUN/'packaging_quality_receipt.json',quality)
sources={"schemaVersion":1,"items":[
 {"id":"sample-input-evidence","title":"12例来源与小文件已核实","queries":[{"id":"official-design-and-barcodes","source":{"label":"GSE253903官方来源及实际小文件核验","files":[{"label":f"{PREFIX}_sample_design_v1.csv"},{"label":f"{PREFIX}_input_CD8_coverage_v1.csv"}],"links":[{"label":"GSE253903 family SOFT","href":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/soft/GSE253903_family.soft.gz"}],"metricDefinitions":[{"label":"输入登记","definition":"12例来源样本的barcode文件共有55,716条唯一的样本内barcode；有症状和无症状各6例。"}],"caveats":["Barcode条目不是QC保留、T细胞或CD8细胞计数。","两组均为颈动脉斑块患者，补表患者键尚未连接。"],"filters":["队列：GSE253903","输入：官方barcode与features小文件"],"evidenceFlow":[{"kind":"validation","title":"实际小文件核验","detail":"24/24 gzip完整，各barcode文件内无重复/空键，各feature文件内ID唯一。7个已得partial的矩阵头维度与对应小文件一致，但不代表全矩阵完整。"}]},"columns":["sample","symptom","registered_barcodes","CD8"],"rows":[{"sample":r['author_sample'],"symptom":r['symptom'],"registered_barcodes":int(r['barcode_file_entries']),"CD8":"未计算"} for r in coverage]}]},
 {"id":"expression-input-block","title":"矩阵传输未完成，CD8可行性尚不能裁定","queries":[{"id":"transport-and-process-receipts","source":{"label":"本任务下载、输入与退出回执","files":[{"label":"bounded_download_stop.json"},{"label":"remote_final_process_check.json"},{"label":f"{PREFIX}_input_manifest_v1.csv"}],"links":[{"label":"NCBI官方GSE253903_RAW.tar","href":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/suppl/GSE253903_RAW.tar"}],"metricDefinitions":[{"label":"表达输入","definition":"12个矩阵均未完成；7个partial保留、5个未下载，真实QC/T/CD8粗注释未启动。"}],"caveats":["输入传输停点不是队列不适用或CD8缺失的生物学结论。","Scrublet/Seurat环境合成预检通过，不等于真实细胞QC通过。"],"evidenceFlow":[{"kind":"validation","title":"实际停点","detail":"4路首批矩阵下载各达记录的600秒时限；剩余大文件进程停止。8个任务子进程均已退出，未生成qc/coarse目录或RDS。官方HEAD给出archive大小415,416,320 bytes；大小仍不能替代下载后完整性核验。"}]}}]}
]}
writej(RUN/'inline_sources.json',sources)
files=set(p for p in RUN.rglob('*') if p.is_file() and '__pycache__' not in p.parts)
files.update(ROOT.glob('reports/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01*'))
files.update(ROOT.glob('reports/tasks/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01*'))
files.update(ROOT.glob('results/tables/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01*'))
files.update(ROOT.glob('scripts/atlas/HUMAN_GSE253903*'))
files={p for p in files if p.is_file()}
entries=[dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p),is_partial='partial' in p.name.lower()) for p in sorted(files)]
writej(RUN/'output_manifest_v1.json',dict(task=PREFIX,status=quality['status'],time=datetime.now(timezone.utc).isoformat(),entries=entries,administrative_current_files='Recorded separately; not represented as unchanged scientific inputs'))
# Re-read and verify every just-sealed entry.
stored=readj(RUN/'output_manifest_v1.json')
assert all((ROOT/x['path']).stat().st_size==x['bytes'] and sha(ROOT/x['path'])==x['sha256'] for x in stored['entries'])
print(json.dumps(quality,ensure_ascii=False,indent=2))
print('MANIFEST_ENTRIES_VERIFIED',len(entries),'MANIFEST_SHA256',sha(RUN/'output_manifest_v1.json'))
