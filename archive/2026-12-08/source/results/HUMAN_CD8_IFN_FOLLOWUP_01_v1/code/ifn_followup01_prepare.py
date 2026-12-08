"""Initialize authorized execution; preserve review files and frozen sources."""
from pathlib import Path
import csv, json, hashlib, shutil, datetime, difflib

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT/'reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1'
OUT = ROOT/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x): p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
OUT.mkdir(exist_ok=False)
for n in ['administrative_before','code','inputs','logs','receipts','tables','figures','reports']: (OUT/n).mkdir()
for name in ['PROJECT_CURRENT.md','STATUS.md']: shutil.copy2(ROOT/name,OUT/'administrative_before'/name)
for p in PLAN.iterdir():
    if p.is_file(): shutil.copy2(p,OUT/'inputs'/p.name)
shutil.copytree(PLAN/'code',OUT/'code/design_source')
shutil.copytree(PLAN/'code/scripts',OUT/'code/scripts')
# Only output-location guards change: science and function bodies remain frozen.
p=OUT/'code/scripts/ifn_sensitivity.R';old=p.read_text('utf-8')
new=old.replace("normalizePath(file.path(project,'reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1'),mustWork=TRUE)","normalizePath(file.path(project,'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'),mustWork=TRUE)")
assert old!=new;p.write_text(new,encoding='utf-8')
(OUT/'code/R_output_location.diff').write_text(''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile='review',tofile='execution')),encoding='utf-8')
p=OUT/'code/scripts/patient_member_join.py';old=p.read_text('utf-8')
new=old.replace('assert output.is_relative_to(task) and not output.exists()',"assert output.is_relative_to(root/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1') and not output.exists()")
assert old!=new;p.write_text(new,encoding='utf-8')
(OUT/'code/Python_output_location.diff').write_text(''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile='review',tofile='execution')),encoding='utf-8')
cfg=json.loads((PLAN/'RUN_CONFIG_REVIEW_ONLY.json').read_text('utf-8'))
cfg.update(approved=True,status='REVIEWED_FOR_EXECUTION',output_relative='results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/sensitivity')
put(OUT/'inputs/RUN_CONFIG.json',cfg)
put(OUT/'receipts/AUTHORIZATION.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),user_instruction='启动任务',source_message='Sentinel_b95f03d1225881918b84275fe24089b3',plan_sha256=sha(PLAN/'PLAN_REVIEW.md'),readme_sha256=sha(PLAN/'README.md'),modules=['existing patient/member descriptive joins','TR_Tcm baseline/depth six-set sensitivity, fixed BH n=12','read-only original full-fit availability check'],hold=['TF/regulon and perturbation analysis','full-background refit without additional approval'],workers=1,threads=1,memory_budget_GiB=8,execution='local; remote only original-fit read-only inventory'))
rows=[]
with (PLAN/'SOURCE_MANIFEST.csv').open(encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        p=ROOT/r['path'];h=sha(p);assert h==r['sha256_after'],r['path']
        rows.append(dict(path=r['path'],bytes=p.stat().st_size,sha256_before=h))
for p in PLAN.rglob('*'):
    if p.is_file() and 'upload_20261018' not in p.parts: rows.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256_before=sha(p)))
with (OUT/'inputs/protected_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(OUT/'EXECUTION.md').write_text('# HUMAN-CD8-IFN-FOLLOWUP-01 执行记录\n\n已收到用户“启动任务”授权。按本地批准方案执行模块1现成数据汇总、模块2固定12项敏感性；模块3保持HOLD。全背景仅核查原fit；若需重建则遵循方案停点。1 worker × 1线程，8 GiB预算，本机执行。\n\n当前：输入哈希一致；正在进行独立合成环境预检。\n',encoding='utf-8')
print(json.dumps(dict(status='PREPARED',protected_files=len(rows),output=str(OUT)),ensure_ascii=False))
