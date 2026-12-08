"""Package existing research evidence only. No model, data analysis or server calls."""
from pathlib import Path
from collections import Counter
import hashlib, json, re, zipfile, datetime, csv, gzip

ROOT = Path(r'C:\Users\CYZ20\Documents\单细胞测序')
OUT = ROOT / 'reports/handoffs/PROJECT-FULL-GROK-REVIEW-20261001_v1'
OUT.mkdir(parents=True, exist_ok=True)
MAX_DETAIL = 32 * 1024**2
SKIP_PARTS = {'node_modules', '.git', '__pycache__', '.venv', 'venv', 'site-packages', 'renv', 'R-library', 'R_library', 'Rlibs', 'Rlib', 'library', 'lib', 'libs', 'bin', 'env', 'envs', 'env_private', 'packages', 'private_packages', 'private_plot_packages', 'wheel_cache', 'llm_supervisor', 'server_setup', 'handoffs'}
TEXT = {'.md', '.json', '.csv', '.tsv', '.txt', '.log', '.sealed', '.R', '.r', '.py', '.sh', '.ps1', '.Rmd', '.jsonl'}
ASSET = {'.png', '.svg', '.pdf', '.docx'}
INFRA = re.compile(r'免密|credentials?|(?:^|[_-])secrets?(?:[_.-]|$)|id_rsa|id_ed25519|\.env$|ssh_config|known_hosts|服务器登录|服务器连接信息', re.I)
SENSITIVE = [
    re.compile(rb'-----BEGIN (?:RSA |OPENSSH |EC |DSA )?PRIVATE KEY-----'),
    re.compile(rb'(?i)(?:password|passwd|api_key|apikey|access_token|refresh_token|client_secret)\s*[=:]\s*[\x22\x27]([^\r\n\x22\x27]{8,})[\x22\x27]'),
    re.compile(rb'(?i)Authorization\s*[:=]\s*[\x22\x27]?Bearer\s+[A-Za-z0-9_.-]{24,}'),
    re.compile(rb'sk-(?:proj-)?[A-Za-z0-9_-]{35,}'),
    re.compile(rb'https?://[^\s/:]+:[^\s/@]{5,}@'),
    re.compile(rb'(?i)sshpass\s+-p\s+[\x22\x27]?[^\s\x22\x27$]{4,}'),
]
PLACEHOLDER = re.compile(rb'(?i)example|placeholder|redact|your_|dummy|test|not_|unknown|secret_name|os\.environ|process\.env|token_path|<|\$\{|getenv')

def sha(data): return hashlib.sha256(data).hexdigest()
def dump(name, obj): (OUT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
def file_sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024**2),b''): h.update(b)
    return h.hexdigest()

def risk(data):
    for pat in SENSITIVE:
        for m in pat.finditer(data):
            if PLACEHOLDER.search(m.group(0)): continue
            return True
    return False

def classify_branch(rel):
    s=rel.upper()
    if 'GSE247238' in s or 'GSE294291' in s: return 'HUMAN_PAIRED_ARTERY_LATEST'
    if 'GSE253903' in s: return 'HUMAN_GSE253903'
    if 'GSE253902' in s: return 'HUMAN_GSE253902'
    if 'GSE246315' in s: return 'HUMAN_GSE246315'
    if 'HUMAN' in s: return 'HUMAN_OTHER'
    if any(x in s for x in ['MOUSE', 'MA-ID', 'MA_ID', 'MA-GDT', 'MA_GDT', 'MA-L1', 'MA_L1', 'MA-U1', 'MA_U1', 'MA-S1', 'MA_S1', 'MA-R2', 'MA_R2', 'MA-F1', 'MA_F1', 'C0-', 'C0_']): return 'MOUSE_HISTORY'
    if any(x in s for x in ['ATLAS', 'CD8', 'B0-', 'B1-', 'GSE314596','GSE218166','FOUR_DATASET','REVISION_V']): return 'HUMAN_FOUNDATION_OR_SHARED'
    return 'PROJECT_HISTORY_AND_GOVERNANCE'

# All on-disk formal document names are inventoried; no status is guessed from file dates.
paths=[]
for folder in ['reports','results','scripts','logs']:
    for p in (ROOT/folder).rglob('*'):
        if not p.is_file(): continue
        rel=p.relative_to(ROOT).as_posix()
        if any(x in SKIP_PARTS for x in p.relative_to(ROOT).parts): continue
        if p.name == Path(__file__).name: continue
        # Exclude installed runtime/cache content, not task-level evidence directories.
        if any(x.lower().startswith(('python_env','r_env','private_env','task_env','package_cache')) for x in p.relative_to(ROOT).parts): continue
        if p.suffix in TEXT or p.suffix in ASSET or p.suffix.lower() in {'.rds','.h5ad','.h5','.mtx','.gz'}:
            paths.append(p)
for n in ['PROJECT_CURRENT.md','STATUS.md','PROJECT_CONTEXT.md','README.md','AGENTS.md']:
    if (ROOT/n).exists(): paths.append(ROOT/n)
paths=sorted(set(paths), key=lambda p:p.relative_to(ROOT).as_posix())

inventory=[]; artifacts=[]; docs=[]; exclusions=[]; source_bytes=0
for p in paths:
    rel=p.relative_to(ROOT).as_posix(); size=p.stat().st_size
    row={'path':rel,'bytes':size,'branch':classify_branch(rel),'sha256':None,'delivery':'INDEX_ONLY','reason':''}
    if INFRA.search(rel) or p.name == '本地服务器分工.md':
        row['reason']='OUT_OF_SCOPE_INFRASTRUCTURE_OR_CREDENTIAL_NAME'; exclusions.append(dict(row)); inventory.append(row); continue
    if p.suffix.lower() in {'.rds','.h5ad','.h5','.mtx'} or (p.suffix=='.gz' and not p.name.endswith(('.csv.gz','.tsv.gz'))):
        row['reason']='RAW_OR_EXPRESSION_OBJECT_NOT_READ_OR_PACKAGED'; inventory.append(row); continue
    if size > MAX_DETAIL:
        row['reason']='LARGE_DETAIL_INDEX_ONLY_OVER_32_MIB'; inventory.append(row); continue
    data=p.read_bytes()
    # Scan text, and the XML of generated Word files; credentials are never printed.
    scan=data
    if p.suffix=='.gz':
        try: scan=gzip.decompress(data)
        except (OSError, EOFError): row['reason']='UNREADABLE_COMPRESSED_COPY'; inventory.append(row); continue
    elif p.suffix=='.docx':
        try:
            with zipfile.ZipFile(p) as z: scan=b'\n'.join(z.read(n) for n in z.namelist() if n.endswith('.xml'))
        except zipfile.BadZipFile: row['reason']='INVALID_DOCUMENT_CONTAINER'; inventory.append(row); continue
    is_text=p.suffix in TEXT or p.suffix in {'.gz','.docx','.svg'}
    if is_text and risk(scan):
        row['reason']='POTENTIAL_CREDENTIAL_CONTENT_EXCLUDED_WITHOUT_DISCLOSURE'; exclusions.append(dict(row)); inventory.append(row); continue
    row['sha256']=sha(data)
    # First zip: all reports/taskbooks and current/historical navigation. Second: evidence.
    is_doc=rel.startswith('reports/') or p.parent==ROOT
    row['delivery']='A_REPORTS_AND_TASKBOOKS' if is_doc else 'B_TABLES_FIGURES_CODE_RECEIPTS'
    row['archive_path']='evidence/'+rel
    inventory.append(row); artifacts.append((p,row)); source_bytes+=size
    if len(artifacts) % 2000 == 0: print('Indexed safe evidence files:',len(artifacts),flush=True)
    if rel.startswith('reports/') and p.suffix=='.md':
        text=data.decode('utf-8-sig',errors='replace')
        first=next((line.lstrip('# ').strip() for line in text.splitlines() if line.strip()),p.stem)
        docs.append({'path':rel,'title':first,'branch':row['branch'],'sha256':row['sha256'],'bytes':size})

dump('file_inventory.json',inventory)
dump('document_index.json',docs)
dump('privacy_and_scope_exclusions.json',exclusions)

stages=[
('H01','六队列来源与atlas/上游provenance','已完成；保留provenance warning',['UPSTREAM-PROVENANCE','ATLAS-FREEZE','ATLAS-REPORT','four_dataset','six_dataset']),
('H02','CD8入口/宽注释/身份/127与473','已完成；operational freeze，不是confirmed Tpex',['CD8-GATE','CD8-ATLAS','CD8-IDENTITY','CD8-STATE','CD8-TARGET']),
('H03','metadata gate与单位语义','已完成受限reviewed metadata；后续临床桥有缺口',['CD8-METADATA','HUMAN-CLINICAL','HUMAN-DISEASE']),
('H04','B0分布/参照可行性','GO_WITH_RESTRICTIONS',['B0-CD8']),
('H05','B1输入恢复/staging/功能/matching TR1','已收口PASS WITH LIMITATION；不是balance全通过',['B1-INPUT','B1-CD8','B1-MATCH']),
('H06','真实BIOLOGY与Scrublet补证','run05_retry01完成；run02恢复score；旧失败保留',['HUMAN-CD8-BIOLOGY','HUMAN-SCRUBLET']),
('H07','冠脉127 ADT与RNA联合','已完成描述性比较；身份未升级',['HUMAN-ADT','HUMAN-RNA-ADT']),
('H08','Human参考映射/18/6/蛋白','已完成；参考工作标签不是新候选',['HUMAN-CD8-REFERENCE','HUMAN-CD8-STATE-REFERENCE','HUMAN-REFERENCE']),
('H09','注释竞争/方法比较/患者连接','各报告分开；未恢复314596临床患者桥',['HUMAN-TPEX','HUMAN-CLINICAL','CD8-STATE-COMPARABILITY']),
('H10','253903输入与Phase A入口','已完成；2698/4088/617',['HUMAN-GSE253903-INPUT','HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseA']),
('H11','253903 Phase B/C-D与A90/B222','已完成七状态及探索层',['HUMAN-GSE253903-CD8-ENTRY-STATE']),
('H12','NN/SNN影子与Methods修订','影子对照、审计和说明修订已完成；正式NN11保留',['HUMAN-CD8-GRAPH','HUMAN-CD8-METHOD-EXPLANATION']),
('H13','253903患者/症状定义','12研究内患者单位已接受',['HUMAN-GSE253903-PATIENT-METADATA']),
('H14','253903症状关联','已完成；未取得明确关联，不是等价证明',['HUMAN-GSE253903-PATIENT-SYMPTOM']),
('H15','253903全基因参照与配对功能','已完成7患者143/467；853/19',['HUMAN-GSE253903-FUNCTION-INPUT','HUMAN-GSE253903-PATIENT-STATE-FUNCTION']),
('H16','资源主清单与项目架构','已完成；50资源不是50独立队列',['HUMAN-ARTERY-SINGLECELL','HUMAN-OTHER-ARTERY']),
('H17','246315准备度与模块','已完成方向性模块背景支持；非候选严格复制',['HUMAN-GSE246315']),
('H18','253903受限通路/写作','已完成；非机制确证',['HUMAN-GSE253903-RESTRICTED-PATHWAY','HUMAN-GSE253903-PATHWAY-REVIEW']),
('H19','端到端审计/论文稿/图件','Methods/Results审阅稿已完成；非投稿终稿',['HUMAN-CD8-END-TO-END','HUMAN-CD8-MANUSCRIPT','HUMAN-CD8-RESULTS-DISCUSSION','CORONARY-CD8-END']),
('H20','253902输入/竞争表型v1a','正式收口，UNRESOLVED_COVERAGE_OR_BACKGROUND',['HUMAN-GSE253902']),
('H21','队列portfolio及四家族delta','已完成；旧推荐已接续Pauli Phase A',['HUMAN-ARTERY-PROJECT-STRATEGY','HUMAN-ARTERY-COHORT-DELTA']),
('H22','Pauli来源闭合/入口Phase A','已完成；core配对0；Phase B/C未执行',['HUMAN-GSE247238-GSE294291-SOURCE','HUMAN-GSE247238-GSE294291-PAIRED','HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED']),
('H23','Pauli入口适配一次设计','DESIGN FROZEN / NOT AUTHORIZED / NOT STARTED',['HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION']),
('M01','C0跨物种及各修订','方法下未识别合格状态；非生物学不存在',['C0-','C0_']),
('M02','Mouse native/feasibility/route/rescue','历史分支保留；不是当前自动恢复许可',['MOUSE-TPEX-NATIVE','MOUSE-TPEX-RESCUE']),
('M03','Mouse meta-atlas/谱系/单位/状态/功能','已建1757/8工作图谱，单位语义受限',['MOUSE-AORTA-META','MA-L1','MA-U1','MA-S1','MA-R2','MA-F1','MA-REPORT']),
('M04','Mouse身份与γδ别名修订','315/15/13保留；95新增REVIEW_HOLD覆盖层',['MA-ID-A1','MA-GDT','MA-ID_direction']),
('M05','Mouse TCR/ADT/竞争解释','描述任务完成，身份未建立',['MA-ID-TCR','MA-ID-ADT','MA-ID-TPEX']),
('M06','Mouse参考映射/可比性','映射已完成，2个参考Tpex不是confirmed Tpex',['MOUSE-CD8-REFERENCE','MOUSE-COMPARABILITY']),
('G01','authority快照/治理/环境与历史报告','point-in-time，不能覆盖较新授权',['PROJECT-AUTHORITY','PROJECT-GOVERNANCE','项目','任务','审计']),
]
ledger=[]; lines=['# 阶段与权威报告索引','', '本表手工给出阶段当前解释；所列匹配文件是现有证据入口，不意味着每个旧版本都仍是当前版本。完整文档目录另列。','']
for sid,title,status,patterns in stages:
    matches=[d for d in docs if any(q.upper() in d['path'].upper() for q in patterns)]
    matches.sort(key=lambda d:(not bool(re.search('controller|adjudication|integrated_report|recommendation', d['path'],re.I)), '/tasks/' in d['path'],d['path']))
    ledger.append({'id':sid,'title':title,'current_interpretation':status,'source_documents':matches})
    lines += [f'## {sid} {title}', '',status,'']
    for d in matches: lines += [f'- [{d["path"]}](evidence/{d["path"]})']
    if not matches: lines += ['- 未匹配独立报告名：请查完整文档目录/STATUS历史；不可从缺少命名推断未执行。']
    lines += ['']
dump('phase_ledger.json',ledger)
(OUT/'03_阶段与权威报告索引.md').write_text('\n'.join(lines),encoding='utf-8')
lines=['# 全部已收录文档目录','', '包括设计、执行、审计、失败/恢复、历史行政快照；旧“待执行”不能覆盖较新回执。只列目录并不宣称逐篇重新科学验收。','']
for branch in sorted({d['branch'] for d in docs}):
    lines += [f'## {branch}','']
    for d in docs:
        if d['branch']==branch: lines += [f'- **{d["title"]}** — [{d["path"]}](evidence/{d["path"]})']
    lines += ['']
(OUT/'04_全部文档目录.md').write_text('\n'.join(lines),encoding='utf-8')

# Exact nineteen-gene source excerpt, selection ONLY by already-frozen reporting field.
p=ROOT/'results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_gene_patient_consistency_sensitivity_summary_v1.csv'
if p.exists():
    with p.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    dump('existing_gene_sensitivity_table_column_index.json',{'source':p.relative_to(ROOT).as_posix(),'columns':list(rows[0]) if rows else [],'rows':len(rows),'note':'File inventory only; no gene selection or recalculation performed.'})

counts=Counter(r['delivery'] for r in inventory)
reason_counts=Counter(r['reason'] for r in inventory if r['reason'])
coverage={'task':'PROJECT-FULL-GROK-REVIEW-20261001_v1','client_date':'2026-10-01','built_at':datetime.datetime.now().astimezone().isoformat(),'no_scientific_analysis':True,'no_server_connection':True,'originals_modified':False,'current_navigation_not_updated':True,'scope':'All discoverable formal project documents and bounded local evidence; not raw data or credentials','source_files_indexed':len(inventory),'source_files_in_archives':len(artifacts),'source_bytes_in_archives':source_bytes,'delivery_counts':dict(counts),'index_only_reasons':dict(reason_counts),'docs_indexed':len(docs),'manual_scientific_stages':len(stages),'large_detail_limit_bytes':MAX_DETAIL,'note':'SHA hashes of selected files are current packaging hashes, not blanket confirmation against every historical frozen manifest. No hashes recomputed for excluded large expression objects.'}
dump('handoff_coverage.json',coverage)
large=[r for r in inventory if r['delivery']=='INDEX_ONLY']
lines=['# 打包范围、缺件与使用说明','',f'- 本轮索引 {len(inventory)} 个项目文件；实际收录 {len(artifacts)} 个源文件，共 {source_bytes/1024**2:.1f} MiB（未压缩）。',f'- 人工阶段账本 {len(stages)} 个大阶段；全部报告Markdown目录 {len(docs)} 项，另含任务规范JSON和审计表。','- A包是全部收录的报告、任务书和行政导航；B包是表、图、代码和回执。两包解压到同一目录即可合并evidence路径。','- 先上传01主交接和02审查指令；Grok若能解压，再给A/B包。不能解压时，按03索引指定关键报告，避免把ZIP上传等同已经阅读。','- 只交接现有材料：没有新生物学计算、没有新的网上队列检索、没有RDS/SSH访问、没有状态文件写回。','- 文件校验为本轮打包一致性，不是重做所有既有科学审计；旧manifest保留供Grok进一步对照。','- 不含大原始矩阵/RDS/FASTQ、运行依赖、服务器凭据配置；超过32MiB的单个明细仅索引，避免上传重复巨型中间表。这些不是分析未完成。','- 不承诺附件可单独重跑全部计算；远端唯一文件以已有manifest/回执为依据。文件缺失或未打包时可明确点名索取，不要当成生物学失败。','- 对可能带认证字段的文件，保守整文件不打包；未显示或传播任何匹配值。隐私扫描不是安全认证，上传仍由用户决定。','- 原始报告链接常含本机或服务器绝对路径。便携evidence路径与file_inventory.json给出对应；不要期望Grok直接访问本机。','- 项目既有Git修改/删除及未跟踪材料保留，未清理或恢复。','', '## 仅索引文件与原因','']
for r in large: lines += [f'- `{r["path"]}` — {r["bytes"]} bytes；{r["reason"]}']
(OUT/'05_打包范围与未附大文件.md').write_text('\n'.join(lines),encoding='utf-8')

# All handoff authoring above is separate from the science. Freeze packaged bytes in two zips.
index_files=[p for p in OUT.iterdir() if p.is_file() and p.suffix in {'.md','.json'}]
archive_receipts=[]
for part,name in [('A_REPORTS_AND_TASKBOOKS','Grok_A_全部阶段报告与任务书.zip'),('B_TABLES_FIGURES_CODE_RECEIPTS','Grok_B_结果表图代码及回执.zip')]:
    dest=OUT/name
    if dest.exists(): raise RuntimeError('Refusing to overwrite existing archive: '+name)
    entries=[]
    with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5,allowZip64=True) as z:
        for p in index_files: z.write(p,p.name)
        for p,r in artifacts:
            if r['delivery']!=part: continue
            # Recheck current bytes before storing; any concurrent change stops delivery.
            data=p.read_bytes()
            if len(data)!=r['bytes'] or sha(data)!=r['sha256']: raise RuntimeError('Concurrent source drift: '+r['path'])
            z.writestr(r['archive_path'],data)
            entries.append(r)
    with zipfile.ZipFile(dest) as z:
        if len(z.namelist())!=len(set(z.namelist())): raise RuntimeError('Duplicate archive paths')
        for r in entries:
            b=z.read(r['archive_path'])
            if sha(b)!=r['sha256'] or len(b)!=r['bytes']: raise RuntimeError('ZIP readback mismatch')
    archive_receipts.append({'file':name,'bytes':dest.stat().st_size,'sha256':file_sha(dest),'source_entries':len(entries),'handoff_entries':len(index_files),'all_source_entries_readback_verified':True})
dump('archive_receipts.json',archive_receipts)
source_after=[]
for n in ['PROJECT_CURRENT.md','STATUS.md','reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_executor_task_v1.md']:
    old=next(r for r in inventory if r['path']==n)
    now=file_sha(ROOT/n)
    source_after.append({'path':n,'packaging_snapshot_sha256':old['sha256'],'post_sha256':now,'same':old['sha256']==now})
if not all(x['same'] for x in source_after): raise RuntimeError('Protected navigation/taskbook changed')
dump('delivery_verification.json',{'status':'HANDOFF_COMPLETE_NO_SCIENTIFIC_EXECUTION','archives':archive_receipts,'protected_files':source_after,'scientific_review_scope':'Synthesis of selected authoritative reports; not reanalysis or all-file scientific audit','warnings':['Current navigation header lags latest documents','Historical scientific claims and proposed statuses must be interpreted through later controller decisions','Large detail tables and raw objects are indexed but not packaged']})
print(json.dumps({'coverage':coverage,'archives':archive_receipts,'protected_files_same':True},ensure_ascii=False,indent=2))
