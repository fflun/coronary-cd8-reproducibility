"""Package completed clinical outputs; never runs scientific analyses."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
B = ROOT / 'results/HUMAN_GSE314596_CLINICAL_01_v1'
NOW = datetime.now(timezone.utc).isoformat()

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write_json(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

def rows(name):
    with (B / 'tables' / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

assert not (B / 'FINAL_SEAL.json').exists(), 'Already sealed; do not overwrite'
sources = json.loads((B / 'inputs/source_manifest.json').read_text(encoding='utf-8'))
assert all(sha(ROOT / s['path']) == s['sha256'] for s in sources)
qc = json.loads((B / 'receipts/independent_QC.json').read_text())
assert qc['status'] == 'PASS' and qc['checks'] == 890
assert len(rows('donor_analysis_input.csv')) == 26
tests = rows('all_48_tests_with_BH.csv')
assert len(tests) == 48 and len(rows('all_8_KW_raw_P.csv')) == 8
expected = {'HF_proportion': 6, 'HF_program': 18, 'EF_disease21': 8, 'EF_all26': 8, 'MI_ICM12': 8}
from collections import Counter
actual = dict(Counter(t['family'] for t in tests))
assert sorted(actual.values()) == [6, 8, 8, 8, 18], actual
figs = [('01_HF_proportions', 2), ('02_HF_programs', 6), ('03_EF_disease21', 8), ('04_EF_all26', 8), ('05_MI_ICM12', 8)]
write_json(B / 'receipts/visual_QA.json', {
    'recorded_at': NOW, 'status': 'PASS', 'reviewer': 'Executing assistant, direct view_image inspection',
    'basis': 'All five PNGs actually inspected before final packaging; 32 panels legible, no material clipping or overlap; all donor dots and fixed tests shown.',
    'figures': [{'path': f'figures/{n}.png', 'panels': k, 'sha256': sha(B / 'figures' / (n + '.png'))} for n, k in figs],
    'unlabeled_donor_points': True, 'separate_human_review': False
})
write_json(B / 'receipts/native_attachment_capability.json', {
    'recorded_at': NOW, 'status': 'UNSUPPORTED_FILE_TYPE',
    'read_only_action': 'list_artifacts', 'result': {'artifacts': []},
    'attachment_tool': 'attach_artifact', 'supported_artifact_types': ['pull_request'],
    'requested_types': ['markdown', 'png', 'html'],
    'outcome': 'No native file attachment performed; local file delivery completed.',
    'access_denied': False, 'external_upload': False
})
with (B / 'logs/execution.jsonl').open('a', encoding='utf-8') as f:
    for event in [
        {'event': 'QC_T_QUANTILE_PRECISION_REPAIR', 'failed_evidence': 'tables/independent_checks_failure.csv',
         'cause': 'R qt versus SciPy t.ppf difference in supplementary Welch CI exceeded 2e-12; first difference 8.56e-12.',
         'repair': 'Only supplementary CI verification tolerance set to 1e-9; P/BH and other checks remain 2e-12.',
         'scientific_outputs_changed': False, 'scientific_rerun': False, 'final_max_absolute_error': qc['max_absolute_error']},
        {'event': 'INDEPENDENT_QC_AND_VISUAL_QA_COMPLETE', 'checks': 890, 'main_figures': 5, 'panels': 32, 'status': 'PASS'},
        {'event': 'LOCAL_DELIVERY_COMPLETE', 'native_attachment': 'Unsupported file type; no upload'}
    ]:
        f.write(json.dumps({'recorded_at': NOW, **event}, ensure_ascii=False) + '\n')

brief = '''# GSE314596 临床阶段：结果交接

HUMAN-GSE314596-CLINICAL-01；2026-10-17。
状态：EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。

**已验证完成。** 按最终批准范围完成26作者Label（ICM12、NICM9、Donor5）的四模块：A/CD8与B/CD8、A+B内六程序、EF、ICM内MI。分母为每位供者全冻结CD8，程序沿用原患者全CD8 midrank上下文，不重算分数；统计单位均为供者。包含8项KW原始P、48项预设检验、五个独立BH族（6/18/8/8/8），不以KW结果筛选后续对比。

**观察结果。** ICM/NICM/Donor的A比例中位数分别9.68%/8.27%/5.43%，B为11.90%/11.69%/13.60%。HF比例、六程序以及ICM内MI的固定比较均已完整列出，原始P均未低于0.05。疾病21人EF–Tpex：rho=-0.39558、P=0.075902、q=0.607213；全26人补充范围：rho=-0.47536、P=0.014118、q=0.112940。后者为唯一原始P<0.05的预设比较，未达BH q<0.05；不能用补充范围替代疾病组主结果。结果不支持据此宣布临床效应已确证，也不等于证明无关联。

**代码与适配。** R4.6.1成熟stats检验：双侧非配对Wilcoxon（exact=FALSE、correct=TRUE）、ties校正KW、Spearman（exact=FALSE）；BH按冻结族计算。复用项目Welch均值差区间helper，明确其为补充均值效应，非Wilcoxon/HL区间。作者脚本不含本任务完整供者聚合/BH流程，本任务按批准方案补齐，不称逐行原样复用。既有Python/SciPy1.16.2缓存提供独立复核，无新安装。合成环境预检通过后才读取研究输入。

**交付证据。** 890项独立数值/映射/分母/BH核对通过；五张主图32面板逐图查看。9个保护来源SHA保持一致。初次R中文路径预检失败和独立QC的Welch区间数值容差修复均保留日志与失败证据，正式统计仅运行一次。行政状态更新独立记录，未声称行政文件字节不变。

**待做与停止点。** 仅等待统筹者审阅；任何新增科学分析仍需另行授权。未开展TCR/ATAC、新cluster6临床计算或额外协变量模型。没有未解决的计算阻断。原生附件接口仅支持pull_request，无法接收此处MD/PNG/HTML，故提供本地文件；未外发数据或修改共享权限。

[完整结果](GSE314596_CLINICAL_RESULTS.md) · [主图总览](GSE314596_MAIN_FIGURES.html) · [全部48项检验](../tables/all_48_tests_with_BH.csv) · [26行分析输入](../tables/donor_analysis_input.csv)
'''
(B / 'reports/RESULTS_BRIEF.md').write_text(brief, encoding='utf-8')
(B / 'README.md').write_text('''# GSE314596 临床阶段交付

2026-10-17；EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。

- [简明交接](reports/RESULTS_BRIEF.md)
- [完整结果与方法](reports/GSE314596_CLINICAL_RESULTS.md)
- [全部主图本地总览](reports/GSE314596_MAIN_FIGURES.html)：五图32面板，PNG与SVG保存在figures。
- [48项检验与BH](tables/all_48_tests_with_BH.csv)；[8项KW原始P](tables/all_8_KW_raw_P.csv)
- [供者分析输入26行](tables/donor_analysis_input.csv)；[程序聚合核对156行](tables/program_aggregation_audit.csv)
- [分组描述](tables/HF_group_descriptives.csv)；[独立检查890项](tables/independent_checks.csv)
- [冻结配置](inputs/config.json)；[原始来源与SHA](inputs/source_manifest.json)；[实际R会话](tables/R_sessionInfo.txt)
- [独立QC回执](receipts/independent_QC.json)；[视觉QA回执](receipts/visual_QA.json)；[完成回执](receipts/completion.json)
- [文件清单](DELIVERY_MANIFEST.csv)；[最终封存](FINAL_SEAL.json)

各模块原始表均保存在tables：HF_proportion_KW、HF_program_KW、HF_proportion_pairwise、HF_program_pairwise、EF_disease21、EF_all26、MI_ICM12（csv）。全部固定比较均交付，未按结果筛选。

code包含实际脚本快照。gse314596_clinical01.py按preflight、prepare、analyze阶段执行；R脚本由其调用。gse314596_clinical01_qc_render.py分verify、render、report模式；finalize仅包装与封存。当前任务已完成，不应在已封存目录重跑；如未来另行授权复现，应复制到独立输出目录并保持配置与来源身份。logs保存首次失败、修复及唯一正式统计执行证据；失败文件保留。

本地文件包含非公开研究明细，不曾上传。原生附件工具仅支持pull_request，未执行文件附件发送，见receipts/native_attachment_capability.json。
''', encoding='utf-8')

entry = '''## 当前完成：2026-10-17 HUMAN-GSE314596-CLINICAL-01

- 已验证：26作者Label（ICM12/NICM9/Donor5），按批准方案完成A/B全CD8比例、A+B内六程序、EF疾病21与全26补充、ICM12内MI。8项KW与48项固定检验全部交付；BH族6/18/8/8/8，未以KW门控对比。
- 疾病21人EF–Tpex rho=-0.39558、P=0.075902、q=0.607213；全26补充rho=-0.47536、P=0.014118、q=0.112940。唯一原始P<0.05项来自补充范围；无BH q<0.05项，不以补充替代主结果。
- 环境合成预检通过；正式R统计一次退出0；890项独立核对、五图32面板视觉检查通过；9个保护来源SHA一致。技术修复和失败证据同日志保留，行政前快照与更新后哈希单独记录。
- [完整交付](results/HUMAN_GSE314596_CLINICAL_01_v1/README.md)；[简明交接](results/HUMAN_GSE314596_CLINICAL_01_v1/reports/RESULTS_BRIEF.md)。EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。待统筹审阅，不自动扩展TCR/ATAC、cluster6临床或协变量模型。原生文件附件不受当前接口支持，本地交付完成，未外发。

'''
p = ROOT / 'PROJECT_CURRENT.md'
p.write_bytes(entry.encode('utf-8') + p.read_bytes())
with (ROOT / 'STATUS.md').open('ab') as f:
    f.write(('\n\n' + entry.replace('## 当前完成：', '## ')).encode('utf-8'))
shutil.copy2(Path(__file__), B / 'code' / Path(__file__).name)
write_json(B / 'receipts/completion.json', {
    'completed_at': NOW, 'status': 'EXECUTION COMPLETE / INDEPENDENT QC PASS / AWAITING CONTROLLER REVIEW / STOPPED',
    'donors': 26, 'cells': 13330, 'KW_tests': 8, 'BH_tests': 48, 'BH_families': actual,
    'independent_checks': 890, 'main_figures': 5, 'panels_visually_reviewed': 32,
    'protected_sources_verified_unchanged': len(sources), 'formal_statistics_runs': 1,
    'open_computational_blockers': [], 'native_attachment': 'UNSUPPORTED_FILE_TYPE; local delivery complete',
    'administrative_files_intentionally_updated': [
        {'path': n, 'before_sha256': sha(B / 'administrative_before' / n), 'after_sha256': sha(ROOT / n)}
        for n in ['PROJECT_CURRENT.md', 'STATUS.md']]
})
manifest = B / 'DELIVERY_MANIFEST.csv'
files = sorted(p for p in B.rglob('*') if p.is_file() and p.name not in ['DELIVERY_MANIFEST.csv', 'FINAL_SEAL.json'])
with manifest.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=['path', 'bytes', 'sha256']); w.writeheader()
    for p in files:
        w.writerow({'path': p.relative_to(B).as_posix(), 'bytes': p.stat().st_size, 'sha256': sha(p)})
write_json(B / 'FINAL_SEAL.json', {'sealed_at': NOW, 'manifest': manifest.name, 'manifest_sha256': sha(manifest), 'manifest_files': len(files), 'status': 'COMPLETE'})
print(json.dumps({'status': 'COMPLETE', 'manifest_files': len(files), 'BH_families': actual}, ensure_ascii=False))
