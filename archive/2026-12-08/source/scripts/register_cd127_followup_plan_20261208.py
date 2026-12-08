"""Register the requested plan; check small existing tables only, no new science."""
from pathlib import Path
import csv
import hashlib
import json
import re
import shutil

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/CD127受体表型与维持状态_后续任务书_20261208_v1'
BRIEF = OUT / '后续任务书.md'
RECEIPT = OUT / '核对与计划登记.json'
assert BRIEF.exists() and not RECEIPT.exists(), 'Plan absent or already registered'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def rows(rel):
    with (ROOT / rel).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

paths = [
    'results/tables/LUO_DOWNSTREAM_COMPLETION_v1/A3_within_C2_donor26_multimodal_profiles.csv',
    'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv',
    'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T02_patient_comparison_and_eligibility.csv',
    'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv',
    'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T11_common_patient_C2_composition_standardization.csv',
    'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T12_composition_sensitivity_effects.csv',
    'results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/tables/T3B0_MSigDB_External_IL7_GeneSets_Manifest.json',
    'results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/tables/T3B3_GSE314596_WithinC2_25Donors_IL7_PathwayShift.csv',
    'results/tables/GSE253902_C2_CD127_20261208_v1/conditional_CD8/T16_CD127_patient_level_tests.csv',
    'scripts/run_dir3b_multicohort_il7_symptom_20261202.py',
    'scripts/luo_downstream_completion_v1/r_module_adt_de_pathway.R',
    'scripts/luo_discovery_refinement_v1/r_server_m1_m2.R',
    'scripts/luo_discovery_refinement_v1/prepare.py',
]
before = {p: sha(ROOT / p) for p in paths}
old, pure, protein = (rows(p) for p in paths[:3])
assert sum(int(r['c2_cells']) for r in old) == 2440
assert sum(int(r['pure_C2_cells']) for r in pure) == 2153
assert len(old) == len(pure) == len(protein) == 26
pure_by_sample = {r['sample_batch']: r for r in pure}
assert len(pure_by_sample) == 26
eligible = [r for r in protein if r['primary_eligible'].lower() == 'true']
assert len(eligible) == 25
assert sum(r['HF_group'] == 'Donor' for r in eligible) == 5
max_error = max(abs(float(r['C2_CD127_mean']) -
                    float(pure_by_sample[r['sample_batch']]['C2pure_ADT_IL7R.1']))
                for r in eligible)
assert max_error < 1e-10

missing = []
for href in re.findall(r'\]\(([^)]+)\)', BRIEF.read_text(encoding='utf-8')):
    if not href.startswith(('https://', 'http://')):
        path = (OUT / href.split('#')[0]).resolve()
        if not path.exists():
            missing.append(href)
assert not missing, missing

heading = '## 2026-12-08 CD127受体表型与维持状态：后续任务书已编制，尚未执行'
entry = f'''{heading}

用户本次要求判断优先级并制定一份后续任务书。计划聚焦“心衰是否伴随冠脉C2的CD127受体表型及相关维持状态改变”：优先补同患者连续CD127与RNA程序联合比较，同步开展独立疾病蛋白队列资格检索；新队列计算另行落实。本轮没有启动联合统计、新队列下载/计算或论文/PPT改写。

已验证：当前纯化C2为2153，主蛋白表25人（5供体/20心衰），与纯化版患者表的CD127均值一致。旧方向三STAT5汇总调用早期A3的2440个C2，不能直接作为当前2153个C2的联合证据；需复用其基因集/实现，先统一对象，仅补缺项。旧结果保留，不撤销已验证的CD127主关联。颈动脉六人新结果用于外部表型一致性，四人可比较，不代替心衰蛋白重复。

待验证：统一C2后连续蛋白—RNA关系及独立冠脉疾病蛋白重复。计划拟固定少数程序、患者级检验、定义基因排查和已有组成解释，避免切高低组追显著；以生信为主，不以新增实验为启动前提。旧细胞名单、注释及科学结果未改。此次行政计划登记前保留PROJECT_CURRENT/STATUS快照。

[后续任务书](reports/CD127受体表型与维持状态_后续任务书_20261208_v1/后续任务书.md) · [核对与登记](reports/CD127受体表型与维持状态_后续任务书_20261208_v1/核对与计划登记.json)
'''
admin_before = OUT / 'administrative_before'
admin_before.mkdir(exist_ok=False)
admin_record = []
for filename in ['PROJECT_CURRENT.md', 'STATUS.md']:
    p = ROOT / filename
    original = p.read_bytes()
    assert heading.encode('utf-8') not in original
    shutil.copy2(p, admin_before / filename)
    assert p.read_bytes() == original, 'Concurrent administrative change'
    if filename == 'PROJECT_CURRENT.md':
        new = entry.encode('utf-8') + b'\n' + original
    else:
        new = original + b'\n\n' + entry.encode('utf-8')
    p.write_bytes(new)
    admin_record.append({'path': filename,
                         'before_sha256': hashlib.sha256(original).hexdigest(),
                         'after_sha256': sha(p), 'change': 'planning only'})

after = {p: sha(ROOT / p) for p in paths}
assert before == after, 'Source files changed during plan registration'
receipt = {
    'date': '2026-12-08', 'status': 'PLAN_DELIVERED_NOT_EXECUTED',
    'scope': 'Requested follow-up task brief and bounded reuse audit',
    'no_new_statistical_tests': True, 'no_research_objects_loaded': True,
    'no_server_connections': True, 'no_new_cohort_computation': True,
    'old_C2_cells': 2440, 'current_pure_C2_cells': 2153,
    'eligible_patients': 25, 'donor_patients': 5, 'HF_patients': 20,
    'existing_CD127_patient_table_max_abs_difference': max_error,
    'interpretation': 'Old A3/T3B3 RNA result is not the same frozen cell set as current protein endpoint',
    'missing_relative_links': missing,
    'sources_unchanged': True, 'source_sha256': before,
    'administrative_changes': admin_record,
    'brief_sha256': sha(BRIEF),
    'web_checked': [
        'https://bioconductor.org/packages/release/bioc/html/muscat.html',
        'https://bioconductor.org/packages/release/bioc/html/diffcyt.html',
        'https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_IL2_STAT5_SIGNALING.html',
        'https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_APOPTOSIS.html',
    ],
}
RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({k: receipt[k] for k in [
    'status', 'old_C2_cells', 'current_pure_C2_cells', 'eligible_patients',
    'existing_CD127_patient_table_max_abs_difference', 'sources_unchanged',
    'missing_relative_links']}, ensure_ascii=False))
