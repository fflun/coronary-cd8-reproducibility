"""Local small-file ADT provenance/coverage audit. No expression evaluation.

All outputs are new; existing outputs cause a stop. RDS is never opened or hashed.
CSV writing is mechanical generation of trace artifacts from the audited inputs.
"""
from pathlib import Path
import csv
import hashlib
import json
import math
from collections import Counter
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-ADT-EXACT127-FEASIBILITY-01'
PREFIX = 'human_ADT_exact127_feasibility01_'
TABLES = ROOT / 'results/tables'
REPORT = ROOT / f'reports/{TASK}_report.md'
SOURCE = {
    'status': 'STATUS.md',
    'roles': 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv',
    'metadata': 'results/tables/atlas_CD8_only_provisional_v1_metadata.csv',
    'target_status': 'results/tables/atlas_CD8_target01_cell_proposed_status.csv',
    'target_freeze': 'results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv',
    'matching': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/frozen_matching_trace.csv',
    'panel': 'results/tables/GSE314596_ADT_features.csv',
    'legacy_assays': 'results/tables/archive/legacy_subtype8_unified/GSE314596_postfix_assay_summary.csv',
    'legacy_features': 'results/tables/archive/legacy_subtype8_unified/GSE314596_postfix_relevant_ADT_features.txt',
    'target_adt': 'results/tables/atlas_CD8_target01_ADT_validation.csv',
    'identity_markers': 'results/tables/atlas_CD8_identity01_marker_detection_by_population_dataset.csv',
    'target_inputs': 'results/tables/atlas_CD8_target01_input_manifest.csv',
    'identity_inputs': 'results/tables/atlas_CD8_identity01_input_manifest.csv',
    'target_log': 'logs/CD8-TARGET-01.log',
    'identity_log': 'logs/CD8-IDENTITY-01.log',
    'target_script': 'scripts/atlas/10_cd8_target01.R',
    'identity_script': 'scripts/atlas/09_cd8_identity01.R',
    'historical_mapping_script': 'scripts/audit_fix/adt_mapping.R',
    'historical_validation_script': 'scripts/audit_fix/adt_validate.R',
    'paths': 'config/paths.R',
    'target_acceptance': 'reports/CD8-TARGET-01_orchestrator_freeze.md',
    'identity_acceptance': 'reports/CD8-IDENTITY-01_orchestrator_acceptance.md',
    'latest_acceptance': 'reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md',
}
OUTPUT_NAMES = ['candidate127_ledger', 'fixed_reference630_ledger', 'coverage_summary',
                'same_unit_reference_availability', 'panel_inventory', 'prior_panel_scope',
                'local_header_inventory', 'input_integrity', 'checks']
OUTPUTS = [TABLES / f'{PREFIX}{n}.csv' for n in OUTPUT_NAMES]
MANIFEST = TABLES / f'{PREFIX}output_manifest.json'
assert not any(p.exists() for p in OUTPUTS + [REPORT, MANIFEST]), 'Existing output: no overwrite'

def sha(p):
    assert p.suffix.lower() != '.rds' and p.stat().st_size <= 25_000_000
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(key):
    p = ROOT / SOURCE[key]
    assert p.suffix == '.csv' and p.stat().st_size <= 25_000_000
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def istrue(v):
    return str(v).upper() == 'TRUE'

def number(v):
    if v in ('', 'NA', 'NaN', None):
        return None
    x = float(v)
    assert math.isfinite(x) and x >= 0
    return x

def write(name, rows):
    assert rows
    with (TABLES / f'{PREFIX}{name}.csv').open('x', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows({k: 'NA' if v is None else v for k, v in row.items()} for row in rows)

pre = {k: {'path': rel, 'bytes': (ROOT / rel).stat().st_size, 'sha256': sha(ROOT / rel)}
       for k, rel in SOURCE.items()}
checks = []
def check(name, condition, detail):
    checks.append({'check': name, 'status': 'PASS' if condition else 'FAIL', 'detail': detail})
    assert condition, (name, detail)

roles = read('roles')
metadata = read('metadata')
statuses = read('target_status')
freeze = read('target_freeze')
matching = read('matching')
rm = {x['barcode']: x for x in roles}
mm = {x['barcode']: x for x in metadata}
sm = {x['barcode']: x for x in statuses}
check('CD8_three_table_closure', len(rm) == len(roles) == len(mm) == len(metadata) == len(sm) == len(statuses) == 16323
      and set(rm) == set(mm) == set(sm), '16323 unique exact barcodes, zero-loss/zero-gain')
check('freeze_source_hash', all(x['source_file_sha256'] == pre['target_status']['sha256'] for x in freeze), pre['target_status']['sha256'])
candidates = [x for x in roles if istrue(x['candidate_full127'])]
support = [x for x in roles if istrue(x['supporting473'])]
cs = {x['barcode'] for x in candidates}
ss = {x['barcode'] for x in support}
check('frozen_127_473', len(cs) == 127 and len(ss) == 473 and not cs & ss
      and cs == {x['barcode'] for x in statuses if x['proposed_status'] == 'target_compatible_provisional_candidate'}
      and ss == {x['barcode'] for x in statuses if x['proposed_status'] == 'dataset_dominant_unresolved'}, 'Exact freeze filters; original locale barcode digest not redefined')
primary = {x['barcode'] for x in candidates if istrue(x['primary'])}
refs = [rm[x['barcode']] for x in matching]
rs = {x['barcode'] for x in refs}
check('fixed_matching_closure', len(primary) == 126 and len(matching) == len(rs) == 630
      and not rs & (cs | ss) and all(x['population_role'] == 'primary_reference' for x in matching), '126/1/630 retained; no matching run')
pair_counts = Counter(x['pairing_candidate_barcode'] for x in matching)
check('exact_strata_and_1to5', set(pair_counts) == primary and set(pair_counts.values()) == {5}
      and all((rm[x['barcode']]['dataset'], rm[x['barcode']]['unit_id'], rm[x['barcode']]['cluster']) ==
              (rm[x['pairing_candidate_barcode']]['dataset'], rm[x['pairing_candidate_barcode']]['unit_id'], rm[x['pairing_candidate_barcode']]['cluster']) for x in matching)
      and len({rm[b]['stratum_id'] for b in primary}) == 60, 'Existing 60 strata and pairings only')
check('metadata_keys_semantics', all(mm[b]['dataset'] == rm[b]['dataset'] and mm[b]['sample_batch'] == rm[b]['sample_batch'] for b in rm), 'Old metadata contributes ADT technical fields only, not clinical or annotation fields')

def has_summary(x):
    md = mm[x['barcode']]
    return number(md['nCount_ADT']) is not None and number(md['nFeature_ADT']) is not None

def ledger(x, role):
    md = mm[x['barcode']]
    measured_summary = has_summary(x)
    return {
        'barcode': x['barcode'], 'dataset': x['dataset'], 'unit_id': x['unit_id'],
        'unit_level': x['unit_level'], 'donor_id': x['donor_id'], 'donor_status': x['donor_status'],
        'condition_analysis': x['condition_analysis'], 'frozen_cluster': x['cluster'], 'population': role,
        'primary_candidate': istrue(x['primary']), 'working_class': x['working_class'],
        'state_reviewed': x['state_reviewed'],
        'nCount_ADT_inherited': number(md['nCount_ADT']), 'nFeature_ADT_inherited': number(md['nFeature_ADT']),
        'ADT_technical_summary_present': measured_summary,
        'summary_provenance': SOURCE['metadata'],
        'documented_source_barcode_query': x['barcode'].removeprefix('atlas_GSE314596_') if x['dataset'] == 'GSE314596' else None,
        'query_is_verified_ADT_match': None,
        'ADT_exact_match_to_historical13729_source': 'NOT_VERIFIED_NO_LOCAL_CROSSWALK' if x['dataset'] == 'GSE314596' else 'NOT_EVALUATED_OUTSIDE_DOCUMENTED_ADT_ROUTE',
        'per_protein_values_available_for_this_cell': None,
        'missingness_interpretation': 'SUMMARY_ONLY_NOT_A_PROTEIN_RESULT' if measured_summary else 'NO_DOCUMENTED_ADT_ROUTE_NOT_PROTEIN_NEGATIVE',
    }

candidate_ledger = [ledger(x, 'frozen_candidate127') for x in candidates]
reference_ledger = [ledger(x, 'fixed_B1_v1_reference630') for x in refs]
semantic = {n: [x for x in roles if istrue(x['eligible']) and istrue(x[n])] for n in ('N', 'M', 'A')}
check('semantic_reference_exclusion', all(not ({x['barcode'] for x in rows} & (cs | ss)) for rows in semantic.values()), '473 not negative; candidate not reference; N/M/A overlap retained')
populations = {'frozen_CD8': roles, 'frozen_candidate127': candidates, 'supporting473': support,
               'fixed_B1_v1_reference630': refs, **{f'eligible_{k}': v for k, v in semantic.items()}}
coverage = []
for name, rows in populations.items():
    for dataset in sorted({x['dataset'] for x in roles}):
        part = [x for x in rows if x['dataset'] == dataset]
        covered = [x for x in part if has_summary(x)]
        coverage.append({'population': name, 'dataset': dataset, 'n_frozen_cells': len(part),
                         'n_units_in_population': len({x['unit_id'] for x in part}),
                         'n_cells_with_inherited_ADT_summary': len(covered),
                         'n_units_with_summary': len({x['unit_id'] for x in covered}),
                         'n_protein_evaluable_cells': None, 'n_exact_source_mapped_cells': None,
                         'interpretation': 'TECHNICAL_METADATA_COVERAGE_ONLY; protein denominator unresolved'})

availability = []
for dataset, unit in sorted({(x['dataset'], x['unit_id']) for x in candidates}):
    ca = [x for x in candidates if (x['dataset'], x['unit_id']) == (dataset, unit)]
    for comparator, pool in {'B1_fixed': refs, **semantic}.items():
        rr = [x for x in pool if (x['dataset'], x['unit_id']) == (dataset, unit)]
        rc = [x for x in rr if has_summary(x)]
        cc = [x for x in ca if has_summary(x)]
        candidate_clusters = {x['cluster'] for x in ca}
        availability.append({'dataset': dataset, 'unit_id': unit, 'unit_level': ca[0]['unit_level'],
            'comparator': comparator, 'candidate_cells': len(ca), 'candidate_ADT_summary': len(cc),
            'reference_cells_same_unit': len(rr), 'reference_ADT_summary_same_unit': len(rc),
            'reference_ADT_summary_in_any_candidate_cluster': sum(x['cluster'] in candidate_clusters for x in rc),
            'both_have_summary': bool(cc and rc), 'actual_protein_comparison_evaluable': None,
            'note': 'Coverage inventory only; no matching, cutoff, scoring or protein comparison; N/M/A are frozen proxy roles'})

panel_rows = read('panel')
panel = [x['x'] for x in panel_rows]
check('panel_unique', len(panel) == len(set(panel)) == 279, 'Historical full source feature export; not a cell-specific measurement table')
prior_markers = ['CD8A','CD4','CD45RA','CD45RO','CCR7','SELL','IL7R','CD27','CD28','PDCD1','TIGIT','LAG3','HAVCR2','CTLA4','TNFRSF9','KLRD1','KLRF1','NCAM1','NCR1','SLAMF6']
groups = {'CD8A':'lineage_QC','CD4':'lineage_QC', 'CD45RA':'naive_memory_context','CD45RO':'naive_memory_context',
          'CCR7':'naive_memory_context','SELL':'naive_memory_context','IL7R':'naive_memory_context','CD27':'memory_context','CD28':'memory_context',
          'PDCD1':'checkpoint_activation_context','TIGIT':'checkpoint_activation_context','LAG3':'checkpoint_activation_context',
          'HAVCR2':'checkpoint_activation_context','CTLA4':'checkpoint_activation_context','TNFRSF9':'activation_context',
          'KLRD1':'NK_boundary','KLRF1':'NK_boundary','NCAM1':'NK_boundary','NCR1':'NK_boundary','SLAMF6':'memory_checkpoint_combination_context'}
prior_scope = []
identity_adt = [x for x in read('identity_markers') if x['modality'] == 'ADT']
for marker in prior_markers:
    feature = marker if marker in panel else marker + '.1' if marker + '.1' in panel else None
    prior = [x for x in identity_adt if x['marker'] == marker]
    prior_scope.append({'prior_marker': marker, 'documented_feature': feature,
                        'in_279_feature_export': feature is not None,
                        'prior_identity_ADT_rows': len(prior),
                        'existing_role_description': groups[marker],
                        'cell_127_values_verified': False,
                        'interpretation_ceiling': 'PANEL_POTENTIAL_ONLY; no single-marker identity or positivity inference'})
check('prior_panel_19_of_20', sum(x['in_279_feature_export'] for x in prior_scope) == 19,
      '20 markers pre-existing in identity01; NCR1 absent from this exported panel')
check('historical_mapping_log', 'ADT_SOURCE_CELLS 13729 ADT_ATLAS_CELLS 13330 ADT_MAPPED 10683' in (ROOT/SOURCE['target_log']).read_text(encoding='utf-8-sig'),
      'Historical run says 10683/13330; no exact127 extrapolation')

# Header-only local search, explicit bounded roots. No RDS opens / matrix scans.
search_roots = ['results/tables', 'data', 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables',
                'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables']
inventory = []
for sub in search_roots:
    for p in sorted((ROOT/sub).rglob('*')):
        if p.suffix.lower() not in {'.csv', '.tsv'} or p.stat().st_size > 25_000_000:
            continue
        rel = p.relative_to(ROOT).as_posix()
        if any(tag in rel.lower() for tag in ['mouse','ma_id','a1_tr1','c0_','ma-id','c0-']):
            continue
        with p.open(encoding='utf-8-sig', errors='replace', newline='') as f:
            h = next(csv.reader(f, delimiter='\t' if p.suffix == '.tsv' else ','), [])
        fields = [x for x in h if any(t in x.lower() for t in ['adt','protein','source_barcode','mapped','mapping'])]
        feature_hits = sorted(set(h) & set(panel))
        inventory.append({'path': rel, 'bytes': p.stat().st_size, 'header_columns': len(h),
                          'mapping_or_ADT_fields': ';'.join(fields), 'panel_feature_column_hits': ';'.join(feature_hits),
                          'screening_only': 'Header inventory; header hit is not evidence of exact source membership'})

for name, rows in [('candidate127_ledger',candidate_ledger),('fixed_reference630_ledger',reference_ledger),
                   ('coverage_summary',coverage),('same_unit_reference_availability',availability),
                   ('panel_inventory',[{'source_feature': f, 'source': SOURCE['panel'],
                                        'role': 'FULL_PANEL_INVENTORY_NOT_TARGET_SELECTION'} for f in panel]),
                   ('prior_panel_scope',prior_scope),('local_header_inventory',inventory)]:
    write(name,rows)

pairable = {name: sum(x['both_have_summary'] for x in availability if x['comparator']==name)
            for name in ['B1_fixed','N','M','A']}
dataset_rows = [x for x in coverage if x['population']=='frozen_candidate127']
dataset_table = '\n'.join(f"|{x['dataset']}|{x['n_frozen_cells']}|{x['n_units_in_population']}|{x['n_cells_with_inherited_ADT_summary']}|NA|" for x in dataset_rows)
report = f'''# Human 精确127候选：ADT输入可行性核查

任务：`{TASK}`；日期：2026-09-10。独立新增报告；STATUS及既有科学结果不变。

## 结论先行

**PARTIAL SUPPORT / EXACT-CELL PROTEIN INPUT NOT YET VERIFIED。** 已证实 Human 有真实ADT来源和具有进一步比较价值的面板，不能说“没有蛋白数据”。但现有本地小文件不足以建立精确127及参照的逐细胞蛋白比较；本轮没有完成蛋白验证，也没有将候选升级为Tpex。

- 精确127集合中，GSE314596的121个、22个working units全部可在冻结CD8 metadata找到继承的`nCount_ADT`与`nFeature_ADT`；其总计数范围181–3830、检出特征56–264。它们是**技术汇总覆盖**，不是逐marker值、质量合格或蛋白阳性证明。
- 原固定630参照中，GSE314596的600个、21个working units也全部有ADT技术汇总。其余30个参照和6个候选没有本次已记录的ADT来源，保留不可评价，不能补为蛋白阴性。
- 冻结127、473及16323条码三表完全闭合；126 primary、1 unmatched、630唯一参照、60 exact strata及1:5原配对不变。473没有进入negative reference。
- 历史脚本从13729-cell `GSE314596_CD8_purified.rds`的ADT/data层映射出10683/13330个GSE314596 atlas细胞，旧main候选是971/1227，不是最终127。本地只保存汇总及方法，**没有找到这套source的完整逐细胞crosswalk或精确127蛋白导出**。
- 因而不能用121条技术汇总或旧10683/13330、194/249等working-class映射率推断最终127的可评价蛋白分母。每条候选的当前source映射状态显式为未核实。

## 1. 精确覆盖与单位

|cohort|冻结候选|候选单位数|有ADT技术汇总的候选|本轮核实的逐蛋白可评价数|
|---|---:|---:|---:|---|
{dataset_table}

GSE314596的unit只能称working sample，不升格donor；GSE198750的5个候选分别归3个已核实donor、4个sample；GSE184073的1个属SAP pooled unit。技术汇总缺失不等于原研究绝无蛋白测量，只表示当前审计来源不支持调用。GSE131778/GSE317680候选数为零，也不产生蛋白阴性结论。

同unit已有RNA角色参照与技术汇总均存在的候选unit数：固定B1 `{pairable['B1_fixed']}`；N `{pairable['N']}`；M `{pairable['M']}`；A `{pairable['A']}`。该数字仅是潜在比较可行性，不是ADT比较已通过。详表保留每单位零参照和实际蛋白评价NA，不强制“所有类别同时成立”。原unmatched候选只列覆盖，不回收进126 primary。

N是ordinary-naive/Tcm-compatible既有代理；M是GZMK-memory/transition代理，不是确证静息ordinary memory；A包含activation/stress/unresolved边界，不是纯近期activation。N/M/A角色按`eligible=TRUE`与既有标记相交，保留重叠而不相加作独立细胞；没有重新挑选参照。

## 2. 真正的panel与来源版本

完整本地导出为279个唯一feature，历史assay表同样记ADT279。沿用identity01既有20-marker范围，19项在导出中，只有NCR1不在：

- naive/memory相关组合：CD45RA、CD45RO、CCR7.1、SELL.1（CD62L）、IL7R.1、CD27.1、CD28.1。
- checkpoint/activation辅助组合：PDCD1.1（PD-1/CD279）、TIGIT.1、LAG3.1、HAVCR2.1、CTLA4.1、TNFRSF9.1、SLAMF6.1。
- 谱系与边界：CD8A.1、CD4.1、KLRD1.1、KLRF1.1、NCAM1.1；NCR1缺少该feature，不等于蛋白阴性。

这说明不是“只有CD3/CD8面板”，值得优先补齐现有输入；不说明这些蛋白已在127中显示任何特定模式。本轮未新增marker集合或搜寻最有利marker。完整279表仅作库存，不能被解释为已授权279项探索性检验。

历史正式输入manifest记载ADT来源`/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds`，619846545bytes，MD5 `c50a5dab489cba5480310782128843c5`。这是**历史记录值，本轮未连接、未读取、未hash该RDS**。配置预期本地`data/objects/GSE314596_CD8_purified.rds`及作者全对象路径，本轮这两个确切路径都不存在；不据此声称服务器或其他路径已丢失。

历史09/10脚本明确使用ADT/data，不重新Normalize。当前小文件未闭合该data层的原始归一化方法、参数、背景/抗体质量控制，不能擅称CLR或raw counts。09脚本中counts不存在时回退data的变量不是原始count真实性证明；本轮不沿用其回退产生新值。面板名称与历史运行支持来源可用性，但逐barcode及marker零值必须由实际层确认。

## 3. 什么已验证，什么尚未验证

已验证：小文件hash、精确RNA条码与127/473/630闭合；逐cell继承ADT技术字段；实际feature库存；历史ADT来源与映射方法/汇总；固定参照及same-unit覆盖。正常化方法与逐细胞蛋白记录缺口未被模糊为生物学缺失。

尚未验证：121个候选分别是否包含于历史13729-cell ADT来源；固定参照的该source实际覆盖；单marker原始/规范化数值、背景以上阳性；蛋白组合与任何竞争解释的差异；跨unit方向一致性。所有这些保持NA/NOT_VERIFIED，不计为0。

历史ADT working-class级结果支持一般记忆/激活语境，是同一cohort不同模态的辅助描述，不是精确127独立验证、更不是跨来源复现。不能把多个蛋白或多个RNA程序当多次独立验证。

检索范围为本项目`results/tables`（含历史目录）、`data`中的≤25MB CSV/TSV，以及已验收Human run05_retry01、Scrublet run02表目录；共{len(inventory)}个文件的header记录在库存表。结合09/10写出逻辑、正式manifest、日志和已验收报告，未定位可直接重建source映射与逐蛋白数据的导出。不宣称穷尽服务器或所有非CSV格式。Mouse ADT未用作本次证据。

## 4. 唯一最小后续缺口：先提取，而非先比较

**建议提交单独的现有ADT精确输入导出请求，当前未授权执行。** 不再找新队列或新marker。

1. 首选上述已审计13729-cell ADT源。仅在获得读取该源的明确许可后，核对其版本和hash，导出完整source cell-ID、RNA↔ADT同名一致性、feature/layer目录及现有normalization/QC出处。查询键只可沿用09/10中记录的`^atlas_GSE314596_`前缀去除；保留完整后缀，执行双向唯一性和unit核对，不猜测或模糊匹配。
2. 对固定127、630及现有eligible N/M/A参照原名单做独立crosswalk；候选/473不可作参照。只导出已存在的上述19个marker原始counts（确有该层才导出）和原data值，明确层名。不得以data代counts、重归一化、补零或重配对。缺feature=NOT_MEASURED，未命中source=NOT_MAPPED，未获原始层=NOT_AVAILABLE，真正观测0另列。
3. 若13729子源缺目标条码，只报告覆盖缺口；既有作者全对象可能保留更多ADT只是备选定位线索，不能自动扩大读取范围或用其新路径补齐。需要Controller另行确认直接可信祖先后才准最小导出，不改变frozen membership。
4. 导出后先复核精确coverage、单位、layer尺度与背景可解释性，再决定是否值得**单独授权**同unit组合描述。只有具备真实数值的比较各自可评价；缺参照的那项NA，单unit可描述但不作独立生物学复现。仍保留原unmatched身份。

如以后获准比较，其唯一问题应为：固定候选与已有N/M/A及原B1参照是否呈现无法由普通naive-memory或activation代理单独概括的蛋白组合线索。PD-1、CD62L或记忆相关单蛋白均不确证Tpex。替代结果包括普通记忆兼容、激活兼容、有限额外线索、无额外鉴别力或coverage-limited；均不改127，不通过更换尺度/cutoff追阳性。只报告same-unit配对方向/原值描述，禁止cell-level P值、bootstrap伪重复及疾病推断。

## 5. 当前停止点与交付

本次是有限可行性核查完成，**不是精确ADT映射门禁PASS，也不是ADT身份结果**。无RDS读/hash、无SSH、无表达计算、无新匹配、无新比较、无下游dispatch；STATUS和旧结果保持原值。现有RNA/TCR/Mouse结论未变。

- 精确127逐cell台账：`results/tables/{PREFIX}candidate127_ledger.csv`
- 固定630参照台账：`results/tables/{PREFIX}fixed_reference630_ledger.csv`
- 覆盖/同unit/实际panel/输入完整性/搜索范围：同前缀CSV；output manifest逐件绑定。
- 可复核代码：`scripts/audit/HUMAN_ADT_EXACT127_FEASIBILITY_01.py`。仅精确joins和计数，无生物学计算。

建议下一步指令：仅授权从既有已审计Human ADT源导出精确127及固定参照的条码映射、既有panel值和normalization出处；不新增蛋白比较，输入复核后再决定是否分析。
'''
with REPORT.open('x',encoding='utf-8',newline='\n') as f:
    f.write(report)
integrity = []
for key, record in pre.items():
    post = sha(ROOT / record['path'])
    check('unchanged_' + key, post == record['sha256'], record['path'])
    integrity.append({'item': key, **record, 'post_sha256': post, 'pre_post_same': post == record['sha256']})
write('input_integrity',integrity)
write('checks',checks)
manifest_paths = OUTPUTS + [REPORT, Path(__file__).resolve()]
manifest = {'task_id': TASK, 'generated_utc': datetime.now(timezone.utc).isoformat(),
            'status': 'LOCAL_FEASIBILITY_COMPLETE / PARTIAL_SUPPORT / EXACT_PROTEIN_INPUT_UNVERIFIED',
            'RDS_reads': 0, 'SSH_calls': 0, 'protein_comparisons': 0, 'STATUS_modified': False,
            'artifacts': [{'path': p.relative_to(ROOT).as_posix(), 'bytes':p.stat().st_size,'sha256':sha(p)} for p in manifest_paths]}
with MANIFEST.open('x',encoding='utf-8') as f:
    json.dump(manifest,f,ensure_ascii=False,indent=2)
print(json.dumps({'report':str(REPORT),'artifacts':len(manifest_paths),'checks':len(checks),
                  'same_unit_summary_availability':pairable,'status':manifest['status']},ensure_ascii=False))
