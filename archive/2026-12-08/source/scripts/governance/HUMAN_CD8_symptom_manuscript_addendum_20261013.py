"""Writing-only integration: transcribe saved statistics; never fit or test data."""
from pathlib import Path
from datetime import datetime, timezone
import csv
import difflib
import hashlib
import io
import json
import re

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_CD8_MANUSCRIPT_SYMPTOM_ADDENDUM_20261013_v1'
SRC = ROOT / 'results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1'
PREFIX = 'HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_'
REPORTS = ROOT / 'reports'

def readj(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def receipt(p):
    b = p.read_bytes()
    return {'path': str(p.relative_to(ROOT)).replace('\\', '/'), 'bytes': len(b),
            'sha256': hashlib.sha256(b).hexdigest()}

def write(p, text):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding='utf-8')

def writej(p, obj):
    write(p, json.dumps(obj, ensure_ascii=False, indent=2) + '\n')

def replace_once(text, old, new):
    assert text.count(old) == 1, f'Unexpected edit anchor: {old[:80]}'
    return text.replace(old, new, 1)

def table(header, rows):
    return '\n'.join(['|' + '|'.join(header) + '|', '|' + '|'.join(['---'] * len(header)) + '|'] +
                     ['|' + '|'.join(map(str, row)) + '|' for row in rows])

def f3(x):
    return f'{x:.3f}'

def main():
    RUN.mkdir(parents=True, exist_ok=True)
    assert not (RUN / 'writing_build_receipt.json').exists(), 'Already built; do not overwrite completed package.'
    originals = [REPORTS / f'{PREFIX}{s}_v4a.md' for s in
                 ['manuscript', 'figures', 'source_index', 'terminology_ledger', 'QC_supplement']]
    original_manifest = readj(SRC / 'output_manifest.json')
    manifest_checks = []
    for row in original_manifest['artifacts']:
        got = receipt(ROOT / row['path'])
        ok = got['bytes'] == row['bytes'] and got['sha256'] == row['sha256']
        manifest_checks.append({**got, 'pass': ok})
    assert len(manifest_checks) == 22 and all(x['pass'] for x in manifest_checks)
    protected = set(originals + [ROOT / 'STATUS.md', SRC / 'output_manifest.json'])
    protected.update(ROOT / r['path'] for r in original_manifest['artifacts'])
    for r in readj(SRC / 'freeze.json')['inputs'].values():
        p = ROOT / r['path']
        if p.name != 'PROJECT_CURRENT.md':
            protected.add(p)
    # Original scientific images are protected; no chart is regenerated.
    figure_text = (REPORTS / f'{PREFIX}figures_v4a.md').read_text(encoding='utf-8-sig')
    images = re.findall(r'!\[[^\]]*\]\(([^)]+)\)', figure_text)
    protected.update(Path(x) if Path(x).is_absolute() else REPORTS / x for x in images)
    before = [receipt(p) for p in sorted(protected)]
    writej(RUN / 'protected_inputs_before.json', before)
    writej(RUN / 'original_manifest_check.json', manifest_checks)
    current_before = (ROOT / 'PROJECT_CURRENT.md').read_bytes()
    (RUN / 'PROJECT_CURRENT.before.md').write_bytes(current_before)

    primary = readj(SRC / 'primary_results.json')
    sensitivities = readj(SRC / 'sensitivity_results.json')
    coverage = readj(SRC / 'patient_coverage.json')
    deltas = readj(SRC / 'patient_deltas.json')
    assert [r['gene'] for r in primary] == ['CST7', 'GZMA', 'CCL4']
    rows_a = []
    rows_c = []
    for r in primary:
        rows_a.append([r['gene'], f3(r['mean_symptomatic_delta']), f3(r['mean_asymptomatic_delta']),
                       f3(r['difference_symptomatic_minus_asymptomatic']),
                       f"{f3(r['approx_CI95_low'])} to {f3(r['approx_CI95_high'])}",
                       f"{r['extreme_allocations']}/35 = {f3(r['exact_absolute_tail_P'])}",
                       f3(r['BH_q_three_endpoints'])])
        s = {x['branch']: x for x in sensitivities if x['gene'] == r['gene']}
        rows_c.append([r['gene'], f3(r['difference_symptomatic_minus_asymptomatic']),
                       f3(s['depth_S1']['difference']), f3(s['same6_CU']['difference']),
                       f3(s['same6_U']['difference']), f"{r['LOO_same_direction']}/7",
                       f"{f3(r['LOO_min'])} to {f3(r['LOO_max'])}"])
    by_patient = {r['patient']: r for r in coverage}
    d = {(r['patient'], r['gene']): r['delta_log2CPM_candidate_minus_reference']
         for r in deltas if r['branch'] == 'primary'}
    patient_order = ['carotid_9', 'carotid_13', 'carotid_18', 'carotid_15', 'carotid_16', 'carotid_17', 'carotid_19']
    rows_b = []
    for p in patient_order:
        r = by_patient[p]
        rows_b.append([p, r['symptom'], f"{r['C1_AB']}/{r['C1_CU_reference']}",
                       *[f3(d[p, g]) for g in ['CST7', 'GZMA', 'CCL4']]])
    tables = '\n\n'.join([
        '### Supplementary Table 14a | All fixed primary endpoints',
        table(['Gene', 'Mean d: symptomatic', 'Mean d: asymptomatic', 'D', 'Approximate 95% CI', 'Exact P', 'BH q (three tests)'], rows_a),
        '### Supplementary Table 14b | All seven patient contrasts',
        table(['Patient', 'Clinical group', 'Candidate/reference cells', 'CST7 d', 'GZMA d', 'CCL4 d'], rows_b),
        '### Supplementary Table 14c | Existing branch and patient sensitivities',
        table(['Gene', 'Primary D', 'Depth S1 D', 'Same-six C+U D', 'Same-six U D', 'Omissions retaining direction', 'Omission D range'], rows_c),
        'All numbers are rounded transcriptions of saved results. Sensitivity P values were not generated and remain NA; U-depth effects remain unavailable. Primary and sensitivity differences concern the same or overlapping patients, not separate replications.'
    ])
    note = REPORTS / f'{PREFIX}symptom_supplement_v4b.md'
    write(note, replace_once(note.read_text(encoding='utf-8'), '<!-- TABLES_FROM_SAVED_RESULTS -->', tables))
    # Machine-readable exports transcribe source fields at their saved precision.
    for name, data in [('primary', primary), ('sensitivities', sensitivities),
                       ('patient_deltas', [r for r in deltas if r['branch'] == 'primary'])]:
        output = io.StringIO(newline='')
        cw = csv.DictWriter(output, fieldnames=list(data[0]))
        cw.writeheader()
        cw.writerows({k: ('NA' if v is None else v) for k, v in r.items()} for r in data)
        write(ROOT / f'results/tables/HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_{name}_v4b.csv', output.getvalue())

    edits = []
    for section in ['manuscript', 'figures', 'source_index', 'terminology_ledger']:
        oldpath = REPORTS / f'{PREFIX}{section}_v4a.md'
        old = oldpath.read_text(encoding='utf-8-sig')
        new = old
        for s in ['manuscript', 'figures', 'source_index', 'terminology_ledger']:
            new = new.replace(f'{PREFIX}{s}_v4a.md', f'{PREFIX}{s}_v4b.md')
        new = new.replace('· v4a', '· v4b').replace('术语锁 v4a', '术语锁 v4b')
        if section == 'manuscript':
            new = replace_once(new, '· QC provenance addendum**', '· QC and exploratory symptom addenda**')
            new = replace_once(new, 'Earlier manuscripts v1–v4 are preserved.',
                               'It also incorporates the accepted symptom-contrast exploration as Supplementary Note 2 / Table 14, without establishing a clinical association. Earlier manuscripts v1–v4a are preserved.')
            old_sentence = 'Both groups had plaques; these results established neither equivalence nor protection. [CL05]'
            new = replace_once(new, old_sentence, old_sentence + '\n\nA separate seven-patient exploration of three within-patient C1 candidate–reference transcript differences also did not establish a symptom association. The directionally consistent but statistically uncertain GZMA observation and all three endpoint results are reported in Supplementary Note 2 / Table 14, rather than as a definitive clinical finding. [CL15]')
            method_end = 'No missing clinical variables were imputed, and no cell-level P values were used.'
            new = replace_once(new, method_end, method_end + '\n\nThe subsequently accepted, limited exploration of symptom-stratified C1 candidate–reference differences used a distinct seven-patient population and three fixed endpoints (CST7, GZMA and CCL4). Supplementary Note 2 specifies the saved log2CPM contrast scale, 35-allocation absolute-tail test, three-endpoint correction and descriptive sensitivities. It did not re-fit differential-expression models or change candidate membership. [CL15]')
            table_row = '|GSE253903 symptom layer|12 patients; six symptomatic/six asymptomatic|Patient, equally weighted|Unadjusted exploratory association; asymptomatic is not healthy|'
            new = replace_once(new, table_row, table_row + '\n|GSE253903 C1 symptom-contrast supplement|Seven patients, three symptomatic/four asymptomatic; 143/467 cells; six-patient U sensitivity 136/237|Patient, equally weighted; saved candidate–reference log2CPM differences|Limited three-endpoint exploration; GZMA clue, no established symptom association|')
            new += f'\n[Supplementary Note 2: exploratory symptom contrasts and complete Table 14]({PREFIX}symptom_supplement_v4b.md). This accepted endpoint is distinct from the earlier candidate-fraction analysis and the separate symptoms-program task.\n'
        elif section == 'figures':
            new = replace_once(new, 'QC provenance caption addendum only; every original panel is retained.',
                               'QC provenance captions are retained; a new symptom-supplement navigation entry adds no new figure. Every original panel is retained.')
            new += f'\n## Supplementary Table 14 | Exploratory symptom contrasts (CL15)\n\n[Full table and Supplementary Note 2]({PREFIX}symptom_supplement_v4b.md). Three symptomatic and four asymptomatic patients; saved within-patient candidate-minus-reference log2CPM contrasts. All CST7, GZMA and CCL4 primary results, patient values and descriptive sensitivities are shown. GZMA remains a directional clue, not an established symptom association. No new scientific figure was generated.\n'
            assert re.findall(r'!\[[^\]]*\]\(([^)]+)\)', new) == images
        elif section == 'source_index':
            new = new.replace('current Table 1 is embedded in manuscript v4 ', 'current Table 1 is embedded in manuscript v4b ')
            new += f'\n## SuppTable14 · Limited C1 symptom-contrast exploration (CL15)\n\n- [Supplementary Note 2 / complete tables]({PREFIX}symptom_supplement_v4b.md)\n- [Formal acceptance](HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_controller_acceptance_v1.md)\n- [Frozen specification](tasks/HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_executor_task_v1.md)\n- [Original execution evidence](HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_completion_v1.md)\n- [Full-precision primary export](../results/tables/HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_primary_v4b.csv)\n- [Full-precision sensitivity export](../results/tables/HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_sensitivities_v4b.csv)\n- [Patient contrast export](../results/tables/HUMAN-CD8-MANUSCRIPT-SUPPTABLE14_patient_deltas_v4b.csv)\n- [Original analysis manifest](../results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1/output_manifest.json)\n\nCL15 adds no clinical identity or risk claim. Its seven-patient transcript-difference endpoint is not CL05\'s 12-patient candidate fraction. It does not accept the separate older symptoms-program task.\n'
        else:
            new += '\n## Symptom-contrast supplement · 2026-10-13 (CL15)\n\n|Term|Allowed meaning|Not equivalent to|\n|---|---|---|\n|Patient contrast d|Saved TMM log2CPM candidate minus same-patient C1 reference|Fitted QL-model logFC or single-cell activity|\n|Symptom contrast D|Mean d in three symptomatic minus four asymptomatic patients|Original 12-patient candidate-fraction endpoint|\n|GZMA symptom-related clue|Direction retained but P=0.143, BH q=0.429 and interval spans zero|Established association, clinical predictor or independent validation|\n|Descriptive symptom sensitivities|Overlapping-patient depth, reference and fixed-d omission descriptions|New independent cohorts or complete covariate control|\n|No established symptom association|Uncertain evidence in this specific exploratory endpoint|Proof of no biological relationship or equivalence|\n'
        destination = REPORTS / f'{PREFIX}{section}_v4b.md'
        assert not destination.exists(), f'Refuse overwrite: {destination}'
        write(destination, new)
        edits.extend(difflib.unified_diff(old.splitlines(True), new.splitlines(True),
                                         fromfile=oldpath.name, tofile=destination.name))
    write(RUN / 'manuscript_changes.diff', ''.join(edits))
    admin = '''## 正式收口与论文更新｜2026-10-13 C1症状差距限定探索

`HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01 = ACCEPT WITH LIMITATIONS / EXPLORATORY SUPPLEMENT ONLY / CLOSED`。

- 依据用户本轮授权正式验收：主3对4患者、143/467、固定CST7/GZMA/CCL4全部结果可进入论文补充；三个端点均未建立明确症状关联。GZMA仅方向保持的探索线索（P=0.143，q=0.429），不是临床预测或Tpex身份验证。
- 独立只读核验原包22/22输出及26/26非行政保护输入；复核既有实现与数值检查，未追加统计、模型、评分、表达读取或服务器任务。
- 论文v4b新增Supplementary Note 2 / Table 14 [CL15]，正文仅加限定指引；保留v4a、原图、科学结果及历史STATUS。当前文件更新前快照保存在本次写作run，行政变更与科学输入保护分开记录。
- [正式验收](reports/HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_controller_acceptance_v1.md) · [中文阅读入口](results/HUMAN_CD8_MANUSCRIPT_SYMPTOM_ADDENDUM_20261013_v1/preview/index.html) · [论文v4b](reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4b.md) · [补充Note 2](reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_symptom_supplement_v4b.md)。
- 下一步只建议审阅完整稿并完善摘要/引言；不自动追加计算。原症状程序任务仍保持其原待验收状态。本节不改变下方冠脉现行SNN15绑定及其他科学版本。

'''
    current = current_before.decode('utf-8-sig')
    write(ROOT / 'PROJECT_CURRENT.md', replace_once(current, '# 当前工作与结果\n\n', '# 当前工作与结果\n\n' + admin))
    after = [receipt(ROOT / r['path']) for r in before]
    assert before == after, 'Protected input drift'
    writej(RUN / 'protected_inputs_after.json', after)
    writej(RUN / 'administrative_update.json', {'before': receipt(RUN / 'PROJECT_CURRENT.before.md'),
                                              'after': receipt(ROOT / 'PROJECT_CURRENT.md'),
                                              'scientific_state_changed': False})
    writej(RUN / 'writing_build_receipt.json', {
        'time': datetime.now(timezone.utc).isoformat(), 'purpose': 'writing only; no new scientific computation',
        'original_manifest_items_verified': len(manifest_checks), 'protected_files_unchanged': len(after),
        'original_image_links_and_bytes_unchanged': len(images), 'three_endpoints_transcribed': True,
        'statistics_recomputed': False, 'expression_read': False, 'STATUS_changed': False,
        'independent_readonly_review': 'ACCEPT WITH LIMITATIONS / EXPLORATORY SUPPLEMENT ONLY; no blocker',
        'final_acceptance': 'CLOSED / NO ESTABLISHED SYMPTOM ASSOCIATION'})
    print(json.dumps({'writing_built': True, 'protected_unchanged': len(after), 'images_unchanged': len(images)}))

if __name__ == '__main__':
    main()
