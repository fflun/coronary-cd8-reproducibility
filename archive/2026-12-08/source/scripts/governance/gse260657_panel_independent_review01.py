"""Independent arithmetic audit of existing 42-gene exports only; no source matrix access."""
from pathlib import Path
from collections import Counter
import json, hashlib, datetime

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
OUT = BASE / 'review'
T = 'CD3D CD3E CD3G TRAC TRBC1 TRBC2'.split()
AB = 'TRAC TRBC1 TRBC2'.split()
MEM = 'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split()
ANCHOR = 'TCF7 LEF1 CCR7 SELL IL7R MAL'.split()
CYTO = 'PRF1 GZMB FGFBP2 GNLY'.split()
NK = 'NKG7 KLRD1 FCGR3A TYROBP'.split()
MYELOID = 'LST1 LYZ CD68 S100A8 S100A9'.split()
FLAGS = {'b': ['MS4A1','CD79A'], 'ec': ['PECAM1','VWF'], 'mural':['ACTA2','RGS5']}
STATES = ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']

def read(p):
    return json.loads(p.read_text(encoding='utf-8'))

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write_new(p, obj):
    with p.open('x', encoding='utf-8') as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)
        f.write('\n')

def main():
    OUT.mkdir(exist_ok=True)
    original_paths = sorted((BASE/'panel_values').glob('*.json')) + sorted((BASE/'cell_calls').glob('*.json'))
    original_paths += [BASE/'patient_coverage.json', BASE/'coverage_summary.json']
    before = {p.relative_to(ROOT).as_posix():digest(p) for p in original_paths}
    coverage = {r['gsm']:r for r in read(BASE/'patient_coverage.json')}
    assert len(coverage)==15
    checks=0
    def check(actual, expected, context):
        nonlocal checks
        assert actual == expected, (context, actual, expected)
        checks += 1
    patient_results=[]
    global_states=Counter()
    global_flags=Counter()
    global_counts=Counter()
    example=None
    for file in sorted((BASE/'panel_values').glob('*.json')):
        payload=read(file)
        gsm=payload['gsm']
        rows=payload['gene_rows']
        calls=read(BASE/'cell_calls'/file.name)
        check(len(rows),42,(gsm,'gene_count'))
        check(any(g.startswith('HLA') or g=='CD74' for g in rows),False,(gsm,'no_outcome_values'))
        check(payload['missing_features'],[],(gsm,'complete_panel'))
        check([c['cell'] for c in calls],payload['cells'],(gsm,'cell_order'))
        n=Counter(); before_states=Counter(); before_b_states=Counter(); boundary_flags=Counter(); strict_states=Counter(); strict_b_states=Counter()
        for i,c in enumerate(calls):
            d={g:v[i] for g,v in rows.items()}
            detected={g for g,v in d.items() if v>0}
            count=lambda gs:len(set(gs)&detected)
            t=count(T); ab=count(AB)
            b=t>=2 and ab>=1 and 'CD8B' in detected
            a=t>=3 and ab>=1 and 'CD8A' in detected and 'CD8B' not in detected
            flags={'gamma_delta':'TRDC' in detected and bool({'TRGC1','TRGC2'}&detected),
                   'myeloid':count(MYELOID)>=2,
                   **{name:count(gs)>=2 for name,gs in FLAGS.items()}}
            conflict=any(flags.values())
            eligible=(b or a) and not conflict
            mem=count(MEM)>=2 and count(ANCHOR)>=1
            cy=bool({'PRF1','GZMB'}&detected) and bool({'FGFBP2','GNLY'}&detected)
            state='MIXED' if mem and cy else 'MEMORY_ONLY' if mem else 'CYTOTOXIC_ONLY' if cy else 'STATE_UNRESOLVED'
            derived={'T_n_detected':t,'T_supported':t>=2,'alpha_beta_n_detected':ab,'CD8B_support':b,
                     'CD8A_only_support':a,'CD4_detected':'CD4' in detected,'boundary_flags':flags,
                     'any_coherent_conflict':conflict,'CD8_screen_eligible':eligible,
                     'memory_n_detected':count(MEM),'memory_supported':mem,'cytotoxic_n_detected':count(CYTO),
                     'cytotoxic_supported':cy,'state_screen':state,'NK_n_detected':count(NK)}
            for field,value in derived.items(): check(c[field],value,(gsm,c['cell'],field))
            n['released']+=1; n['T_supported']+=t>=2; n['CD8B']+=b; n['CD8A_only']+=a; n['preboundary']+=b or a
            n['conflict']+=(b or a) and conflict; n['strict']+=eligible; n['strict_B']+=eligible and b
            if b or a:
                before_states[state]+=1
                for f,v in flags.items(): boundary_flags[f]+=v
            if b: before_b_states[state]+=1
            if eligible: strict_states[state]+=1
            if eligible and b: strict_b_states[state]+=1
            if c['cell']=='Plate_733s_C17':
                example={'gsm':gsm,'cell':c['cell'],'allowed_panel_values':d,'derived':derived,
                         'interpretation':'T/CD8 support and nonzero conflict-panel reads coexist; boolean detection alone cannot establish true lineage conflict.'}
        pc=coverage[gsm]
        for field,key in [('released_cells','released'),('T_multigene_supported','T_supported'),('CD8B_supported_before_boundary','CD8B'),('CD8A_only_supported_before_boundary','CD8A_only'),('CD8_supported_with_conflict','conflict'),('CD8_panel_eligible','strict'),('CD8B_panel_eligible','strict_B')]:
            check(pc[field],n[key],(gsm,field))
        for st in STATES:
            check(pc['state_counts'][st],strict_states[st],(gsm,st))
            check(pc['CD8B_only_state_counts'][st],strict_b_states[st],(gsm,'B',st))
        for gate in [3,5]:
            check(pc[f'both_states_ge{gate}'],strict_states['MEMORY_ONLY']>=gate and strict_states['CYTOTOXIC_ONLY']>=gate,(gsm,gate))
        result={'gsm':gsm,'patient':pc['patient'],'symptom_label_for_coverage_only':pc['symptom'],'counts':dict(n),
                'preboundary_state_upper_bound':{s:before_states[s] for s in STATES},
                'preboundary_CD8B_state_upper_bound':{s:before_b_states[s] for s in STATES},
                'flags_among_preboundary_supported_cells':dict(boundary_flags),
                'both_preboundary_states_ge3':before_states['MEMORY_ONLY']>=3 and before_states['CYTOTOXIC_ONLY']>=3,
                'both_preboundary_states_ge5':before_states['MEMORY_ONLY']>=5 and before_states['CYTOTOXIC_ONLY']>=5,
                'strict_eligible_cells':n['strict'], 'upper_bound_is_not_authorized_entry':True}
        patient_results.append(result); global_states.update(before_states); global_flags.update(boundary_flags); global_counts.update(n)
    check(len(patient_results),15,'15_patients')
    check(global_counts['released'],7690,'7690_cells')
    check(global_counts['strict'],0,'strict_zero')
    after={p.relative_to(ROOT).as_posix():digest(p) for p in original_paths}
    check(after,before,'source_outputs_unchanged')
    result={'date_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'INDEPENDENT_ARITHMETIC_PASS / BOUNDARY_RULE_INTERPRETABILITY_LIMITED',
            'checks_passed':checks,'patients':patient_results,'global_counts':dict(global_counts),
            'global_preboundary_states':dict(global_states),'global_preboundary_flags':dict(global_flags),
            'coverage_upper_bound_ge3':dict(Counter(p['symptom_label_for_coverage_only'] for p in patient_results if p['both_preboundary_states_ge3'])),
            'coverage_upper_bound_ge5':dict(Counter(p['symptom_label_for_coverage_only'] for p in patient_results if p['both_preboundary_states_ge5'])),
            'example':example,'protected_artifact_sha256':before,
            'limits':['No source matrix or HLA outcomes were read.','No new cutoff, score, clinical test, or entry revision was performed.',
                      'Preboundary counts are audit upper bounds under the same fixed positive rules, not accepted CD8/state membership or a biological maximum; a justified future method adaptation can change state allocation.',
                      'Nonzero co-detection alone does not distinguish genuine mixed lineage from low-level background in these processed SmartSeq2 counts.',
                      'Zero strict entry is a frozen-rule result, not evidence of absence of CD8 or of two biological states.',
                      'Exact alignment assembly and author final-QC membership remain unproven.']}
    write_new(OUT/'independent_arithmetic_review.json',result)
    lines=['# GSE260657最小面板预检：独立算术及解释审查','',
           '**INDEPENDENT ARITHMETIC PASS / BOUNDARY RULE INTERPRETABILITY LIMITED**。','',
           f'独立复算{checks:,}项通过，15个患者、7,690细胞；仅读取已生成42基因panel_values和cell_calls，不访问原矩阵或HLA数值。原32个结果文件hash前后不变。','',
           f"预边界CD8支持共{global_counts['preboundary']}个（CD8B支持{global_counts['CD8B']}，CD8A-only {global_counts['CD8A_only']}）；其中{global_flags['myeloid']}个触发≥2髓系基因>0警示。严格入口仍为0，计算正确。",'',
           '这不能证明没有CD8。固定>0布尔共检出门禁缺少区分背景与真实谱系冲突的能力；不能把每个警示都解释为双细胞/髓系细胞。下表是边界判定前的审计上限，不是放行名单，不改变冻结规则。','',
           '|患者|CD8支持上限|CD8B支持|记忆-only上限|细胞毒-only上限|混合|未解决|严格入口|','|---|---:|---:|---:|---:|---:|---:|---:|']
    for p in patient_results:
        s=p['preboundary_state_upper_bound']; n=p['counts']
        lines.append(f"|{p['patient']}|{n['preboundary']}|{n['CD8B']}|{s['MEMORY_ONLY']}|{s['CYTOTOXIC_ONLY']}|{s['MIXED']}|{s['STATE_UNRESOLVED']}|{p['strict_eligible_cells']}|")
    lines += ['',f"即使暂不施加边界，固定互斥状态每类≥3覆盖上限为{sum(result['coverage_upper_bound_ge3'].values())}患者，每类≥5为{sum(result['coverage_upper_bound_ge5'].values())}患者；均不代表实际合格患者。",'',
              '## 固定示例','',
              'Plate_733s_C17同时具有CD3D=364、CD3E=93、TRAC=711、CD8A=615、CD8B=526；LYZ=17、CD68=4、S100A8=2也触发了既定髓系警示。该示例只说明技术解释歧义，不据此设新阈值或逐细胞救援。','',
              '这些上限仅针对当前冻结二值规则，不是真实CD8的生物学上限；相对强弱尚未辨别，MIXED也不等于独立生物学亚群，不能据此断言未来合理方法适配后仍仅这些患者可用。','',
              '## 裁决建议','',
              '接受算术完成，但不应报告“没有CD8”“没有记忆或细胞毒状态”或生物学FAIL。本次不能直接放行症状分析。先依据现有预边界覆盖上限判断进一步适配是否有信息增益；若上限仍不足，不应仅为增加人数修改门槛。精确参考组装版本与作者最终QC名单仍未由小面板证明。','',
              '无新cutoff扫描、评分、分组检验或成员修改；仅补充已冻结规则的独立算术和方法解释。']
    with (OUT/'independent_arithmetic_review.md').open('x',encoding='utf-8') as f: f.write('\n'.join(lines)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['patients','example','protected_artifact_sha256']},ensure_ascii=False,indent=2))

if __name__=='__main__': main()
