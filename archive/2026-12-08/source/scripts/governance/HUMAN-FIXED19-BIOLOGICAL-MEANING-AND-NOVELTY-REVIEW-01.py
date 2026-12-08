"""Join accepted result tables only. No expression, fitting, scoring or new tests.

The generated CSVs are machine-readable evidence intermediates for the Markdown
review, not new model results. All original numeric fields are copied as strings.
Only descriptive counts, sign checks and an explicit published-list intersection
are calculated. No gene is selected or dropped from the frozen 19.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
import sys
import shutil
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-FIXED19-BIOLOGICAL-MEANING-AND-NOVELTY-REVIEW-01'
OUT = ROOT / 'results' / 'HUMAN_FIXED19_BIOLOGICAL_MEANING_AND_NOVELTY_REVIEW_01_v1'
TAB = ROOT / 'results/tables'
QROOT = Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/gse246315_q2_six_patient_exploration_20261013_v1')
P = 'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_'
U = 'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_'
E = 'HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_'
FILES = {
    'discovery': TAB / (P+'primary_all_gene_effects_v1.csv'),
    'discovery_sensitivity': TAB / (P+'gene_patient_consistency_sensitivity_summary_v1.csv'),
    'discovery_patients': TAB / (P+'all_feature_patient_descriptive_delta_v1.csv.gz'),
    'discovery_libraries': TAB / (P+'primary_library_design_v1.csv'),
    'circularity': TAB / (P+'evidence_circularity_boundary_v1.csv'),
    'U_summary': TAB / (U+'fixed19_and33_evidence_v1.csv'),
    'U_patients': TAB / (U+'patient_effect_direction_comparison_v1.csv'),
    'external': TAB / (E+'fixed19_evidence_summary_v1a.csv'),
    'external_patients': TAB / (E+'P8_patient_deltas_v1a.csv'),
    'external_libraries': TAB / (E+'library_design_v1a.csv'),
    'quality': QROOT / 'results/tables/fixed19_full_branch_summary.csv',
    'quality_patients': QROOT / 'results/tables/all_models_fixed19_patient_deltas.csv',
    'quality_report': QROOT / 'RESULT.md',
    'UP32': TAB / 'HUMAN-GSE159677-UP32-READINESS-01_v1_UP32_canonical_gene_freeze.csv',
    'UP32_raw': ROOT / 'results/HUMAN_GSE159677_UP32_READINESS_01_v1/UP32_source_members.csv',
    'UP32_source': ROOT / 'results/HUMAN_GSE159677_UP32_READINESS_01_v1/sources/zenodo_record.json',
    'coronary': ROOT / 'results/HUMAN_CORONARY_FIXED19_CONTEXT_COMPARISON_01_v1a/fixed19_summary.csv',
    'competitive': ROOT / 'results/HUMAN_GSE253903_GSE147394_NONDEFINITION_COMPETING_COMPARISON_01_v1a/run01/tables/report19_annotations_only.csv',
    'pathway': TAB / 'HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01_pathway_integrated_adjudication_v1.csv',
    'pathway_manifest': TAB / 'HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01_database_manifest_v1.csv',
    'current_manuscript': ROOT / 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4h.md',
}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    opener = gzip.open if p.suffix == '.gz' else open
    with opener(p, 'rt', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def indexed(rows, key):
    assert len({r[key] for r in rows}) == len(rows), ('duplicate',key)
    return {r[key]:r for r in rows}

def num(v):
    try:
        x=float(v)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError): return None

def sign(v):
    v=num(v)
    return None if v is None else (1 if v>0 else -1 if v<0 else 0)

def true(v): return str(v).lower() == 'true'

def write_csv(name, rows):
    assert rows
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT/name,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader();w.writerows(rows)

def fmt(v):
    x=num(v)
    if x is None: return 'NA'
    return f'{x:.3g}' if 0<abs(x)<0.001 else f'{x:.3f}'

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    if (OUT/'reconciliation_receipt.json').exists():
        if '--refresh-derived' not in sys.argv:
            raise RuntimeError('Evidence join exists; inspect or explicitly refresh derived delivery only.')
        archive=OUT/('draft_join_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
        archive.mkdir()
        for p in OUT.iterdir():
            if p.is_file(): shutil.copy2(p,archive/p.name)
    before={k:{'source':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for k,p in FILES.items()}
    (OUT/'PROJECT_CURRENT.before.md').write_bytes((ROOT/'PROJECT_CURRENT.md').read_bytes())
    (OUT/'STATUS.before.sha256').write_text(sha(ROOT/'STATUS.md')+'\n',encoding='utf-8')
    drows=read(FILES['discovery']); discovery=indexed(drows,'feature_id')
    targets=[r for r in drows if true(r['report_flag'])]
    assert len(targets)==19 and len({r['feature_id'] for r in targets})==19
    assert sum(sign(r['logFC'])==1 for r in targets)==4
    assert sum(true(r['primary_family']) for r in drows)==853
    sig33=[r for r in drows if true(r['primary_family']) and num(r['FDR']) is not None and num(r['FDR'])<.05]
    assert len(sig33)==33
    s=indexed(read(FILES['discovery_sensitivity']),'feature_id')
    u=indexed(read(FILES['U_summary']),'feature_id')
    e=indexed(read(FILES['external']),'source_feature_id')
    qrows=read(FILES['quality']); models=['Q2_6','Q2_6_dropflag','Q3_5','Q3_5_dropflag']
    q={m:indexed([r for r in qrows if r['model']==m],'source_feature_id') for m in models}
    assert all(len(z)==19 for z in q.values())
    c=indexed(read(FILES['coronary']),'gene')
    comp=indexed(read(FILES['competitive']),'feature_id')
    up={r['mapped_gene'] for r in read(FILES['UP32'])}
    rawup={r['source_id'] for r in read(FILES['UP32_raw'])}
    annotations={
        'RUNX3':('T细胞分化调节','已知效应/记忆分化语境；PRDM1文献调控因子；不等于本项目证实调控关系'),
        'RPS8':('核糖体','翻译装置相关；外部幅度小；不能推断蛋白合成或自我更新'),
        'CD247':('TCR信号/谱系','已有谱系信息，不是新的正交身份证据；相对下降不等于丢失T细胞谱系'),
        'XCL2':('趋化因子','发现队列效应相关描述；外部低表达不可评价，不是无表达'),
        'XCL1':('趋化因子','发现队列效应相关描述；外部低表达不可评价，不可用于排除Tpex'),
        'RGS1':('信号调节','本地U参照仍支持；外部不稳，不应升级为普遍迁移或驻留功能变化'),
        'ITM2C':('膜蛋白/未定状态相关','生物学归属不强行指定；外部方向支持但Q2低表达NA'),
        'HOPX':('分化相关','与分化程序相容；不能单基因推断干性或自我更新'),
        'GZMA':('效应相关','较强方向支持；并非Tpex专一；质量敏感性影响显著性'),
        'NSA2':('RNA/核糖体生成相关','不等于实测翻译增强或增殖；外部幅度较小'),
        'HLA-DRB1':('抗原呈递/激活相关','状态内RNA关联较有支持；不是蛋白阳性或临床关联'),
        'LDHB':('代谢相关','单基因转录变化，不证明代谢通量；外部幅度小'),
        'CD63':('囊泡/溶酶体相关','转录语境提示，不是实测分泌功能'),
        'TRAC':('TCR谱系','已用于上游谱系识别；相对下降不等于T细胞身份变弱'),
        'CCL4':('趋化/效应相关','本地最强，U参照保留；外部支持受患者/过滤条件影响'),
        'KLF2':('静息/归巢相关','发现队列较高；外部近零且Q2变号，不是可重复的干性标志'),
        'CST7':('蛋白酶调节/效应相关','外部较稳；也属于已知UP-32 T细胞网络，不能称新基因或新Tpex标志'),
        'LGALS1':('免疫调节相关','外部近零及质量分支变号，解释强度低'),
        'APOBEC3G':('抗病毒/免疫相关','同向但外部统计不足；不能单独证明IFN程序或抗病毒功能改变'),
    }
    wide=[]
    for d in targets:
        fid,g=d['feature_id'],d['submitted_symbol']; sr,ur,er,cr=s[fid],u[fid],e[fid],c[g]
        assert g==sr['submitted_symbol']==ur['symbol']==er['gene']
        assert math.isclose(float(d['logFC']),float(er['original_logFC']),rel_tol=1e-12)
        row={'feature_id':fid,'gene':g,'direction':'UP' if sign(d['logFC'])==1 else 'DOWN',
             'functional_context_annotation_not_test':annotations[g][0],'interpretation':annotations[g][1]}
        for label,src,cols in [
            ('discovery',d,['logFC','logCPM','F','PValue','FDR']),
            ('discovery',sr,['patient_delta_valid_n','patient_delta_same_sign_n','S1_logFC','S1_FDR','LOO_valid_n','LOO_sign_agree_n','LOO_min_logFC','LOO_max_logFC','LOO_most_influential_patient']),
            ('local_U6',ur,['old_six_logFC','old_six_FDR','U_logFC','U_FDR','absolute_effect_reduced','patient_direction_agree_n','patient_evaluable_n','depth_interpretation']),
            ('external',er,[k for k in er if k not in ['source_feature_id','gene','original_logFC','original_FDR']]),
            ('coronary',cr,[k for k in cr if k not in ['gene','original_carotid_logFC','carotid_direction']]),
            ('competitive_blood_annotation_only',comp[fid],['TPEX_minus_TCM','TPEX_minus_TSCM','TSCM_minus_TCM','TEM_minus_TCM','TPEX_minus_TEM'])]:
            row.update({label+'_'+k:src[k] for k in cols})
        for m in models:
            qr=q[m][fid]
            for k in ['reason','logFC','FDR_fixed853','n_patients','n_negative','n_positive','LOO_total','LOO_logFC_min','LOO_logFC_max','LOO_max_FDR853']:
                row[m+'_'+k]=qr[k]
        row.update({'Jin_UP32_canonical_membership':g in up,'Jin_UP32_exact_original_membership':g in rawup,
                    'state_definition_direct_marker':False,'same_RNA_selection_conditioned':True,
                    'prior_lineage_marker':g in ['TRAC','CD247'],
                    'Mulholland_direct_identity_marker':False,
                    'Mulholland_gene_level_mouse_DE_direction':'NOT_AUDITED_NO_ORTHOLOG_INFERENCE'})
        wide.append(row)
    write_csv('fixed19_evidence_full.csv',wide)
    write_csv('discovery_FDR33_context.csv',sig33)
    write_csv('literature_UP32_fixed19_overlap.csv',[{'gene':r['gene'],'in_author_raw250':r['Jin_UP32_exact_original_membership'],'in_resolved246':r['Jin_UP32_canonical_membership'],'our_direction':r['direction'],'paper_gene_specific_clinical_direction':'DOWN_RUNX3_IN_PLAQUE_OR_SYMPTOM_T_CELLS' if r['gene']=='RUNX3' else 'NOT_ESTABLISHED_BY_MODULE_MEMBERSHIP','same_comparison':False} for r in wide])
    write_csv('existing_Hallmark_evidence.csv',[r for r in read(FILES['pathway']) if r['database']=='Hallmark'])

    # Traceable individual patient effects, keeping each source estimator separate.
    ids={d['feature_id']:d['submitted_symbol'] for d in targets}; long=[]
    for src,key,branch in [('discovery_patients','feature_id','GSE253903_primary7'),('external_patients','source_feature_id','GSE246315_primary8')]:
        for r in read(FILES[src]):
            if r[key] not in ids: continue
            for pat,val in r.items():
                if pat==key: continue
                long.append({'gene':ids[r[key]],'feature_id':r[key],'branch':branch,'patient':pat,'delta_log2CPM':val,'source_key':src,'NA_reason':'AS_SOURCE_NA' if num(val) is None else ''})
    for r in read(FILES['U_patients']):
        if r['feature_id'] not in ids: continue
        for branch,col in [('GSE253903_U6','U_delta'),('GSE253903_same6_CplusU','old_mixed_delta')]:
            long.append({'gene':ids[r['feature_id']],'feature_id':r['feature_id'],'branch':branch,'patient':r['patient_unit_id'],'delta_log2CPM':r[col],'source_key':'U_patients','NA_reason':'AS_SOURCE_NA' if num(r[col]) is None else ''})
    for r in read(FILES['quality_patients']):
        if r['model'] not in models or r['feature_id'] not in ids: continue
        long.append({'gene':ids[r['feature_id']],'feature_id':r['feature_id'],'branch':'GSE246315_'+r['model'],'patient':r['patient_unit'],'delta_log2CPM':r['delta_log2CPM'],'candidate_cells':r['candidate_cells'],'reference_cells':r['reference_cells'],'source_key':'quality_patients','NA_reason':'AS_SOURCE_NA' if num(r['delta_log2CPM']) is None else ''})
    # Explicitly materialize low-expression branch/individual NA instead of
    # letting absent effect rows disappear from the 19-gene evidence inventory.
    for m in models:
        branch='GSE246315_'+m
        pats={r['patient'] for r in long if r['branch']==branch}
        for fid,g in ids.items():
            for pat in sorted(pats):
                if any(r['branch']==branch and r['patient']==pat and r['gene']==g for r in long): continue
                assert q[m][fid]['reason']!='EVALUABLE', (m,g,'unexpected missing effect')
                long.append({'gene':g,'feature_id':fid,'branch':branch,'patient':pat,
                    'delta_log2CPM':'NA','source_key':'quality/quality_patients',
                    'NA_reason':q[m][fid]['reason']+'; NOT_EXPORTED_AS_ESTIMABLE_PATIENT_EFFECT'})
    assert len({(r['gene'],r['branch'],r['patient']) for r in long})==len(long)
    assert len(long)==19*(7+8+6+6+6+6+5+5)
    write_csv('fixed19_patient_effects_long.csv',long)
    # Reconcile stored per-patient direction counts, without re-estimating effects.
    for w in wide:
        for branch,nkey,skey in [('GSE253903_primary7','discovery_patient_delta_valid_n','discovery_patient_delta_same_sign_n'),('GSE246315_primary8','external_patient_valid','external_patient_same_original')]:
            vals=[r['delta_log2CPM'] for r in long if r['gene']==w['gene'] and r['branch']==branch]
            usable=[v for v in vals if num(v) is not None]
            # For external low-expression genes, descriptive per-patient values may exist
            # even when inferential effect is unavailable; do not silently infer eligibility.
            if branch.endswith('primary8') and w['external_reason']!='EVALUABLE': continue
            assert len(usable)==int(w[nkey]),(w['gene'],branch,'n')
            assert sum(sign(v)==sign(w['discovery_logFC']) for v in usable)==int(w[skey]),(w['gene'],branch,'sign')
    overlaps=[r['gene'] for r in wide if r['Jin_UP32_canonical_membership']]
    summary={
        'task':TASK,'scope':'EXISTING_RESULTS_SYNTHESIS_NO_NEW_MODEL',
        'n_fixed19':len(wide),'discovery_tested':853,'discovery_FDR05':len(sig33),
        'external_evaluable':sum(r['external_reason']=='EVALUABLE' for r in wide),
        'external_FDR05':[r['gene'] for r in wide if num(r['external_P8_FDR_fixed853']) is not None and num(r['external_P8_FDR_fixed853'])<.05],
        'local_U_FDR05':[r['gene'] for r in wide if num(r['local_U6_U_FDR'])<.05],
        'Q2_evaluable':sum(r['Q2_6_reason']=='EVALUABLE' for r in wide),
        'Q2_FDR05':[r['gene'] for r in wide if num(r['Q2_6_FDR_fixed853']) is not None and num(r['Q2_6_FDR_fixed853'])<.05],
        'Q2_direction_reversed':[r['gene'] for r in wide if num(r['Q2_6_logFC']) is not None and sign(r['Q2_6_logFC'])!=sign(r['discovery_logFC'])],
        'Q2_NA':[r['gene'] for r in wide if r['Q2_6_reason']!='EVALUABLE'],
        'UP32_overlap':overlaps,'UP32_source_records':250,'UP32_resolved_unique':len(up),
        'patient_table_rows':len(long),'explicit_missing_quality_patient_rows':sum('NOT_EXPORTED' in r.get('NA_reason','') for r in long),'python':sys.version,
        'new_DE_or_GSEA_or_clinical_test':False,'new_expression_read':False,
        'independent_biological_validation_created_by_this_join':False,
        'created_utc':datetime.now(timezone.utc).isoformat(),
    }
    assert len(overlaps)==4
    assert all(r['external_same_direction_magnitude_ratio']=='NA' or 0<float(r['external_same_direction_magnitude_ratio'])<1 for r in wide)
    after=[dict(source_key=k,**v,post_sha256=sha(FILES[k]),unchanged=sha(FILES[k])==v['sha256']) for k,v in before.items()]
    assert all(r['unchanged'] for r in after)
    write_csv('source_manifest_pre_post.csv',after)
    (OUT/'reconciliation_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    md=['# 固定19基因：完整证据表','',
        '这是既有数值的逐基因整合，不是新差异分析。所有log2FC均为候选减各分支既定参照；不同分支不是同一个估计总体。表中FDR沿用各冻结检验家族，不重新按19基因校正。逐患者差值是描述性logCPM差值，不等同于模型log2FC。','',
        '## 1. 原发现与外部配对复现','',
        '|基因|原log2FC|原FDR|原患者同向|外部log2FC|外部FDR853|外部患者同向|外部/原绝对效应比|',
        '|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in wide:
        ep='NA（低表达）' if r['external_reason']!='EVALUABLE' else f"{r['external_patient_same_original']}/8"
        md.append(f"|{r['gene']}|{fmt(r['discovery_logFC'])}|{fmt(r['discovery_FDR'])}|{r['discovery_patient_delta_same_sign_n']}/7|{fmt(r['external_P8_logFC'])}|{fmt(r['external_P8_FDR_fixed853'])}|{ep}|{fmt(r['external_same_direction_magnitude_ratio'])}|")
    md+=['','效应比是log2FC绝对值的比，不是功能保留率，也不是经技术因素解释的比例。17/17同向但均减弱；XCL1/XCL2不可检验不填零。','',
        '## 2. 本地参照替换与外部质量分支','',
        '|基因|同6人旧C+U log2FC|同6人U log2FC / FDR|原深度S1 log2FC / FDR|外部Q2 log2FC / FDR|外部Q3 log2FC / FDR|',
        '|---|---:|---:|---:|---:|---:|']
    for r in wide:
        md.append('|'+ '|'.join([r['gene'],fmt(r['local_U6_old_six_logFC']),fmt(r['local_U6_U_logFC'])+' / '+fmt(r['local_U6_U_FDR']),fmt(r['discovery_S1_logFC'])+' / '+fmt(r['discovery_S1_FDR']),fmt(r['Q2_6_logFC'])+' / '+fmt(r['Q2_6_FDR_fixed853']),fmt(r['Q3_5_logFC'])+' / '+fmt(r['Q3_5_FDR_fixed853'])])+'|')
    md+=['','U是既有未定参照层，不是认证纯naive/Tcm或普通记忆。本地U深度模型未运行。Q2/Q3是同一外部队列重叠患者子集；Q2为6人，Q3为5人，不计为新增独立验证。Q2主掩码使XCL1/XCL2/ITM2C/CCL4不可评价；Q3继承该掩码。完整dropflag、LOO及原始精度见CSV。','',
        '## 3. 功能语境与已发表UP-32重叠','',
        '|基因|一般功能语境（非功能实测）|作者UP-32成员|解释限制|','|---|---|---|---|']
    for r in wide: md.append(f"|{r['gene']}|{r['functional_context_annotation_not_test']}|{'是' if r['Jin_UP32_canonical_membership'] else '否'}|{r['interpretation']}|")
    md+=['','UP-32比较来自作者已下载的250记录及已冻结的246唯一映射表，仅做名单交集，无富集P值。4项重叠是RUNX3、CD247、GZMA、CST7。模块成员身份不赋予每个基因临床效应方向；其余15项未在这份模块名单中，也不等于新基因/新机制。','',
         '## 来源与核验','',
         '- [完整全精度整合CSV](fixed19_evidence_full.csv)：全部19项、原S1/LOO、外部8人/U7/深度、Q2/Q3及dropflag、冠脉语境、血液竞争参照注释。',
         '- [逐患者差值](fixed19_patient_effects_long.csv)：各分支与患者键分别保留，不合并为新的独立样本。',
         '- [来源及前后校验](source_manifest_pre_post.csv)：当前读取文件路径、字节数和SHA256。',
         '- [33项FDR结果背景](discovery_FDR33_context.csv)：不把19效应量子集说成全部显著结果。',
         '- [已有Hallmark证据](existing_Hallmark_evidence.csv)：复用853背景结果，不对19重做富集。',
         '- 数值行拼接与患者方向核对通过；没有重新读取表达、评分、拟合或统计检验。']
    (OUT/'fixed19_evidence_readable.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__': main()
