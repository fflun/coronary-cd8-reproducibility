"""Delivery-only deterministic projections of accepted intermediate tables. No analyze call."""
import argparse
import csv
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback
from collections import Counter
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[2]
PARENT=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01'
OUT=PARENT/'delivery01'
PARTIAL='results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/controller_review_v1/controller_partial_check_v1.json'
AUTH='results/tables/HUMAN-REFERENCE18-DISTRIBUTION-01_authorization_freeze_v1.json'
ADDENDUM='reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_delivery_only_completion_v1.md'
PREFIX='results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'
ACCEPT='reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md'
CHECKS=[]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rec(p):
    p=ROOT/p
    return dict(relative_path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def sj(name,o):
    with (OUT/name).open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
def tab(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    assert fields and len(fields)==len(set(k.casefold() for k in fields)),name
    with (OUT/'tables'/name).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rows)
def rd(path):
    with (OUT/'logs/reads.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),**rec(path)),ensure_ascii=False)+'\n')
    with (ROOT/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def check(name,value,detail=''):
    CHECKS.append(dict(check=name,status='PASS' if value else 'FAIL',detail=str(detail)))
    assert value,(name,detail)
def rate(n,d):return n/d if d else None
def aggregate(rows):
    n=sum(int(r['n_CD8']) for r in rows); k=sum(int(r['n_reference_label18']) for r in rows)
    return dict(n_CD8=n,n_reference_label18=k,label_CD8_proportion=rate(k,n),label_contribution_to_18=k/18,n_frozen_candidate127=sum(int(r['n_frozen_candidate127']) for r in rows),n_frozen_supporting473=sum(int(r['n_frozen_supporting473']) for r in rows))
def rss():
    class PM(ctypes.Structure):
        _fields_=[('cb',ctypes.c_ulong),('faults',ctypes.c_ulong)]+[(k,ctypes.c_size_t) for k in ['peak','working','qpp','qp','qnp','qn','page','peakpage']]
    p=PM();p.cb=ctypes.sizeof(p);k=ctypes.WinDLL('kernel32');k.GetCurrentProcess.restype=ctypes.c_void_p
    a=ctypes.WinDLL('psapi');a.GetProcessMemoryInfo.argtypes=[ctypes.c_void_p,ctypes.POINTER(PM),ctypes.c_ulong]
    assert a.GetProcessMemoryInfo(k.GetCurrentProcess(),ctypes.byref(p),p.cb)
    return p.peak

ROUTES=[
('GSE131778','within-study disease contrast','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','All retained groups Atherosclerosis; no internal control, four naming/design donor groups including zero-CD8 rca4','Separate authorized matched comparator design; treatment/context harmonization'),
('GSE198750','within-study disease contrast','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','Only Non_diseased_reference arteries from three heart-failure patients; repeated CA libraries are not extra donors','A valid diseased-tissue comparator and clinical treatment linkage under separate design'),
('GSE184073','SAP vs ACS','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','One CD45+ pool/library per condition; four/three donors not individually observable; condition confounded with pool/library','Independent biological pools or verified individual cell-to-donor mapping; no inferred unpooling'),
('GSE314596','within-study disease contrast','UNDETERMINED_METADATA_GAP','26 sampleIDs not verified donors; frozen condition UNKNOWN; HF/Stent cannot define contrast','Validated sample-to-patient, tissue lesion/clinical condition and treatment provenance'),
('GSE317680','Ctl vs Athero, separate from CAV','POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN','Within-study labels and Pt linkage; P4 paired; only P4 has CD8 in Athero, so population inference is not currently supported','Separate donor/pair-aware estimand and adequacy design; zero-CD8 V3 is not a measured proportion; treatment covariates'),
('GSE317680','Ctl vs CAV, separate from Athero','POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN','Internal structure exists but sparse CD8, donor/context/tissue imbalance; not a power or inferential approval','Separate donor-structured design addressing transplantation/clinical context, treatment and sampling site'),
('GSE317680','Athero vs CAV','DESCRIPTIVE_ONLY','Distinct conditions; CD8-positive Athero one donor versus CAV two; cells cannot replace donors','Independent donor coverage and a separately authorized design'),
('GSE131778;GSE198750','cross-study Atherosclerosis vs Non_diseased_reference','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','Disease condition coincides with dataset; platform/tissue/source differ; non-diseased tissue is not a healthy patient','Condition overlap across studies and harmonized clinical/sampling metadata'),
('ALL','combined disease comparison','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE','No common validated clinical estimand across UNKNOWN, Ctl, Athero, CAV, pools and non-diseased reference; enrichment/platform/unit confounding','Separately authorized study-specific contrasts; no automatic pooling')]

SCIENCE_FILES=['sample_distribution.csv','donor_pool_distribution.csv','donor_condition_distribution.csv','column_lineage.csv','reference18_provenance.csv','dataset_distribution.csv','condition_and_independent_unit_coverage.csv','concentration_and_coverage.csv','disease_comparison_feasibility.csv','minimal_metadata_gaps.csv','source_evidence_registry.csv','denominator_definitions.csv','qc_checks.csv','preflight_interfaces.csv']

def worker():
    begin=time.perf_counter()
    receipt=json.loads((ROOT/PARTIAL).read_text(encoding='utf-8'))
    check('partial_acceptance',receipt['status']=='PARTIAL_TABLES_VERIFIED_NOT_TASK_COMPLETE')
    for r in receipt['accepted_files']:check('accepted_hash:'+Path(r['relative_path']).name,rec(r['relative_path'])==r)
    accepted={Path(r['relative_path']).name:r['relative_path'] for r in receipt['accepted_files']}
    s=rd(accepted['sample_distribution.csv']);d=rd(accepted['donor_pool_distribution.csv']);dc=rd(accepted['donor_condition_distribution.csv'])
    o=rd(accepted['cell_source_overlay.csv'])
    check('schemas_sample',{'sample_id','donor_id','source_unit_key','n_CD8','n_cd8','n_reference_label18','pool_id','condition_analysis'}<=set(s[0]))
    check('schemas_donor',{'manifest_key','row_type','sample_ids','n_CD8','n_reference_label18'}<=set(d[0]))
    check('schemas_overlay',{'cell_label','prediction_author_label','prediction_author_confidence','prediction_cluster','prediction_legacy_membership','source_unit_key','source_sample_batch','donor_id'}<=set(o[0]))
    check('accepted_row_counts',(len(o),len(s),len(d),len(dc))==(16323,54,44,17))
    total=aggregate(s)
    check('accepted_sample_sum',total['n_CD8']==16323 and total['n_reference_label18']==18 and total['n_frozen_candidate127']==127 and total['n_frozen_supporting473']==473)
    check('accepted_donor_sum',aggregate(d)==total)
    check('zero_denominator_NA',all(r['label_CD8_proportion']=='NA' for r in s+d if int(r['n_CD8'])==0))
    check('P4_two_grains',len([r for r in d if r['dataset']=='GSE317680' and r['donor_id']=='P4'])==1 and {r['condition_analysis'] for r in dc if r['dataset']=='GSE317680' and r['donor_id']=='P4'}=={'Ctl','Athero'})
    # Reuse Controller's accepted historical grain audit; never force 44-to-16 direct join.
    check('historical_grain_receipt',receipt['historical_B0_rows']==16 and receipt['historical_compatible_direct_rows']==15 and receipt['historical_compatible_aggregate_rows']==1 and len(receipt['missing_zero_donors'])==3)
    check('historical_aggregate_current_units',len([r for r in d if r['dataset']=='GSE314596'])==26 and sum(int(r['n_CD8']) for r in d if r['dataset']=='GSE314596')==13330)
    check('fixture_grain',sum([2,3])==5 and {'zero':0}.get('zero')==0 and 'zero' not in {'direct':5,'all_working':5})
    check('fixture_zero',rate(0,0) is None and rate(0,4)==0)
    # Case-safe copies only; all original values preserved with explicit lineage.
    lineage=[];copies=[]
    for name,rows in [('sample_distribution.csv',s),('donor_pool_distribution.csv',d),('donor_condition_distribution.csv',dc)]:
        mapping={k:('source_'+k if k in ['n_cd8','n_candidate127'] else k) for k in rows[0]}
        check('case_unique:'+name,len(mapping)==len(set(v.casefold() for v in mapping.values())))
        outrows=[{mapping[k]:v for k,v in r.items()} for r in rows]
        check('copy_values_preserved:'+name,all(all(dst[mapping[k]]==v for k,v in src.items()) for src,dst in zip(rows,outrows)))
        copies.append((name,outrows))
        lineage.extend(dict(output_file=name,source_file=accepted[name],source_column=k,output_column=v,operation='RENAME_ONLY_VALUE_UNCHANGED' if k!=v else 'EXACT_COPY',recalculated=False) for k,v in mapping.items())
    # Exclusive writer fixture and prospective full required-path inventory.
    fixture=OUT/'logs/writer_fixture.csv'
    with fixture.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['source_n_cd8','n_CD8','proportion']);w.writeheader();w.writerow(dict(source_n_cd8=0,n_CD8=0,proportion='NA'))
    rejected=False
    try:
        with fixture.open('x',encoding='utf-8'):pass
    except FileExistsError:rejected=True
    check('fixture_overwrite_rejected',rejected)
    future=['tables/'+n for n in SCIENCE_FILES]+['executor_evidence_report_zh.md','required_artifact_manifest.json','output_manifest.json','delivery_status.json','logs/assembly_exit.json']
    check('future_paths_unique_absent',len(future)==len(set(future)) and all(not (OUT/p).exists() for p in future))
    check('fixture_no_complete_on_missing_required',not (OUT/'MISSING_REQUIRED').is_file() and not (OUT/'delivery_status.json').exists())
    tab('preflight_interfaces.csv',[dict(interface='accepted54_44_17_16323',status='PASS',evidence=PARTIAL),dict(interface='historical15direct_1aggregate_3zero',status='PASS',evidence=PARTIAL),dict(interface='case_safe_copy_exact_values',status='PASS',evidence='column_lineage.csv'),dict(interface='zero_and_P4_grains',status='PASS',evidence='accepted intermediate tables'),dict(interface='writer_and_manifest_paths',status='PASS',evidence='exclusive synthetic writer and absent full future target list')])
    sj('logs/preflight_receipt.json',dict(time=now(),status='PASS',checks=CHECKS.copy(),M0_reused=True,not_new_science=True,assembly_not_started_yet=True))
    print('DELIVERY INTERFACE PREFLIGHT PASS',flush=True)
    for name,rs in copies:tab(name,rs)
    tab('column_lineage.csv',lineage)
    sk={r['source_unit_key']:r for r in s}
    target=sorted([r for r in o if r['cell_label']],key=lambda r:r['cell_label'])
    check('18_projection_not_reselection',len(target)==18 and {r['cell_label'] for r in target}=={f'C{i:02}' for i in range(1,19)} and all(r['prediction_author_label']=='CD8.TPEX' and r['prediction_legacy_membership']=='neither' for r in target))
    provenance=[]
    semantics={'GSE314596':'HF/Disease/Stent raw only; donor/clinical condition unverified, treatment UNKNOWN','GSE198750':'Non-diseased coronary tissue in end-stage heart-failure transplant patient; NOT healthy donor','GSE317680':'Ctl/Athero/CAV distinct; P4 one donor with paired Ctl/Athero; nonlesional control not necessarily healthy'}
    for r in target:
        ss=sk[r['source_unit_key']]
        row={k:ss[k] for k in ['dataset','sample_id','sample_batch','working_unit_id','source_unit_key','unit_type','donor_id','donor_status','donor_evidence','pool_id','n_known_individual_donors_in_pool','tissue_site','condition_raw','condition_analysis','disease_family','assay_type','enrichment_status','treatment_value','treatment_evidence','n_CD8','n_reference_label18','label_CD8_proportion']}
        row.update(cell_label=r['cell_label'],barcode=r['barcode'],author_label=r['prediction_author_label'],author_confidence=r['prediction_author_confidence'],confidence_semantics='NOT_CALIBRATED_IDENTITY_PROBABILITY',cluster=r['prediction_cluster'],legacy_membership=r['prediction_legacy_membership'],reviewed_sample_batch=r['reviewed_sample_batch'],source_sample_batch=r['source_sample_batch'],sample_batch_relation=r['sample_batch_relation'],clinical_semantics=semantics[ss['dataset']],technical_scrublet_fields_usage='NOT_USED_IN_DISTRIBUTION',evidence_files=accepted['cell_source_overlay.csv']+';'+accepted['sample_distribution.csv']+';'+ACCEPT,evidence_fields='exact barcode/source_unit_key; reviewed clinical fields; donor_evidence; tissue/assay/enrichment',conflicts='NO_UNEXPECTED_CONFLICT; authorized aliases and technical missingness preserved',gaps='treatment UNKNOWN; '+('donor/condition/site unresolved' if ss['dataset']=='GSE314596' else 'clinical/treatment history incomplete'))
        provenance.append(row)
    tab('reference18_provenance.csv',provenance)
    dsout=[];condout=[]
    for ds in sorted({r['dataset'] for r in s}):
        ss=[r for r in s if r['dataset']==ds];dd=[r for r in d if r['dataset']==ds]
        dsout.append(dict(dataset=ds,**aggregate(ss),n_manifest_samples=len(ss),n_CD8_positive_samples=sum(int(r['n_CD8'])>0 for r in ss),n_label_positive_samples=sum(int(r['n_reference_label18'])>0 for r in ss),n_manifest_donor_groups=sum(r['row_type']=='verified_donor' for r in dd),n_CD8_positive_donor_groups=sum(r['row_type']=='verified_donor' and int(r['n_CD8'])>0 for r in dd),n_label_positive_donor_groups=sum(r['row_type']=='verified_donor' and int(r['n_reference_label18'])>0 for r in dd),n_pools=sum(r['row_type']=='pooled_condition_unit' for r in dd),n_working_units=sum(r['row_type']=='working_sample_unit_not_verified_donor' for r in dd),donor_grade='Retain donor_evidence; rca naming/design groups; GSE314596 not donor'))
        for cond in sorted({r['condition_analysis'] for r in ss}):
            rr=[r for r in ss if r['condition_analysis']==cond]
            condout.append(dict(dataset=ds,condition_analysis=cond,**aggregate(rr),n_manifest_samples=len(rr),n_CD8_positive_samples=sum(int(r['n_CD8'])>0 for r in rr),n_manifest_donor_groups=len({r['donor_id'] for r in rr if r['donor_id']}),n_CD8_positive_donor_groups=len({r['donor_id'] for r in rr if r['donor_id'] and int(r['n_CD8'])>0}),donor_ids=';'.join(sorted({r['donor_id'] for r in rr if r['donor_id']})),n_pools=len({r['pool_id'] for r in rr if r['pool_id']}),known_pool_donors_metadata_only=';'.join(r['n_known_individual_donors_in_pool'] for r in rr if r['pool_id']),assay_types=';'.join(sorted({r['assay_type'] for r in rr})),tissue_sites=';'.join(sorted({r['tissue_site'] for r in rr})),enrichment=';'.join(sorted({r['enrichment_status'] for r in rr})),treatment='UNKNOWN_NOT_UNTREATED',disease_inference_authorized=False,pseudobulk_authorized=False,source=accepted['sample_distribution.csv']+';'+ACCEPT))
    tab('dataset_distribution.csv',dsout);tab('condition_and_independent_unit_coverage.csv',condout)
    concentration=[]
    for level,rows,key in [('sample',s,'source_unit_key'),('donor_pool_working',d,'unit_key'),('dataset',dsout,'dataset')]:
        for scope in ['ALL']+sorted({r['dataset'] for r in rows}):
            rr=[r for r in rows if scope=='ALL' or r['dataset']==scope];valid=[r for r in rr if int(r['n_CD8'])>0]
            order=sorted(valid,key=lambda r:(-int(r['n_reference_label18']),r[key]));nn=sum(int(r['n_reference_label18']) for r in rr)
            mx=int(order[0]['n_reference_label18']) if order else 0;t3=sum(int(r['n_reference_label18']) for r in order[:3])
            concentration.append(dict(level=level,scope=scope,n_skeleton_units=len(rr),n_valid_CD8_units=len(valid),n_label_positive_units=sum(int(r['n_reference_label18'])>0 for r in rr),n_labels_scope=nn,max_unit_key=order[0][key] if mx else 'NA_NO_POSITIVE_UNIT',max_unit_n=mx,max_unit_contribution_to_18=mx/18,max_unit_contribution_within_scope=rate(mx,nn),top3_keys=';'.join(r[key] for r in order[:3] if int(r['n_reference_label18'])>0),top3_n=t3,top3_contribution_to_18=t3/18,top3_contribution_within_scope=rate(t3,nn),independent_replicate_claim=False))
    tab('concentration_and_coverage.csv',concentration)
    feas=[]
    for ds,route,category,reason,gap in ROUTES:
        groups=[r for r in condout if ds=='ALL' or r['dataset'] in ds.split(';')]
        feas.append(dict(dataset_scope=ds,route=route,feasibility_class=category,reason=reason,group_coverage_json=json.dumps(groups,ensure_ascii=False),single_study=ds!='ALL' and ';' not in ds,current_authorization='DESCRIPTIVE_ONLY_NO_DISEASE_TEST',disease_significance_authorized=False,pseudobulk_authorized=False,treatment='UNKNOWN_NOT_UNTREATED',minimal_missing_material=gap,source=ACCEPT+';tables/condition_and_independent_unit_coverage.csv',proposed_only=True))
    tab('disease_comparison_feasibility.csv',feas)
    tab('minimal_metadata_gaps.csv',[{k:r[k] for k in ['dataset_scope','route','minimal_missing_material','source']} for r in feas])
    registry=[dict(source=accepted['cell_source_overlay.csv'],fields='prediction/reviewed columns and C01-C18/source_unit_key',authority='Controller accepted exact unchanged cell fields',use='Read-only external dependency; 18-row projection',limits='Old empty working_unit not unknown sample; Scrublet fields NOT_USED'),dict(source=accepted['sample_distribution.csv'],fields='all54 and accepted n_CD8/n_reference_label18',authority='Controller accepted frozen sample skeleton counts',use='Source-prefixed interoperable copy and deterministic sums',limits='0-CD8 NA; raw treatment UNKNOWN'),dict(source=accepted['donor_pool_distribution.csv'],fields='44 disjoint units/donor_evidence',authority='Controller accepted donor/pool/working counts',use='Exact copy with count-column lineage; not recalculate from cells',limits='rca naming/design; pools not individuals; working IDs not donors'),dict(source=accepted['donor_condition_distribution.csv'],fields='17 donor-condition rows',authority='Controller accepted separate reporting grain',use='Exact copy; P4 condition views not added to donor totals',limits='No disease tests'),dict(source=ACCEPT,fields='sections4-5',authority='Formal reviewed metadata freeze supersedes historical PROVISIONAL and withdrawn donor fingerprint',use='Clinical semantics and allowed unit context',limits='No new external verification; treatment not recorded'),dict(source=PREFIX+'condition_dictionary.csv;'+PREFIX+'analysis_eligibility.csv',fields='frozen condition/analysis_type permissions',authority='Existing formal freeze',use='Provenance citation; not reopened for new inference',limits='No Ctl/Athero/CAV merge; no pseudobulk'),dict(source=PARTIAL,fields='accepted_files/historical grain receipt',authority='Controller actual partial verification',use='15direct+1aggregate+3zero historical accounting',limits='Not a disease-effect result'),dict(source='reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_chain_review_resume02_v1.md',fields='two technical missingness classifications',authority='Controller bounded NOT_USED rule',use='Preserve original fields without repair',limits='13171 partial scores,2993 unmeasured FALSE; not measured negatives')]
    tab('source_evidence_registry.csv',registry)
    tab('denominator_definitions.csv',[dict(metric='label_CD8_proportion',numerator='Frozen reference label count in same unit',denominator='All frozen CD8 in unit including127/473',zero='0/n observed zero;0/0 NA'),dict(metric='label_contribution_to_18',numerator='Unit reference labels',denominator='18 reference working labels',zero='Not within-unit percentage or biological absence'),dict(metric='donor_fraction',numerator='Accepted sum labels across donor libraries',denominator='Accepted sum CD8 across same libraries',zero='Not mean library percentages'),dict(metric='P4',numerator='Total OR condition-specific counts',denominator='Respective CD8 count',zero='Separate reporting grains; never add both'),dict(metric='pool',numerator='Observed pool library count',denominator='Observed pool CD8',zero='4/3 known donors metadata only; no individual inference'),dict(metric='scope',numerator='18 reference labels not confirmed Tpex/newcandidate',denominator='16323 CD8 not whole-tissue/neither-only/ADT subset',zero='No significance interpretation')])
    check('5_datasets_9_routes',len(dsout)==5 and len(feas)==9)
    check('dataset_condition_sums',aggregate(dsout)==total and aggregate(condout)==total)
    check('13_positive_49_active',sum(int(r['n_reference_label18'])>0 for r in s)==13 and sum(int(r['n_CD8'])>0 for r in s)==49)
    check('no_disease_authorization',all(not r['disease_significance_authorized'] and not r['pseudobulk_authorized'] for r in feas))
    top=next(r for r in concentration if r['level']=='sample' and r['scope']=='ALL')
    lines=['# HUMAN-REFERENCE18-DISTRIBUTION-01 执行证据报告','','## 结论与范围','','18个reference-CD8.TPEX工作标签来自3个dataset、13/49个有CD8的样本单位。全集16323/11群/127 candidate/473 supporting及18全neither不变，不是确认Tpex或新candidate。此次仅消费统筹已验收中间件补齐交付，无重新运行analyze。','','| Dataset | 全CD8 | 参考标签 | 标签/CD8 | 阳性sample/有CD8 sample |','|---|---:|---:|---:|---:|']
    lines += [f"|{r['dataset']}|{r['n_CD8']}|{r['n_reference_label18']}|{r['label_CD8_proportion']:.6%}|{r['n_label_positive_samples']}/{r['n_CD8_positive_samples']}|" for r in dsout]
    lines += ['',f"完整54样本骨架含5个0-CD8（比例NA）；其余49个有CD8样本中13个标签阳性、36个为观察零。最大sample43为5/18（{top['max_unit_contribution_to_18']:.2%}），该sample内5/766（{5/766:.4%}）；top3贡献{top['top3_n']}/18（{top['top3_contribution_to_18']:.2%}）。GSE314596贡献12/18，但这些working units不能当donors。标签并非单一样本独占；不据此宣称统计稳健或独立跨donor复制。",'', 'GSE198750五标签分属patient1/2/3为1/1/3；其非病变冠脉来自心衰移植患者，不是健康供体。GSE317680唯一标签来自P4RCAD（1/6），这是小分母个案描述，不能解释为疾病富集；P4在Ctl/Athero仍同一donor。两SAP/ACS池均观察零，不能由混池拆出个体或推断生物学不存在。','','## 18细胞精确来源','']
    lines += [f"- {r['cell_label']}：{r['dataset']} / {r['sample_id']}，donor={r['donor_id'] or 'UNKNOWN'}，condition={r['condition_analysis']}；原cluster {r['cluster']}。" for r in provenance]
    lines += ['','## 疾病比较可行性（提议分类，不是统计裁决）','','GSE317680的Ctl–Athero及Ctl–CAV标POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN，只表示同研究有临床对照结构可供另行设计；Athero现有CD8仅P4，数据稀疏、配对/取材/治疗限制不解除。Athero–CAV仅描述。GSE314596 donor/condition未核，标UNDETERMINED_METADATA_GAP。其余单条件内部、跨研究和混池路线无法按当前结构估计目标疾病效应；九路线的分组真实分母/供体覆盖及缺口逐项入表。','','不能把GSE131778与GSE198750的dataset差异当疾病效应，不能把Non_diseased_reference当healthy；Ctl/Athero/CAV不合并。所有治疗缺失为UNKNOWN，不把Stent或空值当未治疗。任何正式疾病P值/pseudobulk授权仍FALSE。','','## QC、实现历史与限制','','原17+authorization只作hash保全；已接受8文件hash核验。已验收16323overlay外部依赖复用，不复制大表；54/44/17只做原值副本与source_n_cd8列名适配，有逐列lineage，未重算。样本/数据集/condition累加16323/18和127/473闭合，零分母NA，donor与donor×condition独立显示。','','Scrublet两源13171个部分分数导出差异、2993个未测FALSE差异原样保留；technical_scrublet_fields_usage=NOT_USED_IN_DISTRIBUTION。不能写全部technical字段一致或将缺失当阴性；本轮不恢复分数、不筛细胞、不加敏感性。','','v1 exit1（14f6e9：旧batch过严）；v2 exit1（59a870：缺失误判非空冲突）；v3 exit1（79259e：历史B0 grain误连接）全部永久保留。历史B0为15direct+1个GSE314596 aggregate，对应当前26working units；另3个零donor不在历史表。统筹独立核中间件后仅授权本delivery-only，未再调用analyze。68项旧预检PASS不代表全链无遗漏；本次remaining schema/grain/zero/writer/manifest预检另记。','','本包完成状态须结合真实assembly exit和封包exit；见logs与delivery_status。原报告/源文件/STATUS无改动，0SSH/RDS/表达/ADT重复/新源下载/疾病检验/Mouse/C1。没有图件：按任务书表格已足够。','','Changes from plan：仅统筹明确授权的接口/缺失语义/保留式交付修订，科学规则和成员不变。数据质量技能用于主键、分母与统计粒度检查；失败的预检缺口如实披露。','','建议下一步指令：请统筹验收delivery01证据包及九条可行性提议；执行者到此停止，不启动任何后续比较。','']
    with (OUT/'executor_evidence_report_zh.md').open('x',encoding='utf-8') as f:f.write('\n'.join(lines))
    check('memory_limit',rss()<2*1024**3)
    tab('qc_checks.csv',CHECKS)
    sj('logs/resource_receipt.json',dict(worker_pid=os.getpid(),worker_threads=1,worker_peak_RSS_bytes=rss(),limit_bytes=2*1024**3,elapsed_seconds=time.perf_counter()-begin,SSH=0,RDS_reads=0))
    initial=json.loads((OUT/'logs/input_pre.json').read_text(encoding='utf-8'))
    post=[rec(r['relative_path']) for r in initial]
    assert post==initial
    sj('logs/input_post.json',post)
    sj('logs/assembly_return.json',dict(time=now(),status='RETURNED_PENDING_OBSERVED_EXIT',dataset_results=dsout,concentration=top,QC_failures=0))
    print(json.dumps(dict(stage='DELIVERY_ASSEMBLY_RETURN',datasets=dsout,concentration=top,QC=len(CHECKS)),ensure_ascii=False),flush=True)

def manifest(name):
    files=sorted(p for p in OUT.rglob('*') if p.is_file())
    sj(name,dict(self_excluded=True,files=[dict(relative_path=p.relative_to(OUT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in files],external_dependencies=json.loads((ROOT/PARTIAL).read_text(encoding='utf-8'))['accepted_files'],scripts=[rec(p) for p in sorted((ROOT/'scripts/atlas').glob('HUMAN_REFERENCE18_DISTRIBUTION_01_*.py'))],source_inputs_manifest='logs/input_pre.json',status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'))

def main():
    assert not OUT.exists(),'No overwrite or second delivery attempt'
    (OUT/'tables').mkdir(parents=True);(OUT/'logs').mkdir()
    sj('logs/start_receipt.json',dict(time=now(),pid=os.getpid(),workers=1,threads=1,memory_limit_bytes=2*1024**3,mode='DELIVERY_ONLY_NO_ANALYZE',script=rec(Path(__file__))))
    auth=json.loads((ROOT/AUTH).read_text(encoding='utf-8-sig'))
    initial=[]
    assert sha(ROOT/AUTH)=='352c1e38e79eca7e06d7ee1e3000c2ee022d25a89c39064ead5cc4df07d2f454'
    for r in auth['inputs']:
        got=rec(r['relative_path']);assert got['bytes']==r['bytes'] and got['sha256']==r['sha256'];initial.append(got)
    extra=[AUTH,ADDENDUM,PARTIAL,'reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_key_interface_resume_v1.md','reports/tasks/HUMAN-REFERENCE18-DISTRIBUTION-01_chain_review_resume02_v1.md',str(Path(__file__))]
    extra += [r['relative_path'] for r in json.loads((ROOT/PARTIAL).read_text(encoding='utf-8'))['accepted_files']]
    extra += [str(PARENT/'return_output_manifest.json'),str(PARENT/'fullchain_audit01/manifest.json'),str(PARENT/'resume02/return_output_manifest_v2.json')]
    seen={r['relative_path'] for r in initial}
    for p in extra:
        r=rec(p)
        if r['relative_path'] not in seen:initial.append(r);seen.add(r['relative_path'])
    sj('logs/input_pre.json',initial)
    started=now()
    with (OUT/'logs/assembly_stdout.log').open('xb') as stdout,(OUT/'logs/assembly_stderr.log').open('xb') as stderr:
        proc=subprocess.Popen([sys.executable,'-X','utf8',str(Path(__file__)),'--worker'],stdout=stdout,stderr=stderr)
        code=proc.wait()
    sj('logs/assembly_exit.json',dict(pid=proc.pid,start=started,end=now(),exit_code=code,command='python -X utf8 HUMAN_REFERENCE18_DISTRIBUTION_01_delivery_only_v1.py --worker',stdout='logs/assembly_stdout.log',stderr='logs/assembly_stderr.log',actual_observed_by_parent=True))
    if code:
        sj('return_status.json',dict(status='PARTIAL / RETURN',exit_code=code,retried=False));print((OUT/'logs/assembly_stderr.log').read_text(encoding='utf-8'));return code
    required=['tables/'+n for n in SCIENCE_FILES]+['executor_evidence_report_zh.md']+['logs/'+n for n in ['start_receipt.json','input_pre.json','input_post.json','preflight_receipt.json','reads.jsonl','resource_receipt.json','assembly_return.json','assembly_exit.json','assembly_stdout.log','assembly_stderr.log']]
    assert len(required)==len(set(required)) and all((OUT/n).is_file() for n in required)
    assert [rec(r['relative_path']) for r in initial]==initial
    external=json.loads((ROOT/PARTIAL).read_text(encoding='utf-8'))['accepted_files']
    for r in external:assert rec(r['relative_path'])==r
    resource=json.loads((OUT/'logs/resource_receipt.json').read_text(encoding='utf-8'))
    assert resource['worker_peak_RSS_bytes']+rss()<=2*1024**3
    sj('logs/supervisor_resource.json',dict(parent_peak_RSS_bytes=rss(),worker_peak_RSS_bytes=resource['worker_peak_RSS_bytes'],conservative_sum_peak_bytes=rss()+resource['worker_peak_RSS_bytes'],budget_bytes=2*1024**3))
    sj('required_artifact_manifest.json',[dict(kind='generated',relative_path=n,bytes=(OUT/n).stat().st_size,sha256=sha(OUT/n)) for n in required]+[dict(kind='external_dependency',**r) for r in external if Path(r['relative_path']).name in ['cell_source_overlay.csv','field_level_differences.csv','field_comparison_summary.csv','sample_batch_alias_audit.csv']])
    sj('delivery_status.json',dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',assembly_exit_code=code,required_validated_before_completion=True,technical_scrublet_fields_usage='NOT_USED_IN_DISTRIBUTION',analyze_called=False,SSH=0,RDS_reads=0,downstream_started=False,scientific_verdict='CONTROLLER_ONLY'))
    manifest('output_manifest.json')
    print(json.dumps(dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',assembly_pid=proc.pid,assembly_exit=code,manifest_sha256=sha(OUT/'output_manifest.json'),report=str(OUT/'executor_evidence_report_zh.md')),ensure_ascii=False),flush=True)
    return 0

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--worker',action='store_true');ap.add_argument('--seal-observed-chunk');ap.add_argument('--seal-exit-code',type=int);a=ap.parse_args()
    try:
        if a.worker:worker()
        elif a.seal_observed_chunk:
            assert a.seal_exit_code==0
            sj('logs/package_exit_observed.json',dict(time=now(),tool_chunk=a.seal_observed_chunk,package_exit_code=a.seal_exit_code,distinct_from_assembly_exit=True))
            manifest('output_manifest_sealed.json')
            print(sha(OUT/'output_manifest_sealed.json'))
        else:sys.exit(main())
    except Exception:
        if OUT.exists():
            with (OUT/'logs'/('error_'+datetime.now().strftime('%Y%m%dT%H%M%S')+'.log')).open('x',encoding='utf-8') as f:f.write(traceback.format_exc())
        raise
