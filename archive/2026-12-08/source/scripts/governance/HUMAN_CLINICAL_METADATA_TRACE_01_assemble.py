"""Assemble proposed clinical sidecars from bounded saved sources; never fetch or analyze expression."""
import csv
import ctypes
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import traceback
from collections import defaultdict,Counter
from HUMAN_CLINICAL_METADATA_TRACE_01_executor import ROOT,RUN,FREEZE,save,record,sha,now,csvread

BASE=ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/tables'
PREFIX='results/tables/atlas_CD8_metadata_gate01_reviewed_v1_'
REPORT=ROOT/'reports/HUMAN-CLINICAL-METADATA-TRACE-01_executor_evidence.md'
MANIFEST=ROOT/'results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json'
QC=[]
TABLES=['source_registry.csv','source_access_log.csv','clinical_field_evidence.csv','sample_clinical_sidecar.csv','GSE314596_26_sample_reconciliation.csv','sample_distribution_clinical_overlay.csv','reference18_clinical_provenance.csv','clinical_grouping_descriptive.csv','comparison_feasibility.csv','unresolved_and_conflicts.csv','qc_checks.csv','input_integrity_pre_post.csv']
def table(name,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r));assert cols and len(cols)==len({k.casefold() for k in cols})
    with (RUN/'tables'/name).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rows)
def ck(name,ok,detail=''):
    QC.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=str(detail)));assert ok,(name,detail)
def ratio(n,d):return n/d if d else None
def peak_rss():
    class PM(ctypes.Structure):
        _fields_=[('cb',ctypes.c_ulong),('faults',ctypes.c_ulong)]+[(k,ctypes.c_size_t) for k in ['peak','working','qpp','qp','qnp','qn','page','peakpage']]
    p=PM();p.cb=ctypes.sizeof(p);k=ctypes.WinDLL('kernel32');k.GetCurrentProcess.restype=ctypes.c_void_p
    a=ctypes.WinDLL('psapi');a.GetProcessMemoryInfo.argtypes=[ctypes.c_void_p,ctypes.POINTER(PM),ctypes.c_ulong]
    assert a.GetProcessMemoryInfo(k.GetCurrentProcess(),ctypes.byref(p),p.cb)
    return p.peak
def gsm_parse():
    rows=[];cur=None
    for line_no,line in enumerate((RUN/'sources/S02.payload').read_text(encoding='utf-8').splitlines(),1):
        if line.startswith('^SAMPLE = '):
            cur=dict(accession=line.split(' = ',1)[1],start_line=line_no,fields=defaultdict(list));rows.append(cur)
        elif cur and ' = ' in line:
            k,v=line.split(' = ',1);cur['fields'][k].append((line_no,v))
    parsed=[]
    for r in rows:
        title=r['fields']['!Sample_title'][0]
        m=re.fullmatch(r'CITE-seq, (.+), (ADT|GEX)',title[1]);assert m,title
        parsed.append(dict(accession=r['accession'],sample_id=m[1],layer=m[2],title_line=title[0],tissue=r['fields']['!Sample_source_name_ch1'][0][1],tissue_line=r['fields']['!Sample_source_name_ch1'][0][0],instrument=r['fields']['!Sample_instrument_model'][0][1],fields=r['fields']))
    return parsed

def worker():
    start=time.perf_counter()
    save('logs/assembly_start.json',dict(time=now(),pid=os.getpid(),mode='SAVED_METADATA_ONLY',SSH=0,RDS_reads=0,network_calls=0))
    s=csvread(BASE/'sample_distribution.csv');c18=csvread(BASE/'reference18_provenance.csv')
    raw=csvread(ROOT/'results/tables/GSE314596_sample_metadata_summary.csv')
    fp=csvread(ROOT/'results/tables/GSE314596_sample_donor_fingerprint.csv')
    # Read only for provenance, not donor assignments or obsolete counts.
    legacy_map=csvread(ROOT/'results/tables/atlas_CD8_metadata_gate01_map_GSE314596.csv')
    gsm=gsm_parse();gm=defaultdict(list)
    for g in gsm:gm[g['sample_id']].append(g)
    rawi={r['sampleID']:r for r in raw};sk={r['source_unit_key']:r for r in s}
    ck('54_unique_keys',len(s)==len(sk)==54)
    ck('26_priority_keys',sum(r['dataset']=='GSE314596' for r in s)==26)
    ck('26_raw_key_closure',{r['sample_id'] for r in s if r['dataset']=='GSE314596'}==set(rawi))
    ck('58_GSM_29_sample_labels',len(gsm)==58 and len(gm)==29)
    ck('each_official_key_GEX_ADT',all({r['layer'] for r in v}=={'GEX','ADT'} and len(v)==2 for v in gm.values()))
    counts=['n_CD8','n_reference_label18','n_frozen_candidate127','n_frozen_supporting473']
    ck('frozen_totals',[sum(int(r[k]) for r in s) for k in counts]==[16323,18,127,473])
    ck('18_CID_set',len(c18)==18 and {r['cell_label'] for r in c18}=={f'C{i:02}' for i in range(1,19)} and all(r['legacy_membership']=='neither' for r in c18))
    # Metadata-only decisions precede count overlay. Never use label positivity as evidence.
    ev=[];side=[];reconciliation=[]
    def evidence(sample,field,rawval,value,grade,source,anchor,key,old='UNKNOWN',reason=''):
        ev.append(dict(sample_key=sample,field_name=field,raw_value=rawval,proposed_value=value,evidence_grade=grade,source_id=source,anchor=anchor,exact_join_key=key,reviewed_value=old,change_reason=reason,conflict_or_unreported_reason=reason if grade in ['UNRESOLVED','NOT_REPORTED','CONFLICT'] else '',proposed_only=True))
    for row in s:
        ds=row['dataset'];sid=row['sample_id'];key=row['source_unit_key']
        primary=ds=='GSE314596'
        z=dict(sample_key=key,dataset=ds,sample_id=sid,sample_batch=row['sample_batch'],unit_type=row['unit_type'],patient_id='UNKNOWN',donor_id=row['donor_id'] or 'UNKNOWN',pool_id=row['pool_id'] or 'NOT_APPLICABLE_OR_UNREPORTED',donor_evidence=row['donor_evidence'],donor_status=row['donor_status'],condition_analysis=row['condition_analysis'],condition_status='UNRESOLVED' if row['condition_analysis']=='UNKNOWN' else 'REUSED_REVIEWED',patient_diagnosis='UNKNOWN',sample_lesion='UNKNOWN',organ_context='UNKNOWN',coronary_site=row['tissue_site'],site_status='UNRESOLVED' if primary else 'REUSED_REVIEWED',treatment='UNKNOWN',treatment_status='NOT_REPORTED',collection_context='UNKNOWN',pooling_status='EXPLICIT_POOL' if row['pool_id'] else 'NOT_REPORTED',technical_replicate_relation='UNKNOWN',geo_gex_accession='UNRESOLVED',geo_adt_accession='UNRESOLVED',source_status='UNRESOLVED' if primary else 'REUSED_REVIEWED',source_scope='checked materials only',disease_test_authorized=False,pseudobulk_authorized=False,target_identity_upgraded=False,metadata_authority='PROPOSED_AWAITING_CONTROLLER')
        if ds in ['GSE198750','GSE317680']:
            z['patient_id']=row['donor_id'];z['patient_id_status']='REUSED_REVIEWED'
        else:z['patient_id_status']='UNRESOLVED' if primary or ds=='GSE131778' else 'NOT_APPLICABLE_POOLED'
        if ds=='GSE198750':z.update(patient_diagnosis='END_STAGE_HEART_FAILURE_STUDY_CONTEXT',sample_lesion='Non_diseased_reference',organ_context='transplant coronary reference; not healthy donor')
        elif ds=='GSE317680':z.update(sample_lesion=row['condition_analysis'],organ_context='preserve Ctl/Athero/CAV and P4 pairing; exact treatment unknown')
        elif ds=='GSE131778':z.update(sample_lesion='Atherosclerosis',organ_context='transplant recipient RCA study context; donor group from naming/design not explicit patient-ID')
        elif ds=='GSE184073':z.update(patient_diagnosis=row['condition_analysis'],organ_context='CD45+ enriched coronary plaque pool; individual donor assignment unavailable')
        if primary:
            rr=rawi[sid]
            ck('raw_code_vs_reviewed:'+sid,row['condition_raw']==f"HF={rr['HF']};Disease={rr['Disease']};Stent={rr['Stent']}")
            z.update(HF_raw=rr['HF'],Disease_raw=rr['Disease'],Stent_raw=rr['Stent'],HF_definition='UNRESOLVED',Disease_definition='UNRESOLVED',Stent_definition='UNRESOLVED',age_raw=rr['Age'],sex_raw=rr['Sex'],race_raw=rr['Race'],patient_diagnosis='UNKNOWN',sample_lesion='UNKNOWN',donor_id='UNKNOWN',donor_status='UNRESOLVED',organ_context='STUDY_CONTEXT_ONLY: explanted transplant hearts or DCD/DBD donor hearts; no per-sample assignment',collection_context='STUDY_CONTEXT_ONLY: LM/LAD/LCX dissection for CITE-seq; proximal LAD paragraph not an exact sample-site crosswalk')
            for field,sourcecol in [('HF_raw','HF'),('Disease_raw','Disease'),('Stent_raw','Stent'),('age_raw','Age'),('sex_raw','Sex'),('race_raw','Race')]:
                evidence(key,field,rr[sourcecol],rr[sourcecol],'CONFIRMED_EXACT_LINK' if sourcecol in ['HF','Disease','Stent'] else 'UNRESOLVED','L_RAW','sampleID='+sid+';column='+sourcecol,sid,row['condition_raw'] if sourcecol in ['HF','Disease','Stent'] else 'UNKNOWN','Raw stored value only; no clinical code interpretation or donor inference')
            for field in ['patient_id','donor_id','coronary_site','patient_diagnosis','sample_lesion','HF_definition','Disease_definition','Stent_definition','technical_replicate_relation']:
                evidence(key,field,'UNKNOWN',z.get(field,'UNKNOWN'),'UNRESOLVED','S01;S02;S03;S04','Series overall_design; GSM titles/characteristics; PMC methods; Table1 access unresolved',sid,row.get('donor_id','') if field=='donor_id' else 'UNKNOWN','No exact clinical crosswalk in accessed materials; not inferred from demographics or code patterns')
            for field in ['treatment','pooling_status']:
                evidence(key,field,'NOT_REPORTED_IN_ACCESSED_METADATA',z[field],'NOT_REPORTED','S01;S02;S03','GEO clinical fields and PMC Human specimens/isolation sections',sid,'UNKNOWN','Limited to accessed sources; unavailable Table1 may contain additional information; not untreated/unpooled assertion')
            for field in ['organ_context','collection_context']:
                evidence(key,field,'transplant or DCD/DBD; LM/LAD/LCX dissection',z[field],'STUDY_CONTEXT_ONLY','S01;S03','Series_overall_design; PMC readable lines326-330','GSE314596 study, NOT sample-specific','UNKNOWN','Cohort methods cannot assign a specific heart context/site to each ID')
            hits=gm.get(sid,[])
            if hits:
                z['source_status']='CONFIRMED_EXACT_LINK'
                for g in hits:
                    field='geo_'+g['layer'].lower()+'_accession';z[field]=g['accession']
                    evidence(key,field,g['accession'],g['accession'],'CONFIRMED_EXACT_LINK','S02',f"line {g['title_line']}: Sample_title; {g['accession']}",sid,'UNKNOWN','Exact author sample title; modality records are not separate donors or biological replicates')
                evidence(key,'tissue_general',hits[0]['tissue'],hits[0]['tissue'],'CONFIRMED_EXPLICIT','S02',f"line {hits[0]['tissue_line']}: Sample_source_name_ch1",sid,row['tissue_site'],'General human coronary tissue does not resolve artery segment')
                z['technical_replicate_relation']='GEX_ADT_MODALITY_RECORD_PAIR_NOT_INDEPENDENT_DONORS'
                evidence(key,'technical_replicate_relation',';'.join(g['accession'] for g in hits),z['technical_replicate_relation'],'CONFIRMED_EXACT_LINK','S02','Sample_title lines '+','.join(str(g['title_line']) for g in hits),sid,'UNKNOWN','Same explicit sample title with GEX/ADT modality labels; no individual donor/independent replicate claim')
            else:
                evidence(key,'geo_sample_link','NO_EXACT_SAMPLE_TITLE','UNRESOLVED','UNRESOLVED','S02','All58 GSM titles searched',sid,'UNKNOWN','sample10 absent from retrieved titles; do not relabel or drop')
            reconciliation.append(dict(sample_key=key,sample_id=sid,raw_HF=rr['HF'],raw_Disease=rr['Disease'],raw_Stent=rr['Stent'],geo_record_count=len(hits),geo_gex_accession=z['geo_gex_accession'],geo_adt_accession=z['geo_adt_accession'],patient_id='UNKNOWN',donor_id='UNKNOWN',clinical_condition='UNKNOWN',site='UNRESOLVED',treatment='UNKNOWN',source_status=z['source_status'],reported_arteries=27,official_sample_names=29,current_working_samples=26,cardinality_reconciliation='UNRESOLVED_NO_EXACT_AUTHOR_EXPLANATION',fingerprint_is_donor_evidence=False))
        else:
            z.update(HF_raw='NOT_APPLICABLE_OR_UNREPORTED',Disease_raw='NOT_APPLICABLE_OR_UNREPORTED',Stent_raw='NOT_APPLICABLE_OR_UNREPORTED',HF_definition='NOT_EVALUATED',Disease_definition='REUSED_REVIEWED_CONDITION',Stent_definition='NOT_REPORTED',age_raw='UNKNOWN',sex_raw='UNKNOWN',race_raw='UNKNOWN')
            for field in ['patient_id','donor_id','pool_id','unit_type','condition_analysis','coronary_site','patient_diagnosis','sample_lesion','organ_context']:
                val=z[field];grade='UNRESOLVED' if val=='UNKNOWN' else ('STUDY_CONTEXT_ONLY' if field in ['patient_diagnosis','organ_context'] else 'CONFIRMED_EXACT_LINK')
                evidence(key,field,val,val,grade,'L_REVIEWED','reviewed sample_manifest dataset+sample_id; donor_evidence; formal acceptance sections4-5',ds+'+'+sid,val,'REUSED_REVIEWED; original evidence grade retained: '+row['donor_evidence'])
            evidence(key,'treatment','UNKNOWN','UNKNOWN','NOT_REPORTED','L_REVIEWED','reviewed manifest lacks medication history',ds+'+'+sid,'UNKNOWN','No new official checks after source-access stop; unknown not untreated')
        side.append(z)
    ck('sidecar_54_unique',len(side)==len({r['sample_key'] for r in side})==54)
    ck('official_link_25of26',sum(r['geo_record_count']==2 for r in reconciliation)==25)
    ck('GSE314596_donor_not_guessed',all(r['donor_id']=='UNKNOWN' for r in side if r['dataset']=='GSE314596'))
    table('clinical_field_evidence.csv',ev);table('sample_clinical_sidecar.csv',side);table('GSE314596_26_sample_reconciliation.csv',reconciliation)
    bykey={r['sample_key']:r for r in side}
    overlay=[{**r,**{'clinical_'+k:v for k,v in bykey[r['source_unit_key']].items()}} for r in s]
    ck('counts_unchanged_per_sample',all(all(a[k]==b[k] for k in counts) for a,b in zip(s,overlay)))
    table('sample_distribution_clinical_overlay.csv',overlay)
    cp=[{**r,**{'clinical_'+k:v for k,v in bykey[r['source_unit_key']].items()}} for r in c18]
    table('reference18_clinical_provenance.csv',cp)
    groups=[]
    for view in ['dataset_condition_full','resolved_donor_subset','resolved_donor_condition_subset','pool_subset','unknown_working_subset']:
        buckets=defaultdict(list)
        for r in s:
            z=bykey[r['source_unit_key']]
            if view=='dataset_condition_full':key=(r['dataset'],z['condition_analysis'])
            elif view=='resolved_donor_subset':
                if z['donor_id']=='UNKNOWN':continue
                key=(r['dataset'],z['donor_id'])
            elif view=='resolved_donor_condition_subset':
                if z['donor_id']=='UNKNOWN':continue
                key=(r['dataset'],z['donor_id'],z['condition_analysis'])
            elif view=='pool_subset':
                if not r['pool_id']:continue
                key=(r['dataset'],r['pool_id'])
            else:
                if r['dataset']!='GSE314596':continue
                key=(r['dataset'],r['sample_id'])
            buckets[key].append(r)
        subset_n=sum(int(r['n_CD8']) for rr in buckets.values() for r in rr);subset_k=sum(int(r['n_reference_label18']) for rr in buckets.values() for r in rr)
        for key,rr in buckets.items():
            n=sum(int(r['n_CD8']) for r in rr);k=sum(int(r['n_reference_label18']) for r in rr)
            groups.append(dict(view=view,group_key='::'.join(key),source_sample_keys=';'.join(r['source_unit_key'] for r in rr),n_samples=len(rr),n_CD8=n,n_reference_label18=k,proportion=ratio(k,n),n_frozen_candidate127=sum(int(r['n_frozen_candidate127']) for r in rr),n_frozen_supporting473=sum(int(r['n_frozen_supporting473']) for r in rr),view_covered_CD8=subset_n,view_covered_labels=subset_k,grain='disjoint_within_view_NOT_ADDITIVE_ACROSS_VIEWS',clinical_complete_for_comparison=False if 'UNKNOWN' in key or view=='unknown_working_subset' else 'DESCRIPTIVE_ONLY',disease_test_authorized=False,pseudobulk_authorized=False,target_identity_upgraded=False))
    table('clinical_grouping_descriptive.csv',groups)
    oldf=csvread(BASE/'disease_comparison_feasibility.csv')
    mapping={'DESCRIPTIVE_ONLY':'DESCRIPTIVE_ONLY','UNDETERMINED_METADATA_GAP':'METADATA_GAP','NOT_ESTIMABLE_UNDER_CURRENT_STRUCTURE':'NO_INTERNAL_CONTRAST','POTENTIALLY_COMPARABLE_REQUIRES_SEPARATE_DESIGN':'POTENTIAL_DESIGN_REQUIRES_CONTROLLER'}
    feas=[]
    for r in oldf:
        cls=mapping[r['feasibility_class']]
        if r['dataset_scope'] in ['GSE184073','ALL','GSE131778;GSE198750']:cls='DESCRIPTIVE_ONLY' if r['dataset_scope']=='GSE184073' else 'METADATA_GAP'
        feas.append(dict(dataset_scope=r['dataset_scope'],route=r['route'],comparison_status=cls,reason=r['reason'],new_trace_impact='25 GSE source-name links but no validated clinical recoding/donor link; no change to comparative permission' if r['dataset_scope'] in ['GSE314596','ALL'] else 'REUSED_REVIEWED; no new clinical facts linked',remaining_requirement=r['minimal_missing_material'],disease_test_authorized=False,pseudobulk_authorized=False,target_identity_upgraded=False,group_counts_source='clinical_grouping_descriptive.csv; preserved original distribution',proposed_only=True))
    table('comparison_feasibility.csv',feas)
    unresolved=[{k:r[k] for k in ['sample_key','field_name','evidence_grade','source_id','anchor','change_reason']} for r in ev if r['evidence_grade'] in ['UNRESOLVED','NOT_REPORTED','CONFLICT']]
    unresolved += [dict(sample_key='GSE314596::ALL',field_name='27_vs_29_vs_26',evidence_grade='UNRESOLVED',source_id='S01;S02;L_REVIEWED',anchor='Series_summary; all GSM titles; frozen26',change_reason='No author crosswalk explains differences; GEO-only sample21/sample45/sample49/sample51 not added; current sample10 not removed'),dict(sample_key='sample20;sample48;sample37;sample47',field_name='fingerprint_inference',evidence_grade='CONFLICT',source_id='L_FINGERPRINT;L_OLD_REPORT',anchor='Age/Sex/Race/HF combinations',change_reason='Old uniqueness claim false; neither merge nor independent-donor proof follows from demographic equality')]
    table('unresolved_and_conflicts.csv',unresolved)
    access=[json.loads(l) for l in (RUN/'logs/source_access.jsonl').read_text(encoding='utf-8').splitlines()]
    access.append(dict(source_id='S01',url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314596',attempt=1,start='NOT_EXPOSED_BY_WEB_TOOL',end='NOT_EXPOSED_BY_WEB_TOOL',status='ACCESS_CHALLENGE',stage='NO_STUDY_CONTENT',tool_reference='turn49view0'))
    access.append(dict(source_id='S04',url='https://pmc.ncbi.nlm.nih.gov/articles/instance/13481335/bin/NIHMS2195233-supplement-Supplemental_Table_1.csv',attempt=2,start='NOT_EXPOSED_BY_WEB_TOOL',end='NOT_EXPOSED_BY_WEB_TOOL',status='ACCESS_CHALLENGE',stage='NO_CSV_CONTENT_NETWORK_STOP',tool_reference='turn51view0'))
    for r in access:
        if r['source_id']=='S04' and r['attempt']==1:r['payload_review']='HTML_DOWNLOAD_CHALLENGE_NOT_CSV'
    table('source_access_log.csv',access)
    registry=[]
    for source_id,label,kind,valid in [('S01','GSE314596 Series official text','geo/text',True),('S02','GSE314596 all58 GSM metadata','geo/text',True),('S03','GEO-linked Science paper PMC13481335','text/html',True),('S04','Linked Supplemental Table1 attempted','text/html NOT CSV',False)]:
        receipt=json.loads((RUN/'sources'/f'{source_id}_receipt.json').read_text(encoding='utf-8'))
        registry.append(dict(source_id=source_id,label=label,path=receipt['path'],url=receipt['url'],bytes=receipt['bytes'],sha256=receipt['sha256'],content_type=kind,scientific_payload_valid=valid,scope='primary',authority='official exact publication/GEO; S04 content unavailable',anchor='Source line/GSM field or readable PMC methods',limitations='No donor/site/code crosswalk verified; do not equate HTTP200 with valid CSV'))
    locals=[('L_REVIEWED',ROOT/(PREFIX+'sample_manifest.csv'),'authoritative reviewed mapping plus formal report; reused'),('L_RAW',ROOT/'results/tables/GSE314596_sample_metadata_summary.csv','raw field only; old n NEVER used'),('L_FINGERPRINT',ROOT/'results/tables/GSE314596_sample_donor_fingerprint.csv','raw demographic collisions; NEVER donor proof'),('L_OLD_MAP',ROOT/'results/tables/atlas_CD8_metadata_gate01_map_GSE314596.csv','superseded donor interpretation; raw clue only'),('L_OLD_REPORT',ROOT/'reports/GSE314596样本供体映射与编码核实报告.md','superseded uniqueness/27-26 inference and obsolete counts NOT USED'),('L_DISTRIBUTION',BASE/'sample_distribution.csv','accepted54 counts reused unchanged')]
    for sid,p,lim in locals:registry.append(dict(source_id=sid,label=p.name,**record(p),url='LOCAL',content_type='local metadata/report',scientific_payload_valid=True,scope='existing',authority=lim,anchor='exact dataset/sample key or named raw column',limitations=lim))
    table('source_registry.csv',registry)
    collision=defaultdict(list)
    for r in fp:collision[tuple(r[k] for k in ['Age','Sex','Race','HF'])].append(r['sampleID'])
    collision_sets={tuple(sorted(v)) for v in collision.values() if len(v)>1}
    ck('fingerprint_collision_preserved',collision_sets=={('sample20','sample48'),('sample37','sample47')})
    ck('official_only_not_added',set(gm)-set(rawi)=={'sample21','sample45','sample49','sample51'})
    ck('frozen_only_not_removed',set(rawi)-set(gm)=={'sample10'})
    ck('new_evidence_source_ids_closed',all(all(sid in {r['source_id'] for r in registry} for sid in r['source_id'].split(';')) for r in ev))
    ck('zero_CD8_still_NA',all(r['label_CD8_proportion']=='NA' for r in overlay if int(r['n_CD8'])==0))
    ck('donor_subset_coverage',all(r['view_covered_CD8']==2611 and r['view_covered_labels']==6 for r in groups if r['view'] in ['resolved_donor_subset','resolved_donor_condition_subset']))
    ck('permission_false',all(not r['disease_test_authorized'] and not r['pseudobulk_authorized'] and not r['target_identity_upgraded'] for r in side))
    initial=json.loads((RUN/'logs/assembly_input_pre.json').read_text(encoding='utf-8'))
    integrity=[]
    for r in initial:
        post=record(ROOT/r['path']);ck('input_unchanged:'+r['path'],post==r)
        integrity.append(dict(path=r['path'],pre_bytes=r['bytes'],post_bytes=post['bytes'],pre_sha256=r['sha256'],post_sha256=post['sha256'],unchanged=post==r))
    ck('worker_memory_budget',peak_rss()<=2*1024**3)
    save('logs/resource_receipt.json',dict(pid=os.getpid(),worker_peak_RSS_bytes=peak_rss(),elapsed_seconds=time.perf_counter()-start,local_workers=1,internal_threads=1,memory_limit_bytes=2*1024**3,network_calls_during_assembly=0))
    table('input_integrity_pre_post.csv',integrity);table('qc_checks.csv',QC)
    report='''# HUMAN-CLINICAL-METADATA-TRACE-01 执行证据

## 新确认事实与未解决问题

正式GEO资料确认GSE314596对应论文DOI 10.1126/science.adx1736、PMID41610194。公开PMC正文存在Supplemental Table1链接；因此旧报告“补表必为付费不可得”不能作为当前事实。但本轮两次尝试均返回下载验证/验证码HTML，未取得CSV，已停止网络，不绕验证；不能据此宣称Table1不存在。

完整58个GEX/ADT GSM metadata记录对应29个样本名，其中25个与当前26 working sample精确同名（50个modality记录）；这些是来源记录，不是独立donor或重复个体。当前sample10无精确同名GSM；GEO另外sample21/45/49/51不在冻结26中，不追加，不替换。

论文/Series所述27条冠脉、GEO29个样本名、冻结26 working IDs没有逐ID解释，仍未闭合。不能凭差值认定一个donor缺失、多段同donor或表达dropout。原sample20/48与sample37/47人口学组合确有碰撞；旧“全部唯一所以26donors”既不符合表中事实，也不是有效的身份推理。既不按碰撞合并，也不声明其独立donor。

## 临床证据边界

GSE314596全26逐字段溯源，donor/patient、精确冠脉位点、Disease/HF/Stent代码定义及患者诊断/组织病变关联仍未获得可采纳的exact crosswalk。旧raw代码原样保存，不用RNA或细胞比例反推。官方方法给出移植或DCD/DBD供心、LM/LAD/LCX分离以及另一段proximal LAD描述，只记STUDY_CONTEXT_ONLY；不静默把每个sample标为LAD、健康或无治疗。

其余四队列继承reviewed-v1：GSE131778为作者命名/设计支持的rca donor group，不伪装成明确patient-ID；GSE198750为心衰患者非病变冠脉，非healthy；GSE317680 P4跨Ctl/Athero保持同一donor；GSE184073 SAP/ACS为4/3供体混池，不能unpool。未新增临床来源检索到网络停点之后；治疗未报告仅限查过的材料，不当未治疗。

## 对18标签与原127/473的影响

只连接已冻结54样本计数；16323 CD8、18参考标签、127 candidate、473 supporting每sample原值均不动。54键、49正分母/5零分母NA、26优先样本含全部零标签单位完整。18个C-ID/barcode/全neither不变。25个官方来源链接覆盖sample10以外的25样本；sample10的参考标签保持原样而不剔除。

来源可追溯性有所增加，但没有新donor/condition许可。所有分组明确view/subset：全condition视图覆盖16323/18，resolved donor和donor×condition各覆盖2611/6，彼此不可相加；unknown working/pool单列。临床比较九路线仍只限描述或后续独立设计建议，没有P值/回归/pseudobulk或身份升级。

## 实际执行、来源预算与交付

本地1 worker/1线程；0SSH/RDS/表达/ADT/TCR/新队列/Mouse/C1。使用数据质量技能保护确切键、原计数、缺失语义与证据等级。25冻结输入及authorization、实际新增来源/脚本pre/post有hash回执；未修改STATUS或任何历史包。

主线定位查询1/4，独立来源材料尝试4/12（Series、GSM family、PMC正文、Table1）；其他四队列0/4查询、0/8新资料，复用reviewed。Series网页首次验证码后官方text成功；Table1两次无有效CSV，NETWORK_STOP。HTTP200不等于成功取得临床表。旧大对象、表达文件和未取补表未假装已核hash。所有actual exit/stdout/stderr在logs，报告不把preflight通过当科学结果。

最终提议：EXECUTION COMPLETE / PROPOSED PASS WITH UNRESOLVED LIMITATIONS / AWAITING CONTROLLER REVIEW。以真实assembly exit及最终manifest为完成回执；新sidecar仍待统筹采用，未替换当前权威metadata。

主要来源：[官方GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314596)、[GEO关联PMC论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13481335/)。精确证据见clinical_field_evidence.csv的source_id/anchor/exact_join_key；访问失败亦保留。

建议下一步指令：请统筹验收临床sidecar和未解析边界；如确需Table1或作者crosswalk，另行解决来源访问，不据此启动疾病分析。
'''
    with REPORT.open('x',encoding='utf-8') as f:f.write(report)
    save('logs/assembly_return.json',dict(time=now(),status='RETURNED_PENDING_ACTUAL_EXIT',sidecar_rows=len(side),evidence_rows=len(ev),grouping_rows=len(groups),provenance_rows=len(cp),clinical_patient_links_new=0,exact_GEO_sample_links=25,priority_unresolved_donor=26,elapsed_seconds=time.perf_counter()-start,QC_failures=0))
    print('ASSEMBLY_RETURNED: 54 sidecar;26 priority;25 exact GEO links;26 donors unresolved;18 unchanged',flush=True)

def main():
    assert not REPORT.exists() and not MANIFEST.exists()
    assert not (RUN/'logs/assembly_input_pre.json').exists()
    initial=json.loads((RUN/'logs/input_pre.json').read_text(encoding='utf-8'))
    for r in initial:assert record(ROOT/r['path'])==r
    extra=[p for p in (RUN/'sources').iterdir() if p.is_file()]+[Path(__file__),ROOT/'scripts/governance/HUMAN_CLINICAL_METADATA_TRACE_01_executor.py',ROOT/'scripts/governance/HUMAN_CLINICAL_METADATA_TRACE_01_parse_sources.py',RUN/'logs/NETWORK_STOP.json',RUN/'logs/search_budget.json']
    pre=initial+[record(p) for p in extra];save('logs/assembly_input_pre.json',pre)
    with (RUN/'logs/assembly_stdout.log').open('xb') as out,(RUN/'logs/assembly_stderr.log').open('xb') as err:
        p=subprocess.Popen([sys.executable,'-X','utf8',str(Path(__file__)),'--worker'],stdout=out,stderr=err);code=p.wait()
    save('logs/actual_assembly_exit.json',dict(time=now(),pid=p.pid,exit_code=code,observed_by_parent=True,preflight_exit_code=0,preflight_tool_chunk='ab8efb',stdout='logs/assembly_stdout.log',stderr='logs/assembly_stderr.log'))
    if code:print((RUN/'logs/assembly_stderr.log').read_text(encoding='utf-8'));return code
    worker_resource=json.loads((RUN/'logs/resource_receipt.json').read_text(encoding='utf-8'))
    assert worker_resource['worker_peak_RSS_bytes']+peak_rss()<=2*1024**3
    save('logs/supervisor_resource.json',dict(parent_peak_RSS_bytes=peak_rss(),worker_peak_RSS_bytes=worker_resource['worker_peak_RSS_bytes'],conservative_sum_peak_bytes=peak_rss()+worker_resource['worker_peak_RSS_bytes'],limit_bytes=2*1024**3))
    required=[RUN/'tables'/n for n in TABLES]+[REPORT,RUN/'logs/actual_assembly_exit.json',RUN/'logs/assembly_stdout.log',RUN/'logs/assembly_stderr.log',RUN/'logs/environment_fixture_receipt.json']
    assert all(p.exists() for p in required)
    assert all(record(ROOT/r['path'])==r for r in pre)
    status='EXECUTION COMPLETE / PROPOSED PASS WITH UNRESOLVED LIMITATIONS / AWAITING CONTROLLER REVIEW'
    save('delivery_status.json',dict(status=status,actual_assembly_exit=code,required_verified=True,SSH=0,RDS_reads=0,new_disease_authority=False))
    files=sorted(p for p in RUN.rglob('*') if p.is_file())+[REPORT]
    result=dict(task='HUMAN-CLINICAL-METADATA-TRACE-01',status=status,self_excluded=True,required_outputs=[record(p) for p in required],files=[record(p) for p in files],scripts=[record(p) for p in [Path(__file__),ROOT/'scripts/governance/HUMAN_CLINICAL_METADATA_TRACE_01_executor.py',ROOT/'scripts/governance/HUMAN_CLINICAL_METADATA_TRACE_01_parse_sources.py']],external_dependencies=pre)
    with MANIFEST.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps(dict(status=status,manifest=record(MANIFEST),report=str(REPORT)),ensure_ascii=False));return 0
if __name__=='__main__':
    try:
        if '--worker' in sys.argv:worker()
        else:sys.exit(main())
    except Exception:
        with (RUN/'logs'/('assembly_error_'+time.strftime('%Y%m%dT%H%M%S')+'.log')).open('x',encoding='utf-8') as f:f.write(traceback.format_exc())
        raise
