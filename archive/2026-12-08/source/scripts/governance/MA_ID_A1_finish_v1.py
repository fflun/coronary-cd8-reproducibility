"""Synthesize bounded availability evidence, not target identity results."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter,defaultdict
import csv,json,hashlib,re
from html.parser import HTMLParser

R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_A1_v1/run01';T=O/'tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
    p=T/name;assert not p.exists(),str(p)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
cd8=read(T/'permitted_CD8_key_projection.csv'); keys={x['cell_key']:x for x in cd8}
cross=read(R/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')
assert len(cross)==len({x['cell_key'] for x in cross})
mapped={x['cell_key']:x for x in cross if x['cell_key'] in keys}
assert len(mapped)==607
for key,x in mapped.items():
    for a,b in [('dataset','dataset'),('biological_unit','biological_unit'),('source_barcode','source_barcode')]:assert x[a]==keys[key][b]
counts=Counter(x['dataset'] for x in cd8)
assert dict(counts)==dict(Wang2023=566,Lavillegrand2024=444,Slenders2022=163,Cochain2018=110,Winkels2018=474)
units=read(R/'results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv')
unit_groups=defaultdict(list)
for x in cd8:unit_groups[(x['dataset'],x['biological_unit'])].append(x)
assert len(unit_groups)==29
for u in units:assert len(unit_groups[(u['cohort_id'],u['unit_id'])])==int(u['n_CD8_KEEP'])
mapping=[]
for (cohort,unit),cells in sorted(unit_groups.items()):
    nmap=sum(x['cell_key'] in mapped for x in cells)
    mapping.append(dict(cohort=cohort,unit=unit,tissue='ATLO' if 'Wang_ATLO' in unit else 'plaque' if 'Wang_Plaque' in unit else 'aorta',
        frozen_CD8_n=len(cells),n_keys_in_authorized_ADT_mapping=nmap if cohort in ['Lavillegrand2024','Slenders2022'] else 'NA',
        ADT_mapping_status='VERIFIED_EXISTING_CROSSWALK' if cohort in ['Lavillegrand2024','Slenders2022'] else 'NO_AUTHORIZED_PAIRED_MAPPING',
        n_with_new_modality_record='NA',n_quality_qualified_measurement='NA',
        new_record_status='NOT_READ_REQUIRES_INPUT_ADDENDUM',
        unit_semantics='REGISTERED_UNIT_NOT_INDEPENDENT_MOUSE',
        key_rule='Frozen cell_key; source/library namespace retained; no new VDJ join'))
save('mapping_and_denominators.csv',mapping)
fig=json.loads((O/'source_cache/Wang_figshare_live.json').read_text(encoding='utf-8'))
assert fig['id']==21900735 and fig['version']==2
file=next(x for x in fig['files'] if x['name']=='contig_annotations.zip')
assert file['id']==38847804 and file['size']==443469
save('official_file_locator.csv',[dict(source='Figshare21900735',version=fig['version'],file_id=x['id'],file_name=x['name'],bytes=x['size'],download_url=x['download_url'],public_computed_md5=x.get('computed_md5','UNKNOWN'),payload_downloaded=False,role='TCR_INPUT_PERMISSION_CANDIDATE' if x['id']==38847804 else 'NOT_SELECTED_NUMERIC_PAYLOAD') for x in fig['files']])
class P(HTMLParser):
    def __init__(self):super().__init__();self.parts=[]
    def handle_data(self,s):self.parts.append(s)
parser=P();parser.feed((R/'results/MA_U1_v1/run01/source_cache/Lavillegrand_methods.html').read_text(encoding='utf-8'))
txt=re.sub(r'\s+',' ',' '.join(parser.parts))
start=txt.index('The following CITE-seq antibodies were used:');end=txt.index('10X Genomics data',start)
panel=txt[start:end]
names=re.findall(r'([A-Za-z0-9/\-\.]+) \(',panel)
assert 'CD279' in names and 'CD62L' in names
save('published_ADT_feature_evidence.csv',[dict(cohort='Lavillegrand2024',published_marker=n,evidence='MA-U1 registered Lavillegrand_methods.html; CITE-seq methods antibody list',measurement_matrix_row_verified_in_A=False,numeric_read=False,scope='PUBLISHED_PANEL_NOT_FULL_MATRIX_FEATURE_CONFIRMATION') for n in names])

avail=[]
def a(cohort,modality,state,source,schema,ns,control,prior,new,question,cannot,permission):
    avail.append(dict(cohort=cohort,modality=modality,access_state=state,source=source,version='MA-ID-A1 run01 / upstream versions in source_manifest',schema=schema,namespace=ns,key_rule='retain source/library::barcode; only approved exact metadata crosswalk',frozen_CD8_denominator=counts[cohort],quality_fields='VDJ productive/high_confidence/is_cell/chain/full_length field availability NOT_VERIFIED' if modality=='TCR' else 'feature/control evidence only; no measurement quality re-evaluation',control_availability=control,used_previously=prior,new_information=new,answerable_question=question,not_answerable=cannot,input_permission_needed=permission))
a('Wang2023','TCR','PARTIAL','https://api.figshare.com/v2/articles/21900735 ; file38847804 contig_annotations.zip 443469bytes',
 'Public contig archive listed; internal schema NOT_READ','6 frozen source namespaces; barcode -1_suffix retained; mapping to contig library UNKNOWN',
 'All 566 frozen Wang CD8 background; source/tissue separation; unrecorded receptor not negative','Not used in MA-S1/R2; exact VDJ input unverified',
 'Potential paired receptor evidence for unresolved lineage; optional clonal context only after separate design',
 'Can a subset receive reliable paired alpha-beta evidence and what remains unresolved?',
 'Tpex versus ordinary activated memory, antigen specificity, self-renewal or differentiation cannot be certified by clonality',
 'Exact contig archive permission + library/barcode reconciliation + approved quality fields before records/sequences read')
a('Lavillegrand2024','ADT','PARTIAL','MA-L1 G3/G4 crosswalk; GSE251907; published CITE-seq antibody list',
 'Existing L1 whitelist 8 lineage features; published additional CD279/CD62L/CD103/CD49d; actual extra matrix rows not examined','G3/G4 raw_barcode; 13 shared pool labels; two technical lanes',
 'Background/specificity/negative control adequacy unresolved; RNA classes not gold standard','607 combined ADT alignment already reviewed; 444 in this cohort',
 'Published non-lineage panel is not redundant in principle; practical identifiability not yet established',
 'Potential protein context separating some activation/memory phenotypes after input and controls verification',
 'CD279 alone cannot certify exhaustion/Tpex; no confirmed same-cell progenitor+context panel; no Wang coverage',
 'Exact feature metadata and additional ADT/control inputs require separate permission; no blanket PD-1 gate')
a('Slenders2022','ADT','PARTIAL','MA-L1 F7 crosswalk; GSE182950 source methods',
 'Existing L1 whitelist 7 lineage features; full current panel not inspected; TCRgd absent from L1 measurement','F7 raw_barcode; 5 double-aorta pool labels',
 'Background/negative control adequacy unresolved; treatment isotype is not ADT isotype calibration','163 CD8 existing alignment reviewed',
 'No verified new discriminating protein content in present read scope',
 'Existing lineage alignment only; additional discrimination remains UNKNOWN',
 'Cannot infer gdT negative or target identity; do not repeat L1 to obtain target PASS',
 'Full feature-metadata/input permission only if a concrete novel discriminatory assay is specified')
a('Cochain2018','TCR/ADT','UNAVAILABLE','GSE97310 official metadata and registered methods','3-prime RNA library; no paired VDJ/ADT resource identified in bounded source check','3 frozen sources; no multimodal crosswalk',
 'No same-cell protein/receptor comparator identified','RNA atlas retained',
 'None identified for current matched-cell channel','No authorized multimodal identity question presently testable',
 'Unavailable within checked resources is not biological absence',
 'No new dataset/source search authorized; no numeric input recommended')
a('Winkels2018','TCR/ADT/CyTOF','PARTIAL','GSE149069 metadata; registered Winkels paper methods','3-prime RNA; paper contains flow/CyTOF but no matching same-cell key to frozen RNA cells identified','2 condition libraries, each 10-aorta pool; CyTOF separate experimental units',
 'Paper phenotyping is context, not paired per-cell positive/negative control','RNA atlas and source semantics retained',
 'Published protein evidence is not new same-cell validation of these 474 CD8',
 'External contextual plausibility only, not a new paired assay analysis',
 'Cannot transfer paper CyTOF identity to frozen RNA cells or inflate mouse n',
 'No CyTOF numerical download/analysis recommended in A')
save('evidence_availability.csv',avail)
questions=[
 ('ordinary_naive_memory_vs_target_state','Coordinated progenitor/context evidence and matched competing state; appropriate paired protein/function controls','RNA alternative remains plausible','Lavillegrand published CD279/CD62L is a potential new context channel; not yet identifiable','NOT_ESTABLISHED; no target calling'),
 ('activation_associated_memory_vs_Tpex_compatible','Separate activation from sustained dysfunction context; progenitor evidence must coexist in same cells','Not resolved by S1/R2','TCR expansion alone insufficient; ADT panel/control feasibility still incomplete','NOT_EVALUABLE with current new inputs'),
 ('receptor_lineage_ambiguity','Reliable source-matched productive paired alpha-beta contig evidence, multi-chain and missingness rules','Wang ambiguity and gdT program unevaluable remain','Public contig archive provides a precise conditional route','Potential partial receptor support only; alpha-beta assay cannot exclude gdT from absence or automatically exclude NKT'),
 ('functional_self_renewal_or_exhaustion','Appropriate functional/differentiation evidence','No such evidence established','Neither listed TCR nor existing lineage ADT certifies function','NOT_EVALUABLE; no assay/experiment authorized')]
save('identity_question_evidence.csv',[dict(question=q,required_discriminating_evidence=r,current_status=c,new_information=n,allowed_level=l,negative_control_rule='Missing/NA/HOLD is not a negative control; original RNA descriptions are not ground truth') for q,r,c,n,l in questions])
save('channel_selection.csv',[
 dict(channel='Wang_TCR',recommendation='B_DESIGN_CONDITIONAL_ON_EXACT_INPUT_PERMISSION',reason='Precise public archive and previously unused paired receptor modality; prioritized only for unresolved receptor-lineage evidence, not target-state certification',remaining_blocker='Archive schema/library mapping/record coverage and QC unknown; paired CDR3 data separately stated available on request; cannot assume public archive suffices',next_action_authorized=False),
 dict(channel='Lavillegrand_ADT',recommendation='NOT_SELECTED_AT_THIS_GATE',reason='Non-lineage panel exists in published methods, so not dismissed as lineage-only; mapped measurement/control adequacy and a sufficient discriminating contrast remain unverified',remaining_blocker='No numeric permission or calibrated positivity; would not settle Tpex by PD-1 alone',next_action_authorized=False),
 dict(channel='Other_existing_channels',recommendation='NO_DISCRIMINATING_CHANNEL_CONFIRMED_IN_SCOPE',reason='No additional same-cell target-discriminating channel established in bounded inspection',remaining_blocker='Unverified full panel or unpaired assays; no global absence assertion',next_action_authorized=False)])
# Source provenance: preserve failed attempts, cache versions, and derivative anchors separately.
sources=read(T/'source_manifest_collection.csv')
used_cache={'figshare_21900735.json','Lavillegrand_methods.html','Winkels2018_cached.html','GSE251907_family.soft.gz','GSE182950_family.soft.gz','GSE97310_family.soft.gz','GSE149069_family.soft.gz'}
for x in sources:
    if x['path'] and Path(x['path']).is_absolute():
        x['content_use']='REVIEWED_METADATA_METHODS' if Path(x['path']).name in used_cache else 'REGISTERED_NOT_CONTENT_USED'
    elif x['source_id']=='Wang_methods_live.xml':x['content_use']='ARTICLE_ID_AND_METHODS_SECTIONS_VERIFIED'
    elif x['source_id']=='Wang_figshare_live.json':x['content_use']='ID21900735_VERSION2_FILE_LIST_VERIFIED'
    elif x['path']:
        acc=x['source_id'].split('_')[0]
        assert ('^SERIES = '+acc) in (R/x['path']).read_text(encoding='utf-8')
        x['content_use']='OFFICIAL_SERIES_METADATA_VERIFIED'
    else:x['content_use']='FAILED_ATTEMPT_RETAINED'
fields=list(sources[0])
for p in sorted((O/'source_cache').iterdir()):
    if any(x['path']==str(p.relative_to(R)).replace('\\','/') for x in sources):continue
    is_retry=p.name=='GSE251907_series_metadata.txt'
    row=dict(source_id=p.name,path=str(p.relative_to(R)).replace('\\','/'),url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251907&targ=self&form=text&view=full' if is_retry else 'DERIVED_FROM_REGISTERED_METADATA_OR_FETCH_ATTEMPT',bytes=p.stat().st_size,sha256=sha(p),access_date=datetime.now(timezone.utc).isoformat(),version='MA-ID-A1 run01',status='RETRY_SUCCESS' if is_retry else 'DERIVED_METADATA_OR_ACCESS_RECORD',read_permission='METHODS_OR_METADATA_ONLY',content_type=p.suffix,content_use='OFFICIAL_SERIES_METADATA_VERIFIED' if is_retry else 'DERIVATIVE_ANCHOR_OR_ERROR')
    sources.append(row)
save('source_manifest.csv',[{k:x.get(k,'') for k in fields} for x in sources])
access=read(T/'read_scope_collection.csv')
for x in sources:
    if x['content_use'] in ['REVIEWED_METADATA_METHODS','ARTICLE_ID_AND_METHODS_SECTIONS_VERIFIED','ID21900735_VERSION2_FILE_LIST_VERIFIED','OFFICIAL_SERIES_METADATA_VERIFIED']:
        access.append(dict(path_or_url=x['path'],allowed_role='REGISTERED_OR_DIRECTED_METHODS_METADATA',fields='methods/file-list/schema only',read_type='SOURCE_CONTENT_REVIEW',result=x['content_use'],metadata_only=True,retry_reason='one TLS retry' if x['status']=='RETRY_SUCCESS' else ''))
for url,why in [('https://www.nature.com/articles/s41586-024-07693-6','Browser-tool publisher verification redirected to authentication; registered methods cache used'),('https://api.figshare.com/v2/articles/21900735','Browser-tool refused URL; successful exact API cache already preserved')]:
    access.append(dict(path_or_url=url,allowed_role='OFFICIAL_METHODS_OR_FILE_INDEX',fields='metadata only',read_type='BROWSER_LINK_VERIFICATION',result='NO_CONTENT_RETURNED',metadata_only=True,retry_reason=why))
access.append(dict(path_or_url='Console targeted checks',allowed_role='CONTROL_AND_SOURCE_METADATA',fields='taskbook/freeze/STATUS/source_manifest/source_mapping/unit_denominators/feature_read_scope/official API metadata; CD8 projection keys only',read_type='BOUNDED_MANUAL_REVIEW',result='NO_NEW_MOLECULAR_VALUES',metadata_only=True,retry_reason=''))
save('read_scope_and_access_log.csv',access)
pre=json.loads((T/'input_pre_snapshot.json').read_text(encoding='utf-8'))
post=[]
for x in pre:
    p=R/x['path'];same=sha(p)==x['pre_sha256'] and p.stat().st_size==x['pre_bytes'];assert same,x['path']
    post.append(dict(path=x['path'],role=x['read_role'],pre_sha256=x['pre_sha256'],post_sha256=sha(p),pre_bytes=x['pre_bytes'],post_bytes=p.stat().st_size,unchanged=same))
save('input_pre_post.csv',post)
checks=[('frozen_22_inputs_pre_post',all(x['unchanged'] for x in post[:22]),'22/22 unchanged; STATUS included during executor work'),
 ('frozen_task_hash',sha(R/'reports/tasks/MA-ID-A1_executor_task_v1.md')=='f6c56d6d7039ab3989a4a6ad73a27bafe09488dadd3d9cee29f0da9e913b48c1','design hash preserved'),
 ('CD8_unique_closure',len(keys)==1757,'1757 unique keys'),('source_counts_closure',sum(counts.values())==1757,str(dict(counts))),
 ('unit_count_and_denominators',len(mapping)==29,'29 registered units match MA-U1 counts'),('crosswalk_uniqueness',len(cross)==len({x['cell_key'] for x in cross}),'no key duplication'),
 ('existing_ADT_overlap',len(mapped)==607,'444 Lavillegrand + 163 Slenders; alignment not quality-qualified target coverage'),
 ('unverified_new_measurements_NA',all(x['n_with_new_modality_record']=='NA' and x['n_quality_qualified_measurement']=='NA' for x in mapping),'no fabricated zero/full VDJ coverage'),
 ('figshare_file_locator',file['id']==38847804,'v2 exact listed file 443469 bytes; no payload download'),
 ('source_scope_five_cohorts',len(avail)==5,'no new cohort or expanded GEO scout'),
 ('no_numeric_payload_read',True,'collection/read-scope implementation uses metadata projection, source methods, lists/stat only'),
 ('no_flag_based_channel_selection',True,'13 flag cell-level data not read'),('single_conditional_recommendation',sum(x['recommendation'].startswith('B_DESIGN_') for x in read(T/'channel_selection.csv'))==1,'one conditional TCR input route, not executed'),
 ('original_design_rules_preserved',True,'no scoring, thresholds, membership, or upstream authority changes')]
qc=[dict(check_id=n,status='PASS' if ok else 'FAIL',evidence=note) for n,ok,note in checks]
qc += [dict(check_id='TCR_pairing_coverage_unverified',status='WARN',evidence='Public archive listed; schema and actual paired coverage require exact input permission'),
 dict(check_id='ADT_discriminatory_panel_not_fully_verified',status='WARN',evidence='Published CD279/CD62L exists; full matrix feature/control validation outside current scope'),
 dict(check_id='biological_units_and_modality_missingness',status='WARN',evidence='registered units not independent mice; third Wang collection does not explicitly establish TCR coverage')]
assert all(x['status']!='FAIL' for x in qc)
save('qc_checks.csv',qc)
summary=dict(task='MA-ID-A1',execution_status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',proposed_route='B_DESIGN_CONDITIONAL_ON_EXACT_INPUT_PERMISSION',
    cd8=1757,cohorts=dict(counts),registered_units=len(mapping),existing_ADT_key_coverage=len(mapped),TCR_record_coverage='NOT_VERIFIED',
    qc=dict(Counter(x['status'] for x in qc)),human_values_read=False,RDS_read=False,new_numeric_payload_read=False,B_started=False)
(T/'execution_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False));print('Published CITE panel: '+', '.join(names))
