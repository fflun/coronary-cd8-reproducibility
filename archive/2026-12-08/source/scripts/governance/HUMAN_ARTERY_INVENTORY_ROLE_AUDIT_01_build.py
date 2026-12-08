"""Build metadata-only audit deliverables. No expression/RDS loading or scientific analysis.
All numerical operations count metadata records or copy accepted report rows.
"""
import csv, json, re, hashlib, sys, collections, xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01'
OUT=ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1'
SRC=OUT/'sources'; TAB=ROOT/'results/tables'; REP=ROOT/'reports'
CUR=Path(__file__).with_name('HUMAN_ARTERY_INVENTORY_ROLE_AUDIT_01_curation.json')
GEO=json.loads((OUT/'parsed_geo_metadata.json').read_text(encoding='utf8'))
cur=json.loads(CUR.read_text(encoding='utf8'))
stamp=lambda:datetime.now(timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def savejson(p,o):p.write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf8')
def csvout(suffix,rows):
    p=TAB/f'{TASK}_{suffix}_v1.csv'
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    return p
def text(v):return '; '.join(v) if isinstance(v,list) else str(v)
def records(pattern):
    out={}
    for f in SRC.glob(pattern):
        o=json.loads(f.read_text(encoding='utf8')).get('result',{})
        out.update({k:v for k,v in o.items() if k!='uids'})
    return out
def protected():
    paths=[ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'AGENTS.md',
      REP/'ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md',
      REP/'CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md',
      REP/'UPSTREAM-PROVENANCE-REVIEW-01_orchestrator_adjudication.md',
      REP/'HUMAN-OTHER-ARTERY-DATASET-INVENTORY-01.md',
      REP/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_integrated_report_v1.md',
      REP/'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_controller_decision_v1.md',
      ROOT/'scripts/atlas/01_integrate_annotate_major.R']
    pats=['atlas_CD8_metadata_gate01_reviewed_v1_*.csv','atlas_CD8_target01_orchestrator_freeze_v1.csv',
      'atlas_CD8_entry_reviewed_v1_manifest.csv',
      'HUMAN-GSE253903-CD8-ENTRY-STATE-01_*freeze.json',
      'HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_*reviewed_v1.csv',
      'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv',
      'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_gene_patient_consistency_sensitivity_summary_v1.csv',
      'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_controller_decision_v1.json',
      'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv']
    for pat in pats:paths+=list(TAB.glob(pat))
    return [dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(paths)) if p.exists()]
if len(sys.argv)>1 and sys.argv[1]=='protect':
    p=OUT/'protected_local_inputs_before_build.json'
    if p.exists():raise SystemExit('Preserve existing baseline; no overwrite')
    savejson(p,dict(captured_utc=stamp(),scope='Before deliverable generation; not a pre-network or remote-RDS snapshot',files=protected()))
    print('Protected local controls/sidecars:',len(protected()));raise SystemExit

# Secondary aortic strata: diagnosis remains separate, never made generic healthy/AS.
aortas={
 'GSE143921':('6 source specimens; individual mapping pending','3 normal /3 sporadicTAA','scRNA','Adultascendingaorta; controls procurement pending'),
 'GSE153534':('1 human young Marfan patient','Marfan root;7otherGSMmouse','scRNA','Mixedspecies 1human/7mouse; nohumannondiseasedpair'),
 'GSE155468':('11 subjects reported','8ATAA/3control','scRNA','Controltransplant/donor procurement; notatheroscleroticdisease'),
 'GSE166676':('UNKNOWN distinctdonors among6GSM','AAA /nonaneurysmal occlusive-disease surgical controls','scRNA','Repeateddate/sampleNina relation unresolved; nothealthycontrols'),
 'GSE189795':('9 source units; individual map pending','5acuteATAD/4control','scRNA','Dissection notatherosclerosis'),
 'GSE207784':('13 reported donors','6TAA/7nonaneurysmal','snRNA','Ao12 overlaps naming in165824; patient reuse needsclosure'),
 'GSE213740':('9sourceunits; individual map pending','6AD/3normal-labelled','scRNA','Normalprocurement mustbeverified'),
 'GSE222318':('14 source subjects','4acute/3subacute/2chronicAD/5normal-labelled','scRNA','Dissectionphase notatheroplaquestage'),
 'GSE224559':('2 human donorlabels3and6','humanAD / mouseexperiment','scRNA','6GSM=3human+3mouse; donor3intima/adventitia not2patients'),
 'GSE224587':('5 AAA patients','center/proximalpieces','scRNA','8GSM=5patients with3pairedpieces; nocontrolsubjects'),
 'GSE226492':('10 reported patients','3nondiseased/3AAA/3AD/1Marfan','scRNA','Control1HFtransplantrecipient+2donors; site/disease intertwined'),
 'GSE237230':('4 AAA patients','AAAonly','scRNA','8GSM=4patients×2 explicittechnicalreplicates'),
 'GSE253933':('1 H137 donor','aorticroot/ascending/arch','scRNA','3anatomicalsitesnot3patients; dbGaPrawaccess'),
 'GSE253934':('1 H143 donor','aorticmedia vascularcells','scRNA','4sites;CD45/CD235astaining vascularselection; noestablishedCD8universe'),
 'GSE254132':('6sourceunits; individualmap pending','3ATAD/3normal','scRNA','Dissectionnotatherosclerosis; surgicalcontrolbridge pending'),
 'GSE201091':('2 human pediatricsubjects','ACTA2R179Haneurysm1/healthypediatricdonor1','scRNA','4GSM=2human+2mouse; developmental/geneticdiseaseboundary'),
 'GSE235678':('CONFLICT:design5LDS+2control;GSM6LDS+2control','LDSroot/ascending;donorcontrols','scRNA','16GSM vsdesign12; do notresolvebyguess; samepatients2regions')}
for k,(patients,disease,tech,note) in aortas.items():
    cur[k]=dict(bed='aorta; region in GSM',disease=disease,patients=patients,
      units=f"{len(GEO[k]['samples'])} total GSM; {note}",technology=tech,
      counts='Public submitted processed expression/count files listed; full-gene integer layer UNVERIFIED',
      mapping='PARTIAL research-source naming; see sample ledger',clinical=note,
      t_cd8='UNKNOWN per-source CD8 coverage; whole-cell/nucleus assay alone is not proof',
      pb='NOT READY for current atherosclerotic-CD8 inference; requires donor/count/yield closure',
      reference='UNKNOWN; no candidate or matched-reference computation in this audit',
      overlap=note,role='DESCRIPTIVE_ONLY',priority='P3_AORTIC_DISEASE_BOUNDARY',
      fitness='Separate aortic diagnosis stratum, not generic AS or normal controls')

# Additional source-resolved arterial resources; all remain bounded by their actual bed.
extras={
 'GSE255895':dict(bed='internal thoracic/mammary artery',disease='CAD CABG; plaque-free arterial segment, NOT healthy donor',patients='12 declared individual patients',units='12 snRNA GSM,6men/6women',technology='snRNA',clinical='Sex and study-declared individual IDs; all CAD CABG',mapping='DECLARED_INDIVIDUAL_SUBJECT; not a carotid/coronary tissue control',overlap='Same lab as278420; cross-study donor reuse not established; must close before joint inference',priority='P3_NONATHEROSCLEROTIC_SEGMENT_BOUNDARY',role='VASCULAR_BED_COMPARISON',fitness='Non-plaque segment in patients with CAD; not disease-free subjects'),
 'GSE278420':dict(bed='internal thoracic artery',disease='CAD CABG; randomized quercetin/placebo',patients='12 sequenced patients out of97 trial recruits',units='12snRNA GSM;3per sex-by-treatment stratum',technology='snRNA',clinical='Quercetin/placebo and sex;97trialparticipants is not97snRNApatients',mapping='DECLARED_INDIVIDUAL_SUBJECT',overlap='Possible same-recruitment/lab as255895; overlap UNKNOWN; not automatically independent controls',priority='P3_TREATMENT_BOUNDARY',role='DESCRIPTIVE_ONLY',fitness='Treatment/sex context, not unperturbed atherosclerosis control'),
 'GSE112417':dict(bed='carotid artery',disease='diseased carotid artery; VSMC-focused',patients='2 scRNA source samples; clinical donor mapping UNKNOWN',units='52mixedmodality/species GSM;4human scRNA GSM explicitly2sources x2 split records',technology='UMI scRNA; non-scRNA mouse assays separately',clinical='Detailed clinical labels UNKNOWN',mapping='92467 and92558 source keys; _1/_2 explicitly split files of same sample',overlap='GSM3069820/21 same sample;3069822/23 same sample; do notcount4patients',priority='P3_HISTORICAL_SMALL_CAROTID',role='DESCRIPTIVE_ONLY',fitness='Historical carotid resource; available UMI matrix VSMC-focused, T/CD8 coverage unverified'),
 'GSE292037':dict(bed='femoral artery',disease='surgical arterial disease/hypertension study',patients='UNKNOWN;two source prefixes3467-AB and7509-JF, notconfirmed patientIDs',units='4human scRNA GSM;two prefixes x1/2, replicate semantics unresolved',technology='10x5primev2 protocol link',clinical='Clinical group/donor bridge UNKNOWN',mapping='HOLD: source-prefix/technical-replicate semantics unresolved',overlap='No proven overlap; duplicate prefix cannot be treated as independentpatients',priority='P2_FEMORAL_METADATA_REPAIR',role='DESCRIPTIVE_ONLY',fitness='Arterial source declared but extraction protocol incorrectly describes skin; source/technical protocol discrepancy requires confirmation')}
for k,c in extras.items():
    c.update(counts='Public barcode-level processed count/UMI endpoint listed; full-gene integer content UNVERIFIED',t_cd8='UNKNOWN; no expression read',pb='NOT READY until source/donor/count/CD8 coverage closure',reference='UNKNOWN; no expression read')
    cur[k]=c

# SRA link comes from exact GSM identity or explicit study accession, never inferred patients.
gsm_to_gse=collections.defaultdict(set)
for g,o in GEO.items():
    for s in o['samples']:gsm_to_gse[s['gsm'][0]].add(g)
srat=[]
for uid,v in records('esummary_sra_*.json').items():
    try:
        x=ET.fromstring('<root>'+v.get('expxml','')+'</root>');study=x.find('Study');exp=x.find('Experiment');org=x.find('Organism')
        srp=study.attrib.get('acc','UNKNOWN') if study is not None else 'UNKNOWN'
        desc=study.attrib.get('name','') if study is not None else '';title=x.findtext('./Summary/Title') or ''
        gsms=set(re.findall(r'GSM\d+',title));links=set(re.findall(r'GSE\d+',desc))
        for gsm in gsms:links.update(gsm_to_gse[gsm])
        srat.append(dict(SRA_uid=uid,SRP=srp,SRX=exp.attrib.get('acc','UNKNOWN') if exp is not None else 'UNKNOWN',GSM=';'.join(sorted(gsms)),GSE_links=';'.join(sorted(links)),join_basis='EXACT_GSM_OR_EXPLICIT_STUDY_GSE' if links else 'NOT_CLOSED',title=title,organism=org.attrib.get('ScientificName','UNKNOWN') if org is not None else 'UNKNOWN',note='Experiment/run is not patient; parent and child links are not additive',source=f'https://www.ncbi.nlm.nih.gov/sra/?term={srp}'))
    except ET.ParseError:srat.append(dict(SRA_uid=uid,SRP='PARSE_ERROR',GSE_links='',note='Preserved source; no patient inference'))

# Publication metadata: take article's own identifiers, never the reference list identifiers.
papers={}
for f in [*SRC.glob('linked_pubmed_*.xml'),SRC/'additional_pubmed.xml',SRC/'late_linked_pubmed.xml']:
    if not f.exists():continue
    for a in ET.parse(f).getroot().findall('PubmedArticle'):
        pmid=a.findtext('./MedlineCitation/PMID'); title=a.find('./MedlineCitation/Article/ArticleTitle')
        ids={x.attrib.get('IdType'):x.text for x in a.findall('./PubmedData/ArticleIdList/ArticleId')}
        papers[pmid]=dict(pmid=pmid,title=''.join(title.itertext()) if title is not None else '',doi=ids.get('doi','UNKNOWN'),pmc=ids.get('pmc','UNKNOWN'))

master=[]; samples=[]; family=[]; filelinks=[]
old={'GSE314596','GSE131778','GSE198750','GSE317680','GSE184073','GSE218166'}
for k,c in cur.items():
    o=GEO[k];se=o['series']; ss=o['samples']; human=[x for x in ss if x.get('organism_ch1')==['Homo sapiens']]
    pmids=se.get('pubmed_id',[]); primary=c.get('primary_pmid',pmids[0] if pmids else 'UNKNOWN')
    paper=papers.get(primary,{})
    supp=list(dict.fromkeys(se.get('supplementary_file',[])+[v for x in ss for key,vs in x.items() if key.startswith('supplementary_file') for v in vs]))
    protocols=list(dict.fromkeys(v for x in human for key in ['extract_protocol_ch1','data_processing'] for v in x.get(key,[])))
    chemistry=[v for v in protocols if re.search(r'10.?x|3.? Library|5.?|Smart.seq|SeekOne|Multiome|CG000',v,re.I)]
    relation=se.get('relation',[]); parents=[x.split(': ',1)[1] for x in relation if x.startswith('SubSeries of:')]
    srp=';'.join(sorted(set(re.findall('SRP[0-9]+',' '.join(relation)))|{r['SRP'] for r in srat if k in r['GSE_links'].split(';')})) or 'NOT_CLOSED_BY_GEO_OR_EXACT_GSM'
    row=dict(dataset_id=k,repository='GEO',as_of='2026-09-22',primary_role=c['role'],role_status='PROPOSED_SCOPE_ROLE_ONLY_NO_NEW_ANALYSIS_AUTHORIZED',
      species='Homo sapiens subset' if len(human)!=len(ss) else 'Homo sapiens',vascular_bed=c['bed'],disease_type=c['disease'],
      tissue_procurement=c.get('procurement',text(se.get('overall_design',['UNKNOWN']))),
      independent_patients=c['patients'],technical_and_specimen_units=c['units'],gse_total_GSM=len(ss),human_GSM_records=len(human),
      clinical_groups=c['clinical'],assay=c['technology'],library_protocol_evidence=text(chemistry) or 'UNKNOWN; see sourceGSM',
      full_raw_counts=c['counts'],unfiltered_droplet_counts='UNKNOWN_NOT_EQUIVALENT_TO_SUBMITTED_RAW_COUNTS',
      barcode_level_matrix='VERIFIED_PREVIOUS_TASK' if 'VERIFIED' in c['counts'] and 'UNVERIFIED' not in c['counts'] else ('DECLARED_FILE_ENDPOINT_NOT_DOWNLOADED' if supp else 'UNKNOWN'),
      gsm_to_patient=c['mapping'],explicit_donor_field='; '.join(sorted(set(v for x in human for v in x.get('characteristics_ch1',[]) if re.match(r'patient|donor|individual|subject',v,re.I)))) or 'NO_EXPLICIT_DONOR_FIELD_FOUND_IN_GEO; research labels may supply bridge',
      clinical_detail_availability=c['clinical'],T_CD8_availability=c['t_cd8'],patient_pseudobulk_fitness=c['pb'],same_patient_candidate_reference=c['reference'],
      overlap_or_duplicate=c['overlap'],search_omission=c.get('history','NOT_IN_ORIGINAL_SIX; historical_search_mechanism_UNKNOWN'),
      metadata_completeness='PARTIAL unless explicit accepted bridge cited; public record not complete clinical metadata',
      patient_unit_clarity=c['mapping'],count_availability_adjudication=c['counts'],question_match=c['fitness'],
      integration_fitness='CONDITIONAL research-state reference only; no automatic Harmony inclusion',
      patient_inference_fitness=c['pb'],external_validation_fitness=('NOT_INDEPENDENT_OF_CURRENT_ATLAS' if k in old or k=='GSE253903' else 'CONDITIONAL; independently verify donor/sample overlap and counts before validation'),
      priority=c['priority'],primary_PMID=primary,primary_DOI=c.get('primary_doi',paper.get('doi','UNKNOWN')),primary_paper=paper.get('title',text(se.get('title',[]))),
      preprint_DOI=c.get('preprint_doi','NOT_VERIFIED'),all_linked_PMIDs=text(pmids),SRP=srp,parent_GSE=text(parents) or 'NONE_RECORDED',
      publication_status=text(se.get('status',[])),GEO_last_update=text(se.get('last_update_date',[])),
      source_url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={k}',extra_source=c.get('extra_source',''),
      local_evidence=f'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/{k}_metadata.txt',
      evidence_level='VERIFIED_METADATA_AND_PRIOR_ACCEPTED_PROJECT_FACTS; EXPRESSION_NOT_TESTED_THIS_TASK')
    master.append(row)
    for url in supp:filelinks.append(dict(dataset_id=k,url=url.replace('ftp://','https://'),status='LISTED_NOT_DOWNLOADED',raw_filename_not_content_verification=True))

parents_or_other=set(GEO)-set(cur)
nonrna=[]
classifications={
 'GSE150644':'All current22GSM mouse RNA/ChIP although series design mentionshuman; no submittedhumanGSM verified',
 'GSE175621':'snATAC only; notRNA', 'GSE241346':'Visiumspatial; notscRNA', 'GSE270496':'ExtracellularvesiclemiRNA/bulk; notcellRNA',
 'GSE277170':'Spatialtranscriptomics; notscRNA', 'GSE294466':'Xeniumspatial; same247238/294291study',
 'GSE316390':'Spatial same317680study; notnewpatients', 'GSE280608':'Reanalysis of260657 fifteenGSM; no newdonors',
 'GSE335789':'PBMCs notarterialwall/plaque', 'GSE271408':'CAV PBMC notarterialwall;40paperpatientsnot16GSMpatients',
 'GSE345146':'HumanbulkRNA8samples; notscRNA; parent345220mixedspecies',
 'GSE277441':'CosMx spatial coronary; notscRNA', 'GSE286575':'snATAC human aortic media; notRNA',
 'GSE314851':'Visium same314596 study; notnewRNApatients', 'GSE315246':'Xenium same314596 study; notnewRNApatients',
 'GSE215922':'Human ischemic limb MUSCLE, not arterial wall or plaque;2amputees andmouseexperiment',
}
for k in sorted(parents_or_other):
    se=GEO[k]['series'];isparent=any(x.startswith('SuperSeries') for x in se.get('relation',[]))
    nonrna.append(dict(dataset_id=k,record_type='PARENT_SERIES_NOT_NEW_COHORT' if isparent else 'OTHER_MODALITY_OR_EXCLUDED',
      main_role='EXCLUDE',exclusion_scope='EXCLUDE_AS_ADDITIONAL_SC_SN_RNA_COHORT_NOT_DELETE',
      reason=classifications.get(k,'SuperSeries: child-specific species/modality/subject counts only'),
      total_GSM=len(GEO[k]['samples']),relations=text(se.get('relation',[])),source_url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={k}'))

# Full source sample registry. Inferred keys never automatically become accepted donors.
patfile=TAB/'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'
with patfile.open(encoding='utf-8-sig') as f:accepted_patients=list(csv.DictReader(f))
for k,o in GEO.items():
    se=o['series']; relation=se.get('relation',[])
    for r in relation:
        if r.startswith(('SubSeries of:','SuperSeries of:')):
            other=r.split(': ',1)[1];par,chi=(other,k) if r.startswith('Sub') else (k,other)
            family.append(dict(parent=par,child=chi,relation='PARENT_CHILD_NOT_ADDITIVE_PATIENTS',parent_total_GSM=len(GEO.get(par,{}).get('samples',[])) or 'NOT_FETCHED',child_total_GSM=len(GEO.get(chi,{}).get('samples',[])) or 'NOT_FETCHED',patient_count=cur.get(chi,{}).get('patients','UNKNOWN_OR_OTHER_MODALITY'),source=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={k}'))
    for s in o['samples']:
        gsm=s['gsm'][0];title=text(s.get('title',[]));chars=text(s.get('characteristics_ch1',[]))
        key='UNKNOWN';stat='UNRESOLVED_NOT_INFERRED'
        if k in ('GSE247238','GSE294291'):
            m=re.search(r'CAR\d+',title);key=m.group() if m else 'UNKNOWN';stat='PATIENT_PREFIX_SUPPORTED; Seq_piece_mapping_pending'
        elif k=='GSE131778':
            m=re.search(r'rca\d+',title,re.I);key=m.group().lower() if m else 'UNKNOWN';stat='AUTHOR_GROUP_ALREADY_ACCEPTED'
        elif k=='GSE253903':
            m=re.search(r'carotid[_ ]?(\d+)',title,re.I);key=f'GSE253903::carotid_{m.group(1)}' if m else 'UNKNOWN';stat='ACCEPTED_STUDY_DECLARED_INDIVIDUAL_SUBJECT'
        elif k=='GSE198750':
            m=re.search(r'patient[_ ]?(\d+)',title,re.I);key=f'patient{m.group(1)}' if m else 'UNKNOWN';stat='RESEARCH_PATIENT_NAMING_ACCEPTED'
        elif k=='GSE237230':
            m=re.search(r'patient (\d+)',title,re.I);key=f'AAA{m.group(1)}' if m else 'UNKNOWN';stat='PATIENT_DECLARED; technical_duplicate'
        elif k in ('GSE253933','GSE253934'):key='H137' if k.endswith('933') else 'H143';stat='ONE_DONOR_MULTIPLE_REGIONS'
        elif k=='GSE184073':key='SAP_POOL_4DONORS' if 'SAP' in title else 'ACS_POOL_3DONORS';stat='POOL_NOT_INDIVIDUAL'
        samples.append(dict(dataset_id=k,gsm=gsm,title=title,organism=text(s.get('organism_ch1',[])),source_tissue=text(s.get('source_name_ch1',[])),characteristics=chars,
          assay_library_strategy=text(s.get('library_strategy',[])),patient_or_pool_key=key,key_status=stat,patient_not_equal_GSM=True,
          platform=text(s.get('platform_id',[])),relations=text(s.get('relation',[])),source_url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}'))
family=list({(x['parent'],x['child']):x for x in family}.values())
for k in cur:
    if not any(r['child']==k for r in family):
        family.append(dict(parent='NONE_RECORDED',child=k,relation='STANDALONE_SERIES_NOT_ADDITIVE_TO_REANALYSIS',parent_total_GSM='NA',child_total_GSM=len(GEO[k]['samples']),patient_count=cur[k]['patients'],source=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={k}'))
for r in family:
    ch=r['child'];se=GEO.get(ch,{}).get('series',{});pmids=se.get('pubmed_id',[])
    r.update(child_PMIDs=text(pmids),child_DOIs='; '.join(papers.get(p,{}).get('doi','UNKNOWN') for p in pmids),patient_map_table=f'{TASK}_GSM_sample_patient_ledger_v1.csv',modality=cur.get(ch,{}).get('technology','OTHER_OR_UNRESOLVED'))
    if ch in cur:
        pmid=cur[ch].get('primary_pmid')
        if pmid:r['child_PMIDs']=pmid+'; '+r['child_PMIDs']
        if cur[ch].get('primary_doi'):r['child_DOIs']=cur[ch]['primary_doi']

roles=[{k:r[k] for k in ['dataset_id','vascular_bed','primary_role','role_status','priority','question_match','patient_inference_fitness','external_validation_fitness','overlap_or_duplicate','source_url']} for r in master]
priority=[r for r in roles if r['priority'].startswith(('P1','P2'))]

# Searches are reproducible broad retrieval, not an assertion that every paper is a new cohort.
searchrows=[];screen=[]
for x in json.loads((OUT/'systematic_search.json').read_text(encoding='utf8')):
    searchrows.append(dict(database='GEO_GDS',block=x['block'],query=x['query'],reported_hits=x['count'],retrieved_ids=len(x['ids']),url=x['url']))
for db in ['pubmed','sra']:
    q=json.loads((SRC/f'esearch_{db}.json').read_text(encoding='utf8'))['esearchresult']
    searchrows.append(dict(database=db,block='all_arterial',query=q.get('querytranslation',''),reported_hits=q['count'],retrieved_ids=len(q['idlist']),url=f'local:esearch_{db}.json'))
gds=records('esummary_gds_*.json');pm=records('esummary_pubmed_*.json');sr=records('esummary_sra_*.json')
for uid,v in gds.items():
    g=v.get('accession','');title=v.get('title','');summary=v.get('summary','')
    status='DETAILED_METADATA_CURATED' if g in cur else ('OTHER_MODALITY_OR_PARENT_CURATED' if g in GEO else 'RETRIEVED_NOT_FULLY_ADJUDICATED')
    if status=='RETRIEVED_NOT_FULLY_ADJUDICATED' and re.search(r'femoral head|valve|organoid|cell line|in vitro|PBMC|peripheral blood|muscle|CRISPR',title,re.I):status='TITLE_OUT_OF_PRIMARY_TISSUE_SCOPE;not_fulltext_exclusion'
    screen.append(dict(database='GEO',id=g,title=title,status=status,source=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}',summary=summary))
for uid,v in pm.items():
    title=v.get('title','');status='PUBLICATION_LINKED_TO_CURATED_SOURCE' if uid in papers else 'CITATION_RETRIEVED_NOT_FULLTEXT_ADJUDICATED'
    screen.append(dict(database='PubMed',id=uid,title=title,status=status,source=f'https://pubmed.ncbi.nlm.nih.gov/{uid}/',summary=''))

history=[]
for k in sorted(old|{'GSE253903','GSE196943'}):
    c=cur[k]
    history.append(dict(dataset_id=k,current_route=c.get('history','HISTORICAL_LOAD_OR_PUBLIC_LEAD_NOT_PRIMARY'),
      original_scoped_record='scripts/atlas/01_integrate_annotate_major.R; scripts/atlas/02_tcell_recluster_annotate.R; scripts/atlas/05_map_gse218166.R; logs/2026-08-11/execution_log.md',
      inclusion_basis=c['fitness'],exclusion_reason_for_other_routes=('Not whole-tissue denominator' if k in ('GSE184073','GSE218166') else ('Carotid supplemental route documented2026-09-19' if k=='GSE253903' else 'See source-specific constraints')),
      documented_historical_search_reason='UNKNOWN unless explicit dated source identified; absence in inclusion list is not proof keyword failure',
      present_availability_not_past_motive=True))
reasonrows=[]
for reason,verdict,evidence in [
 ('血管床不符合当时范围','SUPPORTED_SCOPE_DIFFERENCE_NOT_PROVEN_EXCLUSION_EVENT','旧01脚本为冠脉primary；253903为颈动脉；2026-09-19另血管清单正式提出补充'),
 ('检索遗漏','UNKNOWN','无可重放原始全部query/hit/reject日志；不可把未纳入直接等同未检出'),
 ('关键词范围遗漏','UNKNOWN','无逐query命中证据'),('父子系列解析失败','UNKNOWN','无原失败回执'),('模态误判','UNKNOWN','无原排除记录'),
 ('患者映射当时不可用','UNKNOWN_AS_CAUSE','本轮已闭合12患者；不倒推原选择动机'),
 ('原始数据当时未释放','NOT_SUPPORTED_FOR_2026_ATLAS_PERIOD','GEO253903公开记录早于2026-08原atlas；历史快照缺失，不能断言每个文件当时完整可用'),
 ('技术兼容性问题','UNKNOWN_AS_CAUSE','现可独立分析不证明历史不存在技术顾虑'),
 ('已发现但未进入执行队列','UNKNOWN_BEFORE_2026_09_19','最早可核本地明确推荐为2026-09-19；文件创建时间只作辅证'),
 ('最终裁决','UNKNOWN_ORIGINAL_SEARCH_MECHANISM;SCOPE_DIFFERENCE_DOCUMENTED','无法唯一归因；不是当前结果好所以推断早期遗漏')]:
    reasonrows.append(dict(dataset_id='GSE253903',possible_reason=reason,adjudication=verdict,evidence=evidence))

gene_src=TAB/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_gene_patient_consistency_sensitivity_summary_v1.csv'
with gene_src.open(encoding='utf-8-sig') as f:genes=[r for r in csv.DictReader(f) if r['report_flag'].upper()=='TRUE']
assert len(genes)==19 and sum(float(r['logFC'])>0 for r in genes)==4
gene_register=[dict(feature_id=r['feature_id'],symbol=r['submitted_symbol'],frozen_direction='UP' if float(r['logFC'])>0 else 'DOWN',source_logFC=r['logFC'],source_FDR=r['FDR'],source_sha256=sha(gene_src),audit_action='COPIED_EXISTING_REPORT_ROW_NOT_RECOMPUTED',interpretation='C1 same-patient A+B vs noncandidate conditional contrast; not Tpex identity marker') for r in genes]
external=[]
for r in master:
    g=r['dataset_id'];role=r['primary_role']
    if role not in ('EXTERNAL_VALIDATION_COHORT','VASCULAR_BED_COMPARISON') and g!='GSE253902':continue
    external.append(dict(dataset_id=g,direction_19gene_validation='THEORETICAL_CONDITIONAL; no expression inspected',module_validation='CONDITIONAL coverage and pre-registered4up/15down or per-gene endpoint; NOT newidentityclassifier',
      same_patient_same_state_replication=('PREFERRED_FEASIBILITY_NEXT; not yet demonstrated' if g=='GSE246315' else 'UNKNOWN until CD8/state/candidate/reference coverage'),
      candidate_fraction_replication='NOT_DIRECTLY_COMPARABLE: originalsource-relative A/B selection and capturebias; independentdefinitiontransfer must be prespecified',
      vascular_bed_specificity='Same-bedtest' if 'carotid' in r['vascular_bed'] and 'femoral' not in r['vascular_bed'] else 'CONFOUNDED_DESCRIPTIVE_UNLESS_REPLICATED_WITHIN_BED_STUDY_DESIGN',
      independence_boundary=r['overlap_or_duplicate'],required_inputs='Fullgene raw counts +verifiedpatient keys +CD8/state labels independent of19genes; no thresholdretuning',
      gene_feature_coverage='UNKNOWN_NOT_TESTED',actual_validation_run=False,priority=r['priority']))

# Literature-only / access-restricted leads are not silently counted as open expression cohorts.
leads=[
 dict(id='SRP357663 / PRJNA802316',paper='GSDME-mediated Pyroptosis Promotes Atherosclerosis; PMID35527426',bed='carotid plaque',patients='2SRAexperiments; independent patients/pooling UNKNOWN',assay='scRNA per study abstract',access='PUBLIC_SRA_METADATA_AND_RAW_READ_ENDPOINT; processedbarcodecountendpointUNKNOWN',role='DESCRIPTIVE_ONLY',source='https://www.ncbi.nlm.nih.gov/sra/?term=SRP357663',next='SRA-only resource; no FASTQ retrieval ornewquantification'),
 dict(id='SRP468619 / PRJNA341431',paper='STARNET; exact linkedsingle-nucleuspublication unresolved',bed='aorticroot/internalmammaryartery andotherorgans',patients='600parentstudyCADpatients is NOT44sn/snATACexperimentpatients',assay='snRNA/snATAC subset',access='SRAmetadata public; dbGaPparent; raw/controlpermissions not verified',role='DESCRIPTIVE_ONLY',source='https://www.ncbi.nlm.nih.gov/sra/?term=SRP468619',next='Do notcount44experiments as44donors; noaccessapproval requested'),
 dict(id='SRP460237 / PRJNA1016424',paper='Spatial transcriptomics of smooth muscle cell in human atherosclerosis',bed='coronary artery',patients='2SRAexperiments; plaqueerosion/rupture/AIT study',assay='SPATIAL',access='PUBLICmetadata',role='EXCLUDE',source='https://www.ncbi.nlm.nih.gov/sra/?term=SRP460237',next='Separate spatial record, notscRNA validation'),
 dict(id='doi:10.34894/RWAHLS',paper='Depuydt2020;PMID32981416',bed='carotid',patients='18reported inpaper; publicfileaccess/clinicalDSA needsconfirmation',assay='SORT-seq scRNA;scATACseparate',access='PUBLIC_LANDING_PAGE; count/clinicalaccesscontrolledorDSA; notverifiedopenusable',role='DESCRIPTIVE_ONLY',source='https://doi.org/10.34894/RWAHLS',next='Do not countPlaqView/reanalysis asnewpatients'),
 dict(id='doi:10.34894/DDYKLL',paper='Depuydt2023;PMID38665903',bed='carotid+pairedPBMC',patients='3scRNA/scTCR;flow61 andbulkTCR10 notscRNApatients',assay='scRNA/scTCR',access='CONTROLLED_DSA_NOT_OPEN',role='EXCLUDE',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC11041750/',next='No request ordownload authorized'),
 dict(id='PMID37881939',paper='Single-Cell Transcriptomics Reveals Crucial Cell Subsets...',bed='carotid+PBMC',patients='20pairedpatients;40specimens',assay='BDRhapsody',access='ARTICLE_AND_PORTAL_PUBLIC; completearterialbarcodematrixendpoint_not_verified',role='DESCRIPTIVE_ONLY',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC10659258/',next='Truebloodportal168141PBMC isnotplaque matrix; noassumeddatadownload'),
 dict(id='PMID36547462',paper='Wang2022 femoral atlas',bed='femoral',patients='1successfullysequenced femoral sample; not3usablepatients',assay='scRNA',access='PUBLIC_ARTICLE; officialcountaccessionUNKNOWN',role='DESCRIPTIVE_ONLY',source='https://pmc.ncbi.nlm.nih.gov/articles/PMC9788114/',next='Do not manufactureGSE orreplicates'),
 dict(id='Zenodo6032099',paper='Hu2021;PMID33626908',bed='coronary/AO/PA',patients='3; sameGSE198750studyline',assay='scRNA',access='PUBLIC1.7GBprocessedfiles_NOT_DOWNLOADED',role='EXCLUDE',source='https://zenodo.org/records/6032099',next='DUPLICATE_MIRROR_NOT_NEW_COHORT'),
 dict(id='PMID40931012',paper='Integratedsingle-cellatlas2025',bed='coronary/carotid/femoral',patients='79analysis samples not79independentdonors',assay='secondaryRNAreference',access='Publicintegratedresource',role='EXCLUDE',source='https://www.nature.com/articles/s41467-025-63202-x',next='Sourcecohortsarecountedindividually;notexternalindependentvalidation'),
]
for pmid in ['35163719','36741406','38363908','42699238']:
    p=papers.get(pmid,{})
    leads.append(dict(id='PMID'+pmid,paper=p.get('title','UNKNOWN'),bed='carotid / arterial lead',patients='UNKNOWN',assay='scRNA/snRNA reported; exactmodalitynotfullyadjudicated',access='CITATION_VERIFIED; fullcountendpoint_notclosed',role='DESCRIPTIVE_ONLY',source='https://pubmed.ncbi.nlm.nih.gov/'+pmid+'/',next='Unresolvedliteraturelead; notcountedasopenindependentdataset'))

outputs=[]
architecture=[
 dict(option='KEEP_EXISTING_ATLAS_UNCHANGED',question='Shared coronary cell-state discovery',advantages='Preserves accepted states, versions and reproducibility',limitations='Not comprehensive all-artery inventory; donor and condition confounding remain',decision='KEEP_AS_FROZEN_DISCOVERY_LAYER_NOT_SOLE_PROJECT_ARCHITECTURE',actual_reintegration=False),
 dict(option='REBUILD_STRICT_CORONARY_ATLAS',question='Potential future native-coronary-only estimand',advantages='Could explicitly separate transplantation/CAV if a new question requires it',limitations='Current anatomical input is already coronary; removing disease strata changes universe and estimand, not mere naming',decision='NOT_RECOMMENDED_NOW_NO_NEW_RERUN_EVIDENCE',actual_reintegration=False),
 dict(option='LAYERED_HUMAN_ARTERY_FRAMEWORK',question='Discovery vs patient inference vs independent replication vs bed context',advantages='Keep original coronary discovery;253903 inference;independent carotid validation;aortic/femoral/CAV strata',limitations='Requires source-aware models and independent units; cannot claim a shared disease trajectory',decision='RECOMMENDED_DESIGN_ONLY_NO_AUTOMATIC_MERGE',actual_reintegration=False)]
fitness=[
 dict(dimension='Anatomicalbed',finding='Current primary4 uses coronarysubset;198750AO/PAexcluded',adjudication='NO_NEW_WRONGBED_INPUT_EVIDENCE',consequence='Maintainfrozenatlas;do notmergecarotidbythisaudit',evidence='scripts/atlas/01_integrate_annotate_major.R;reports/ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md'),
 dict(dimension='Diseaseentity',finding='CAV/nativeatherosclerosis/non-diseasedHF-tissue differ',adjudication='MATERIAL_FOR_DISEASE_INFERENCE_NOT_AUTOMATIC_DISCOVERY_INVALIDATION',consequence='Separateconditionetiology;no pooled DiseaseControl',evidence='SourceGEO;reviewedmetadata_gate'),
 dict(dimension='Donorvsrun',finding='52samplebatchNOT52donors;4rca/3patients/9Pt/26workingkeys;184073pools',adjudication='INDEPENDENTUNITMUSTBESOURCEVERIFIED',consequence='253903 acceptedpatientpairedC1 remains separate',evidence='reports/CD8-METADATA-GATE-01_orchestrator_acceptance_and_freeze.md'),
 dict(dimension='QC_doublet',finding='Authorprocessed/rawchains differ;existingprovenancewarningretained',adjudication='NOT_EQUIVALENT_CHAINS_NO_NEW_RERUN_EVIDENCE',consequence='Do notreopenScrublet/BIOLOGYfix;independentDF-equivalencependingstaysseparate',evidence='reports/UPSTREAM-PROVENANCE-REVIEW-01_orchestrator_adjudication.md'),
 dict(dimension='Normalization_graph',finding='Use priorcountclosure;NN11official/SNN15shadow separate',adjudication='NO_NEW_EXPRESSION_OR_GRAPH_REVIEW_PERFORMED',consequence='NoHarmonyorclusterreplacement',evidence='CurrentPROJECT_CURRENT.md andfrozenmethodrecords'),
 dict(dimension='Inventorycompleteness',finding='Originalcoronaryscope notallpublichumanarterialresources',adjudication='SCOPELIMITATION_CONFIRMED;HISTORICSEARCHCAUSEUNKNOWN',consequence='Registernewroleswithoutretrospectivedesignrewrite',evidence='Original01inputlist;2026-09-19otherarteryinventory;currentsearchledger')]
outputs.append(csvout('architecture_comparison',architecture))
outputs.append(csvout('existing_atlas_fitness',fitness))
for suffix,rows in [('master_inventory',master),('series_paper_patient_map',family),('GSM_sample_patient_ledger',samples),('other_modalities_and_exclusions',nonrna),('public_file_endpoints',filelinks),('roles',roles),('high_priority_supplements',priority),('inclusion_exclusion_provenance',history),('GSE253903_omission_adjudication',reasonrows),('external_validation_opportunities',external),('frozen_19_gene_register',gene_register),('search_queries',searchrows),('retrieval_screening_ledger',screen),('SRA_experiment_study_crosswalk',srat),('non_GEO_and_unresolved_literature_leads',leads),('publication_links',list(papers.values()))]:
    outputs.append(csvout(suffix,rows))

pre=json.loads((OUT/'protected_local_inputs_before_build.json').read_text(encoding='utf8'))['files'];post=protected();pmap={r['path']:r for r in post}
integrity=[dict(**r,post_bytes=pmap[r['path']]['bytes'],post_sha256=pmap[r['path']]['sha256'],unchanged=r==pmap[r['path']]) for r in pre]
assert all(r['unchanged'] for r in integrity)
outputs.append(csvout('protected_input_integrity',integrity))
assert len({r['dataset_id'] for r in master})==len(master)
assert all(k in cur for k in old|{'GSE253903'})
assert not any(r['dataset_id'] in ['GSE175621','GSE316390','GSE345146','GSE150644'] for r in master)
assert len([s for s in samples if s['dataset_id']=='GSE253903'])==12
qcs=[dict(check='Required7existingcohorts',result='PASS'),dict(check='UniqueprimaryroleperRNAseries',result='PASS'),dict(check='SpatialATACbulknotmainRNA',result='PASS'),dict(check='Frozen19genes copied4up15down',result='PASS'),dict(check='Protectedlocalinputsunchanged',result='PASS',detail=str(len(integrity))),dict(check='Expression_or_RDS_read',result='NOT_PERFORMED'),dict(check='Noanalysis_or_externalvalidation',result='PASS'),dict(check='Paper21_public18_subjectreconciliation',result='OPEN_METADATA_GAP'),dict(check='Completeclinicaldonorcoverage_allresources',result='NOT_ESTABLISHED'),dict(check='Exhaustiveglobalinventory_claim',result='NOT_CLAIMED',detail='Systematicreproducibleretrieval; unresolvedleadsandnon-prioritizedhitsretained')]
qcs.append(dict(check='ExactGSM_to_SRA_crosswalk',result='PASS_WITH_UNRESOLVED_LINKS',detail=f"{sum(not r['SRP'].startswith('NOT_') for r in master)}/{len(master)} RNAseries have linkedSRP; others remainUNKNOWN"))
outputs.append(csvout('audit_QC',qcs))
summary=dict(task=TASK,generated_utc=stamp(),status='EXECUTION_COMPLETE_SOURCE_BACKED_INVENTORY_WITH_EXPLICIT_GAPS_AWAITING_REVIEW',
 main_RNA_series=len(master),detailed_GEO_series=len(GEO),parent_other_modality_rows=len(nonrna),GSM_ledger_rows=len(samples),GEO_retrieved=len(gds),PubMed_retrieved=len(pm),SRA_experiments=len(sr),SRA_unique_studies=len(set(x['SRP'] for x in srat)),frozen_local_files_unchanged=len(integrity),reportgenes=len(genes),large_matrix_downloads=0,RDS_reads=0,scientific_analysis_runs=0,pathway_started=False,mouse_started=False,actual_external_validation=False)
savejson(OUT/'audit_summary.json',summary)
print(json.dumps(summary,ensure_ascii=False,indent=2))
