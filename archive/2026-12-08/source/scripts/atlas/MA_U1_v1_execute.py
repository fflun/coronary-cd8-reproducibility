"""MA-U1 metadata-only certificate candidate. No expression or response modeling."""
import csv,gzip,hashlib,json,re,shutil,html,xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2];O=R/'results/MA_U1_v1/run01';C=O/'source_cache';P='MA_U1_v1_'
D=R/'results/A1_TR1_IR2_v2_run03/delivery_review';M=R/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv'
MH='431a2ed4d91ea269a3aa7cac0a38e45a406e95ba384f3e2a06d272608c01cd92'
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def write(n,data):
    assert not (O/(P+n)).exists(),'Existing output '+n
    fields=list(dict.fromkeys(k for d in data for k in d))
    with open(O/(P+n),'x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)
def log(s):
    with open(O/(P+'active.log'),'a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' '+s+'\n')
qc=[]
def check(k,ok,detail=''):
    qc.append(dict(check=k,passed=bool(ok),detail=detail))
    if not ok:raise ValueError(k+': '+detail)
def cleantext(p):return re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>',' ',p.read_text(encoding='utf-8'))))
sources={
 'REG':(R/'results/A1_TR1_IR2_v2_run03/tables/unit_registry_freeze.csv','FROZEN_LOCAL_METADATA'),
 'META':(D/'existing_source_metadata.csv','FROZEN_LOCAL_METADATA'),
 'COUNT':(M,'FROZEN_LOCAL_METADATA'),
 'IR2':(R/'reports/MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR2_v2_controller_acceptance.md','CONTROLLER_ACCEPTANCE'),
 'GEO_L':(C/'GSE251907_family.soft.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251907'),
 'GEO_S':(C/'GSE182950_family.soft.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182950'),
 'GEO_C':(C/'GSE97310_family.soft.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97310'),
 'GEO_WI':(C/'GSE149069_family.soft.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149069'),
 'FIG':(C/'figshare_21900735.json','https://api.figshare.com/v2/articles/21900735'),
 'PAPER_L':(C/'Lavillegrand_methods.html','https://pmc.ncbi.nlm.nih.gov/articles/PMC12019644/'),
 'PAPER_WI':(C/'Winkels2018_cached.html','https://pmc.ncbi.nlm.nih.gov/articles/PMC5993603/'),
 'PUB':(C/'publications.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/search'),
 'SEARCH':(O/(P+'source_search_audit.md'),'BOUNDED_TWO_ROUND_SEARCH_AUDIT')}
def main():
    check('preflight exists',(O/(P+'preflight_inputs.csv')).exists())
    for r in read(O/(P+'preflight_inputs.csv')):check('input unchanged '+r['path'],sha(Path(r['path']))==r['pre_sha256'])
    check('membership SHA',sha(M)==MH)
    # Only categorical identity/decision fields retained; RNA/program columns unused.
    fields=['cell_key','dataset','accession','source_barcode','biological_unit','T_status','CD8_status']
    with open(M,encoding='utf-8-sig',newline='') as f:cells=[{k:r[k] for k in fields} for r in csv.DictReader(f)]
    meta=read(D/'existing_source_metadata.csv');md={r['cell_key']:r for r in meta}
    check('metadata keys exact',len(md)==len(meta)==15593 and set(md)=={r['cell_key'] for r in cells})
    reg=read(sources['REG'][0]);old=read(D/'comparability_units.csv');oldmap={r['unit_id']:r for r in old}
    check('29 registry keys',len(reg)==len(oldmap)==29 and {r['biological_unit'] for r in reg}==set(oldmap))
    counts=defaultdict(lambda:[0,0,0]);byunit=defaultdict(list)
    for r in cells:
        check('metadata unit '+r['cell_key'],md[r['cell_key']]['biological_unit']==r['biological_unit'] and md[r['cell_key']]['cohort_id']==r['dataset'])
        check('CD8 subset '+r['cell_key'],r['CD8_status']!='KEEP' or r['T_status']=='KEEP')
        a=counts[r['biological_unit']];a[0]+=1;a[1]+=r['T_status']=='KEEP';a[2]+=r['CD8_status']=='KEEP';byunit[r['biological_unit']].append(r)
    check('frozen denominators',tuple(map(sum,zip(*counts.values())))==(15593,5059,1757))
    check('exact 29 count keys',set(counts)==set(oldmap))
    for r in read(D/'unit_denominators.csv'):
        check('accepted unit denominator '+r['unit_id'],counts[r['unit_id']]==[int(r['n_QC']),int(r['n_T_KEEP']),int(r['n_CD8_KEEP'])])
    # Verify exact source anchors before deriving any facts.
    soft={}
    for key in ['GEO_L','GEO_S','GEO_C','GEO_WI']:
        with gzip.open(sources[key][0],'rt',encoding='utf-8') as f:soft[key]=f.read()
        check(key+' metadata only','!sample_table_begin' not in soft[key].lower())
    check('Lavillegrand duplicate lane anchor','duplicate lanes' in soft['GEO_L'] and 'Hashtag 11 to 13: 3 pools of 2 aortas' in soft['GEO_L'])
    check('G3 G4 official file descriptions',all(s in soft['GEO_L'] for s in ['G3_2_filtered_feature_bc_matrix','G4_2_filtered_feature_bc_matrix','GSM7989838','GSM7989841']))
    check('Slenders five two-aorta pools','n=5 pools' in soft['GEO_S'] and '2 aortas were pooled' in soft['GEO_S'])
    check('Winkels ten-aorta single GEM','10 individual aortas were pooled for one GEM preparation' in soft['GEO_WI'])
    check('Winkels source paper12w','12 weeks' in cleantext(sources['PAPER_WI'][0]) and '8-week old, female' in cleantext(sources['PAPER_WI'][0]))
    fig=json.loads(sources['FIG'][0].read_text(encoding='utf-8'));check('Figshare exact record',fig['id']==21900735)
    # Output all required fields with explicit provenance, including unknown values.
    units=[];provenance=[];unknown=[];changes=[];denoms=[]
    fieldnames=list(old[0])+['registered_unit_id','physical_source_id','independent_collection_id','pairing_id','pool_observation_status','certification_status','scope_role','source_age_scope','feeding_regimen_context']
    for rr in reg:
        uid=rr['biological_unit'];cohort=rr['dataset'];u={k:'UNKNOWN' for k in fieldnames};evidence={}
        def setv(k,v,src='REG',loc='',rule='',status='OBSERVED_SOURCE'):
            u[k]=v;evidence[k]=(src,loc or uid,rule,status)
        for k,v in [('unit_id',uid),('registered_unit_id',uid),('cohort_id',cohort),('accession',rr['accession']),('condition_raw',rr['condition_strata'])]:setv(k,v)
        for k in ['platform','source_library_ids','HTO_key','tissue_raw','enrichment_selection']:
            if oldmap[uid].get(k):setv(k,oldmap[uid][k],'META',uid+' categorical fields','Retain observed source namespace/label, not independent certification','DERIVED_WITH_RULE')
        for k,v in zip(['n_QC','n_T_KEEP','n_CD8_KEEP'],counts[uid]):setv(k,v,'COUNT',uid,'count frozen cells per unit and status','DERIVED_WITH_RULE')
        for k,v in [('denominator_version','FROZEN_IR2_RUN03'),('denominator_hash',MH),('denominator_status','FROZEN'),('denominator_population','15593 QC; T_KEEP5059; CD8_KEEP1757'),('zero_vs_missing','integer0=observed_count; UNKNOWN=not_verified; NOT_APPLICABLE=not_applicable')]:setv(k,v,'COUNT',uid,'Current membership, not registry historical T/CD8 counts','DERIVED_WITH_RULE')
        setv('count_layer_available','ACCEPTED_NATIVE_RAW_COUNTS_NOT_REOPENED','IR2','Expression and final delivery authority')
        setv('raw_count_provenance','IR2 acceptance native_RNA counts; metadata-only evidence this task','IR2','Expression and final delivery authority')
        setv('pool_independence','UNKNOWN','SEARCH','No individual-member roster / explicit disjointness verification',status='UNKNOWN')
        setv('independence_status','UNKNOWN','SEARCH','Do not infer biological independence from registered names',status='UNKNOWN')
        setv('certification_status','PROPOSED_CERTIFIED_METADATA_WITH_LIMITATIONS','SEARCH','No statistical authorization','DERIVED_WITH_RULE')
        setv('allowed_role','REFERENCE_DESCRIPTION_ONLY; independent_state_replication_NOT_CERTIFIED','SEARCH','Unit provenance limitation','DERIVED_WITH_RULE')
        setv('scope_role','NO_DISEASE_OR_STATE_ANALYSIS_AUTHORIZATION','REG',uid,'Frozen task boundary','DERIVED_WITH_RULE')
        if cohort=='Lavillegrand2024':
            src='GEO_L';h=int(uid.split('Hashtag')[1]);condition='Continuous' if h<=5 else ('Alternate' if h<=10 else 'Healthy_chow')
            for k,v in [('source_library_ids','GSE251907_G3|GSE251907_G4'),('technical_lane_ids','library1:G3_2|library2:G4_2'),('HTO_key','Hashtag'+str(h)),('pool_id','GSE251907::Hashtag'+str(h)),('physical_source_id','GSE251907::Hashtag'+str(h)),('pool_size',2),('pool_observation_status','OBSERVED_TWO_AORTA_POOL'),('source_collection_id','GSE251907_combined_13_pool_cell_suspension'),('technical_replicate_group','GSE251907_same_pool_across_G3_G4'),('genotype','Ldlr-/-' if h<=10 else 'C57BL6/J_WT'),('condition_analysis_candidate',condition),('tissue_harmonized','Aorta'),('anatomic_site','Aorta; thoracic-only subsite not confirmed'),('plaque_ATLO_other','WHOLE_AORTA_NOT_ISOLATED_PLAQUE'),('enrichment_selection','viable_Ter119neg_intravascular_CD45neg_CD45pos'),('platform','10x_3prime_v3'),('membership_evidence','Unique Hashtag pool before all preparations combined; duplicate Chromium lanes, not duplicate biological units')]:setv(k,v,src,'GSM7989838/GSM7989841 extract_protocol; description')
            setv('biological_unit_type','UNKNOWN',src,'Pool observed; disjoint_pool category not asserted without member evidence','Pool entity not a single mouse','UNKNOWN')
            setv('feeding_regimen_context','Study protocol: alternate4HFD+8chow+4HFD vs continuous last8HFD of16-week protocol; scRNA-specific collection-time mapping UNKNOWN','PAPER_L','Diet protocol and Single cell RNA-seq of aortic leukocytes','Do not interpret frozen suffix16w as16HFD weeks','DERIVED_WITH_RULE')
            setv('diet','HFD_alternating_schedule' if h in range(6,11) else ('HFD_continuous_schedule' if h<=5 else 'Chow'),src,'Hashtag scheme')
            setv('paired_structure','TECHNICAL_DUPLICATE_LANES; mouse/tissue pairing UNKNOWN',src,'duplicate lanes')
            setv('nonestimable_reason','Individual pool nonoverlap / full unit covariates unknown; healthy contrast mixes genotype and diet','SEARCH','Bounded reconciliation','DERIVED_WITH_RULE')
        elif cohort=='Slenders2022':
            src='GEO_S';h=uid.split('Hashtag')[1]
            for k,v in [('source_library_ids','GSM5543540:F7_2'),('technical_lane_ids','F7_2; sequencer_lane_UNKNOWN'),('HTO_key','Hashtag'+h),('pool_id','GSE182950::Hashtag'+h),('physical_source_id','GSE182950::Hashtag'+h),('source_collection_id','GSM5543540_combined5pools'),('pool_size',2),('pool_observation_status','OBSERVED_TWO_AORTA_POOL'),('genotype','Ldlr-/-; C57BL6/J_background'),('condition_analysis_candidate','HFD13w_isotype_last4w'),('diet','HFD_15percent_milkfat_1.25percent_cholesterol'),('feeding_duration',13),('duration_unit','weeks'),('duration_reference','HFD exposure before sacrifice'),('intervention','rat_IgG2b_isotype_100ug_IP_twice_weekly_last4weeks'),('tissue_harmonized','Whole_aorta'),('anatomic_site','Aorta'),('plaque_ATLO_other','WHOLE_AORTA_NOT_ISOLATED_PLAQUE'),('enrichment_selection','viable_Ter119neg_IV_CD45neg_CalceinAMpos; adjusted_approximately50percent_leukocytes'),('platform','10x_3prime_v3'),('membership_evidence','Five separately Hashtag-labeled two-aorta pools combined before loading'),('biological_unit_type','UNKNOWN')]:setv(k,v,src,'GSM5543540; series overall_design',status='UNKNOWN' if k=='biological_unit_type' else 'OBSERVED_SOURCE')
            setv('nonestimable_reason','Only one condition in five current units; no condition contrast','REG',uid,'All frozen condition labels HFD13w','DERIVED_WITH_RULE')
        elif cohort=='Cochain2018':
            src='GEO_C';cond=rr['condition_strata'];gsm={'11w_HFD':'GSM2882367','20w_HFD':'GSM2561498','healthy_aorta':'GSM2882368'}[cond]
            for k,v in [('source_library_ids',gsm),('physical_source_id',gsm),('source_collection_id',gsm),('biological_unit_type','source_library'),('pool_observation_status','POOL_STATUS_UNKNOWN; name_not_proof'),('condition_analysis_candidate',cond),('genotype','Ldlr-/-'),('sex','male'),('tissue_harmonized','Aorta'),('anatomic_site','Aorta'),('plaque_ATLO_other','WHOLE_AORTA_NOT_A11_A12'),('enrichment_selection','viable_CD45pos_leukocytes'),('platform','10x_3prime_v2'),('diet','control_chow' if cond=='healthy_aorta' else 'high_fat_high_cholesterol'),('membership_evidence','One deposited source sample per selected condition; pool mouse roster/size not in inspected records')]:setv(k,v,src,gsm+' characteristics/extract_protocol','match unique condition-specific source within frozen three-condition selection','DERIVED_WITH_RULE')
            if cond!='healthy_aorta':
                setv('feeding_duration',11 if cond=='11w_HFD' else 20,src,gsm+' treatment');setv('duration_unit','weeks',src,gsm+' treatment');setv('duration_reference','HFD exposure before sacrifice',src,gsm+' treatment')
            setv('nonestimable_reason','Single source sample per condition; mouse/pool size and independence UNKNOWN','SEARCH','GEO plus inaccessible original article; search exhausted','DERIVED_WITH_RULE')
        elif cohort=='Winkels2018':
            src='GEO_WI';wd=rr['condition_strata']=='12w_WD';gsm='GSM4489574' if wd else 'GSM4489573'
            for k,v in [('source_library_ids',gsm),('physical_source_id',gsm+'_10aorta_pool'),('source_collection_id',gsm+'_GEM'),('pool_id',gsm+'_10aorta_pool'),('pool_size',10),('pool_observation_status','OBSERVED_ONE_POOL_PER_CONDITION'),('biological_unit_type','source_library'),('genotype','ApoE-/-; C57BL6/J'),('diet','WD' if wd else 'CD_chow'),('condition_analysis_candidate','WD' if wd else 'CD'),('platform','10x_3prime_v2'),('enrichment_selection','viable_CD45pos_leukocytes_NOT_CD4_only'),('tissue_harmonized','Aorta'),('anatomic_site','Aorta'),('plaque_ATLO_other','WHOLE_AORTA'),('membership_evidence','10 individual aortas pooled into one GEM for each condition')]:setv(k,v,src,gsm+' characteristics/extract_protocol')
            for k,v in [('sex','female'),('age_at_start',8),('age_at_collection',20),('age_unit','weeks'),('feeding_duration',12),('duration_unit','weeks'),('duration_reference','CD/WD exposure in linked2018 protocol')]:setv(k,v,'PAPER_WI','Figure1b and cohort collection description','age at collection8+12; GEO links PMID29545366; not individual age measurement','DERIVED_WITH_RULE')
            setv('source_age_scope','linked2018 protocol, not individual mouse record','PAPER_WI','Figure1b')
            setv('nonestimable_reason','One10-aorta pool/GEM per condition; pool size10 is not n10','GEO_WI',gsm+' extract_protocol','no within-condition replicates','DERIVED_WITH_RULE')
        else:
            src='FIG';atlo='ATLO' in uid
            for k,v in [('tissue_harmonized','ATLO_remainder_aorta' if atlo else 'Isolated_plaque'),('anatomic_site','remaining_aorta_after_plaque_removal' if atlo else 'manually_dissected_aortic_plaque'),('plaque_ATLO_other','ATLO' if atlo else 'PLAQUE'),('age_at_collection','78-85'),('age_unit','weeks'),('diet','standard_rodent_chow'),('source_age_scope','Figshare study-level range; per-unit identity mapping UNKNOWN'),('membership_evidence','Three source collection designs described; F/S/T and batch-to-mouse/pool mapping not explicitly supplied')]:setv(k,v,src,'description: animal housing and collection methods','study-level context, not inferred individual membership','DERIVED_WITH_RULE')
            setv('genotype','Apoe-/-_study_plaque_ATLO_context; exact_unit_mapping_UNKNOWN',src,'description','Do not certify mouse identity from label','DERIVED_WITH_RULE')
            setv('physical_source_id','UNKNOWN','SEARCH','F/S/T names are only source labels',status='UNKNOWN')
            setv('biological_unit_type','UNKNOWN','SEARCH','Three source designs cannot be assigned to unit keys by initials',status='UNKNOWN')
            setv('nonestimable_reason','ATLO/plaque different compartments; exact source collection, pool/mouse pairing and enrichment mapping unknown','SEARCH','Two round source reconciliation','DERIVED_WITH_RULE')
        # No quantitative lesion measurements or fictitious individual mouse IDs inferred.
        setv('estimable_contrast_ids','NONE_CERTIFIED','SEARCH','Independent units unresolved or no replication/contrast','DERIVED_WITH_RULE')
        setv('source_record','|'.join(sorted({x[0] for x in evidence.values()})),'SEARCH','Field-level provenance sidecar','DERIVED_WITH_RULE')
        setv('field_completeness',round(sum(v!='UNKNOWN' for v in u.values())/len(u),4),'SEARCH','non-UNKNOWN field fraction; not evidence strength','DERIVED_WITH_RULE')
        for k,v in u.items():
            src,loc,rule,stat=evidence.get(k,('SEARCH','No qualifying evidence after bounded lookup','Do not substitute zero, infer IDs or transfer study-only parameters','UNKNOWN'))
            path,url=sources[src]
            provenance.append(dict(entity_type='unit',entity_id=uid,field=k,value=v,evidence_status=stat,source_id=src,source_path=str(path),source_sha256=sha(path),source_url=url,locator=loc,raw_value_or_anchor=str(v) if stat!='UNKNOWN' else 'NOT_FOUND_OR_NOT_ASSIGNABLE',derivation_rule=rule))
            ov=oldmap[uid].get(k,'ABSENT')
            if str(ov)!=str(v):changes.append(dict(unit_id=uid,field=k,old_value=ov,new_value=v,evidence_status=stat,source_id=src,locator=loc))
            if stat=='UNKNOWN':unknown.append(dict(entity_id=uid,field=k,status='UNKNOWN',reason=loc,impact='No inference from missing metadata; see contrast restriction',action='CONTROLLER_REVIEW_ONLY; no new expression work'))
        units.append(u);denoms.append({k:u[k] for k in ['unit_id','cohort_id','n_loaded','n_QC','n_T_KEEP','n_CD8_KEEP','denominator_version','denominator_hash','denominator_status','zero_vs_missing']})
    write('comparability_units.csv',units);write('unit_denominators.csv',denoms);write('field_changes.csv',changes)
    log('U1/U3 29 unit records and denominators closed; UNKNOWNs explicit')
    # Relationships retain observed lane namespaces without multiplying denominators.
    um={u['unit_id']:u for u in units};mapping=[];bio=[]
    for oldr in read(D/'source_mapping.csv'):
        u=um[oldr['unit_id']];lib=oldr['source_library_namespace'];co=u['cohort_id']
        gsm=('GSM7989838' if lib.endswith('_G3') else 'GSM7989841') if co=='Lavillegrand2024' else (u['source_library_ids'] if co!='Wang2023' else 'UNKNOWN')
        mapping.append(dict(cohort_id=co,registered_unit_id=u['unit_id'],source_library_namespace=lib,physical_source_id=u['physical_source_id'],official_sample_id=gsm,technical_lane_id=('library1:G3_2' if lib.endswith('_G3') else 'library2:G4_2') if co=='Lavillegrand2024' else 'UNKNOWN',fraction=u['enrichment_selection'],HTO_key=u['HTO_key'],independent_collection_id=u['independent_collection_id'],pairing_id=u['pairing_id'],source_id={'Lavillegrand2024':'GEO_L','Slenders2022':'GEO_S','Cochain2018':'GEO_C','Winkels2018':'GEO_WI','Wang2023':'META|FIG'}[co],evidence_status='DERIVED_WITH_RULE',rule='Observed library namespace + official description where available; no biological n from lane count'))
    for u in units:bio.append(dict(cohort_id=u['cohort_id'],registered_unit_id=u['unit_id'],physical_source_id=u['physical_source_id'],mouse_id=u['mouse_id'],pool_id=u['pool_id'],pool_size=u['pool_size'],independent_collection_id=u['independent_collection_id'],pairing_id=u['pairing_id'],pool_independence=u['pool_independence'],membership_evidence=u['membership_evidence']))
    check('source mapping29 keys',set(r['registered_unit_id'] for r in mapping)==set(um))
    check('one biological row per registered key',len(bio)==29)
    check('relation distinct key join denominator closure',sum(um[k]['n_QC'] for k in set(r['registered_unit_id'] for r in mapping))==15593)
    write('source_mapping.csv',mapping);write('biological_membership.csv',bio)
    contrasts=[]
    def contrast(cid,co,groups,disp,reason,estimand,n,genotype='UNKNOWN',batch='UNKNOWN',pairing='UNKNOWN'):
        contrasts.append(dict(contrast_id=cid,cohort_id=co,scientific_question='Metadata-only within-cohort design feasibility',groups=groups,tissue_model_compatibility='ATLO_vs_PLAQUE_DISTINCT_COMPARTMENTS' if co=='Wang2023' else 'aorta_within_source_protocol',enrichment_compatibility='UNKNOWN' if co=='Wang2023' else 'same_recorded_within_cohort_selection',genotype_compatibility=genotype,intervention_context='protocol-specific; no stage ordering',condition_coding_evidence={'Wang2023':'REG|META|FIG','Lavillegrand2024':'GEO_L|PAPER_L','Slenders2022':'GEO_S','Cochain2018':'GEO_C','Winkels2018':'GEO_WI|PAPER_WI'}[co],independent_units_per_group=n,pairing_structure=pairing,batch_confounding=batch,raw_count_availability='IR2 accepted native counts; not reopened',denominator='FROZEN_IR2_RUN03; n_QC/T_KEEP/CD8_KEEP by registered unit',estimand=estimand,covariates_available='See29unit fields; UNKNOWN not imputed',design_rank_or_aliasing='NOT_COMPUTED; no response fitted; independence/replication gate first',proposed_method='NONE_AUTHORIZED; metadata certification only',allowed_claim='source design/limitations only',forbidden_claim='disease/time effects; cells as n; target identity; statistics authorized',disposition=disp,reason=reason))
    for a,b in [('11w_HFD','20w_HFD'),('11w_HFD','healthy_aorta'),('20w_HFD','healthy_aorta')]:contrast('Cochain_'+a+'_vs_'+b,'Cochain2018',a+'|'+b,'DESCRIPTIVE_ONLY','One source sample per group; no within-condition replication; pool membership unknown','source-condition description, not disease progression effect','UNKNOWN biological;1source/group','same_Ldlr-/-','source_sample and condition inseparable')
    contrast('Lavillegrand_Continuous_vs_Alternate','Lavillegrand2024','Continuous|Alternate','UNKNOWN_PENDING_SOURCE','5 distinct labeled pools per group observed; explicit individual-member/disjointness and unit-level covariate map not recovered','diet-regimen contrast only if separately certified later','UNKNOWN certified independent;5registered pools/group','same_Ldlr-/-','both groups share duplicate lanes; collection/cage effects UNKNOWN','technical_duplicate_lanes_not_pairs')
    for diet in ['Continuous','Alternate']:contrast('Lavillegrand_'+diet+'_vs_Healthy','Lavillegrand2024',diet+'|Healthy_chow','NON_ESTIMABLE','Pure diet/disease effect inseparable from Ldlr genotype vs WT control; no inference from labeled pool n','isolated diet effect cannot be identified; combined genotype/diet context descriptive only','UNKNOWN certified independent;registered5vs3','CONFOUNDED_Ldlr_vs_WT','shared technical lanes; genotype/diet aliasing')
    contrast('Slenders_within_condition','Slenders2022','HFD13w_isotype','NON_ESTIMABLE','Only one current condition; no within-cohort condition contrast','NOT_APPLICABLE','UNKNOWN certified independent;5registered pools','same_Ldlr-/-','single shared library')
    contrast('Wang_ATLO_vs_Plaque','Wang2023','ATLO|Plaque','UNKNOWN_PENDING_SOURCE','Exact source mouse/pool, paired tissue and fraction mapping unresolved; do not infer pairing from F/batch','tissue-associated description only; not disease progression','UNKNOWN;4ATLO/2plaque registered','study Apoe context; exact mapping UNKNOWN')
    contrast('Wang_genotype_condition','Wang2023','Unassigned','NON_ESTIMABLE','Current6registered units lack a registered verified WT/control condition; no new source units allowed','NOT_APPLICABLE','UNKNOWN;6registered')
    contrast('Winkels_WD_vs_CD','Winkels2018','WD|CD','DESCRIPTIVE_ONLY','One10aorta pooledGEM per condition;10mice/pool not10 expression replicates','source diet-condition description only','1source pool/group; no replicated group','same_ApoE-/-','GEM/library and condition inseparable')
    for x in contrasts:
        for k,v in x.items():provenance.append(dict(entity_type='contrast',entity_id=x['contrast_id'],field=k,value=v,evidence_status='DERIVED_WITH_RULE',source_id=x['condition_coding_evidence'],source_path=str(O/(P+'comparability_units.csv')),source_sha256=sha(O/(P+'comparability_units.csv')),source_url='see unit source IDs',locator='cohort_id='+x['cohort_id'],raw_value_or_anchor=v,derivation_rule='Frozen SPEC: no independence/replication imputation; no response fit'))
    write('comparability_contrasts.csv',contrasts);write('field_provenance.csv',provenance);write('unknown_conflict_log.csv',unknown)
    roles=[dict(cohort_id=c,contrast_id='COHORT',allowed_role='reference_description_with_tissue/selection_flags',independent_state_replication='NOT_CERTIFIED',formal_condition_analysis='NOT_AUTHORIZED',reason='Unit metadata certification does not authorize next stage') for c in sorted({u['cohort_id'] for u in units})]
    roles += [dict(cohort_id=x['cohort_id'],contrast_id=x['contrast_id'],allowed_role=x['disposition'],independent_state_replication='NOT_CERTIFIED',formal_condition_analysis='NOT_AUTHORIZED',reason=x['reason']) for x in contrasts]
    write('allowed_roles.csv',roles)
    pub=ET.fromstring((C/'publications.xml').read_bytes());pm={x.findtext('id'):x for x in pub.findall('.//result')}
    publications=[]
    for co,acc,pid in [('Lavillegrand2024','GSE251907','39232165'),('Slenders2022','GSE182950','34897380'),('Cochain2018','GSE97310','29545365'),('Winkels2018','GSE149069','29545366')]:
        a=pm[pid];publications.append(dict(cohort_key=co,accession=acc,publication_id='PMID'+pid,doi=a.findtext('doi'),publication_year=a.findtext('pubYear'),publication_title=a.findtext('title'),relationship='GEO_citation' if co!='Lavillegrand2024' else 'original_paper_data_availability_names_accession',source_reuse_note='GEO2020deposition cites2018paper; not new independent replicate' if co=='Winkels2018' else ('InternalSlenders2022key differs from linkedGil-Pulido2022author; key retained' if co=='Slenders2022' else 'No additional cohort imported'),evidence='GEO family + publications.xml' if co!='Lavillegrand2024' else 'PAPER_L data availability + publications.xml'))
    publications.append(dict(cohort_key='Wang2023',accession='Figshare_21900735',publication_id='DOI10.1038/s44161-023-00218-w',doi='10.1038/s44161-023-00218-w',publication_year='2023',publication_title='Pairing of single-cell RNA analysis and T cell antigen receptor profiling indicates breakdown of T cell tolerance checkpoints in atherosclerosis',relationship='original_publisher_metadata + authorFigshare record',source_reuse_note='Wang publisher method fetch not usable; exact perunit collection remains UNKNOWN',evidence='source_search_audit + Figshare21900735v2; local publisher access response NOT_EVIDENCE'))
    write('source_accession_publication_map.csv',publications)
    source_records=[]
    for key,(p,url) in sources.items():source_records.append(dict(source_id=key,path=str(p),bytes=p.stat().st_size,sha256=sha(p),url=url,access_date='2026-09-07',content_status='METADATA_OR_METHODS_USED',note='cached official copy' if p.name.endswith(('.soft.gz','cached.html','.json')) else 'frozen or directed evidence'))
    for r in read(O/(P+'directed_retrieval_log.csv')):
        p=C/r['file'];source_records.append(dict(source_id='RETRIEVAL_'+r['file'],path=str(p),bytes=p.stat().st_size if p.exists() else 'UNKNOWN',sha256=sha(p) if p.exists() else 'UNKNOWN',url=r['url'],access_date=r['access_time'],content_status='ACCESS_RESPONSE_NOT_SOURCE_EVIDENCE' if r['file']=='Wang_methods.html' else r['status'],note='HTTP success alone not source validation; see bounded audit'))
    write('source_manifest.csv',source_records)
    check('no changed scope',all('target' not in k.lower() for k in units[0]))
    check('no inferential contrast claimed',not any(x['disposition']=='DESIGN_ESTIMABLE_PENDING_POWER' for x in contrasts))
    write('qc_checks.csv',qc)
    post=[]
    for r in read(O/(P+'preflight_inputs.csv')):
        p=Path(r['path']);h=sha(p);post.append(dict(**r,post_bytes=p.stat().st_size,post_sha256=h,unchanged=h==r['pre_sha256']))
    check('all frozen input pre/post',all(r['unchanged'] for r in post));write('input_pre_post.csv',post)
    log('U2/U4/U5 complete; no response, matrix, RDS, ADT, HTO or human inputs read; proposed PASS WITH LIMITATIONS')
    print(json.dumps(dict(units=len(units),source_mapping_rows=len(mapping),denominators=list(map(sum,zip(*counts.values()))),contrast_dispositions=Counter(x['disposition'] for x in contrasts),unknown_fields=len(unknown),hard_conflicts=0),indent=2))
if __name__=='__main__':
    try:main()
    except Exception as e:
        log('RETURN / INPUT OR SEMANTIC CONFLICT: '+type(e).__name__+': '+str(e));raise
