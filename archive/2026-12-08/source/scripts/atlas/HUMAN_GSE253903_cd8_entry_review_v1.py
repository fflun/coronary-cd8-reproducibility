"""Controller's local Phase A review, derived only from preserved evidence tables.
No RDS, network, QC refit, scoring, graph construction, clustering or state discovery.
"""
import csv, gzip, hashlib, json, sys
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/controller_review_v1'
PREFIX='HUMAN-GSE253903-CD8-ENTRY-STATE-01'
def h(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def rows(p):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def truth(v):
    assert str(v).lower() in ('true','false'),v
    return str(v).lower()=='true'
def val(r,g):return int(float(r['observed_count_'+g]))
def det(r,genes):return [g for g in genes if val(r,g)>0]
T=['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2']
AB=['TRAC','TRBC1','TRBC2']
G=['TRDC','TRGC1','TRGC2','TRDV1','TRDV2','TRDV3','TRGV9']
NK=['KLRD1','KLRC1','KLRF1','FCGR3A','XCL1','XCL2','NCAM1','FCER1G','TYROBP']
COMP={'myeloid':['LST1','LYZ','S100A8','S100A9','CSF1R'],'B':['MS4A1','CD79A','CD79B'],'stromal':['COL1A1','COL1A2','DCN','LUM'],'endo':['VWF','PECAM1','EMCN','KDR']}
def signals(r,genes):return ','.join(f'{g}:{val(r,g)}' for g in genes if val(r,g)>0) or 'none_detected'
def brief(r):
    return dict(cell_key=r['cell_key'],gsm=r['gsm'],cluster=r['feasibility_cluster'],old_role=r['coarse_identity'],old_P=truth(r['provisional_CD8']),old_proposal=r['proposed_entry_action'],T=signals(r,T),CD8=signals(r,['CD8A','CD8B','CD4']),gamma=signals(r,G),NK=signals(r,NK),cytotoxic=signals(r,['NKG7','GNLY','PRF1','GZMB','GZMH']),competing=';'.join(k+'='+signals(r,gs) for k,gs in COMP.items() if det(r,gs)) or 'none_detected',innate_reg=signals(r,['SLC4A10','KLRB1','TRAV1-2','FOXP3','IL2RA']),nFeature=r['nFeature'],nCount=r['nCount'],mt=r['percent_mt'],scrublet=r['scrublet_score'],NN_T=r['nn_T_evidence_fraction'],NN_P=r['nn_P_fraction'],NN_same_source_n=r['nn_same_source_n'],NN_same_source_P=r['nn_same_source_P_fraction'])
def writecsv(p,rs):
    assert rs
    with p.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def prepare():
    OUT.mkdir(exist_ok=False)
    manifest=ROOT/'results/tables'/f'{PREFIX}_output_manifest.json'
    assert h(manifest)=='4c5efb7a5f40b89a86926fe4cbb0dfafa84a5e544c36a64818c8ac60ea3cb5c1'
    m=json.loads(manifest.read_text(encoding='utf-8'))
    for x in m['artifacts']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and h(p)==x['sha256'],x['path']
    ev=rows(ROOT/'results/tables'/f'{PREFIX}_entry_cell_evidence.csv.gz')
    P=[r for r in ev if truth(r['provisional_CD8'])];O=[r for r in ev if not truth(r['provisional_CD8'])]
    assert len(ev)==4705 and len({r['cell_key'] for r in ev})==4705 and len(P)==4179 and len(O)==526
    assert all(truth(r['singlet_eligible']) and not truth(r['doublet_prediction']) for r in ev)
    assert all(len(det(r,T))>=1 and len(det(r,['CD8A','CD8B']))>=1 for r in O)
    assert all(sum(g in det(r,G) for g in ['TRDC','TRGC1','TRGC2'])==int(r['n_gamma_core_detected']) for r in ev)
    for name,rr in [('hold58',[r for r in P if r['proposed_entry_action']=='HOLD_LINEAGE_OR_QUALITY']),('outside35',[r for r in P if not truth(r['T_enriched_cluster'])]),('outside526',O)]:
        writecsv(OUT/f'{name}_inspection.csv',[brief(r) for r in rr])
    snap={p:dict(sha256=h(ROOT/p),bytes=(ROOT/p).stat().st_size) for p in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']}
    dump(OUT/'input_check.json',dict(time=datetime.now(timezone.utc).isoformat(),parent_manifest_sha256=h(manifest),parent_files_verified=len(m['artifacts']),P=len(P),O=len(O),real_RDS_reads=0,SSH_attempts=0,administrative_start=snap))
    print('INPUT_AND_EVIDENCE_PRECHECK_PASS',len(ev),len(m['artifacts']))

RULES=ROOT/'reports'/f'{PREFIX}_entry_rules_reviewed_v1.md'
TABLES=ROOT/'results/tables'
def num(r,k):return None if r[k] in ('NA','') else float(r[k])
def adequate_t(r):return bool(det(r,T[:3]) and det(r,AB))
def marker_conflicts(r):return [k for k,gs in COMP.items() if len(det(r,gs))>=2]
def outside35(r):
    if (adequate_t(r) and val(r,'CD8B')>0 and not truth(r['cross_lineage_flag'])
        and not truth(r['additional_gamma_codetection_review']) and not truth(r['innate_codetection_review'])
        and num(r,'nn_T_evidence_fraction') is not None and num(r,'nn_T_evidence_fraction')>=0.5
        and num(r,'nn_P_fraction') is not None and num(r,'nn_P_fraction')>0):
        return 'rescue_candidate','T_CD8B_PLUS_SAVED_T_P_NEIGHBORS_NOT_APPROVED_ENTRY'
    if (num(r,'nn_P_fraction')==0 and num(r,'nn_T_evidence_fraction') is not None
        and num(r,'nn_T_evidence_fraction')<0.5 and val(r,'FCER1G')>0 and val(r,'TYROBP')>0
        and (val(r,'FCGR3A')>0 or marker_conflicts(r))):
        return 'keep_outside','COMBINED_NONT_CONTEXT_AND_POOR_T_NEIGHBOR_SUPPORT_NOT_DOUBLET_DIAGNOSIS'
    return 'unresolved','RNA_T_CD8B_PRESENT_BUT_LOCAL_LINEAGE_OR_DEPTH_EVIDENCE_INSUFFICIENT'
def outside526(r):
    if truth(r['cross_lineage_flag']):return 'unresolved_cross_lineage','T_CD8_COEXPRESSION_DOES_NOT_RESOLVE_NON_T_CODTECTION'
    if truth(r['gamma_delta_boundary']) or truth(r['additional_gamma_codetection_review']):return 'unresolved_gamma_boundary','RECEPTOR_CONFLICT_NOT_OVERRIDDEN_BY_T_NEIGHBORS'
    if truth(r['innate_codetection_review']) or truth(r['regulatory_codetection_review']):return 'unresolved_innate_regulatory','COMPETING_CONTEXT_REMAINS'
    if (r['coarse_identity']=='CD4_CD8_dual_uncertain' and adequate_t(r) and val(r,'CD8A')>0 and val(r,'CD8B')>0
        and num(r,'nn_same_source_P_fraction') is not None and num(r,'nn_same_source_P_fraction')>0):
        return 'extended_nomination_pending','MULTIDOMAIN_T_CD8AB_SAME_SOURCE_P_SUPPORT_BUT_CD4_DUAL_UNRESOLVED_NO_AUTOMATIC_RECOVERY'
    if len(det(r,T))<2:return 'unresolved_low_T_evidence','ONE_T_GENE_PLUS_CD8_NOT_SUFFICIENT_TO_RESOLVE_AMBIENT_OR_LINEAGE'
    if r['coarse_identity']=='CD4_CD8_dual_uncertain':return 'unresolved_CD4_CD8_dual','DUAL_CORECEPTOR_OR_LOCAL_CONTEXT_NOT_RESOLVED'
    return 'unresolved_CD8A_only_T','CD8A_ONLY_T_CONTEXT_NO_WHOLE_MISSED_CD8_CLUSTER_ESTABLISHED_NOT_CD4_DIAGNOSIS'
def decide(r):
    if not truth(r['provisional_CD8']):
        status,reason=outside526(r);return 'BOUNDARY',status,reason
    if not truth(r['T_enriched_cluster']):
        status,reason=outside35(r);return 'BOUNDARY',status,reason
    if truth(r['additional_gamma_codetection_review']):return 'BOUNDARY','HOLD_GAMMA_RECEPTOR_AMBIGUITY','MULTI_RECEPTOR_RNA_CONFLICT_DESPITE_T_CD8_EVIDENCE_NOT_CONFIRMED_GAMMA'
    if truth(r['innate_codetection_review']):
        if val(r,'TRAV1-2')>0 and val(r,'KLRB1')>0:return 'BOUNDARY','HOLD_INNATE_RECEPTOR_CONTEXT','TRAV1_2_KLRB1_AND_T_CD8_COMPETING_INTERPRETATIONS_NOT_CONFIRMED_MAIT'
        if not adequate_t(r):return 'BOUNDARY','HOLD_INNATE_LOW_T_EVIDENCE','INNATE_CODTECTION_WITH_INCOMPLETE_T_RECEPTOR_DOMAIN'
        return 'EXTENDED_ONLY','KEEP_WITH_INNATE_CONTEXT_FLAG','MULTIDOMAIN_T_CD8_ALLOW_SENSITIVITY_NOT_MAIT_EXCLUSION'
    if truth(r['regulatory_codetection_review']):
        assert adequate_t(r) and val(r,'CD8A')>0 and val(r,'CD8B')>0
        return 'EXTENDED_ONLY','KEEP_WITH_REGULATORY_CONTEXT_FLAG','MULTIDOMAIN_T_CD8AB_REGULATORY_ACTIVATION_NOT_CD8_LINEAGE_EXCLUSION'
    if truth(r['NK_associated_flag']) and len(det(r,T))==1:
        assert not det(r,T[:3]) and len(det(r,NK))>=3
        return 'BOUNDARY','HOLD_NK_T_LINEAGE_AMBIGUITY','SINGLE_T_CONSTANT_NO_CD3_MULTI_NK_CYTOTOXIC_COMBINATION_NOT_NK_DIAGNOSIS'
    if len(det(r,T))==1 and val(r,'CD8B')==0 and num(r,'nn_T_evidence_fraction') is not None and num(r,'nn_T_evidence_fraction')<0.5:
        return 'BOUNDARY','HOLD_LOW_T_CD8_CONTEXT','SINGLE_T_CD8A_LOW_DEPTH_AND_WEAK_T_NEIGHBOR_SUPPORT'
    if r['proposed_entry_action']=='KEEP' and adequate_t(r) and not det(r,G):
        return 'CORE','KEEP_CORE_RNA_SUPPORTED','CD3_AND_TCR_CONSTANT_DOMAINS_CD8_AND_NO_UNRESOLVED_OR_FLAGGED_COMPETING_CONTEXT'
    assert r['proposed_entry_action'] in ('KEEP','KEEP_WITH_BOUNDARY_FLAG')
    return 'EXTENDED_ONLY','KEEP_WITH_BOUNDARY_OR_DROPOUT_FLAG','EXISTING_T_CD8_AND_CONTEXT_SUPPORT_RETAINED_FOR_SENSITIVITY_NOT_PURE_ALPHABETA_CERTIFICATION'

def finalize():
    assert (OUT/'input_check.json').exists() and RULES.exists()
    frozen_rules_sha=h(RULES)
    parent=TABLES/f'{PREFIX}_output_manifest.json'
    m=json.loads(parent.read_text(encoding='utf-8'))
    for x in m['artifacts']:
        p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and h(p)==x['sha256'],x['path']
    ev=rows(TABLES/f'{PREFIX}_entry_cell_evidence.csv.gz')
    features=rows(TABLES/f'{PREFIX}_marker_feature_resolution.csv')
    assert len(features)==624 and all(x['status']=='EXACT_UNIQUE' and x['n_exact_rows']=='1' for x in features)
    assert len({(x['gsm'],x['gene']) for x in features})==624
    porder=(ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01/remote/phase_a/P_4179_ordered_cell_keys.txt').read_text().splitlines()
    oorder=(ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/run01/remote/phase_a/O_ordered_cell_keys.txt').read_text().splitlines()
    assert len(porder)==4179 and len(oorder)==526 and not set(porder)&set(oorder)
    ix={k:i+1 for i,k in enumerate(porder+oorder)}
    assert len(ix)==4705 and set(ix)=={r['cell_key'] for r in ev}
    ev.sort(key=lambda r:ix[r['cell_key']])
    source=rows(TABLES/'HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_sample_design_v1.csv')
    sm={s['gsm']:s for s in source};assert len(sm)==12
    decisions=[]
    for r in ev:
        tier,decision,reason=decide(r)
        b=brief(r)
        b.update(review_order=ix[r['cell_key']],author_sample=sm[r['gsm']]['author_sample'],clinical_patient_id=r['clinical_patient_id'],source_unit_semantics=r['source_unit_semantics'],symptom_metadata_only=sm[r['gsm']]['symptom'],exclusive_tier=tier,in_CD8_core=tier=='CORE',in_CD8_extended=tier in ('CORE','EXTENDED_ONLY'),in_CD8_boundary=tier=='BOUNDARY',reviewed_decision=decision,reviewed_reason=reason,core_use='MAIN_INPUT_ONLY_NOT_STATE_IDENTITY' if tier=='CORE' else 'NOT_CORE',newly_recovered_from_O=False,paired_alpha_beta='NOT_EVALUATED_NO_PAIRED_VDJ',ambient_or_doublet='NOT_CONFIRMED_REUSED_QC_ONLY',phase_B_authorized=False)
        for k in ['single_gamma_gene_detected','gamma_core_max_UMI','single_gamma_stratum','additional_gamma_codetection_review','NK_associated_flag','any_quality_flag','mt_gt20_flag','log_depth_3mad_flag','log_feature_3mad_flag','innate_codetection_review','regulatory_codetection_review','cross_lineage_flag','T_enriched_cluster','t_genes_detected','n_alpha_beta_constant_detected']:
            b['original_'+k]=r[k]
        for g in [x['gene'] for x in features if x['gsm']==r['gsm']]:b['RNA_count_'+g]=val(r,g)
        b['competing_nont_domains']=';'.join(marker_conflicts(r)) or 'none_codemonstrated'
        decisions.append(b)
    assert all(r['clinical_patient_id']=='NA_NOT_LINKED' for r in decisions)
    generated=[]
    def table(suffix,rs):
        p=TABLES/f'{PREFIX}_{suffix}.csv';writecsv(p,rs);generated.append(p);return p
    table('entry_cell_decisions_reviewed_v1',decisions)
    sets={k:[r for r in decisions if r[f'in_CD8_{k}']] for k in ['core','extended','boundary']}
    for k,rr in sets.items():
        table(f'CD8_{k}_reviewed_v1',[{c:r[c] for c in ['cell_key','gsm','author_sample','clinical_patient_id','review_order','old_P','cluster','exclusive_tier','reviewed_decision','reviewed_reason']} for r in rr])
        keyfile=OUT/f'CD8_{k}_ordered_cell_keys.txt'
        with keyfile.open('x',encoding='utf-8',newline='\n') as f:f.write(''.join(r['cell_key']+'\n' for r in rr))
        generated.append(keyfile)
    oldhold=[r for r in decisions if r['old_P'] and r['old_proposal']=='HOLD_LINEAGE_OR_QUALITY']
    outs35=[r for r in decisions if r['old_P'] and not truth(r['original_T_enriched_cluster'])]
    outs526=[r for r in decisions if not r['old_P']]
    assert len(oldhold)==58 and len(outs35)==35 and len(outs526)==526
    table('HOLD58_final_review_v1',oldhold)
    table('outside_candidate_review_v1',outs35)
    table('O526_final_review_v1',outs526)
    table('NK129_final_review_v1',[r for r in decisions if r['old_P'] and truth(r['original_NK_associated_flag'])])
    bysource=[]
    for gsm,s in sm.items():
        rr=[r for r in decisions if r['gsm']==gsm];p=[r for r in rr if r['old_P']];o=[r for r in rr if not r['old_P']]
        bysource.append(dict(gsm=gsm,author_sample=s['author_sample'],patient='NA_NOT_LINKED',statistical_unit='GSM_SOURCE_SAMPLE_NOT_VERIFIED_INDIVIDUAL_DONOR',symptom_metadata_only=s['symptom'],original_P=len(p),outside_O=len(o),core=sum(r['in_CD8_core'] for r in rr),extended=sum(r['in_CD8_extended'] for r in rr),extended_only=sum(r['exclusive_tier']=='EXTENDED_ONLY' for r in rr),boundary=sum(r['in_CD8_boundary'] for r in rr),P_to_boundary=sum(r['in_CD8_boundary'] for r in p),O_to_extended=sum(r['in_CD8_extended'] for r in o),disease_comparison_authorized=False,verified_patient_contribution='NA'))
    table('entry_by_source_reviewed_v1',bysource)
    tr=Counter(('P_4179' if r['old_P'] else 'O_526',r['old_proposal'],r['exclusive_tier']) for r in decisions)
    table('entry_transition_reviewed_v1',[dict(original_set=k[0],old_proposal=k[1],new_exclusive_tier=k[2],cells=n) for k,n in sorted(tr.items())])
    bias=[]
    for name,fn in [('single_gamma_core',lambda r:truth(r['original_single_gamma_gene_detected'])),('any_gamma_panel_detection',lambda r:any(r['RNA_count_'+g]>0 for g in G)),('NK_associated',lambda r:truth(r['original_NK_associated_flag'])),('single_T_marker',lambda r:int(r['original_t_genes_detected'])==1),('quality_flag',lambda r:truth(r['original_any_quality_flag']))]:
        for k in ['P','core','extended','boundary']:
            rr=[r for r in decisions if r['old_P']] if k=='P' else sets[k]
            bias.append(dict(flag=name,universe=k,total=len(rr),flag_cells=sum(fn(r) for r in rr),meaning='OVERLAPPING_AUDIT_FLAGS_NOT_STATE_OR_DISEASE_PROPORTIONS'))
    table('entry_flag_sensitivity_inventory_v1',bias)
    c={r['cell_key'] for r in sets['core']};x={r['cell_key'] for r in sets['extended']};b={r['cell_key'] for r in sets['boundary']}
    checks=[]
    def ck(name,ok,detail):
        checks.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=detail));assert ok,(name,detail)
    ck('parent_115_hashes',len(m['artifacts'])==115,'Pre and post comparisons; source RDS not re-read')
    ck('feature_resolution',len(features)==624,'52 exact unique measured genes x 12 sources')
    ck('review_universe',len(decisions)==len(ix)==4705,'P 4179 plus O 526 unique keys')
    ck('core_nested_in_extended',c<x,'core is contained, not additive to extended')
    ck('boundary_disjoint',not x&b,'unresolved boundary differs from retained audit flags')
    ck('universe_closed',x|b==set(ix),'no loss/gain of review records')
    ck('no_automatic_outside_addition',x<=set(porder) and not x&{r['cell_key'] for r in outs35},'35 nominations and 526 outside records remain audit-only')
    ck('all_HOLD58_reviewed',len(oldhold)==58,'each has original and reviewed decision')
    ck('outside35_reviewed',len(outs35)==35,'rescue_candidate / keep_outside / unresolved')
    ck('outside526_reviewed',len(outs526)==526,'all original roles retained with per-cell evidence')
    ck('sample_totals',sum(s['core'] for s in bysource)==len(c) and sum(s['extended'] for s in bysource)==len(x) and sum(s['boundary'] for s in bysource)==len(b),'12 GSM units')
    ck('patient_NA_preserved',all(r['clinical_patient_id']=='NA_NOT_LINKED' for r in decisions),'no donor fabricated or collapsed NA donor')
    ck('raw_marker_values_preserved',all(all(r['RNA_count_'+g]==val(e,g) for g in [z['gene'] for z in features if z['gsm']==e['gsm']]) for r,e in zip(decisions,ev)),'244660 original RNA count values compared')
    ck('no_singlet_redefinition',all(truth(e['singlet_eligible']) and not truth(e['doublet_prediction']) for e in ev),'existing prediction reused; not experimental singlet confirmation')
    ck('same_source_NA_preserved',all(r['NN_same_source_P']==e['nn_same_source_P_fraction'] for r,e in zip(decisions,ev)),'zero same-source neighbors not changed to protein/RNA negative')
    ck('rules_not_tuned_during_generation',h(RULES)==frozen_rules_sha,'rules fixed before final table generation; controller post-evidence review not blind pre-registration')
    for artifact in m['artifacts']:
        p=ROOT/artifact['path'];assert h(p)==artifact['sha256'] and p.stat().st_size==artifact['bytes']
    ck('parent_post_unchanged',True,'115 parent artifacts unchanged')
    ck('Phase_B_not_run',all(not r['phase_B_authorized'] for r in decisions),'no graph/cluster/target analysis in this script')
    table('entry_reviewed_v1_qc_checks',checks)
    summary=dict(status='PHASE_A_ACCEPTED_WITH_BOUNDARY_RESTRICTIONS / OPERATIONAL_ENTRY_FROZEN / PHASE_B_NOT_AUTHORIZED',core=len(c),extended=len(x),extended_only=len(x-c),boundary=len(b),P_to_boundary=len(set(porder)&b),O_added=0,hold58=Counter(r['reviewed_decision'] for r in oldhold),outside35=Counter(r['reviewed_decision'] for r in outs35),outside526=Counter(r['reviewed_decision'] for r in outs526),tier_counts=Counter(r['exclusive_tier'] for r in decisions),QC=Counter(r['status'] for r in checks),rules_sha256=frozen_rules_sha,script_sha256=h(Path(__file__)),parent_manifest_sha256=h(parent),real_RDS_reads=0,SSH_attempts=0,generated_at_utc=datetime.now(timezone.utc).isoformat())
    dump(OUT/'review_summary.json',summary)
    generated.append(OUT/'review_summary.json')
    dump(OUT/'review_generated_files.json',[str(p.relative_to(ROOT)).replace('\\','/') for p in generated])
    print(json.dumps(summary,ensure_ascii=False,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='finalize':finalize()
