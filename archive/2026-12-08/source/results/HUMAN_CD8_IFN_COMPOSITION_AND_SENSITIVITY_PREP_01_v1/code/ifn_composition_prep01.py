"""Describe existing frozen IFN outputs; never fit models, run GSEA or change labels.

ID joins adapt project patient_member_join.py (IFN_FOLLOWUP_01); the explicit
metadata exclusion fixes definition25 being mistaken for a patient column.
Leading-edge sets are imported as saved, including negative-NES leading edges.
Binary intersections/Jaccard follow the GSEA documented descriptive approach;
this Python adapter is project-authored, not a copied author analysis pipeline.
"""
from pathlib import Path
import argparse, hashlib, itertools, json, sys, platform
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1'
SOURCES={}
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def source(p):
    p=ROOT/p
    assert p.is_file(),p
    rel=p.relative_to(ROOT).as_posix()
    SOURCES.setdefault(rel,{'path':rel,'bytes':p.stat().st_size,'sha256_before':sha(p)})
    return p
def read(p,**kwargs):return pd.read_csv(source(p),**kwargs)
def js(p):return json.loads(source(p).read_text(encoding='utf-8-sig'))
def csv(name,d):d.to_csv(OUT/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA')
def put(name,obj):(OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def boolean(x):return str(x).lower()=='true'
def le_set(x):return set() if pd.isna(x) else set(str(x).split(';'))
def pairs(a,b):
    return dict(intersection_n=len(a&b),union_n=len(a|b),jaccard=len(a&b)/len(a|b) if a|b else np.nan,
                intersection=';'.join(sorted(a&b)))
def synthetic():
    assert pairs({'a','b'},{'b','c'})['jaccard']==1/3
    assert le_set(np.nan)==set()
    d=pd.DataFrame({'feature_id':['f1'],'definition25':[False],'P1':[-2.]})
    pt=[k for k in d if k not in {'feature_id','definition25'}]
    assert pt==['P1'] and 'missing' not in set(d.feature_id)
    print(json.dumps({'status':'PASS','real_research_reads':0,'checks':['intersection and Jaccard','missing not zero','definition25 excluded from patient columns']}))

def main():
    for x in ['tables','reports','inputs','code','receipts','figures']:(OUT/x).mkdir(parents=True,exist_ok=True)
    if not (OUT/'inputs/PROJECT_CURRENT_before.md').exists():
        (OUT/'inputs/PROJECT_CURRENT_before.md').write_bytes((ROOT/'PROJECT_CURRENT.md').read_bytes())
    sets=js('reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/PROPOSED_SENSITIVITY_SETS.json')
    gamma=set(sets['gamma_full']);alpha=set(sets['alpha_full'])
    assert len(gamma)==200 and len(alpha)==97
    assert set(sets['shared_gamma_alpha'])==gamma&alpha
    assert set(sets['gamma_not_alpha'])==gamma-alpha
    assert set(sets['alpha_not_gamma'])==alpha-gamma
    removed=gamma-set(sets['gamma_without_Cai_CD8_cytotoxic'])
    assert removed=={'B2M','CCL5','GZMA','KLRK1'}
    old=js('reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/ANALYSIS_CATALOG.json')
    full='results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
    mixed='results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1'
    protein='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1'
    cat=[dict(old[0],role='PRIMARY',gene_q='FDR',contrast='AB_minus_CU')]
    for co,branch,n in [('GSE246315','P8',8),('GSE314596','P16',16)]:
        cat.append(dict(analysis_id=co,cohort=co,contrast='AB_minus_CU',role='PRIMARY',patient_pairs=n,
            background='author IL7R-naive' if co=='GSE246315' else 'cluster6 naive/Tcm-like',
            rank_path=f'{full}/{co}/full_nondefinition_rank.csv',symbol_column='symbol',gene_q='q_BH_full_nondefinition',
            rank_scope='FULL_COHORT_NONDEFINITION',program_path=f'{full}/{co}/full41_with_old_comparison.csv',
            q_column='q_BH_all41',leading_edge_column='leading_edge',delta_path=f'{full}/{co}/patient_deltas.csv',
            model_path=f'{full}/{co}/FULL_MODEL.rds',counts_path=f'{full}/inputs/{co}/counts.csv.gz'))
    cat.append(dict(analysis_id='GSE196943',cohort='GSE196943',contrast='AB_minus_CU',role='PRIMARY',patient_pairs=8,
        background='adjudicated mixed memory',rank_path=f'{mixed}/tables/full_nondefinition_rank.csv',symbol_column='symbol',
        gene_q='q_BH_full_nondefinition',rank_scope='FULL_COHORT_NONDEFINITION',program_path=f'{mixed}/tables/all41_GSEA.csv',
        q_column='q_BH_all41',leading_edge_column='leading_edge',delta_path=f'{mixed}/tables/patient_deltas_all_fit.csv',
        model_path=f'{mixed}/FULL_MODEL.rds',counts_path=f'{mixed}/inputs/pseudobulk_counts.csv.gz'))
    cat.extend([dict(c,role='SAME_COHORT_SENSITIVITY',gene_q='q_BH_all') for c in old[3:5]])
    allrows=[];summary=[];coverage=[];ranks={};les={};deltas=[];inventory=[]
    for c in cat:
        co=c['cohort'];aid=c['analysis_id'];r=read(c['rank_path']).rename(columns={c['symbol_column']:'gene'})
        assert r.gene.notna().all() and r.gene.is_unique
        assert np.isfinite(r.logFC).all()
        ranks[aid]=r
        p=read(c['program_path']);g=p[p.pathway.str.contains('INTERFERON_GAMMA',case=False,regex=False)]
        assert len(g)==1,(aid,p.pathway.tolist())
        g=g.iloc[0];le=le_set(g[c['leading_edge_column']]);les[aid]=le
        assert le<=gamma&set(r.gene)
        if co=='GSE253903':
            ledger=read('results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/primary/all_gene_effects.csv')
            ledger=ledger.rename(columns={'submitted_symbol':'gene','selection_or_previously_described':'definition','low_expression_pass':'keep'})
        elif c['role']=='SAME_COHORT_SENSITIVITY':
            ledger=read(f'{protein}/tables/TR_Tcm_all33538_ledger.csv').rename(columns={'feature_id':'gene','filter_pass':'keep','definition25':'definition'})
            effects=read(f'{protein}/tables/{c["background"]}_all_genes.csv').rename(columns={'feature_id':'gene'})
            r=r.merge(effects[['gene','PValue','q_BH_all']],on='gene',validate='one_to_one')
        elif co in ['GSE246315','GSE314596']:
            ledger=read(f'{full}/inputs/{co}/filter_ledger.csv')
            if co=='GSE246315':
                fmap=read(f'{full}/inputs/{co}/feature_map.tsv',sep='\t',header=None,names=['feature_id','gene','type'])
                ledger=ledger.merge(fmap,on='feature_id',validate='one_to_one')
            else:ledger['gene']=ledger.feature_id
        else:
            ledger=read(f'{mixed}/tables/filter_ledger.csv').rename(columns={'definition25':'definition'})
            ledger['gene']=ledger.feature_id
        by=r.set_index('gene')
        for gene in sorted(gamma|alpha):
            covered=gene in by.index; ll=ledger[ledger.gene==gene]
            if covered:status='TESTED_FULL_RANK'
            elif ll.empty:status='ABSENT_EXACT_SOURCE_SYMBOL'
            elif len(ll)>1:status='MULTIPLE_SOURCE_FEATURES_NOT_IN_RANK'
            elif boolean(ll.iloc[0]['definition']):status='EXCLUDED_DEFINITION_RELATED'
            elif not boolean(ll.iloc[0]['keep']):status='BELOW_FROZEN_EXPRESSION_FILTER'
            else:status='SOURCE_PRESENT_NOT_IN_RANK_REVIEW'
            rr=by.loc[gene] if covered else {}
            allrows.append(dict(analysis_id=aid,cohort=co,role=c['role'],contrast=c['contrast'],gene=gene,
                in_gamma=gene in gamma,in_alpha=gene in alpha,
                set_partition='shared73' if gene in gamma&alpha else ('gamma_only127' if gene in gamma else 'alpha_only24'),
                in_gamma196=gene in sets['gamma_without_Cai_CD8_cytotoxic'],status=status,testable=covered,
                logFC=rr.get('logFC',np.nan),PValue=rr.get('PValue',np.nan),gene_q_existing=rr.get(c['gene_q'],np.nan),
                direction=('negative' if rr['logFC']<0 else 'positive' if rr['logFC']>0 else 'zero') if covered else 'NOT_TESTABLE',
                leading_edge=(gene in le) if covered and gene in gamma else pd.NA))
        for k,v in sets.items():
            members=sorted(set(v)&set(r.gene));nn=len(members)
            coverage.append(dict(analysis_id=aid,role=c['role'],set_name=k,defined_n=len(v),covered_n=nn,
                eligible=5<=nn<=500,coverage_status='LT5_UNTESTABLE' if nn<5 else 'LOW_5_9' if nn<10 else 'GE10_NOT_CONFIDENCE',
                existing_six_set_run=c['role']=='SAME_COHORT_SENSITIVITY',new_GSEA_run=False,members=';'.join(members)))
        assert int(g['size'])==len(set(r.gene)&gamma)
        summary.append(dict(analysis_id=aid,cohort=co,role=c['role'],contrast=c['contrast'],background=c['background'],
            patients=c['patient_pairs'],full_rank_n=len(r),gamma_covered=int(g['size']),leading_edge_n=len(le),
            NES=g.NES,pval=g.pval,q_existing_original_family=g[c['q_column']],q_source_column=c['q_column'],
            original_family='original41' if c['role']=='PRIMARY' else 'original_branch_36_testable',
            program_source=c['program_path']))
        if c['role']=='PRIMARY':
            d=read(c['delta_path']);assert d.feature_id.is_unique
            pts=[k for k in d if k not in {'feature_id','definition25','symbol','gene'}]
            assert len(pts)==c['patient_pairs']
            rr=r[r.gene.isin(gamma)][['feature_id','gene']]
            dd=rr.merge(d,on='feature_id',validate='one_to_one',how='left')
            assert dd[pts].notna().all().all()
            dd=dd[['feature_id','gene']+pts].melt(id_vars=['feature_id','gene'],var_name='patient_unit',value_name='existing_delta_logCPM')
            dd['analysis_id']=aid;dd['contrast']=c['contrast'];dd['depth_adjusted']=False;deltas.append(dd)
        for key in ['rank_path','program_path','delta_path','model_path','counts_path']:
            pp=ROOT/c.get(key,'');inventory.append(dict(analysis_id=aid,type=key,path=c.get(key,''),exists=pp.is_file(),
                use='READ_EXISTING_TABLE' if key in ['rank_path','program_path','delta_path'] else 'LOCATION_ONLY_NO_OBJECT_READ'))
    mem=pd.DataFrame(allrows);summ=pd.DataFrame(summary);cov=pd.DataFrame(coverage)
    csv('IFN224_members_all_comparisons.csv',mem);csv('EXISTING_IFNG_EVIDENCE.csv',summ);csv('SIX_SET_COVERAGE_ONLY.csv',cov)
    csv('INPUT_INVENTORY.csv',pd.DataFrame(inventory));put('inputs/ANALYSIS_CATALOG.json',cat)
    primary=[c['analysis_id'] for c in cat if c['role']=='PRIMARY']
    gg=mem[(mem.role=='PRIMARY')&mem.in_gamma]
    wide=gg.pivot(index='gene',columns='analysis_id',values=['testable','status','direction','logFC','leading_edge'])
    wide.columns=['__'.join(x) for x in wide.columns];wide=wide.reset_index()
    wide['tested_cohorts_n']=wide[[f'testable__{c}' for c in primary]].sum(axis=1)
    wide['negative_cohorts_n']=sum(wide[f'direction__{c}'].eq('negative') for c in primary)
    wide['LE_cohorts_n']=sum(wide[f'leading_edge__{c}'].eq(True) for c in primary)
    wide['shared4_tested_negative']=(wide.tested_cohorts_n==4)&(wide.negative_cohorts_n==4)
    csv('IFNG200_four_cohort_comparison.csv',wide)
    binary=gg.pivot(index='gene',columns='analysis_id',values='leading_edge').reindex(columns=primary).reset_index()
    csv('IFNG_leading_edge_observable_matrix.csv',binary)
    jac=[]
    for a,b in itertools.combinations(primary,2):
        common=set(ranks[a].gene)&set(ranks[b].gene)&gamma
        jac.append(dict(analysis_a=a,analysis_b=b,**pairs(les[a],les[b]),common_testable_n=len(common),
            common_testable_LE_intersection_n=len(les[a]&les[b]&common),
            common_testable_LE_union_n=len((les[a]|les[b])&common),
            common_testable_LE_jaccard=pairs(les[a]&common,les[b]&common)['jaccard'],
            interpretation='DESCRIPTIVE_DIFFERENT_COVERAGE_AND_BACKGROUNDS_NO_PVALUE'))
    csv('LE_pairwise_overlap_descriptive.csv',pd.DataFrame(jac))
    dl=pd.concat(deltas,ignore_index=True);csv('IFNG_existing_patient_deltas_long.csv',dl)
    ps=dl.groupby(['analysis_id','patient_unit']).agg(covered_gamma_n=('gene','size'),median_delta=('existing_delta_logCPM','median'),negative_members_n=('existing_delta_logCPM',lambda x:(x<0).sum())).reset_index()
    ps['interpretation']='DESCRIPTIVE_DIFFERENT_GENE_COVERAGE_NO_TEST_NO_NEW_SCORE';csv('IFNG_patient_delta_descriptive.csv',ps)
    existing=read('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/tables/sensitivity_all_planned.csv')
    assert len(existing)==12 and set(existing.BH_family_planned_n)=={12}
    csv('EXISTING_PROTEIN_SIX_SET_RESULTS_UNCHANGED.csv',existing)
    # Existing cell metadata, exact formal membership; no new scoring or restriction.
    m1=read('results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_analysis_cells_610_v1.csv')
    m1=m1.rename(columns={'patient_unit_id':'patient_unit','nCount':'UMI'})
    m1['arm']=np.where(m1.is_AB,'candidate','reference');m1['cohort']='GSE253903'
    m2=read('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_cell_rule_sidecar_v1.csv')
    des2=read(f'{full}/inputs/GSE246315/library_design.csv');des2=des2[des2.model=='P8']
    m2=m2[m2.in_primary_background & m2.patient_unit.isin(des2.patient_unit)].copy().rename(columns={'full_gene_UMI':'UMI'})
    m2['arm']=np.where(m2.is_AB,'candidate','reference');m2['cohort']='GSE246315'
    m3=read('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/cells.csv')
    des3=read('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/remote/pseudobulk/P16_design.csv')
    m3=m3[m3.frozen_naive_Tcm_like_annotation & m3.patient_unit.isin(des3.patient_unit)].copy().rename(columns={'full_gene_UMI':'UMI','full_nFeature':'nFeature'})
    m3['arm']=np.where(m3.is_AB,'candidate','reference');m3['cohort']='GSE314596'
    m4=read(f'{mixed}/inputs/formal_members.csv').rename(columns={'patient':'patient_unit','nCount_RNA':'UMI'})
    l4=read(f'{mixed}/tables/all8571_background_ledger.csv')
    m4=m4.merge(l4[['cell_key','nFeature_RNA']],on='cell_key',validate='one_to_one').rename(columns={'nFeature_RNA':'nFeature'});m4['cohort']='GSE196943'
    for m,expect in [(m1,(143,467)),(m2,(1578,636)),(m3,(903,399)),(m4,(759,4825))]:
        assert m.cell_key.is_unique
        assert tuple((m.arm==a).sum() for a in ['candidate','reference'])==expect,(m.cohort.iloc[0],m.arm.value_counts())
        assert m[['UMI','nFeature']].notna().all().all()
    for m,d in [(m2,des2),(m3,des3)]:
        actual=m.groupby(['patient_unit','arm']).size().to_dict()
        assert actual==d.set_index(['patient_unit','arm']).n_cells.to_dict()
    mm=pd.concat([m[['cell_key','cohort','patient_unit','arm','UMI','nFeature']] for m in [m1,m2,m3,m4]])
    csv('STAGE2_existing_formal_cell_covariates.csv',mm)
    stats=[];overlap=[]
    for (co,pt,arm),g in mm.groupby(['cohort','patient_unit','arm']):
        row=dict(cohort=co,patient_unit=pt,arm=arm,n_cells=len(g))
        for k in ['UMI','nFeature']:
            for q,label in [(0,'min'),(.1,'q10'),(.5,'median'),(.9,'q90'),(1,'max')]:row[f'{k}_{label}']=g[k].quantile(q)
        stats.append(row)
    for (co,pt),g in mm.groupby(['cohort','patient_unit']):
        a=g[g.arm=='candidate'];b=g[g.arm=='reference']
        row=dict(cohort=co,patient_unit=pt,AB_n=len(a),CU_n=len(b))
        both=pd.Series(True,index=a.index)
        for k in ['UMI','nFeature']:
            within=a[k].between(b[k].min(),b[k].max());both &= within
            row[f'AB_in_CU_{k}_marginal_range_n']=int(within.sum())
            row[f'median_{k}_AB_over_CU']=a[k].median()/b[k].median()
        row['AB_in_both_CU_marginal_ranges_n']=int(both.sum())
        row['interpretation']='DESCRIPTIVE_ONLY_NOT_JOINT_SUPPORT_NOT_SELECTION_OR_MATCHING'
        overlap.append(row)
    csv('STAGE2_patient_arm_depth_summary.csv',pd.DataFrame(stats));csv('STAGE2_depth_overlap_description.csv',pd.DataFrame(overlap))
    # Draft, deliberately unselected family. The existing 12-test protein q values stay immutable.
    put('inputs/SIX_SET_REVIEW_ONLY.json',dict(status='DRAFT_NOT_EXECUTABLE',approved=False,selected_family=None,
        analysis_ids=primary,sets_source='reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/PROPOSED_SENSITIVITY_SETS.json',
        new_DE_allowed=False,new_GSEA_authorized=False,parameters=dict(seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,rank='logFC descending then symbol',workers=1),
        family_options=[dict(id='WITHIN_COHORT6',planned_n=6,groups=4,interpretation='six planned tests within each cohort; no global cross-cohort error claim'),dict(id='GLOBAL24',planned_n=24,groups=1,interpretation='all four cohorts times six planned sets')],
        untestable='retain NA rows; no zero replacement; if selected, planned family size includes untestable rows as in existing sensitivity implementation',
        labels='shared/gamma-only/alpha-only are set membership, not ligand specificity',
        gamma196_removed=sorted(removed),old41_and_protein12_q_recalculated=False))
    meta=dict(status='DESCRIPTIVE_COMPLETE_STAGE2_PREP_ONLY',python=sys.version,pandas=pd.__version__,numpy=np.__version__,platform=platform.platform(),
        real_DE=0,new_GSEA=0,new_scores=0,label_changes=0,SSH=0,primary_rank_sizes={c:len(ranks[c]) for c in primary},
        IFNG_all4_testable=int((wide.tested_cohorts_n==4).sum()),IFNG_all4_negative=int(wide.shared4_tested_negative.sum()),
        LE_all4=sorted(set.intersection(*(les[c] for c in primary))),LE_at_least2_n=int((wide.LE_cohorts_n>=2).sum()),
        gamma196_removed=sorted(removed),formal_cells=len(mm),formal_patient_pairs=len(overlap))
    put('receipts/DESCRIPTIVE_SUMMARY.json',meta)
    for entry in SOURCES.values():
        entry['sha256_after']=sha(ROOT/entry['path']);entry['unchanged']=entry['sha256_before']==entry['sha256_after'];assert entry['unchanged']
    csv('SOURCE_MANIFEST.csv',pd.DataFrame(SOURCES.values()))
    (OUT/'code/ifn_composition_prep01.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(meta,ensure_ascii=False,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--synthetic',action='store_true');args=parser.parse_args()
    synthetic() if args.synthetic else main()
