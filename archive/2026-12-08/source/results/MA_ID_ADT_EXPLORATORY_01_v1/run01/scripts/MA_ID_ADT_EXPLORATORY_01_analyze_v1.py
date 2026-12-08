"""Frozen same-pool independent descriptive comparisons; no inferential statistics."""
import csv,json,math,statistics,hashlib,itertools
from pathlib import Path
from collections import defaultdict,Counter
from MA_ID_ADT_EXPLORATORY_01_prepare_v1 import ROOT,RUN,MARKERS,read,write,sha,tr,AND,OR
FOCUS=MARKERS[:7];FIELDS=['count','log1p','CLR']
BOUNDARIES=['original_mixed','original_ambient','NK_boundary_high','innate_like_boundary_high','myeloid_boundary_high','CD4_Treg_boundary_high','IFN_response_high','IEG_stress_high','cycling_high']
def num(x):return None if x in ['NA','','None'] else float(x)
def sign(x):return None if x is None else 0 if x==0 else 1 if x>0 else -1
def main():
    tables=RUN/'tables';remote=RUN/'remote';checks=[]
    def ck(n,v):checks.append(dict(check=n,passed=bool(v)));assert v,n
    for r in json.loads((remote/'output_manifest.json').read_text()):
        p=remote/r['name'];ck('remote transport '+r['name'],sha(p)==r['sha256'] and p.stat().st_size==r['bytes'])
    receipt=json.loads((remote/'receipt.json').read_text());ck('control hash',receipt['control_sha256']==sha(RUN/'remote_control.json'))
    roles=read(tables/'cell_role_prelock.csv');rm={r['cell_key']:r for r in roles}
    values=sum([read(remote/(l+'_protein_values.csv')) for l in ['G3','G4','F7']],[]);norm=sum([read(remote/(l+'_normalization.csv')) for l in ['G3','G4','F7']],[])
    ck('607x15 exact values',len(values)==607*15 and len({(r['cell_key'],r['marker']) for r in values})==607*15 and {r['cell_key'] for r in values}==set(rm))
    vi={}
    for r in values:
        c=rm[r['cell_key']];ck('value source '+r['cell_key']+r['marker'],r['cohort']==c['cohort'] and r['pool']==c['registered_unit'] and r['library']==c['library'] and r['raw_barcode']==c['raw_barcode'])
        for f in FIELDS:r[f]=num(r[f])
        if r['measurement_status']=='NOT_MEASURED':ck('unmeasured not zero '+r['cell_key']+r['marker'],all(r[f] is None for f in FIELDS))
        elif r['measurement_status'].startswith('MEASURED'):
            ck('count/log/CLR '+r['cell_key']+r['marker'],r['count']>=0 and r['count'].is_integer() and abs(r['log1p']-math.log1p(r['count']))<1e-12 and abs(r['CLR']-(r['log1p']-float(r['CLR_denominator_mean_log1p'])))<1e-12)
        vi[(r['cell_key'],r['marker'])]=r
    write(tables/'cell_protein_values.csv',values);write(tables/'normalization_denominators.csv',norm)
    unitgroups=defaultdict(list)
    for r in roles:unitgroups[(r['cohort'],r['registered_unit'],r['tissue'],r['library'])].append(r)
    # Every existing pool/library has an independent row, including zero-target/reference strata.
    strata=[(co,p,t,lib,'SAME_POOL_SAME_LIBRARY',cc) for (co,p,t,lib),cc in sorted(unitgroups.items())]
    merged=defaultdict(list)
    for r in roles:
        if r['library'] in ['G3','G4']:merged[(r['cohort'],r['registered_unit'],r['tissue'])].append(r)
    strata += [(co,p,t,'G3+G4','SAME_POOL_LANE_MERGED_DESCRIPTIVE',cc) for (co,p,t),cc in sorted(merged.items())]
    availability=[];comparisons=[];ranks=[];members=[];overlaps=[]
    def eligible(r):return tr(r['entry_conflict']) is False
    def is_target(r):return tr(r['target']) is True
    def summarize(cc,rr,base):
        out=[]
        for m in FOCUS:
            tv=[vi[(r['cell_key'],m)] for r in cc];rv=[vi[(r['cell_key'],m)] for r in rr]
            for f in FIELDS:
                tx=[v[f] for v in tv if v[f] is not None and v['measurement_status'].startswith('MEASURED')];rx=[v[f] for v in rv if v[f] is not None and v['measurement_status'].startswith('MEASURED')]
                status='NOT_EVALUABLE_NO_TARGET' if not cc else 'NOT_EVALUABLE_NO_REFERENCE' if not rr else 'NOT_MEASURED_OR_TECHNICAL_MISSING' if not tx or not rx else 'PAIRWISE_DIFFERENCE_ONLY' if len(rx)==1 else 'SPARSE_REFERENCE_2_TO_4' if len(rx)<5 else 'DESCRIPTIVE_ONLY_NOT_INFERENTIALLY_SUFFICIENT'
                mt=statistics.median(tx) if tx else None;mr=statistics.median(rx) if rx else None
                out.append(dict(**base,marker=m,scale=f,n_target=len(cc),n_reference=len(rr),n_target_measured=len(tx),n_reference_measured=len(rx),target_median=mt,reference_median=mr,median_difference=mt-mr if mt is not None and mr is not None else None,status=status,target_library_counts=json.dumps(Counter(r['library'] for r in cc),sort_keys=True),reference_library_counts=json.dumps(Counter(r['library'] for r in rr),sort_keys=True),target_unknown_boundary_n=sum(any(tr(r[b]) is None for b in BOUNDARIES) for r in cc),reference_unknown_boundary_n=sum(any(tr(r[b]) is None for b in BOUNDARIES) for r in rr)))
        return out
    for co,p,t,lib,mode,cc in strata:
        target=[r for r in cc if is_target(r) and eligible(r)]
        for v in ['N','M','A']:
            ref=[r for r in cc if not is_target(r) and eligible(r) and tr(r['view_'+v]) is True]
            ck('target ref disjoint '+p+lib+v,not ({r['cell_key'] for r in target}&{r['cell_key'] for r in ref}))
            base=dict(cohort=co,pool=p,tissue=t,library=lib,mode=mode,comparison='L2_vs_'+v)
            availability.append(dict(**base,n_target=len(target),n_reference=len(ref),evaluable=bool(target and ref),status='EVALUABLE_DESCRIPTIVE' if target and ref else 'NOT_EVALUABLE_NO_TARGET' if not target else 'NOT_EVALUABLE_NO_REFERENCE',n_reference_view_unknown=sum(tr(r['view_'+v]) is None and eligible(r) and not is_target(r) for r in cc),n_entry_conflict=sum(not eligible(r) for r in cc)))
            comparisons.extend(summarize(target,ref,dict(**base,boundary_view='PRIMARY_OLD_BOUNDARIES_RETAINED')))
            for role,selected in [('target',target),('reference',ref)]:
                members.extend(dict(**base,role=role,cell_key=r['cell_key']) for r in selected)
            if mode=='SAME_POOL_SAME_LIBRARY':
                for r in target:
                    for m in FOCUS:
                        for f in FIELDS:
                            x=vi[(r['cell_key'],m)][f];ys=[vi[(s['cell_key'],m)][f] for s in ref if vi[(s['cell_key'],m)]['measurement_status'].startswith('MEASURED') and vi[(s['cell_key'],m)][f] is not None]
                            rank=(sum(y<x for y in ys)+.5*sum(y==x for y in ys))/len(ys) if len(ys)>=2 and x is not None else None
                            ranks.append(dict(**base,cell_key=r['cell_key'],marker=m,scale=f,n_reference_measured=len(ys),value=x,reference_median=statistics.median(ys) if ys else None,difference=x-statistics.median(ys) if ys and x is not None else None,empirical_midrank_fraction=rank,rank_status='NOT_EVALUABLE_NO_REFERENCE' if not ys else 'SINGLE_REFERENCE_DIFFERENCE_ONLY' if len(ys)==1 else 'EMPIRICAL_REFERENCE_ONLY_NOT_POPULATION_PERCENTILE'))
        for a,bv in itertools.combinations(['N','M','A'],2):
            ref=[r for r in cc if not is_target(r) and eligible(r)]
            overlaps.append(dict(cohort=co,pool=p,library=lib,mode=mode,intersection=a+'&'+bv,n=sum(AND(tr(r['view_'+a]),tr(r['view_'+bv])) is True for r in ref),unknown=sum(AND(tr(r['view_'+a]),tr(r['view_'+bv])) is None for r in ref)))
    write(tables/'target_reference_availability.csv',availability);write(tables/'same_pool_comparisons.csv',comparisons);write(tables/'comparison_membership.csv',members);write(tables/'cell_reference_empirical_ranks.csv',ranks);write(tables/'reference_overlap.csv',overlaps)
    # Predefined boundary views only; newly conflicting cells never become primary references.
    bs=[];bdetail=[]
    for co,p,t,lib,mode,cc in strata:
        if mode!='SAME_POOL_SAME_LIBRARY':continue
        for boundary in BOUNDARIES+['entry_conflict']:
            for state in [True,False,None]:
                sub=[r for r in cc if tr(r[boundary]) is state]
                for m in MARKERS:
                    ys=[vi[(r['cell_key'],m)]['CLR'] for r in sub if vi[(r['cell_key'],m)]['CLR'] is not None]
                    bdetail.append(dict(cohort=co,pool=p,library=lib,boundary=boundary,boundary_value=state,n_cells=len(sub),n_L2=sum(is_target(r) for r in sub),marker=m,n_measured=len(ys),median_CLR=statistics.median(ys) if ys else None,role='BOUNDARY_DESCRIPTION_NOT_NEGATIVE_CONTROL'))
        for boundary in BOUNDARIES+['ANY_KNOWN_OLD_BOUNDARY']:
            kept=[r for r in cc if (not any(tr(r[k]) is True for k in BOUNDARIES) if boundary=='ANY_KNOWN_OLD_BOUNDARY' else tr(r[boundary]) is not True)]
            target=[r for r in kept if is_target(r) and eligible(r)]
            for v in ['N','M','A']:
                ref=[r for r in kept if not is_target(r) and eligible(r) and tr(r['view_'+v]) is True]
                bs.extend(summarize(target,ref,dict(cohort=co,pool=p,tissue=t,library=lib,mode=mode,comparison='L2_vs_'+v,boundary_view='EXCLUDE_TRUE_'+boundary)))
    write(tables/'boundary_sensitivity.csv',bs);write(tables/'boundary_protein_description.csv',bdetail)
    # Nested case references differ from primary: other L2 allowed, self excluded.
    cases=[];case_members=[]
    for j in [r for r in roles if tr(r['joint_flag']) is True]:
        cc=[r for r in roles if (r['cohort'],r['registered_unit'],r['tissue'],r['library'])==(j['cohort'],j['registered_unit'],j['tissue'],j['library']) and r['cell_key']!=j['cell_key'] and eligible(r)]
        for v in ['N','M','A','nonjoint_L2']:
            ref=[r for r in cc if (is_target(r) and tr(r['joint_flag']) is False) if v=='nonjoint_L2'] if v=='nonjoint_L2' else [r for r in cc if tr(r['view_'+v]) is True]
            base=dict(cohort=j['cohort'],pool=j['registered_unit'],tissue=j['tissue'],library=j['library'],mode='NESTED_CASE_NOT_INDEPENDENT_REPLICATION',comparison='joint_vs_'+v,case_cell_key=j['cell_key'],joint_reviewed_overlay=j['joint_reviewed_overlay'],reference_other_L2_n=sum(is_target(r) for r in ref))
            cases.extend(summarize([j],ref,base));case_members.extend(dict(case_cell_key=j['cell_key'],comparison='joint_vs_'+v,reference_cell_key=r['cell_key'],reference_is_L2=is_target(r),pool=r['registered_unit'],library=r['library']) for r in ref)
    write(tables/'joint2_cases.csv',cases);write(tables/'joint2_reference_membership.csv',case_members)
    # Count/log1p/CLR directions reported without thresholds or inferential p values.
    normalized=[];ci=defaultdict(dict)
    for r in comparisons:ci[(r['cohort'],r['pool'],r['library'],r['mode'],r['comparison'],r['marker'])][r['scale']]=r
    for key,d in ci.items():
        signs={k:sign(v['median_difference']) for k,v in d.items()};r=d['CLR']
        normalized.append(dict(cohort=key[0],pool=key[1],library=key[2],mode=key[3],comparison=key[4],marker=key[5],n_target=r['n_target'],n_reference=r['n_reference'],count_direction=signs['count'],log1p_direction=signs['log1p'],CLR_direction=signs['CLR'],direction_agreement=None if None in signs.values() else len(set(signs.values()))==1))
    write(tables/'normalization_sensitivity.csv',normalized)
    lanes=[]
    for r in normalized:
        if r['mode']!='SAME_POOL_LANE_MERGED_DESCRIPTIVE':continue
        sub=[x for x in normalized if x['pool']==r['pool'] and x['comparison']==r['comparison'] and x['marker']==r['marker'] and x['mode']=='SAME_POOL_SAME_LIBRARY']
        dirs={x['library']:x['CLR_direction'] for x in sub};measured=[v for v in dirs.values() if v is not None]
        status='NOT_EVALUABLE_MERGED' if r['CLR_direction'] is None else 'MERGED_ONLY_REFERENCE_AVAILABILITY' if not measured else 'TECHNICAL_LANE_SENSITIVE' if any(v!=r['CLR_direction'] for v in measured) else 'SAME_DIRECTION_IN_EVALUABLE_LANES_NOT_REPLICATION'
        lanes.append(dict(cohort=r['cohort'],pool=r['pool'],comparison=r['comparison'],marker=r['marker'],lane_CLR_directions=json.dumps(dirs),merged_CLR_direction=r['CLR_direction'],status=status,n_evaluable_lanes=len(measured)))
    write(tables/'lane_sensitivity.csv',lanes)
    # An interpretable evidence ledger, not a protein-high classifier or new cell label.
    grades=[]
    for av in availability:
        dd=[r for r in comparisons if all(r[k]==av[k] for k in ['cohort','pool','library','mode','comparison']) and r['scale']=='CLR' and r['marker'] in ['CD279','CD62L','CD127']]
        deltas={r['marker']:r['median_difference'] for r in dd}
        # Numerical pattern is recorded exactly; evidence remains conservative comparative description.
        grade='NOT_EVALUABLE' if not av['evaluable'] else 'SINGLE_CELL_CASE_ONLY' if min(av['n_target'],av['n_reference'])==1 else 'NO_ADDITIONAL_DISCRIMINATION'
        grades.append(dict(**av,evidence_grade=grade,CD279_CLR_delta=deltas.get('CD279'),CD62L_CLR_delta=deltas.get('CD62L'),CD127_CLR_delta=deltas.get('CD127'),grade_basis='Per-pool continuous phenotype evidence only; no pre-registered diagnostic boundary or calibrated background; numerical differences alone do not establish competing identity',competition='Naive/memory/activation remain possible; incomplete references kept explicit',TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False,membership_changed=False))
    for j in [r for r in roles if tr(r['joint_flag']) is True]:
        grades.append(dict(cohort=j['cohort'],pool=j['registered_unit'],tissue=j['tissue'],library=j['library'],mode='NESTED_CASE_NOT_INDEPENDENT_REPLICATION',comparison='joint_'+j['cell_key'],n_target=1,n_reference=None,evaluable=True,status='CASE_COMPARISONS_SEPARATELY_TABULATED',evidence_grade='SINGLE_CELL_CASE_ONLY',grade_basis='Nested in106; no extra independent replication',TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False,membership_changed=False))
    write(tables/'evidence_grade_target_readiness.csv',grades)
    write(tables/'analysis_QC.csv',checks)
    print(json.dumps(dict(protein_rows=len(values),same_pool_comparisons=len(comparisons),availability=len(availability),evaluable=sum(r['evaluable'] for r in availability),same_library_evaluable=sum(r['evaluable'] and r['mode']=='SAME_POOL_SAME_LIBRARY' for r in availability),joint_cases=len({r['case_cell_key'] for r in cases}),normalization_agreement=Counter(str(r['direction_agreement']) for r in normalized)),ensure_ascii=False))
if __name__=='__main__':main()
