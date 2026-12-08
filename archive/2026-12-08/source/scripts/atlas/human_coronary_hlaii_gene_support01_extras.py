"""Existing-score summaries and historical flag inventory; no new scores/flags."""
from collections import Counter
from statistics import median, fmean

HLA=('HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1')
OTHER=('IFNG','CD69','DUSP4','TNFRSF9')
FIELDS=('CD8_entry_reviewed_v1','NK_like_boundary_reviewed_v1',
        'lineage_resolution_reviewed_v1','main_rule_confounder_flag','main_rule_confounder_status')

def describe(ctx,scores,vals,unit,bags,pbag,inputs,write,old):
    ca=old.unique_index(old.read(inputs['cell_annotations']),'barcode')
    ga=old.unique_index(old.read(inputs['group_annotations']),'working_cluster')
    assert ca.keys()==ctx.keys()
    assert all(ca[b]['working_cluster']==ctx[b]['working_cluster'] for b in ctx)
    program=[];parts=[];flags=[];joint=[]
    for u in unit:
        ds,key=u['dataset'],u['unit']
        for phase,bag in [('ORIGINAL',bags),('MATCHED',pbag)]:
            ids={k:bag[ds,key,k] for k in (0,8)}
            med={k:median(float(scores[b]['score_activation_HLAII']) for b in ids[k]) if ids[k] else None for k in (0,8)}
            delta=med[0]-med[8] if med[0] is not None and med[8] is not None else None
            program.append(dict(dataset=ds,unit=key,scope=phase,n0=len(ids[0]),n8=len(ids[8]),
                median0=med[0],median8=med[8],delta_0_minus_8=delta,direction=old.direction(delta),
                balanced_subset=u['interpretation_subset'],original_pairs=u['pairs'],
                matched_count_SMD=u['after_count_SMD'],matched_feature_SMD=u['after_feature_SMD']))
            for k in (0,8):
                bb=ids[k]
                pairs=Counter((sum(vals[g][b][0]>0 for g in HLA),sum(vals[g][b][0]>0 for g in OTHER)) for b in bb)
                for h in range(5):
                    for a in range(5):joint.append(dict(dataset=ds,unit=key,scope=phase,state=k,HLA_hits=h,other_hits=a,n_cells=pairs[h,a],denominator=len(bb)))
                for part,genes in [('HLA_four',HLA),('other_activation_four',OTHER)]:
                    hh=Counter(sum(vals[g][b][0]>0 for g in genes) for b in bb)
                    parts.append(dict(dataset=ds,unit=key,scope=phase,state=k,part=part,n=len(bb),zero=hh[0],one=hh[1],multi=sum(hh[i] for i in (2,3,4)),
                                      any_fraction=(len(bb)-hh[0])/len(bb) if bb else None))
                for field in FIELDS:
                    counts=Counter(scores[b][field] if scores[b][field] not in ('','NA') else 'NA' for b in bb)
                    for value,n in sorted(counts.items()):
                        hla_multi=sum(sum(vals[g][b][0]>0 for g in HLA)>=2 for b in bb if (scores[b][field] if scores[b][field] not in ('','NA') else 'NA')==value)
                        flags.append(dict(dataset=ds,unit=key,scope=phase,state=k,field=field,original_value=value,n=n,HLA_multi_detected=hla_multi,
                                          evidence_scope='HISTORICAL_SIDECAR_NOT_CURRENT_CELL_CERTIFICATION'))
    program_summary=[];part_summary=[]
    for ds in ('GSE198750','GSE314596'):
        us=[u for u in unit if u['dataset']==ds]
        masks={
          'ORIGINAL_ALL':('ORIGINAL',[u['unit'] for u in us if int(u['original_n0']) and int(u['original_n8'])]),
          'ORIGINAL_MATCHABLE':('ORIGINAL',[u['unit'] for u in us if int(u['pairs'])]),
          'MATCHED_ALL':('MATCHED',[u['unit'] for u in us if int(u['pairs'])]),
          'MATCHED_BALANCED':('MATCHED',[u['unit'] for u in us if u['interpretation_subset']=='True'])}
        for scope,(phase,uu) in masks.items():
            rr=[r for r in program if r['dataset']==ds and r['scope']==phase and r['unit'] in uu]
            program_summary.append(dict(dataset=ds,scope=scope,units=len(rr),mean_delta_0_minus_8=fmean(r['delta_0_minus_8'] for r in rr),
                 median_delta_0_minus_8=median(r['delta_0_minus_8'] for r in rr),g8_higher=sum(r['direction']=='GROUP8_HIGHER' for r in rr),
                 g0_higher=sum(r['direction']=='GROUP0_HIGHER' for r in rr),tied=sum(r['direction']=='EQUAL' for r in rr)))
            for k in (0,8):
                for part in ('HLA_four','other_activation_four'):
                    rr=[r for r in parts if r['dataset']==ds and r['scope']==phase and r['unit'] in uu and r['state']==k and r['part']==part]
                    part_summary.append(dict(dataset=ds,scope=scope,state=k,part=part,units=len(rr),n=sum(r['n'] for r in rr),zero=sum(r['zero'] for r in rr),
                       one=sum(r['one'] for r in rr),multi=sum(r['multi'] for r in rr),equal_unit_any_fraction=fmean(r['any_fraction'] for r in rr)))
    write('existing_program_unit',program);write('existing_program_summary',program_summary)
    write('component_hit_unit',parts);write('component_hit_summary',part_summary);write('component_joint_hit_distribution',joint)
    write('historical_flag_inventory',flags)
    write('current_lineage_interpretation',[{k:ga[c][k] for k in ('working_cluster','short_description','interpretation_limits','annotation_status','real_DF_impact','negative_evidence_scope')} for c in ('SNN_WORK_0','SNN_WORK_8')])
