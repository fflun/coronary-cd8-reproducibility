"""Complete frozen B1 sections5-10 from run02 authorized projections only."""
import importlib.util,json,itertools
from pathlib import Path
from collections import Counter,defaultdict
SPEC=importlib.util.spec_from_file_location('b',Path(__file__).with_name('MA_ID_TCR_B1_executor_ir1_v1.py'));b=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(b)
RUN=b.RUN;ROOT=b.ROOT;PAIRS=b.PAIRS;VIEWS=b.VIEWS
def truth(r,k):return b.tri(r[k])
def primary(r):return truth(r,'primary_eligible') is True
def dual(r):return truth(r,'dual_alpha_eligible') is True
def confound(r):return b.OR(*(truth(r,k) for k in ['IFN_response_high','IEG_stress_high','cycling_high']))
def groups(cells):
    g=defaultdict(list)
    for r in cells:g[r['source_assigned_clonotype_group']].append(r)
    return dict(sorted(g.items()))
def event(cells,a,z):
    left=[r for r in cells if truth(r,'view_'+a) is True];right=[r for r in cells if truth(r,'view_'+z) is True]
    pairs=[(l,r) for l in left for r in right if l['cell_key']!=r['cell_key']]
    separated=[(l,r) for l,r in pairs if truth(l,'view_'+z) is False and truth(r,'view_'+a) is False]
    unknown=[(l,r) for l,r in pairs if truth(l,'view_'+z) is None or truth(r,'view_'+a) is None]
    kind='state-separated' if separated else 'unknown-boundary' if unknown else 'overlap-only' if pairs else 'NO_DISTINCT_CELL_EVENT'
    clean=[(l,r) for l,r in separated if confound(l) is False and confound(r) is False]
    p=separated or unknown or pairs
    return dict(pair=a+'-'+z,event_type=kind,left_n=len(left),right_n=len(right),overlap_n=sum(truth(r,'view_'+a) is True and truth(r,'view_'+z) is True for r in cells),left_only_n=sum(truth(r,'view_'+a) is True and truth(r,'view_'+z) is False for r in cells),right_only_n=sum(truth(r,'view_'+z) is True and truth(r,'view_'+a) is False for r in cells),witness_left=p[0][0]['cell_key'] if p else None,witness_right=p[0][1]['cell_key'] if p else None,separated_left_cells=sorted({l['cell_key'] for l,r in separated}),separated_right_cells=sorted({r['cell_key'] for l,r in separated}),known_confounder_false_pair=bool(clean),clean_witness_left=clean[0][0]['cell_key'] if clean else None,clean_witness_right=clean[0][1]['cell_key'] if clean else None,interpretation='source-assigned within-namespace association only; no sequence or lineage direction inference')
def synthetic():
    def r(k,a,z):return dict(cell_key=k,view_J=a,view_A=z,IFN_response_high=False,IEG_stress_high=False,cycling_high=False)
    b.ck('single overlapping cell not cross-state',event([r('1',True,True)],'J','A')['event_type']=='NO_DISTINCT_CELL_EVENT','synthetic')
    b.ck('two overlapping cells not state separated',event([r('1',True,True),r('2',True,True)],'J','A')['event_type']=='overlap-only','synthetic')
    b.ck('two exclusive cells separated',event([r('1',True,False),r('2',False,True)],'J','A')['event_type']=='state-separated','synthetic')
    b.ck('NA exclusivity stays unknown',event([r('1',True,None),r('2',None,True)],'J','A')['event_type']=='unknown-boundary','synthetic')
    b.ck('namespace group isolation',len(groups([dict(source_assigned_clonotype_group='F::1'),dict(source_assigned_clonotype_group='T::1')]))==2,'synthetic')

def main():
    synthetic();cells=sorted(b.read(RUN/'receptor_cell_qc.csv'),key=lambda r:r['cell_key']);ct=b.read(RUN/'receptor_contig_qc.csv');rna=b.read(RUN/'rna_state_prelock.csv')
    b.ck('566 unique receptor cells',len(cells)==len({r['cell_key'] for r in cells})==566)
    b.ck('all frozen RNA columns retained',all(all(r[k]==q[k] for k in q) for r,q in zip(cells,sorted(rna,key=lambda x:x['cell_key']))))
    bycell=defaultdict(list)
    for r in ct:bycell[r['cell_key']].append(r)
    b.ck('961contigs426cells',len(ct)==961 and len(bycell)==426)
    b.ck('primary eligibility no gene conflict',all(truth(r,'any_chain_gene_conflict') is not True for r in cells if primary(r)))
    # Actual three-valued truth validation independent of stored Q serialization.
    for r in ct:b.ck('Q rule '+r['archive_member']+':'+r['member_row_number'],truth(r,'Q')==b.AND(*(truth(r,f) for f in b.FLAGS)))
    for r in cells:
        if r['mapping_status']!='MAPPED_EXACT':b.ck('unmapped receptor NA '+r['cell_key'],all(b.missing(r[k]) for k in ['n_Q','n_productive_TRUE','primary_eligible','dual_alpha_eligible','source_assigned_clonotype_group']))
    pri=[r for r in cells if primary(r)];gg=groups(pri);gsm=[];ginfo={};tuples=[]
    for gid,cc in gg.items():
        signatures=[];complete=True
        for c in cc:
            qr=[r for r in bycell[c['cell_key']] if truth(r,'Q') is True]
            sig=tuple(sorted((r['chain_normalized'],r['v_gene'],r['j_gene']) for r in qr));ok=all(not b.missing(r[k]) for r in qr for k in ['v_gene','j_gene'])
            tuples.append(dict(cell_key=c['cell_key'],source_group=gid,VJ_tuple=sig,gene_comparable=ok,source_records=[r['archive_member']+':'+r['member_row_number'] for r in qr]))
            if ok:signatures.append(sig)
            else:complete=False
        hetero=len(set(signatures))>1
        status='SOURCE_GROUP_HETEROGENEOUS' if hetero else 'NOT_EVALUABLE_MISSING_GENE' if not complete else 'VJ_TUPLE_CONSISTENT_NOT_SEQUENCE_CONFIRMED'
        info=dict(source_assigned_clonotype_group=gid,source_library_namespace=cc[0]['source_library_namespace'],registered_unit=cc[0]['registered_unit'],tissue=cc[0]['tissue'],observed_size=len(cc),observed_singleton=len(cc)==1,observed_expanded_group=len(cc)>=2,VJ_status=status,gene_comparable=complete and not hetero,sequence_confirmed_clonotype_count=None,CD8_scope='strict paired primary within authorized Wang CD8 only; observed lower bound',evidence_level='SOURCE_ASSIGNED_GROUP_ONLY')
        ginfo[gid]=info;gsm.append(info)
        b.ck('group unique cells '+gid,len({r['cell_key'] for r in cc})==len(cc))
        b.ck('group namespace unit isolation '+gid,len({r['source_library_namespace'] for r in cc})==len({r['registered_unit'] for r in cc})==1)
    b.write('source_clonotype_group_summary.csv',gsm,['source_assigned_clonotype_group','source_library_namespace','registered_unit','tissue','observed_size','observed_singleton','observed_expanded_group','VJ_status','gene_comparable','sequence_confirmed_clonotype_count','CD8_scope','evidence_level'])
    b.write('source_group_VJ_audit.csv',tuples,['cell_key','source_group','VJ_tuple','gene_comparable','source_records'])
    consensus=[]
    ci=defaultdict(list)
    for r in ct:
        if not b.missing(r['raw_consensus_id']):ci[(r['source_library_namespace'],r['raw_consensus_id'])].append(r)
    for (ns,cid),rr in sorted(ci.items()):
        consensus.append(dict(namespace=ns,raw_consensus_id=cid,n_contig_rows=len(rr),n_unique_contig_ids=len({r['contig_id'] for r in rr}),n_cells=len({r['cell_key'] for r in rr}),n_nonmissing_source_ids=len({r['raw_clonotype_id'] for r in rr if not b.missing(r['raw_clonotype_id'])}),chain_gene_tuple_conflict=len({(r['chain_normalized'],r['v_gene'],r['j_gene'],r['c_gene']) for r in rr})>1,policy='audit only; no dedup/merge via consensus ID; sequence not available'))
    b.write('raw_consensus_audit.csv',consensus,['namespace','raw_consensus_id','n_contig_rows','n_unique_contig_ids','n_cells','n_nonmissing_source_ids','chain_gene_tuple_conflict','policy'])
    qa=[]
    for r in ct:
        qa.append(dict(archive_member=r['archive_member'],member_row_number=r['member_row_number'],cell_key=r['cell_key'],chain_uppercase_changed=r['chain']!=r['chain_normalized'],missing_V=b.missing(r['v_gene']),missing_J=b.missing(r['j_gene']),missing_C=b.missing(r['c_gene']),**{f+'_tri':truth(r,f) for f in b.FLAGS}))
    b.write('field_normalization_and_missingness.csv',qa)
    # Group by frozen cluster and overlapping query views; never replace annotation.
    states=[]
    for gid,cc in gg.items():
        for cl in map(str,range(8)):states.append(dict(source_group=gid,dimension='frozen_cluster',label=cl,n_cells=sum(r['cluster']==cl for r in cc),n_unknown=0))
        for v in VIEWS:states.append(dict(source_group=gid,dimension='overlapping_RNA_view',label=v,n_cells=sum(truth(r,'view_'+v) is True for r in cc),n_unknown=sum(truth(r,'view_'+v) is None for r in cc)))
        for a,z in itertools.combinations(VIEWS,2):states.append(dict(source_group=gid,dimension='view_intersection',label=a+'&'+z,n_cells=sum(b.AND(truth(r,'view_'+a),truth(r,'view_'+z)) is True for r in cc),n_unknown=sum(b.AND(truth(r,'view_'+a),truth(r,'view_'+z)) is None for r in cc)))
    b.write('state_by_clonotype_evidence.csv',states,['source_group','dimension','label','n_cells','n_unknown'])
    units=sorted({r['registered_unit'] for r in cells});sizes={k:len(v) for k,v in gg.items()}
    mx=max(sizes.values(),default=0);globalmax={k for k,v in sizes.items() if v==mx};unitmax=set()
    for u in units:
        x={k:len(v) for k,v in gg.items() if v[0]['registered_unit']==u};m=max(x.values(),default=0);unitmax.update(k for k,v in x.items() if v==m)
    maxunit=[u for u in units if 'T_ATLO_mouse3' in u];b.ck('frozen maximum unit243',len(maxunit)==1 and sum(r['registered_unit']==maxunit[0] for r in cells)==243);maxunit=maxunit[0]
    specs=[('primary',lambda r:True,False),('exclude_Wang70',lambda r:truth(r,'Wang70') is not True,False),('include_2A1B',lambda r:True,True),('exclude_heterogeneous_or_missing_gene_groups',lambda r:r['source_assigned_clonotype_group'] in ginfo and ginfo[r['source_assigned_clonotype_group']]['gene_comparable'],False)]
    specs += [('leave_out_'+u,lambda r,u=u:r['registered_unit']!=u,False) for u in units]
    specs += [('remove_global_max_primary_groups',lambda r:r['source_assigned_clonotype_group'] not in globalmax,False),('remove_per_unit_max_primary_groups',lambda r:r['source_assigned_clonotype_group'] not in unitmax,False),('ATLO_only',lambda r:r['tissue'].lower()=='atlo',False),('plaque_only',lambda r:r['tissue'].lower()=='plaque',False),('exclude_known_IFN_IEG_cycling',lambda r:confound(r) is not True,False)]
    b.write('sensitivity_contract.csv',[dict(view=n,include_2A1B=d,largest_unit_fixed=maxunit,global_max_primary_group_keys=sorted(globalmax),per_unit_max_primary_group_keys=sorted(unitmax),group_removal='all ties; original primary group sizes',NA_policy='retain unknown confounders; mark unknown') for n,f,d in specs])
    evs=[];sens=[];sgsizes=[];evby={};selected={}
    for name,predicate,include_dual in specs:
        background=[r for r in cells if predicate(r)];sel=[r for r in background if primary(r) or include_dual and dual(r)];sg=groups(sel);selected[name]=sel;events=[]
        for gid,cc in sg.items():
            info=ginfo.get(gid,dict(gene_comparable=False,VJ_status='NOT_PRIMARY_GROUP'))
            sgsizes.append(dict(view=name,source_group=gid,original_primary_size=sizes.get(gid,0),view_observed_size=len(cc),observed_expanded_group=len(cc)>=2,n_dual_alpha=sum(dual(r) for r in cc)))
            for a,z in PAIRS:
                e=dict(view=name,source_group=gid,registered_unit=cc[0]['registered_unit'],tissue=cc[0]['tissue'],original_primary_size=sizes.get(gid,0),view_group_size=len(cc),gene_comparable=info['gene_comparable'],VJ_status=info['VJ_status'],**event(cc,a,z));events.append(e)
        evby[name]=events;evs.extend(events)
        for a,z in PAIRS:
            ee=[e for e in events if e['pair']==a+'-'+z];sep=[e for e in ee if e['event_type']=='state-separated']
            sens.append(dict(view=name,pair=a+'-'+z,n_retained_Wang_CD8=len(background),n_mapped=sum(r['mapping_status']=='MAPPED_EXACT' for r in background),n_primary_or_sensitivity_cells=len(sel),n_J_retained=sum(truth(r,'joint_flag') is True for r in background),n_J_group_evaluable=sum(truth(r,'joint_flag') is True for r in sel),n_source_groups=len(sg),n_expanded_groups=sum(len(c)>=2 for c in sg.values()),n_state_separated_groups=len(sep) if sg else None,n_state_separated_units=len({e['registered_unit'] for e in sep}) if sg else None,n_overlap_only_groups=sum(e['event_type']=='overlap-only' for e in ee) if sg else None,n_unknown_boundary_groups=sum(e['event_type']=='unknown-boundary' for e in ee) if sg else None,n_stress_unknown_cells=sum(confound(r) is None for r in sel),n_known_false_separated_groups=sum(e['known_confounder_false_pair'] for e in sep) if sg else None,evaluability='DESCRIPTIVE_WITHIN_REGISTERED_UNITS' if sg else 'NOT_EVALUABLE_NO_SOURCE_GROUP',largest_unit_removed=name=='leave_out_'+maxunit))
    b.write('cross_state_event_evidence.csv',evs,['view','source_group','registered_unit','tissue','original_primary_size','view_group_size','gene_comparable','VJ_status','pair','event_type','left_n','right_n','overlap_n','left_only_n','right_only_n','witness_left','witness_right','separated_left_cells','separated_right_cells','known_confounder_false_pair','clean_witness_left','clean_witness_right','interpretation'])
    b.write('unit_clone_sensitivity.csv',sens);b.write('sensitivity_group_sizes.csv',sgsizes,['view','source_group','original_primary_size','view_observed_size','observed_expanded_group','n_dual_alpha'])
    gates=[];robust={}
    for a,z in PAIRS:
        pair=a+'-'+z
        def sep(view):return [e for e in evby[view] if e['pair']==pair and e['event_type']=='state-separated' and e['gene_comparable']]
        pp=sep('primary');multi=len(pp)>=2 and len({e['registered_unit'] for e in pp})>=2
        removable=bool(sep('remove_global_max_primary_groups')) and bool(sep('leave_out_'+maxunit))
        clean=any(e['known_confounder_false_pair'] for e in sep('exclude_known_IFN_IEG_cycling'))
        robust[pair]=multi and removable and clean
        gates.append(dict(pair=pair,n_comparable_separated_groups=len(pp),n_registered_units=len({e['registered_unit'] for e in pp}),multiple_units_minimum=multi,global_max_removal_retains=bool(sep('remove_global_max_primary_groups')),max_unit_removal_retains=bool(sep('leave_out_'+maxunit)),gene_comparable_view_retains=bool(sep('exclude_heterogeneous_or_missing_gene_groups')),known_confounder_false_event=clean,within_data_representation=multi and removable,nonstress_robust=robust[pair],evidence_label='SUPPORTED_WITHIN_DATA' if robust[pair] else 'LOCAL/SPARSE/CONCENTRATED',independent_mouse_replication=False))
    b.write('pair_robustness_gate.csv',gates)
    # Denominators are at cell level, missing mapping categories never become failed QC.
    den=[];dominance=[]
    strata=[('overall','Wang566',cells)]+[('unit',u,[r for r in cells if r['registered_unit']==u]) for u in units]+[('tissue',t,[r for r in cells if r['tissue']==t]) for t in sorted({r['tissue'] for r in cells})]+[('cluster',str(c),[r for r in cells if r['cluster']==str(c)]) for c in range(8)]
    for dim,label,cc in strata:
        pc=[r for r in cc if primary(r)];sg=groups(pc);counts=Counter(r['receptor_status'] for r in cc)
        den.append(dict(dimension=dim,label=label,n_CD8=len(cc),n_mapped=sum(r['mapping_status']=='MAPPED_EXACT' for r in cc),n_no_technical_record=counts['NO_TECHNICAL_RECORD'],n_namespace_not_evaluated=counts['NOT_EVALUATED_NAMESPACE'],n_primary=len(pc),n_dual_alpha=sum(dual(r) for r in cc),n_source_groups=len(sg),receptor_status_counts=dict(counts),n_Q_known=sum(not b.missing(r['n_Q']) for r in cc),n_any_Q=sum(not b.missing(r['n_Q']) and int(r['n_Q'])>0 for r in cc),n_J=sum(truth(r,'joint_flag') is True for r in cc),n_J_primary=sum(truth(r,'joint_flag') is True for r in pc),sequence_confirmed_clonotype_count=None))
        if dim=='unit':
            ss=sorted([len(v) for v in sg.values()],reverse=True)
            dominance.append(dict(registered_unit=label,n_CD8=len(cc),n_primary=len(pc),n_source_groups=len(sg),max_group_n=ss[0] if ss else None,max_group_fraction=ss[0]/len(pc) if ss else None,top3_group_fraction=sum(ss[:3])/len(pc) if ss else None,denominator='primary source-assigned cells; not full-library clone frequency'))
    b.write('mapping_denominators.csv',den);b.write('unit_group_dominance.csv',dominance)
    joint=[]
    for r in cells:
        if truth(r,'joint_flag') is not True:continue
        gid=r['source_assigned_clonotype_group'];others=[c for c in gg.get(gid,[]) if c['cell_key']!=r['cell_key']] if primary(r) else []
        d=dict(**r,primary_observed_group_size=sizes.get(gid) if primary(r) else None,primary_observed_expanded=sizes.get(gid,0)>=2 if primary(r) else None,other_primary_group_cell_keys=[c['cell_key'] for c in others] if primary(r) else None,other_cell_cluster_counts=dict(Counter(c['cluster'] for c in others)) if primary(r) else None,other_cell_view_counts={v:sum(truth(c,'view_'+v) is True for c in others) for v in VIEWS} if primary(r) else None,other_cell_view_unknown={v:sum(truth(c,'view_'+v) is None for c in others) for v in VIEWS} if primary(r) else None,source_record_refs=[q['archive_member']+':'+q['member_row_number'] for q in bycell[r['cell_key']]],limitation='source assigned proxy; no CDR3; original boundary/NA retained; no Tpex identity')
        joint.append(d)
    b.ck('Wang8 complete',len(joint)==8 and {r['cell_key'] for r in joint}=={r['cell_key'] for r in rna if truth(r,'joint_flag') is True});b.write('Wang8_joint_cell_evidence.csv',joint)
    # Non-exclusive evidence matrix, descriptive scope explicit; no identity classifier.
    interpretations=['ordinary memory explanation favored','activation-associated memory favored','progenitor/stem-like-compatible evidence strengthened','Tpex-compatible but insufficient for identity','unresolved / lineage-receptor ambiguity']
    scopes=[('overall','Wang566',cells)]+[('unit',u,[r for r in cells if r['registered_unit']==u]) for u in units]+[('source_group',g,c) for g,c in gg.items()]+[('J_cell',r['cell_key'],[r]) for r in joint]
    grade=[]
    for level,label,cc in scopes:
        keys={r['cell_key'] for r in cc};gkeys={r['source_assigned_clonotype_group'] for r in cc if primary(r)}
        ee=[e for e in evby['primary'] if e['source_group'] in gkeys and e['event_type']=='state-separated']
        if level=='J_cell':ee=[e for e in ee if e['pair'].startswith('J-') and label in e['separated_left_cells']]
        mem=[e for e in ee if e['pair']=='J-M'];act=[e for e in ee if e['pair'] in ['J-A','M-A']];target=[e for e in ee if e['pair'] in ['J-C','J-T']];tpex=[e for e in target if e['pair']=='J-T']
        nonjmem=level!='J_cell' and any(len(gg[g])>=2 and any(truth(r,'view_M') is True and truth(r,'view_J') is False for r in gg[g]) for g in gkeys)
        available=bool(gkeys)
        def support(events,strict=False):
            if not events:return 'NO_ADDED_DISCRIMINATION' if available else 'NOT_EVALUABLE'
            qualified=[e for e in events if e['gene_comparable'] and e['known_confounder_false_pair']]
            if not qualified:return 'CONFOUNDED'
            if any(robust[e['pair']] for e in qualified):return 'SUPPORTED_WITHIN_DATA' if level=='overall' else 'SUPPORTED_LOCAL'
            return 'NO_ADDED_DISCRIMINATION' if strict else 'SUPPORTED_LOCAL'
        vals=[support(mem),support(act),support(target,True),support(tpex,True),'SUPPORTED_LOCAL' if any(not primary(r) for r in cc) else 'NO_ADDED_DISCRIMINATION']
        if nonjmem and not mem:vals[0]='SUPPORTED_LOCAL'
        mixed=sum(v.startswith('SUPPORTED') for v in vals[:4])>1
        for interpretation,value in zip(interpretations,vals):
            grade.append(dict(scope=level,scope_id=label,interpretation=interpretation,evidence_grade=value,nonexclusive_result='MIXED' if mixed else 'NO_EXCLUSIVE_IDENTITY_ASSIGNED',supporting_event_pairs=sorted({e['pair'] for e in ee}),nonJ_memory_group_description=nonjmem,scope_primary_cells=sum(primary(r) for r in cc),scope_CD8=len(cc),TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False,limitation='source-group evidence only; no CDR3; NA/naive and other original boundaries retained; registered units not independent mice'))
    b.write('evidence_grade_target_readiness.csv',grade)
    jprimary=sum(primary(r) for r in joint);jsep=[e for e in evby['primary'] if e['pair'].startswith('J-') and e['event_type']=='state-separated']
    status='COMPLETE / INSUFFICIENT RECEPTOR EVIDENCE' if not gg or jprimary==0 else 'TECHNICAL PASS / SUPPORTIVE RECEPTOR EVIDENCE' if jsep else 'TECHNICAL PASS / NO ADDITIONAL TARGET DISCRIMINATION'
    b.write('incremental_value_and_stop.csv',[dict(executor_status=status,can_answer='observed strict receptor configuration and within-namespace source-group RNA association in authorized CD8',cannot_answer='sequence-confirmed clonotypes; self-renewal; chronic stimulation; antigen specificity; Tpex identity; donor or temporal inference',n_primary=len(pri),n_source_groups=len(gg),n_J_primary=jprimary,n_J_state_separated_groups=len({e['source_group'] for e in jsep}),n_nonstress_robust_J_pairs=sum(robust[a+'-'+z] for a,z in PAIRS if a=='J'),stop_reason='one frozen analysis and all predefined views complete; no source/signature/threshold optimization or downstream',TARGET_IDENTITY='NOT_ESTABLISHED',TPEX_READY=False)])
    b.write('analysis_qc.csv',b.CHECKS)
    b.log('IR3 original B1 sections5-10 complete; fixed15 sensitivity views; no inferential p values; STOP after evidence QA/seal')
    print(json.dumps(dict(primary=len(pri),groups=len(gg),expanded=sum(len(v)>=2 for v in gg.values()),joint_primary=jprimary,joint_events=[{k:e[k] for k in ['source_group','pair','event_type','gene_comparable','known_confounder_false_pair']} for e in jsep],robust=robust,status=status),ensure_ascii=False))
if __name__=='__main__':
    try:main()
    except Exception:
        import traceback
        with (RUN/'error.log').open('a',encoding='utf-8') as f:traceback.print_exc(file=f)
        b.log('RETURN / INPUT OR IMPLEMENTATION CONFLICT; STOP');raise
