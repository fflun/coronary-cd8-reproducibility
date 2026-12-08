"""Materialize a finite, qualitative review and shadow coverage; no new scoring.

Explicit ID decisions below were made from the fixed blind evidence cards, not
from patient yield or an outcome. This is not a trained classifier.
"""
from gse260657_outside456_check01 import *

TOTHER = set(('''B00459 B00488 B00512 B00519 B00541 B00548 B00557 B00581
B00593 B00617 B00630 B00641 B00655 B00663 B00675 B00681 B00691 B00707
B01396 B02844 B02906 B02917 B02919 B02920 B02923 B02942 B02943 B02954 B02988
B03018 B03020 B03024 B03027 B03079 B03084 B03095 B03200 B03296 B03803
B05732 B06260 B06304 B06384 B06455 B06480 B06580 B06582 B06625 B06643
B06754 B07188 B07231 B07233 B07242 B07244 B07246 B07256 B07260 B07263
B07271 B07281 B07287 B07292 B07326 B07385 B07416 B07430 B07328''').split())
MIXED = set('''B00920 B01973 B02648 B02654 B02693 B02997 B03280 B03369
B03559 B04020 B04236 B04343 B04919 B05130 B05949 B06079'''.split())
INSUFFICIENT = set('B00454 B03152 B04626 B07423'.split())

def adjudicate():
    assert not (OUT/'review_labels_locked.csv').exists()
    assert not (TOTHER & MIXED or TOTHER & INSUFFICIENT or MIXED & INSUFFICIENT)
    queue=rows(OUT/'review_queue.csv'); ids={r['blind_id'] for r in queue}
    assert TOTHER|MIXED|INSUFFICIENT <= ids
    cards={r['blind_id']:r for r in rows(P/'all_cell_evidence_cards.csv')}
    gd={r['blind_id']:r for r in rows(P/'gamma_delta_variable_context.csv')}
    result=[]
    for q in queue:
        b=q['blind_id']; c=cards[b]
        if b in TOTHER:
            category='T_OTHER_OR_UNRESOLVED'
            why='Coordinated T/receptor evidence; CD8A/B not detected, so CD4/gamma-delta/double-negative or CD8-dropout subtype remains unresolved. No CD8 entry proposal.'
        elif b in MIXED:
            category='MIXED_LINEAGE_BOUNDARY'
            why='T/receptor signal coexists with a substantive coordinated competing lineage pattern; not merely one low competing read. RNA alone does not distinguish mixed-cell capture from other mixed-source explanations.'
        elif b in INSUFFICIENT:
            category='INSUFFICIENT_EVIDENCE'
            why='Limited/fragmentary T evidence without a sufficiently coherent CD8 assignment; competing identity is not resolved. Do not treat as CD8 or definite non-T.'
        else:
            category='NON_T_LINEAGE_SUPPORTED'
            why='Fragmentary T/CD8 reads against a coordinated myeloid, mural/stromal, endothelial or B/plasma pattern in the fixed card; not excluded on one contaminant marker or simple detection alone.'
        if b=='B03280':
            why='TRBC1=128/CD2=155 but CD3D/E/G/TRAC=0; CD8A=34/CD8B=3; CSF1R=51/CD68=104/FCER1G=116/TYROBP=135 plus TAGLN=93/MYH11=68; TRGC2=13/TRGV5=11. Mixed T/NK-myeloid/mural context, not a clean missed CD8.'
        if b=='B07328':
            why='TRBC1=40/TRBC2=9 and T/NK signaling present, but CD3D/E/G/TRAC=0, CD8A=1/CD8B=0; KLRD1=254/KLRF1=88/FCGR3A=196/GNLY=787, TRGV8=51/TRGV7=19/TRGV5=10. T/NK/gamma-lineage ambiguity; one CD8A read is not a subtype call.'
        result.append(dict(blind_id=b,route=q['route'],review_category=category,
                           proposal='NO_CD8_ENTRY_PROPOSAL',review_reason=why,
                           **{k:v for k,v in c.items() if k!='blind_id'},
                           gamma_variable_context=gd[b]['variable_counts']))
    writecsv(OUT/'review_labels_locked.csv',result)
    save(OUT/'review_lock.json',dict(time=now(),file=rec(OUT/'review_labels_locked.csv'),
        method='Same-assistant qualitative fixed-card review; explicit decisions, not an automated classifier or independent expert validation.',
        reviewer_code=rec(Path(__file__)),
        blindness_limitation='Historical aggregate known. Prior15 proposal export inadvertently displayed patient/cell keys before this disk lock; all 15 prior categories retained. No symptoms/HLA results accessed. Newly reviewed decisions were based on blind cards, not coverage. Do not claim complete blinding.'))
    log('review_locked',counts=dict(Counter(r['review_category'] for r in result)),patient_join_started=False)
    print(Counter(r['review_category'] for r in result))

def join_and_check():
    lock=read(OUT/'review_lock.json'); assert rec(OUT/'review_labels_locked.csv')==lock['file']
    reviewed=rows(OUT/'review_labels_locked.csv'); labels={r['blind_id']:r for r in reviewed}
    key={r['blind_id']:r for r in read(P/'identity_key_do_not_review.json')}
    previous=rows(P/'old456_new_review_comparison.csv')
    prior=rows(P/'outside_review_proposals.csv')
    for r in prior:
        assert r['blind_id'] in labels
        assert labels[r['blind_id']]['review_category']==r['review_category']
    oldcalls={}
    for f in sorted((OLD/'cell_calls').glob('*.json')):
        data=read(f)
        assert isinstance(data,list)
        for r in data:
            k=(r['gsm'],r['cell']); assert k not in oldcalls; oldcalls[k]=r
    joined=[]
    for r in reviewed:
        k=key[r['blind_id']]; st=oldcalls[(k['gsm'],k['cell'])]['state_screen']
        joined.append(dict(**r,gsm=k['gsm'],cell=k['cell'],patient=k['patient'],old_state=st,
                           prior15_review=r['blind_id'] in {x['blind_id'] for x in prior}))
    writecsv(OUT/'outside_review_with_identity_and_old_state.csv',joined)
    base=[]
    for r in previous:
        base.append(dict(blind_id=r['blind_id'],patient=r['patient'],review_category=r['review_category'],old_state=r['old_state'],origin='OLD456_REVIEW'))
    additions=[dict(blind_id=r['blind_id'],patient=r['patient'],review_category=r['review_category'],old_state=r['old_state'],origin='OUTSIDE_SHADOW_PROPOSAL') for r in joined if r['review_category'] in ['T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE']]
    shadow=base+additions
    assert len({r['blind_id'] for r in shadow})==len(shadow)
    patients=sorted({r['patient'] for r in key.values()}); coverage=[]
    for patient in patients:
        for tier,cats in [('supported',{'T_CD8_SUPPORTED'}),('supported_plus_compatible',{'T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE'})]:
            for version,items in [('before',base),('shadow_after',shadow)]:
                sub=[r for r in items if r['patient']==patient and r['review_category'] in cats]
                c=Counter(r['old_state'] for r in sub)
                coverage.append(dict(patient=patient,tier=tier,version=version,n=len(sub),
                  memory_only=c['MEMORY_ONLY'],cytotoxic_only=c['CYTOTOXIC_ONLY'],mixed=c['MIXED'],unresolved=c['STATE_UNRESOLVED'],
                  both_ge5=c['MEMORY_ONLY']>=5 and c['CYTOTOXIC_ONLY']>=5,
                  both_ge3=c['MEMORY_ONLY']>=3 and c['CYTOTOXIC_ONLY']>=3))
                assert sum(c.values())==sum(c[s] for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED'])
    writecsv(OUT/'patient_shadow_coverage.csv',coverage)
    # Cross-check newly aggregated coverage against the accepted parent table.
    par={r['patient']:r for r in rows(P/'patient_coverage.csv')}
    for r in coverage:
        for s,col in [('MEMORY_ONLY','memory_only'),('CYTOTOXIC_ONLY','cytotoxic_only'),('MIXED','mixed'),('STATE_UNRESOLVED','unresolved')]:
            assert r[col]==int(par[r['patient']][r['tier']+'__'+s])
    outside=rows(OUT/'outside7234_route_table.csv'); oldids={r['blind_id'] for r in previous}
    assert len(outside)==7234 and not(oldids & {r['blind_id'] for r in outside})
    assert len(labels)==571 and len(oldids)==456 and len(key)==7690
    integrity=[]
    for x in read(OUT/'input_freeze.json'):
        actual=rec(ROOT/x['path']); ok=actual==x; assert ok
        integrity.append(dict(**x,pre_post_same=ok))
    writecsv(OUT/'input_integrity_post.csv',integrity)
    count={}
    for tier in ['supported','supported_plus_compatible']:
        rr=[r for r in coverage if r['tier']==tier and r['version']=='shadow_after']
        count[tier]=dict(cells=sum(r['n'] for r in rr),patients=sum(r['n']>0 for r in rr),both_ge5=sum(r['both_ge5'] for r in rr),both_ge3=sum(r['both_ge3'] for r in rr))
    save(OUT/'completion_receipt.json',dict(task='HUMAN-GSE260657-OUTSIDE456-OMISSION-CHECK-01',
        status='FINITE REVIEW COMPLETE / NO CD8 ADDITION PROPOSED / COVERAGE UNCHANGED / STOPPED',
        outside=7234,reviewed=571,newly_reviewed=556,prior15_retained=15,not_individually_adjudicated=6663,
        new_supported=len([r for r in additions if r['review_category']=='T_CD8_SUPPORTED']),
        new_compatible=len([r for r in additions if r['review_category']=='T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE']),
        review_counts=dict(Counter(r['review_category'] for r in reviewed)),coverage=count,
        protected_inputs=len(integrity),original_membership_changed=False,HLA_results_read=False,symptom_fields_read=False,
        new_expression_objects_read=False,new_scores_or_models=False,independent_expert_review=False))
    # Save original, already-computed context for the two route1 ambiguous cases.
    m=rows(P/'blind_cells.csv'); nn={r['blind_id']:r for r in rows(P/'neighbors_index.csv')}
    context=[]
    for b in ['B03280','B07328']:
        ns=[m[int(nn[b]['X'+str(i)])-1]['blind_id'] for i in range(1,21)]
        for i,n in enumerate(ns,1):context.append(dict(blind_id=b,neighbor_rank=i,neighbor_blind_id=n))
    writecsv(OUT/'borderline_existing_neighbor_context.csv',context)
    ps={r['blind_id']:r['plate'] for r in m}
    writecsv(OUT/'borderline_existing_same_plate_context.csv',[dict(blind_id=b,**r) for b in ['B03280','B07328'] for r in rows(P/'marker_same_gene_distributions.csv') if r['plate']==ps[b] and r['gene'] in CORE+AUX+['CD8A','CD8B','KLRD1','TYROBP','CSF1R','TAGLN']])
    log('coverage_complete',**count,inputs_unchanged=len(integrity))
    print(read(OUT/'completion_receipt.json'))

if __name__=='__main__':
    if sys.argv[1]=='lock':adjudicate()
    elif sys.argv[1]=='join':join_and_check()
    else:raise ValueError('Expected lock or join')
