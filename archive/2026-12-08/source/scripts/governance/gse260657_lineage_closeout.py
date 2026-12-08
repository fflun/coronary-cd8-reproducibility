"""Assemble explicit assistant-reviewed evidence labels; no classifier or new score."""
from scripts.governance.gse260657_full_lineage01 import *
from collections import Counter

def provisional():
 ids=read(OUT/'focus_keys_blind.json');ans={}
 for n in range(1,6):
  b=read(OUT/f'review_batch{n:02d}.json');lo,hi=b['cards_lines'];part=ids[lo-1:hi]
  for bid in part:
   assert bid not in ans
   ans[bid]={'blind_id':bid,'review_category':b['default_reviewed_category'],'review_note':'Weak/fragmentary T evidence with coordinated competing lineage; see cell-specific marker card.'}
  used=set()
  for cat in ['T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE','T_OTHER_OR_UNRESOLVED','MIXED_LINEAGE_BOUNDARY','INSUFFICIENT_EVIDENCE']:
   for bid in b[cat]:
    assert bid in part and bid not in used,(n,bid);used.add(bid)
    ans[bid]['review_category']=cat
    ans[bid]['review_note']={'T_CD8_SUPPORTED':'Coherent T receptor/signalling with CD8B support; competing sparse signals do not establish another lineage.','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE':'T evidence with CD8-compatible pattern; A-only, CD4 overlap or competing context limits subtype certainty.','T_OTHER_OR_UNRESOLVED':'T lineage supported but CD4/gamma-delta/subtype context does not support conventional CD8 assignment.','MIXED_LINEAGE_BOUNDARY':'Coherent T and competing lineage combination; cannot establish doublet or contamination source.','INSUFFICIENT_EVIDENCE':'Insufficient positive lineage evidence; not a biological negative.'}[cat]
  for bid,note in b.get('specific_notes',{}).items():ans[bid]['review_note']+=' '+note
 assert set(ans)==set(ids) and len(ans)==456
 return ans

def context():
 a=provisional();mm=rows(OUT/'blind_marker_logexpression.csv');rr=rows(OUT/'blind_marker_counts.csv');meta=rows(OUT/'blind_cells.csv');nn=rows(OUT/'neighbors_index.csv');gd={r['blind_id']:r for r in rows(OUT/'gamma_delta_variable_context.csv')};cards={r['blind_id']:r for r in rows(OUT/'all_cell_evidence_cards.csv')}
 vals=np.array([[float(r[g]) for g in GENES] for r in mm]);out=[]
 for i,r in enumerate(meta):
  bid=r['blind_id']
  if bid not in a:continue
  ns=[int(nn[i][f'X{k}'])-1 for k in range(1,21)]
  assert len(set(ns))==20 and i not in ns
  d=dict(a[bid]);d.update(r);d.update(gd[bid]);d['neighbors']=';'.join(meta[j]['blind_id'] for j in ns)
  d['same_plate_neighbors']=sum(meta[j]['plate']==r['plate'] for j in ns)
  for g in GENES:d['neighbor_median_'+g]=float(np.median(vals[ns,GENES.index(g)]))
  out.append(d)
 csvwrite(OUT/'blind_context_review.csv',out)
 with (OUT/'context_focus.txt').open('x',encoding='utf-8') as f:
  for d in out:
   if d['review_category']=='NON_T_LINEAGE_SUPPORTED':continue
   b=d['blind_id'];f.write(b+' '+d['review_category']+' plate='+d['plate']+' nn_same='+str(d['same_plate_neighbors'])+' gd='+d['variable_counts']+'\n')
   for role in ['myeloid','B_plasma','endothelial','mural_stroma']:f.write(role+' '+cards[b][role]+'\n')
   gs=['CD3D','CD3E','TRAC','TRBC2','CD8A','CD8B','CD4','TRDC','CSF1R','LYZ','CD79A','VWF','ACTA2','MYH11']
   f.write('NN '+','.join(f'{g}={d["neighbor_median_"+g]:.1f}' for g in gs)+'\n')
 log('context_review_materials',focus=len(out),reviewer='same assistant, not independent expert',labels_unlocked=True)

def outside():
 a=provisional();nn=rows(OUT/'neighbors_index.csv');meta=rows(OUT/'blind_cells.csv');m={r['blind_id']:r for r in rows(OUT/'blind_marker_logexpression.csv')};cards={r['blind_id']:r for r in rows(OUT/'all_cell_evidence_cards.csv')}
 # Bounded descriptive review: nearest available outside neighbor among the fixed k20.
 # This selects a review queue, not cells for a CD8 entry; unreviewed outside cells stay NA.
 chosen={}
 for i,r in enumerate(meta):
  if a.get(r['blind_id'],{}).get('review_category')!='T_CD8_SUPPORTED':continue
  for k in range(1,21):
   bid=meta[int(nn[i][f'X{k}'])-1]['blind_id']
   if bid not in a:chosen.setdefault(bid,[]).append(r['blind_id']);break
 save(OUT/'outside_bounded_review_queue.json',chosen)
 with (OUT/'outside_compact.txt').open('x',encoding='utf-8') as f:
  for bid in sorted(chosen):
   b=m[bid];parts=[]
   for role in PROGRAMS:
    gs=PROGRAMS[role] if role in ['T_core','CD8_CD4','gamma_delta'] else sorted(PROGRAMS[role],key=lambda g:float(b[g]),reverse=True)[:4]
    parts.append(role+':'+','.join(f'{g}={float(b[g]):.1f}' for g in gs))
   f.write(bid+' '+';'.join(parts)+'\n')
 csvwrite(OUT/'outside_queue_full_cards.csv',[cards[b] for b in sorted(chosen)])
 log('outside_review_queue',n=len(chosen),scope='nearest outside neighbor within fixed k20 of provisionally supported focused cells; not exhaustive',no_auto_entry=True)

def lock():
 a=provisional();resolution=read(OUT/'review_context_resolution.json')
 for bid,x in resolution['changes'].items():
  a[bid]['initial_review_category']=a[bid]['review_category'];a[bid]['review_category']=x['category'];a[bid]['review_note']+=' Context resolution: '+x['reason']
 for bid,note in resolution['retained_context_notes'].items():a[bid]['review_note']+=' Context retained: '+note
 for r in a.values():r.setdefault('initial_review_category',r['review_category'])
 csvwrite(OUT/'blinded_review_labels_locked.csv',a.values(),['blind_id','review_category','review_note','initial_review_category'])
 save(OUT/'annotation_lock.json',dict(time=now(),labels=rec(OUT/'blinded_review_labels_locked.csv'),review_inputs=[rec(OUT/f'review_batch{n:02d}.json') for n in range(1,6)]+[rec(OUT/'review_context_resolution.json')],patient_coverage_not_yet_joined=True,symptom_HLA_read=False,blinding_limitation=resolution['blinding_limitation'],experimental_validation=False))
 log('annotation_locked',n=len(a),categories=dict(Counter(x['review_category'] for x in a.values())))

def summarize():
 lk=read(OUT/'annotation_lock.json');assert rec(OUT/'blinded_review_labels_locked.csv')==lk['labels']
 a={r['blind_id']:r for r in rows(OUT/'blinded_review_labels_locked.csv')};keys=read(OUT/'identity_key_do_not_review.json');old={(r['gsm'],r['cell']):r for r in rows(LIN)}
 meta={r['blind_id']:r for r in rows(OUT/'blind_cells.csv')};cards={r['blind_id']:r for r in rows(OUT/'all_cell_evidence_cards.csv')};context={r['blind_id']:r for r in rows(OUT/'blind_context_review.csv')};marker={r['blind_id']:r for r in rows(OUT/'blind_marker_counts.csv')};res=read(OUT/'review_context_resolution.json');oq=read(OUT/'outside_bounded_review_queue.json')
 out=[];wide=[];outside_rows=[]
 for k in keys:
  bid=k['blind_id'];d=dict(k);d.update(meta[bid]);o=old.get((k['gsm'],k['cell']))
  d.update(review_category='NOT_INDIVIDUALLY_ADJUDICATED',review_note='Full marker and fixed-neighborhood evidence available; no individual type assigned.',old456=o is not None,old60=False,old_review_label='NA',old_state='NA',evidence_card='all_cell_evidence_cards.csv',review_scope='BACKGROUND_ONLY')
  if bid in a:
   d.update(a[bid]);d.update(old_review_label=o['new_review_label'],old_state=o['old_state_screen'],old60=o['new_review_label']=='PANEL_SUPPORTED_PROVISIONAL',review_scope='FOCUSED_456')
   d['same_plate_neighbors']=context[bid]['same_plate_neighbors'];d['gamma_variable_context']=context[bid]['variable_counts'];d['receptor_note']='Constant/variable transcript evidence only; no paired receptor reconstruction. Gamma observations are not an automatic exclusion.'
   for role in PROGRAMS:d[role+'_evidence']=cards[bid][role]
   d['T_evidence_interpretation']='COHERENT_T' if d['review_category'].startswith('T_') else ('COEXISTING_T_AND_COMPETING' if d['review_category']=='MIXED_LINEAGE_BOUNDARY' else 'FRAGMENTARY_WITH_COMPETING_LINEAGE')
   d['CD8_interpretation']='CD8B_SUPPORTED_PATTERN' if d['review_category']=='T_CD8_SUPPORTED' else ('CD8_COMPATIBLE_BUT_SUBTYPE_OR_CONTEXT_UNRESOLVED' if d['review_category']=='T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE' else 'NOT_ASSIGNED_AS_CD8')
   out.append(d.copy())
  elif bid in oq:
   d['review_category']='MIXED_LINEAGE_BOUNDARY' if bid in res['outside_queue']['mixed'] else 'T_OTHER_OR_UNRESOLVED'
   d['review_note']=res['outside_queue']['reason'];d['review_scope']='BOUNDED_OUTSIDE_CONTEXT';outside_rows.append({**k,'proposal':'NO_CD8_ENTRY_PROPOSAL','review_category':d['review_category'],'reason':d['review_note']})
  wide.append({key:d[key] for key in ['blind_id','gsm','cell','patient','plate','review_scope','review_category','review_note','old456','old60','old_review_label','old_state','evidence_card']})
 assert len(out)==456 and len(wide)==7690 and len({(r['gsm'],r['cell']) for r in wide})==7690
 # Expected old60 equality is verified explicitly, never inferred from count alone.
 expected=Counter(r['new_review_label'] for r in old.values());assert sum(r['old60'] for r in out)==60,expected
 csvwrite(OUT/'old456_new_review_comparison.csv',out)
 csvwrite(OUT/'old60_specific_review.csv',[r for r in out if r['old60']])
 csvwrite(OUT/'all7690_evidence_coverage.csv',wide)
 csvwrite(OUT/'outside_review_proposals.csv',outside_rows)
 cats=sorted({r['review_category'] for r in out});coverage=[]
 for patient in sorted({r['patient'] for r in keys}):
  sel=[r for r in out if r['patient']==patient];d=dict(patient=patient,old456=len(sel),old60=sum(r['old60'] for r in sel))
  d.update({c:sum(r['review_category']==c for r in sel) for c in cats})
  supported=[r for r in sel if r['review_category']=='T_CD8_SUPPORTED'];broad=[r for r in sel if r['review_category'] in ['T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE']]
  for label,ss in [('supported',supported),('supported_plus_compatible',broad)]:
   for state in sorted({r['old_state'] for r in out}):d[label+'__'+state]=sum(r['old_state']==state for r in ss)
  coverage.append(d)
 csvwrite(OUT/'patient_coverage.csv',coverage)
 transitions=Counter((r['old_review_label'],r['review_category']) for r in out)
 csvwrite(OUT/'old_new_transition_summary.csv',[dict(old_label=k[0],new_label=k[1],cells=v) for k,v in sorted(transitions.items())])
 # Quartiles from all published cells, not selected CD8; descriptive only.
 depth=[];assign=[]
 for plate in ['ALL']+sorted({r['plate'] for r in wide}):
  bg=[r for r in meta.values() if plate=='ALL' or r['plate']==plate];cuts=np.quantile([int(r['detected_endogenous_features']) for r in bg],[.25,.5,.75])
  subset=[r for r in out if plate=='ALL' or r['plate']==plate]
  for q in range(1,5):
   ss=[r for r in subset if int(np.searchsorted(cuts,int(r['detected_endogenous_features']),side='right'))+1==q]
   for c in cats:depth.append(dict(plate=plate,quartile=q,category=c,cells=sum(r['review_category']==c for r in ss),focused_denominator=len(ss),q25=float(cuts[0]),q50=float(cuts[1]),q75=float(cuts[2])))
  for r in subset:assign.append(dict(blind_id=r['blind_id'],plate_scope=plate,quartile=int(np.searchsorted(cuts,int(r['detected_endogenous_features']),side='right'))+1,category=r['review_category']))
 csvwrite(OUT/'depth_selection_by_plate_quartile.csv',depth);csvwrite(OUT/'depth_quartile_assignments.csv',assign)
 summary=dict(cells=7690,focused=456,old60=60,categories=dict(Counter(r['review_category'] for r in out)),patients_with_supported=sum(r.get('T_CD8_SUPPORTED',0)>0 for r in coverage),patients_with_supported_or_compatible=sum(r.get('T_CD8_SUPPORTED',0)+r.get('T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE',0)>0 for r in coverage),outside_reviewed=len(outside_rows),outside_CD8_proposals=0,unadjudicated_background=7690-456-len(outside_rows),old60_new_categories=dict(Counter(r['review_category'] for r in out if r['old60'])))
 summary['depth_category']={c:dict(n=sum(r['review_category']==c for r in out),median_nfeature=float(np.median([int(r['detected_endogenous_features']) for r in out if r['review_category']==c])),median_reads=float(np.median([int(r['endogenous_reads']) for r in out if r['review_category']==c]))) for c in cats}
 save(OUT/'review_summary.json',summary);log('descriptive_summary_complete',**summary);print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':
 if sys.argv[1]=='context':context()
 if sys.argv[1]=='outside':outside()
 if sys.argv[1]=='lock':lock()
 if sys.argv[1]=='summarize':summarize()
