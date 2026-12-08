from pathlib import Path
import csv,json,collections,re,sys,hashlib
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[1];B=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def save(name,rows):
 with (D/'tables'/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
raw=read(B/'tables/raw_exact_expression_crosswalk.csv');obs=read(D/'sources/Chowdhury_obs_original.csv');bykey=collections.defaultdict(list)
for x in raw:bykey[x['original_barcode']].append(x)
over={x['old_cell'] for x in read(B/'tables/Wirka_exact_shared_expression_links.csv')}
joined=[];accepted={};ambiguous=[]
for x in obs:
 key=x['_index'];possible=bykey.get(key,[]);status='UNMATCHED';base=key
 if len(possible)==1:status='EXACT_UNIQUE_KEY_DONOR_TISSUE'
 elif len(possible)>1:status='DUPLICATE_KEY_UNRESOLVED'
 else:
  # Author obs_names_make_unique() suffix is diagnostic evidence, not a positional join.
  mm=re.fullmatch(r'(.+_plaque)-(\d+)',key)
  if mm and len(bykey.get(mm[1],[]))>1:possible=bykey[mm[1]];base=mm[1];status='AUTHOR_UNIQUE_SUFFIX_UNRESOLVED'
 pat=base.split('_')[-2] if possible else '';donor=str(ord(pat)-64)+'_Chowdhury' if pat else ''
 if possible:assert x['donor_id']==donor and x['origin']=='coronary' and all(z['tissue']=='plaque' for z in possible)
 m=possible[0] if status=='EXACT_UNIQUE_KEY_DONOR_TISSUE' else None
 row=dict(**x,join_status=status,original_column_1based=m['original_column_1based'] if m else '',original_barcode=m['original_barcode'] if m else '',patient=pat,old_cell=m['old_cell'] if m else '',possible_original_columns=';'.join(z['original_column_1based'] for z in possible),known_Wirka_shared_expression=m['old_cell'] in over if m else 'UNRESOLVED',conventional_CD8_accepted='NOT_ESTABLISHED',memory_reference_accepted='NOT_ESTABLISHED')
 joined.append(row)
 if m:assert m['old_cell'] not in accepted;accepted[m['old_cell']]=row
 else:ambiguous.append(row)
save('atlas_exact_join.csv',joined);save('atlas_unresolved_keys.csv',ambiguous)
ledger=[]
for x in raw:
 j=accepted.get(x['old_cell']);reason='EXACT_JOIN' if j else 'BLOOD_NOT_IN_PLAQUE_ATLAS' if x['tissue']=='blood' else 'H_I_REMOVED_FROM_UPDATED_ATLAS_NOT_CELL_QC_FAILURE' if x['patient'] in ['H','I'] else 'DUPLICATE_KEY_REQUIRES_DISTINGUISHING_EVIDENCE' if len(bykey[x['original_barcode']])>1 else 'ABSENT_FROM_PUBLIC_ATLAS_REASON_NOT_PER_CELL_VERIFIABLE'
 ledger.append(dict(**x,atlas_join_status=reason,atlas_level1=j['cell_type_level1'] if j else '',atlas_level2=j['cell_type_level2'] if j else '',atlas_observation_joinid=j['observation_joinid'] if j else '',known_Wirka_shared_expression=x['old_cell'] in over,current_valid_CD8='NA_NOT_ESTABLISHED',current_AB='NA_NOT_APPLIED',current_memory_reference='NA_NOT_ESTABLISHED'))
save('all_original_cells_annotation_ledger.csv',ledger)
patients=[]
for p in 'ABCDEFGHIJKL':
 orig=[x for x in ledger if x['patient']==p and x['tissue']=='plaque'];jj=[x for x in joined if x['patient']==p];ok=[x for x in jj if x['join_status']=='EXACT_UNIQUE_KEY_DONOR_TISSUE']
 patients.append(dict(patient=p,original_plaque=len(orig),atlas_rows=len(jj),exact_unique_join=len(ok),ambiguous_atlas_rows=len(jj)-len(ok),atlas_broad_CD8=sum(x['cell_type_level2']=='CD8 T cell' for x in jj),exact_join_broad_CD8=sum(x['cell_type_level2']=='CD8 T cell' for x in ok),accepted_conventional_CD8='NA',accepted_memory_reference='NA',AB_cells='NA',qualified_pairs='NA_NOT_EVALUABLE',reason='H_I_NOT_IN_UPDATED_ATLAS' if p in 'HI' else 'NO_CONVENTIONAL_NONMAIT_GAMMADELTA_OR_MEMORY_SUBTYPE_VALIDATION'))
save('patient_readiness.csv',patients)
old=read(B/'tables/CD8_historical_labels_recovered.csv');ct=collections.Counter()
for x in old:ct[accepted[x['old_cell']]['cell_type_level2'] if x['old_cell'] in accepted else 'NO_EXACT_ATLAS_JOIN']+=1
save('old_CD8_vs_atlas_labels.csv',[dict(atlas_label=k,old_CD8_cells=v) for k,v in sorted(ct.items())])
summary=dict(status='R1_PARTIAL_TECHNICAL_SUCCESS_SCIENTIFIC_ENTRY_HOLD',atlas_rows=len(obs),exact_join_rows=len(accepted),atlas_join_rate=len(accepted)/len(obs),all_original_cells=len(raw),original_join_rate=len(accepted)/len(raw),raw_plaque_cells=sum(x['tissue']=='plaque' for x in raw),plaque_join_rate=len(accepted)/sum(x['tissue']=='plaque' for x in raw),ambiguous_rows=len(ambiguous),join_status=dict(collections.Counter(x['join_status'] for x in joined)),raw_missing_reasons=dict(collections.Counter(x['atlas_join_status'] for x in ledger)),broad_CD8_total=sum(x['cell_type_level2']=='CD8 T cell' for x in joined),broad_CD8_exact=sum(x['cell_type_level2']=='CD8 T cell' and x['join_status']=='EXACT_UNIQUE_KEY_DONOR_TISSUE' for x in joined),donors_with_exact_annotation=len(set(x['patient'] for x in accepted.values())),accepted_conventional_CD8='NA',accepted_memory_reference='NA',eligible_paired_patients='NA_NOT_EVALUABLE',patients_released_for_analysis=0,AB_scoring_starts=0,DE_starts=0,GSEA_starts=0,new_QC_starts=0,new_clustering_starts=0)
(D/'receipts/JOIN_COMPLETE.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False,indent=2))
