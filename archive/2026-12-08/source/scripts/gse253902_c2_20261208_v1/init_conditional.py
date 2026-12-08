from common import *
import shutil
assert CONDITIONAL and not (RUN/'plan.json').exists()
p=RUN.parent;cfg=json.loads((p/'plan.json').read_text(encoding='utf-8'))
cfg['authorization_addendum']='2026-12-08 user explicitly approved CD8-conditional reference branch after full-T/NK donor holdout found C2 recall40.9%; parent T/NK evidence retained. No cell-list/algorithm/PC/score threshold changes.'
cfg['reference']='Frozen pure15973 CD8, C2=2153, all competing CD8 states retained; same counts/sharedgenes. Parent fullTNK predictions remain lineage competition evidence, not silently discarded.'
cfg['validation']='Same heldout donor set and same frozen CD8 validation queries as primary parent branch; no tuning to external CD127 results.'
dump(RUN/'plan.json',cfg)
for n in ['query_blind_metadata.csv','observed_RNA_markers.csv.gz','protein_locked.csv.gz']:shutil.copy2(p/'inputs'/n,RUN/'inputs'/n)
for n in ['r_preflight.json','python_preflight.json']:shutil.copy2(p/n,RUN/n)
dump(RUN/'authorization_and_preflight_reuse.json',dict(user_approved=True,parent_holdout_reason={'C2_recall_all_winner':.4087136929460581,'C2_recall_score50':.34439834024896265},same_installed_packages=True,same_FindTransferAnchors_and_TransferData_interfaces=True,no_new_synthetic_preflight_required=True,scientific_change='Reference scope only; new HVGs/PCA fitted within frozen pureCD8 using same2000/30 settings',parent_protein_result_known_at_authorization=True,not_preregistered=True))
print('Authorized conditional branch initialized; original branch unchanged')
