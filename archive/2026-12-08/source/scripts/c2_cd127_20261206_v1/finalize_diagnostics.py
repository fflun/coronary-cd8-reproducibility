from common import *
import shutil
from PIL import Image
target=TAB/'T22_archived_normalization_and_background_checks.csv'
receipt=RUN/'diagnostic_tie_correction.json'
if not receipt.exists():
 shutil.copy2(target,RUN/'source_snapshot/T22_before_tie_label_correction.csv')
 t=pd.read_csv(target);z=pd.read_csv(TAB/'T21_patient_background_diagnostics.csv')
 corrections=[]
 for col in ['isotype_all_median','isotype_target_median','isotype_target_q95']:
  idx=t.index[(t.endpoint==col)&t.model.isna()]
  assert len(idx)==1
  vals=z[col].to_numpy(float)
  if len(np.unique(vals))<len(vals):
   t.loc[idx,'p_mwu_exact']=np.nan
   t.loc[idx,'p_mwu_tie_corrected_asymptotic']=stats.mannwhitneyu(z.loc[z.HF==1,col],z.loc[z.HF==0,col],method='asymptotic').pvalue
   t.loc[idx,'rank_test_note']='Ties present; exact uncorrected rank test not reported'
   corrections.append(col)
  if np.ptp(vals)==0:t.loc[idx,'status']='CONSTANT_BACKGROUND_NOT_INFORMATIVE'
 csv(t,target.name)
 dump(receipt,{'corrected_diagnostic_endpoints':corrections,'scope':'Rank-test annotation for tied secondary background summaries only; Welch, HC3, primary tests and figures unchanged','primary_sha256':sha(TAB/'T05_primary_effects_and_direct_interaction.csv')})
preview=RUN/'visual_preview';preview.mkdir(exist_ok=True)
for f in sorted(FIG.glob('*.png')):
 with Image.open(f) as im:
  im.thumbnail((1500,1100))
  im.save(preview/f.name)
print('Diagnostic correction and four previews completed')
