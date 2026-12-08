import json
from transport import request,RUN
code="""import csv,json,os,socket,statistics
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_SENSITIVITY_v1/run01')
out={}
for name in ['global_metrics.csv','matched_contrasts.csv','SCT_model_sizes.csv','SCT_model_parameter_quality.csv','PCA_refit_comparison.json']:
 if (r/name).exists():out[name]=(r/name).read_text()
p=r/'marker_sample_profile_agreement.csv'
if p.exists():
 rows=list(csv.DictReader(p.open()));b=sorted(set(x['branch'] for x in rows));out['profile_medians']={k:statistics.median(float(x['leave_one_batch_out_profile_spearman']) for x in rows if x['branch']==k and x['leave_one_batch_out_profile_spearman']) for k in b}
print(json.dumps(out))
"""
out=request('inspect_metrics01',code,60);(RUN/'metrics_preview.json').write_bytes(out)
data=json.loads(out)
for k,v in data.items():print(k,v)
