import json,shutil
from g314596_paga_control import W,ROOT,REMOTE,t,put,sha,progress
cfg=json.loads((W/'inputs/config.json').read_text());oldsha=sha(W/'inputs/config.json')
shutil.copy2(W/'inputs/config.json',W/'inputs/config.before_reduction_mapping.json')
cfg.update(pca_reduction='cd8_pca',umap_reduction='cd8_umap_pca',partition_column='cd8_cluster_res_0_6')
put(W/'inputs/config.json',cfg);shutil.copy2(ROOT/'scripts/atlas/07_cd8_only_atlas.R',W/'inputs/07_cd8_only_atlas.R.source')
s=(W/'code/export_v2.R').read_text();s=s.replace("'cd8_cluster_provisional','cd8_cluster_res0.6'","'cd8_cluster_res_0_6','cd8_cluster_provisional','cd8_cluster_res0.6'")
s=s.replace("cfg<-fromJSON(file.path(root,'inputs/config.json'));cells<-read.csv(file.path(root,'inputs/cells.csv'),check.names=FALSE)","cfg<-fromJSON(file.path(root,'inputs/config.json'));cells<-read.csv(file.path(root,'inputs/cells.csv'),check.names=FALSE)\nfor(k in c('is_A','is_B','is_AB','is_excluded'))cells[[k]]<-tolower(as.character(cells[[k]]))%in%c('true','1')")
(W/'code/export_v3.R').write_text(s)
payload='root='+repr(REMOTE)+'\noldsha='+repr(oldsha)+'\nnew='+repr((W/'inputs/config.json').read_text())+'\n'+r'''
import json,hashlib
from pathlib import Path
r=Path(root);p=r/'inputs/config.json';assert not (r/'analysis').exists() and not (r/'export').exists();assert hashlib.sha256(p.read_bytes()).hexdigest()==oldsha
backup=r/'inputs/config.before_reduction_mapping.json';assert not backup.exists();backup.write_bytes(p.read_bytes());p.write_text(new)
print(json.dumps(dict(status='CONFIG_MAPPING_CORRECTED_BEFORE_REAL_DATA',old_sha256=oldsha,new_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),reason='Actual immutable atlas creation script names cd8_pca/cd8_umap_pca/cd8_cluster_res_0_6; no parameter/coordinate changes')))
'''
z=json.loads(t.request('ssh05_reduction_name_mapping',payload));put(W/'receipts/reduction_name_mapping.json',z);progress(str(z));print(z)
