from pathlib import Path
import subprocess,json,os
base=Path('/home/data/t130627/coronary_Tcell/atlas')
root=base/'results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1'
for d in ['code','reports','receipts','logs','tables','figures','sources','preflight','objects']:(root/d).mkdir(parents=True,exist_ok=True)
r=subprocess.run(['Rscript','-e', 'p<-c("Seurat","SeuratData","Azimuth","SingleR","celldex","UCell","presto"); print(sapply(p,function(x)if(requireNamespace(x,quietly=TRUE))as.character(packageVersion(x))else "ABSENT")); print(.libPaths())'],capture_output=True,text=True,timeout=30)
candidates=[]
for d in [base/'references',base/'reference',base/'sources',base/'data',Path('/home/data/t130627/R_libs')]:
 if d.exists(): candidates.extend(str(x) for x in d.iterdir() if any(k in x.name.lower() for k in ['pbmc','ref','azimuth','monaco','dice','seuratdata','celldex']))
print(json.dumps({'returncode':r.returncode,'stdout':r.stdout,'stderr':r.stderr,'reference_candidates':candidates,'load':os.getloadavg()}))
