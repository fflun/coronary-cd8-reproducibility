"""Read-only inspection of this task's public-resource cache and loader."""
from pathlib import Path
import json,sqlite3,subprocess
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
c=r/"experimenthub_monaco_cache"
con=sqlite3.connect(f"file:{(c/'BiocFileCache.sqlite').as_posix()}?mode=ro",uri=True)
rows=con.execute("select name from sqlite_master where type='table'").fetchall()
out={"cache_tables":{}}
for (name,) in rows:
 if name=="resource":
  cur=con.execute("select * from resource")
  out["cache_tables"][name]=[dict(zip([x[0] for x in cur.description],row))for row in cur.fetchall()]
con.close()
code=r'''
.libPaths(c(file.path(commandArgs(TRUE)[1],"private_R_library"),.libPaths()))
suppressPackageStartupMessages(library(ExperimentHub))
hub<-ExperimentHub(cache=file.path(commandArgs(TRUE)[1],"experimenthub_monaco_cache"),localHub=TRUE,ask=FALSE)
hh<-hub[hub$rdatapath%in%paste0("celldex/monaco_immune/1.0.0/",c("logcounts.rds","coldata.rds"))]
cat("\nRECORDS\n");print(S4Vectors::mcols(hh));cat("IDS ",names(hh),"\n")
for(pkg in c("AnnotationHub","BiocFileCache")){
 ns<-asNamespace(pkg)
 for(n in ls(ns,all.names=TRUE)){
  x<-get(n,ns)
  if(is.function(x)){
   txt<-deparse(x)
   if(any(grepl("fetch/|\\.cache_resource|\\.get_resources|isLocalHub|\\.get1",txt))){
    if(length(txt)<200){cat("\nFUNCTION ",pkg,"::",n,"\n");cat(txt,sep="\n")}
   }
  }
 }
}
'''
p=subprocess.run(["Rscript","-e",code,str(r)],capture_output=True,text=True,timeout=40)
out.update(R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr)
for n in ["IDENTITY_LEGACY_GUARD_02_EXIT.json","LEGACY_REFERENCE_STOP.json"]:
 p=r/"receipts"/n
 if p.exists():out[n]=json.loads(p.read_text())
print(json.dumps(out))
