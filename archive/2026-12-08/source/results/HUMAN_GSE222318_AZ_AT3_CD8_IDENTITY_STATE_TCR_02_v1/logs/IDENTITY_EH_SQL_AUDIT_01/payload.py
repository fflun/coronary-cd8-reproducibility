from pathlib import Path
import sqlite3,json
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
db=next((r/"experimenthub_monaco_cache").glob("*experimenthub.sqlite3"))
c=sqlite3.connect(f"file:{db.as_posix()}?mode=ro",uri=True)
o={}
for name,sql in c.execute("select name,sql from sqlite_master where type='table'"):
 o[name]={"schema":sql}
 cols=[x[1]for x in c.execute('pragma table_info("'+name+'")')]
 for col in cols:
  if col in ["rdatapath","rdata_path","title"]:
   cur=c.execute('select * from "'+name+'" where "'+col+'" like ?',['%monaco%'])
   o[name][col]=[dict(zip([x[0]for x in cur.description],z))for z in cur.fetchall()]
print(json.dumps(o))
