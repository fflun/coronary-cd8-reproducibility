"""Inspect already-downloaded public SQLite header; no network request."""
from pathlib import Path
import json,time
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
rows=[]
for p in (r/"experimenthub_monaco_cache").glob("*sqlite3"):
    with p.open("rb") as f:h=f.read(100)
    if h[:16]==b"SQLite format 3\x00":
        pagesize=int.from_bytes(h[16:18],"big");pagesize=65536 if pagesize==1 else pagesize
        pages=int.from_bytes(h[28:32],"big")
        rows.append({"file":p.name,"actual_bytes":p.stat().st_size,"header_page_size":pagesize,
                     "header_page_count":pages,"header_expected_bytes":pages*pagesize,
                     "seconds_since_write":time.time()-p.stat().st_mtime})
print(json.dumps({"existing_public_index_headers":rows}))
