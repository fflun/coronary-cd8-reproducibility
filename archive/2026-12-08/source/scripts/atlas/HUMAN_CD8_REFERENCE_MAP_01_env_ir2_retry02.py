"""Second attempt in same ENV-IR2 cycle, after recorded 60-second backoff."""
from pathlib import Path
import json,datetime
root=Path(__file__).resolve().parents[2]
receipt=json.loads((root/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2/logs/ssh01/receipt.json').read_text())
assert receipt['ssh_exit']==255
assert (datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(receipt['end'])).total_seconds()>=60
source=root/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_stage.py'
code=source.read_text(encoding='utf-8').replace("OUT=D/'logs/ssh01'","OUT=D/'logs/ssh02'").replace("'attempt':1,'cycle'","'attempt':2,'backoff_sleep_observed_seconds':60.0158,'cycle'")
exec(compile(code,str(source),'exec'))
