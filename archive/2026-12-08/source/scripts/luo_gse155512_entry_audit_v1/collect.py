"""Use the existing bounded transport for one evidence extraction."""
from pathlib import Path
import base64
import gzip
import hashlib
import json
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01'
PARENT = ROOT / 'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
RUN.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN

def main():
    assert not (RUN / 'extraction_done.json').exists(), 'Reuse completed extraction'
    embedding = pd.read_csv(PARENT / 'embedding.csv')
    cells = embedding.loc[embedding.cluster == 6, 'barcode'].tolist()
    assert len(cells) == 727 and len(set(cells)) == 727
    genes = pd.read_csv(PARENT / 'marker_counts.csv.gz', nrows=1).columns[2:].tolist()
    genes += ['CD2','CD247','LCK','BCL11B','TRBC1','TRBC2','TRAV1-2','SLC4A10','IL23R','FOXP3','CSF1R','S100A8','S100A9','TPSAB1','KIT','CPA3','MS4A2','CD69']
    genes = list(dict.fromkeys(genes))
    cfg = dict(task='LUO_GSE155512_ENTRY_AUDIT_v1', authorization='2026-11-13 user requested 727-cell evidence audit and independent reclustering plan', cells=cells, genes=genes, parent_remote='/home/data/t130627/coronary_Tcell/atlas/results/LUO_GSE155512_AUTHOR_v1/run01', samples=[dict(id='004',filename='GSM4705589_RPE004_matrix.txt.gz'),dict(id='005',filename='GSM4705590_RPE005_matrix.txt.gz'),dict(id='006',filename='GSM4705591_RPE006_matrix.txt.gz')])
    (RUN / 'config.json').write_text(json.dumps(cfg,indent=2))
    files = {name:base64.b64encode(value).decode() for name,value in {'extract.py':Path(__file__).with_name('extract.py').read_bytes(),'config.json':(RUN / 'config.json').read_bytes()}.items()}
    code = f'''from pathlib import Path
import base64,gzip,hashlib,json,subprocess
run=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_GSE155512_ENTRY_AUDIT_v1/run01')
assert not run.exists(), 'Existing extraction requires reconciliation'
run.mkdir(parents=True)
files={files!r}
for name,value in files.items():(run/name).write_bytes(base64.b64decode(value))
result=subprocess.run(['python3',str(run/'extract.py'),str(run)],capture_output=True,timeout=90)
(run/'stdout.log').write_bytes(result.stdout);(run/'stderr.log').write_bytes(result.stderr)
output={{'rc':result.returncode,'stderr':result.stderr.decode(errors='replace'),'files':{{}}}}
for name in ['extract_preflight.json','extraction_done.json','expanded_marker_counts.csv.gz','marker_availability.json']:
 if (run/name).exists():
  value=(run/name).read_bytes();output['files'][name]={{'sha256':hashlib.sha256(value).hexdigest(),'data':base64.b64encode(gzip.compress(value,3)).decode()}}
print(json.dumps(output))
'''
    result = json.loads(transport.request('extract727', code, 120))
    (RUN / 'extraction_exit.json').write_text(json.dumps(dict(rc=result['rc'],stderr=result['stderr']),indent=2))
    for name, entry in result['files'].items():
        value = gzip.decompress(base64.b64decode(entry['data']))
        assert hashlib.sha256(value).hexdigest() == entry['sha256']
        (RUN / name).write_bytes(value)
    assert result['rc'] == 0, result['stderr']
    print(json.loads((RUN / 'extraction_done.json').read_text()))

if __name__ == '__main__':
    main()
