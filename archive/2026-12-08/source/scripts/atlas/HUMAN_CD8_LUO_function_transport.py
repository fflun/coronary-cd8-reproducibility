"""Reuse audited bounded SSH transport; isolated receipts for this task."""
import json, hashlib, shutil, sys
from pathlib import Path
import HUMAN_CD8_LUO_transport as transport
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01'
transport.RUN=RUN
request=transport.request
def setup():
    if RUN.exists(): raise RuntimeError('Existing run; inspect before reuse')
    freeze=ROOT/'reports/tasks/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_freeze_v1.json'
    f=json.loads(freeze.read_text(encoding='utf-8'))
    for r in f['scientific_inputs']+[f['taskbook'],f['controller_acceptance']]:
        p=ROOT/r['path']; assert p.stat().st_size==r['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'],str(p)
    RUN.mkdir(parents=True);(RUN/'inputs').mkdir()
    for p in [freeze,ROOT/f['taskbook']['path'],ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']:
        shutil.copy2(p,RUN/'inputs'/p.name)
    (RUN/'authorization.json').write_text(json.dumps({'authorized':True,'scope':'Frozen function task only; latest explicit user approval; no disease, rescoring, membership change','scientific_input_hashes_pass':True},indent=2),encoding='utf-8')
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    else:
        out=request(sys.argv[1],Path(sys.argv[2]).read_text(encoding='utf-8'),int(sys.argv[3]) if len(sys.argv)>3 else 90)
        (RUN/(sys.argv[1]+'_result.json')).write_bytes(out);print(out.decode(errors='replace'))
