"""Resume completed-source samples without rerunning any completed numeric stage."""
from pathlib import Path
import json,sys
from concurrent.futures import ProcessPoolExecutor
import gse309462_panel_coverage01 as m
def numeric_log(obj):
    obj={'time_utc':m.stamp(),**obj}
    with (m.OUT/'numeric_execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(obj,ensure_ascii=False)+'\n')
    print(json.dumps(obj,ensure_ascii=False),flush=True)
def main():
    f=json.loads((m.OUT/'scientific_freeze.json').read_text())
    expected=f['script_sha256']
    repairs=sorted(m.OUT.glob('implementation_repair_v1*.json'))
    if repairs:
        repair=repairs[-1]
        repair_record=json.loads(repair.read_text()); assert repair_record['parent_script_sha256']==expected
        expected=repair_record['script_sha256']
    assert f['design_sha256']==m.sha(m.DESIGN) and expected==m.sha(Path(m.__file__))
    for r in json.loads((m.OUT/'protected_before.json').read_text()): assert m.sha(m.ROOT/r['path'])==r['sha256']
    todo=[]
    for number,(name,size) in enumerate(m.files(),1):
        path=m.SRC/name; receipt=m.OUT/'patients'/f'Sample{number}'/'complete.json'
        if receipt.exists():
            r=json.loads(receipt.read_text()); assert r['source_bytes']==size and r['source_sha256']==m.sha(path)
        elif path.exists(): todo.append(number)
    numeric_log(dict(stage='resume_existing_downloads',samples=todo,workers=2,internal_threads=1))
    with ProcessPoolExecutor(max_workers=2) as pool:
        for r in pool.map(m.process,todo): numeric_log(dict(stage='sample_complete',**r))
    numeric_log(dict(stage='resume_finished',samples=todo))
if __name__=='__main__': main()
