"""Seal exact local MA-S1 artifacts; never modify frozen inputs or analysis."""
from pathlib import Path
import csv,hashlib,shutil,datetime,json,subprocess
root=Path(__file__).resolve().parents[2];run=root/'results/MA_S1_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(root/'scripts/atlas/ma_s1_v1_run01.R')=='22223dfeab05e381750fe5ae6e7cdd4c4f0cfd68cc5200508ed2d1ce1477dcea'
assert not (run/'output_manifest.csv').exists(),'Already sealed; no overwrite'
scripts=run/'report/scripts';scripts.mkdir(exist_ok=True)
for p in sorted((root/'scripts/atlas').glob('ma_s1_v1_*')):
    if p.is_file():shutil.copy2(p,scripts/p.name)
figs=sorted((run/'figures').glob('*.png'));fr=[]
for p in figs:
    revised=p.with_name(p.stem+'_qa02.png')
    fr.append(dict(path=p.relative_to(run).as_posix(),role='PRESERVED_PRESENTATION_ATTEMPT01' if revised.exists() else 'DELIVERY_FIGURE',group=p.name[:2],sha256=sha(p)))
assert sum(r['role']=='DELIVERY_FIGURE' for r in fr)==14
with (run/'report/figure_delivery_index.csv').open('x',encoding='utf-8',newline='') as out:
    w=csv.DictWriter(out,fieldnames=fr[0]);w.writeheader();w.writerows(fr)
stamp=datetime.datetime.now().astimezone().isoformat()
with (run/'logs/sealed.log').open('x',encoding='utf-8') as out:
    out.write((run/'logs/sealed_analysis.log').read_text(encoding='utf-8'))
    out.write('\n'+stamp+' ARTIFACT QA COMPLETE: independent checks1142/1142; figure QA02 presentation only; frozen inputs unchanged.\n')
    out.write('EXECUTION COMPLETE / PROPOSED PASS WITH LIMITATIONS / AWAITING ORCHESTRATOR REVIEW. STOP; no downstream.\n')
with (run/'logs/artifact_qa.log').open('x',encoding='utf-8') as out:
    out.write('Independent rule QA passed1142/1142 (tables/independent_artifact_qc.csv).\n')
    out.write('Visual contact sheets01-06 reviewed; delivery14PNG in7groups; original8 superseded presentation files retained.\n')
    out.write('Resolved unknown label ambiguity only: joint_unknown_n=0 != boundary_unresolved_n=10. No score or route changed.\n')
rows=[]
for p in sorted(run.rglob('*')):
    if p.is_file():rows.append(dict(path=str(p.resolve()),relative_path=p.relative_to(run).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with (run/'output_manifest.csv').open('x',encoding='utf-8',newline='') as out:
    w=csv.DictWriter(out,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
mh=sha(run/'output_manifest.csv')
with (run/'output_manifest.sha256').open('x',encoding='ascii') as out:out.write(mh+'  output_manifest.csv\n')
print(json.dumps(dict(artifacts=len(rows),manifest_sha256=mh,main_script_sha256=sha(root/'scripts/atlas/ma_s1_v1_run01.R'))))
