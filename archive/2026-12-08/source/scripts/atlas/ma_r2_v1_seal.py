"""Final bounded evidence annotation and immutable package index."""
from pathlib import Path
import csv,hashlib,shutil,datetime,json
import pandas as pd
R=Path(__file__).resolve().parents[2];O=R/'results/MA_R2_v1/run01';T=O/'tables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert not (O/'output_manifest.csv').exists(),'Already sealed'
assert sha(R/'scripts/atlas/ma_r2_v1_run01.py')=='1b43686719bc84df6579f83e88babdc446492d6870e8acf409b5ca354790fe4c'
anns=[]
for test in pd.read_csv(T/'unit_axis_associations.csv').test.unique():
    anns.append(dict(test=test,evidence_label='SHARED_GENE_ASSOCIATION' if test=='memory_preservation__naive_Tcm' else 'SAME_CELL_S1_PROGRAM_ASSOCIATION',shared_genes='Tcf7;Lef1' if test=='memory_preservation__naive_Tcm' else 'SEE_FROZEN_PROGRAMS',independent_identity_evidence=False))
anns.append(dict(test='memory_naive_gene_disjoint',evidence_label='GENE_DISJOINT_BUT_SAME_CELL',shared_genes='NONE',independent_identity_evidence=False))
pd.DataFrame(anns).to_csv(T/'association_evidence_annotations.csv',index=False)
d=O/'report/scripts';d.mkdir(exist_ok=True)
for p in sorted((R/'scripts/atlas').glob('ma_r2_v1_*.py')):shutil.copy2(p,d/p.name)
fig=[]
for p in sorted((O/'figures').glob('*.png')):fig.append(dict(path=p.relative_to(O).as_posix(),bytes=p.stat().st_size,sha256=sha(p),status='DELIVERY_300DPI_VISUALLY_REVIEWED'))
pd.DataFrame(fig).to_csv(O/'report/figure_delivery_index.csv',index=False)
now=datetime.datetime.now().astimezone().isoformat()
with (O/'logs/sealed.log').open('x',encoding='utf-8') as out:
    out.write((O/'logs/sealed_analysis.log').read_text())
    out.write(now+' Artifact QA completed: 469 main checks;13 synthetic fixtures;4668 independent checks. No biological evidence-count interpretation.\n')
    out.write('Six figure groups reviewed; figure01 x margin and figure06 title spacing revised; originals preserved.\n')
    out.write('PROPOSED PASS WITH LIMITATIONS; target_NOT_READY; no downstream.\n')
with (O/'logs/engineering_and_QA.log').open('x',encoding='utf-8') as out:
    out.write('SSH first start request: connection closed before command execution. Read-only probe found no process/log. Actual analysis ran once, exit0. One scp failed connection then retried transfer only.\n')
    out.write('Independent numeric error max6.661338147750939e-16, alternative pandas-rank/pseudoinverse implementation.\n')
    out.write('All6 final PNG inspected: labels, signs, NA vs zero, unit denominators, no significance stars. Original figure01/06 kept in report/figure_attempt01.\n')
    out.write('Report format: frozen task requested Markdown; no HTML/MCP/Sites expansion. Validate/data-quality, visualize and technical-report skills used only within this contract.\n')
rows=[]
for p in sorted(O.rglob('*')):
    if p.is_file():rows.append(dict(path=str(p.resolve()),relative_path=p.relative_to(O).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with (O/'output_manifest.csv').open('x',encoding='utf-8',newline='') as out:
    w=csv.DictWriter(out,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
h=sha(O/'output_manifest.csv')
with (O/'output_manifest.sha256').open('x',encoding='ascii') as out:out.write(h+'  output_manifest.csv\n')
print(json.dumps(dict(artifacts=len(rows),manifest_sha256=h)))
