"""Package controller decision without altering the executed evidence package."""
from pathlib import Path
import json,hashlib,shutil,datetime,subprocess
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_acceptance_v1'
R=ROOT/'reports/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_controller_acceptance_v1.md'
NODE=Path('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node.exe')
PLUGIN=Path('C:/Users/CYZ20/.codex/plugins/cache/openai-curated-remote/data-analytics/1.0.11')
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert not (O/'manifest.json').exists()
revision=json.loads((O/'acceptance_checks.json').read_text())['manifest_sha256']
cats=[('usefulness','Usefulness/completeness','Five scoped questions covered; no new analyses.'),('clarity','Analytical clarity','Definitions, limitations and unlike clinical contexts are explicit.'),('visual','Visual/interaction consistency','Two unchanged PNGs reuse recorded visual QA; no dashboard interactions.'),('authority','Source authority/confidence','Frozen primary tables; literature methods inspected; patient bridge limitations retained.'),('value','SQL/value accuracy','Primary arithmetic checked from denominators; unchanged sensitivity numerical QA reused.'),('within-chart','Within-chart agreement','Two unchanged figures reuse verified values, labels and interval types.'),('source-details','Complete source details','Two figure sources and methods recorded in executor report.'),('cross','Cross-artifact consistency','Results agree across tables/report; clinical contrasts explicitly not equivalent.'),('quality','Data-quality controls','Eligibility and depth controls frozen; technical limits disclosed, not repaired by selection.'),('conclusions','Conclusion support','Clinical association not established; no same-direction replication claim.')]
spec=[('primary','claim',['usefulness','clarity','authority','value','quality','conclusions'],'acceptance_checks.json: primary arithmetic and P; frozen taskbook endpoint; executor report sections3-5'),('sensitivity','claim',['usefulness','clarity','authority','value','quality','conclusions'],'unchanged run independent_review.json 341 checks; comparison_results.csv and leave_one_patient_out.csv; report section6'),('cross-context','comparison',['usefulness','clarity','authority','value','cross','conclusions'],'cross_context_comparison.csv; coronary statistics.csv; clinical labels differ'),('literature','question',['usefulness','clarity','authority'],'PMID31591603 full text Methods and Extended Fig9; PMID41082328 local XML Statistical Analysis; ASA statement'),('acceptance','question',['usefulness','clarity','authority','cross'],'114 manifest /62 protected files acceptance_checks.json; retained originals'),('patient-figure','component',['visual','within-chart','source-details'],'unchanged run visual_qa.json and patient_state_gap_v1.png; executor report caption'),('sensitivity-figure','component',['visual','within-chart','source-details'],'unchanged run visual_qa.json and effect_sensitivity_v1.png; executor report caption')]
cov=dict(version=1,artifact=dict(identity='GSE309462 controller acceptance',revision=revision,view='bounded clinical result, comparison and literature methods'),categories=[dict(id=i,label=l,applicable=True,assessment=a) for i,l,a in cats],units=[dict(id=i,label=i,kind=k,revision=revision,categories={c:dict(checks=[dict(id='evidence-reviewed',state='passed',revision=revision,evidence=[e])],findings=[]) for c in cs}) for i,k,cs,e in spec])
save(O/'coverage.json',cov)
p=subprocess.run([str(NODE),str(PLUGIN/'skills/validate-data/scripts/summarize-coverage.mjs'),str(O/'coverage.json'),'--scorecard'],capture_output=True,text=True,encoding='utf-8');assert p.returncode==0,p.stderr
(O/'review_scorecard.md').write_text('## Review presentation and completeness\n\n'+p.stdout.split('## Analytical correctness')[0] if '## Analytical correctness' in p.stdout else p.stdout,encoding='utf-8')
# Preserve exact helper output; narrative in formal acceptance owns the verdict.
(O/'scorecard_helper.stdout').write_text(p.stdout,encoding='utf-8')
for name in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(ROOT/name,O/(name+'.after'))
src=json.loads((O/'sources_receipt.json').read_text(encoding='utf-8'))
src['items'].append(dict(id='significance-methods',title='已发表研究的显著性标准不能按结果择优套用',queries=[dict(id='published-methods',source=dict(label='论文Methods与图注、ASA声明',links=[dict(label='Fernandez2019',url='https://pubmed.ncbi.nlm.nih.gov/31591603/'),dict(label='Li BMP6',url='https://pubmed.ncbi.nlm.nih.gov/41082328/'),dict(label='ASA statement',url='https://www.amstat.org/asa/files/pdfs/p-valuestatement.pdf')],caveats=['不同统计单位和终点的P值不能直接排名论文质量或临床重要性。','相关论文采用P<0.05或FDR校正，不授权事后选择最小P值分支。']),summary='Li论文一般统计阈值P<0.05；Fernandez症状相关T细胞频率和蛋白比较部分采用FDR1%，另有0.5%阈值；本次主P0.294未达常用0.05。')]))
save(O/'sources_receipt_final.json',src)
save(O/'decision.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),verdict='ACCEPT WITH LIMITATIONS / EXPLORATORY CLINICAL EVIDENCE / CLOSED',scientific_result='INCONCLUSIVE_GROUP_DIFFERENCE',coronary_replication='NOT_EQUIVALENT_CLINICAL_CONTRAST',outcome_driven_threshold_selection='NOT_PERFORMED',new_analysis=False,report=R.relative_to(ROOT).as_posix()))
files=[p for p in O.rglob('*') if p.is_file()]+[R,ROOT/'scripts/governance/gse309462_hladr_accept01.py',Path(__file__)]
records=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]
save(O/'manifest.json',dict(files=records,scope='Controller decision only; original executed run untouched; self excluded'))
save(O/'manifest_sha256.json',dict(sha256=sha(O/'manifest.json')))
print(p.stdout if isinstance(p,subprocess.CompletedProcess) else 'ACCEPTANCE PACKAGE COMPLETE')
