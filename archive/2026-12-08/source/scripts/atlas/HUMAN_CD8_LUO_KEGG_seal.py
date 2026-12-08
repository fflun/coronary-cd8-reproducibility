"""Seal KEGG-only addendum; never launches analysis."""
import json,csv,hashlib,shutil,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01'
T=ROOT/'results/tables/HUMAN_CD8_LUO_KEGG_RESUME_20261022'
F=ROOT/'results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022'
REPORT=ROOT/'reports/HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert json.loads((RUN/'independent_QA.json').read_text())['status']=='PASS'
assert json.loads((RUN/'remote/numeric_complete.json').read_text())['status']=='KEGG_NUMERIC_COMPLETE'
assert not json.loads((RUN/'collect01_receipt.json').read_text())['active_related']
assert not (RUN/'execution_complete.json').exists()
for r in json.loads((RUN/'input_preservation_pre.json').read_text()):
 p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
visual={'PNG_visual_review':'PASS','observed':'Both panels readable, full labels, thresholds and counts; panel ranges differ and start at zero; disease names are annotations only','PDF':'Same figure exported; not independently rendered','date':'2026-10-22'}
(RUN/'visual_QA.json').write_text(json.dumps(visual,indent=2))
log=ROOT/'logs/HUMAN-CD8-LUO-KEGG-RESUME-20261022.log';assert not log.exists()
parts=['KEGG-only addendum. No DE/GO rerun or expression read.\n']
for p in [RUN/'authorization_and_parameters.json',RUN/'info_format_repair.json',RUN/'transport_classification_repair.json',RUN/'remote/path_adapter_repair.json',RUN/'remote/preflight02_stdout.log',RUN/'remote/preflight02_stderr.log',RUN/'remote/compute_stdout.log',RUN/'remote/compute_stderr.log',RUN/'remote/completion_recovery.json',RUN/'independent_QA.json']:
 parts.append('\n### '+p.name+'\n'+p.read_text(encoding='utf-8'))
log.write_text(''.join(parts),encoding='utf-8');sealed=log.with_suffix('.log.sealed');assert not sealed.exists();shutil.copy2(log,sealed)
rec={'status':'KEGG_ONLY_EXECUTION_COMPLETE_NUMERIC_QA_PASS','time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'up_tested':203,'up_BH_lt_005':24,'down_tested':117,'down_BH_lt_005':0,'old_inputs_unchanged':222,'independent_checks':910,'actual_model_restarts':0,'original_wrapper_exit_code':1,'model_exit_code':None,'completion_basis':'terminal numeric receipt + post-integrity + independent verification + process ended','expression_read':False,'DE_GO_rerun':False,'report':str(REPORT.relative_to(ROOT)),'log_sha256':sha(log),'interpretation':'Same-RNA transcriptional context; source/depth and clinical limits unchanged'}
(RUN/'execution_complete.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8')
paths=set(p for p in RUN.rglob('*') if p.is_file())|set(T.glob('*.csv'))|set(F.glob('*'))|set(ROOT.glob('scripts/atlas/HUMAN_CD8_LUO_KEGG*'))|{REPORT,log,sealed}
manifest=T/'output_manifest.csv';assert not manifest.exists()
rows=[{'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(paths) if p.is_file() and p!=manifest]
with manifest.open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
(RUN/'manifest_validation.json').write_text(json.dumps({'status':'PASS','files':len(rows),'manifest_sha256':sha(manifest),'excluded_self_and_this_validation_receipt':True},indent=2))
print(json.dumps(rec,ensure_ascii=False));print('MANIFEST_PASS',len(rows))
