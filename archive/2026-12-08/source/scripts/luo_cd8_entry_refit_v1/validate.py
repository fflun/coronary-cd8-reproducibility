from pathlib import Path
import hashlib,json,re,urllib.parse,datetime
import pandas as pd,numpy as np,fitz
from PIL import Image
R=Path(__file__).resolve().parents[2];RUN=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01';E=RUN/'exports';T=R/'results/tables/LUO_CD8_ENTRY_REFIT_v1';F=R/'results/figures/LUO_CD8_ENTRY_REFIT_v1';D=R/'reports/CD8入口15687独立对照_20261107_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def check(v,label):
 assert v,label
 checks.append(label)
auth=json.loads((RUN/'authorization.json').read_text(encoding='utf-8'));approved=pd.read_csv(RUN/'approved_membership.csv');fit=pd.read_csv(E/'refit.csv');done=json.loads((E/'done.json').read_text())
check(sha(RUN/'approved_membership.csv')==auth['membership_sha256'],'approved_membership_sha')
check(len(approved)==15687 and fit.barcode.tolist()==approved.barcode.tolist(),'membership_order_exact')
check(fit.refit_cluster.nunique()==13 and len(set(auth['added']))==6,'cluster_and_add_counts')
check(done['before']==done['after'],'remote_old_inputs_unchanged')
for n in ['preflight_exit.json','adapter_preflight_exit.json','compute_exit.json','review_preflight_exit.json','assess_attempt02_exit.json','supplement_exit.json']:check(json.loads((E/n).read_text())['rc']==0,'exit0_'+n)
check(sha(E/'pipeline.R')==json.loads((E/'preflight.json').read_text())['pipeline_sha256'],'H30_pipeline_same_as_preflight')
check(sha(R/'scripts/luo_cd8_entry_refit_v1/runner.R')==done['runner_sha'],'runner_matches_executed')
input_manifest=json.loads((R/'results/LUO_CD8_ENTRY_PREVIEW_v1/run01/input_manifest.json').read_text())
for v in input_manifest:check(sha(R/v['path'])==v['sha256'],'prior_scientific_input_'+v['path'])
check(sha(R/'results/tables/LUO_CD8_ENTRY_PREVIEW_v1/C_proposed_expansion_PREVIEW_ONLY.csv')==auth['preview_sha256'],'historical_preview_unchanged')
for p in (E/'review_tables').glob('*'):check(sha(p)==sha(T/p.name),'collected_table_'+p.name)
flow=pd.read_csv(T/'sample_flow.csv');check(flow[['A16323','B15681','C15687']].sum().tolist()==[16323,15681,15687],'sample_flow_totals')
check(flow.removed_A_to_B.sum()==642 and flow.added_B_to_C.sum()==6,'sample_flow_deltas')
six=pd.read_csv(T/'six_candidates_new_placement.csv');check(set(six.barcode)==set(auth['added']) and (six.RNA_TCF7==0).all(),'six_exact_no_TCF7_claim')
check(six.new_cluster.value_counts().to_dict()=={'N11':2,'N9':2,'N7':2},'six_placement')
mk=pd.read_csv(T/'panel_markers_all_versions.csv');n7=mk[(mk.version=='C15687')&(mk.cluster=='N7')&mk.gene.isin(['TCF7','LEF1','CCR7','SELL'])]
check((n7.matched_batches==18).all() and (n7.matched_sources==1).all() and (n7.positive_fraction==1).all(),'N7_marker_scope')
b=pd.read_csv(T/'common_cell_boundary.csv');pair=b[(b.batch!='ALL')&(b.pair=='C7/C9')&(b.version=='C15687')].pivot(index='batch',columns='space',values='crossing');check((pair.Harmony30>pair.PCA30).sum()==8 and (pair.Harmony30<pair.PCA30).sum()==4,'C7_C9_within_sample_Harmony_8_worse_4_better')
prior_hashes=json.loads((RUN/'B_PCA_reuse_receipt.json').read_text());check(prior_hashes['B_checkpoint_before']==prior_hashes['B_checkpoint_after'],'B_PCA_checkpoint_unchanged')
page=(D/'00_独立对照.html').read_text(encoding='utf-8');links=re.findall(r'(?:href|src)="([^"]+)"',page)
for url in links:
 if url.startswith(('http:','https:','#')):continue
 check((D/urllib.parse.unquote(url)).resolve().is_file(),'link_'+url)
for f in F.glob('*.png'):
 with Image.open(f) as im:im.verify()
 check(f.stat().st_size>10000,'PNG_'+f.name)
for f in F.glob('*.pdf'):
 doc=fitz.open(f);check(len(doc)==1 and len(doc[0].get_text())>30,'PDF_structure_'+f.name);doc.close()
check(len(list(F.glob('*.png')))==4 and len(list(F.glob('*.pdf')))==4,'four_figures_two_formats')
receipt=dict(status='DELIVERY_CHECK_PASS',time=datetime.datetime.now().isoformat(),checks=len(checks),details=checks,figure_visual_review='PNG reviewed via image viewer; figures 1/2/4 reviewed after labeling updates',browser_UI_test=False,formal_inputs_preserved=True)
(RUN/'delivery_check.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=[]
for folder in [T,F,D,R/'scripts/luo_cd8_entry_refit_v1']:
 for p in folder.rglob('*'):
  if p.is_file() and '__pycache__' not in str(p):manifest.append(dict(path=str(p.relative_to(R)),sha256=sha(p),bytes=p.stat().st_size))
(RUN/'output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status=receipt['status'],checks=len(checks),outputs=len(manifest)),indent=2))
