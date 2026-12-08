"""Local delivery checks only. No RDS, SSH, classification or M2 regeneration."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,hashlib,math,datetime
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';F=RUN/'figures'
REC=RUN/'env_ir2/resume01/logs/class_export_ir1_collect01/attempt1/snapshot/class_export_ir1'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
if __name__=='__main__':
 checks=[]
 def check(name,value,detail):
  checks.append(dict(check=name,passed=bool(value),detail=detail));assert value,name
 cells=read(RUN/'tables/cell_reference_predictions.csv');by={r['barcode']:r for r in cells}
 check('barcode_n_unique',len(cells)==len(by)==16323,'16323 unique nonempty barcodes')
 mem=read(RUN/'input/legacy_membership_crosswalk.csv');side=read(RUN/'input/descriptive_anchor.csv')
 check('membership_exact',all(by[r['barcode']]['legacy_membership']==r['legacy_membership'] for r in mem) and len(mem)==16323,'All frozen roles compared by barcode')
 check('metadata_exact',all(all(by[r['barcode']][k]==v for k,v in r.items()) for r in side),'All fields in frozen descriptive anchor; no donor reinterpretation')
 check('roles',Counter(r['legacy_membership'] for r in cells)=={'candidate127':127,'supporting473':473,'neither':15723},'127/473/15723')
 groups={'cluster':'cluster','cohort':'dataset','working_unit':'descriptive_unit_key','legacy_membership':'legacy_membership'}
 for filename in ['cluster_label_summary.csv','cohort_unit_label_summary.csv','legacy_membership_mapping.csv']:
  for r in read(RUN/'tables'/filename):
   part=[c for c in cells if c[groups[r['scope']]]==r['group']];n=sum(c['author_label']==r['author_label'] for c in part);assigned=sum(c['author_label']!='NA' for c in part)
   assert n==int(r['n']) and len(part)==int(r['total_input_n']) and assigned==int(r['assigned_n'])
   assert math.isclose(n/len(part),float(r['proportion_all']),abs_tol=1e-12)
   assert r['proportion_assigned']=='NA' if r['author_label']=='NA' else math.isclose(n/assigned,float(r['proportion_assigned']),abs_tol=1e-12)
  check(filename,True,'Independent CSV/Counter numerator and both denominator checks; no tables rewritten')
 names=js(REC/'preflight/names_vs_values_check.json');coords=js(REC/'preflight/coordinate_check.json')
 check('same_call_export_values',names['pass'] and all(names['checks'].values()) and len(names['checks'])==13,'Reuse actual R execution 13 names/order/value checks; not new scientific tests')
 check('names_only_failure_documented',names['old_strict_NA_identical'] is False and not names['NA_mismatch_indices'],'Original assertion failure retained')
 check('coordinates_unchanged',all(coords['original_export_bytes_identical'].values()) and coords['checkpoint_unchanged'],'Existing coordinate/checkpoint receipt; no RDS reread')
 check('source_preservation',js(RUN/'input/source_post.json')['unchanged'],'Existing server post-hash receipt, not new SSH check')
 check('actual_exit',js(RUN/'logs/actual_science_exit.json')['exit']==0,'Recovery pid2502359; original pid2478280 exit1 retained')
 active=js(F/'figure_manifest_v2.json');check('nine_active_figures',len(active)==9 and len({r['name'] for r in active})==9,'02/07 route to v2, others original')
 visuals=[]
 for row in active:
  name=row['name'];png=F/(name+'.png');pdf=F/(name+'.pdf')
  check('exports_'+name,png.read_bytes()[:8]==b'\x89PNG\r\n\x1a\n' and pdf.read_bytes()[:5]==b'%PDF-' and b'%%EOF' in pdf.read_bytes()[-1024:],'PNG/PDF file signature checks only; no independent PDF render claim')
  visuals.append({'name':name,'PNG_visual_inspection':'PASS','inspection_basis':'Main executor inspected all 9 original PNGs before interruption; current turn inspected both revised PNGs. Controller independently inspected all 9 originals.','png_sha256':sha(png),'pdf_sha256':sha(pdf)})
 visual={'status':'PASS','scope':'9 active static PNGs visually checked; PDF from same Matplotlib canvas; PDF file structure sanity only','figures':visuals,'fixes':'02 small nonzero percentages; 07 separate legend/colorbar and empty NA row retained','limitations':['PDF not independently rasterized for visual inspection','No formal color-vision simulation; categorical palette preserved, exact numeric tables and direct labels supplied. Scatter categorical colors may be less distinguishable in grayscale.'],'old_figures_retained':True}
 assert not (F/'visual_QA.json').exists();(F/'visual_QA.json').write_text(json.dumps(visual,indent=2))
 legends=['# Figure legends — HUMAN-CD8-REFERENCE-MAP-01 v1 / run01','','Author ProjecTILs 3.7.0 pinned commit1159e1778820180fd0233bbfc0d7f296e35bd25f; query16323; reference CD8 TIL v1 actual10045. All cell-level descriptive displays, no donor-level inference. Figure data paths are relative to run01.','']
 sources={'03_cohort_distribution_page1':'tables/cohort_unit_label_summary.csv','04_unit_distribution_page1':'tables/cohort_unit_label_summary.csv','04_unit_distribution_page2':'tables/cohort_unit_label_summary.csv','05_frozen_roles_page1':'tables/legacy_membership_mapping.csv'}
 for row in active:
  legends+=['## '+row['name'],'','Data: '+sources.get(row['name'],row['source'])+'. '+row['legend'],'']
 legends+=['07: TPEX n=18, MAIT n=3; NA n=0, empty row is no cells, not zero expression. Other label denominators: NaiveLike1334, CM6443, EM7644, TEMRA657, TEX224. Dot area is fraction original counts>0; color is original normalized RNA mean, not z-score or new module score.','02/07 v2 replace original display versions only; original PNG/PDF retained. No data or color-scale change.','Reference TPEX18 are all neither; not a new candidate set. Frozen127 have zero reference TPEX assignments; that alone neither rules out nor certifies biological identity.']
 (F/'figure_legends.md').write_text('\n'.join(legends),encoding='utf-8')
 out={'status':'PASS_WITH_DESCRIPTIVE_AND_RENDER_LIMITATIONS','checks':checks,'all_checks_passed':True,'scientific_calls_this_script':0,'RDS_reads':0,'SSH_calls':0,'M2_recomputed':False,'controller_checks_not_counted':True,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 (RUN/'logs/delivery_qc.json').write_text(json.dumps(out,indent=2));print(json.dumps({'status':out['status'],'checks':len(checks)}))
