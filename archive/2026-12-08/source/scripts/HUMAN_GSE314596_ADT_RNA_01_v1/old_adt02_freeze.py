from pathlib import Path
import json,hashlib,datetime,shutil,ast
root=Path('C:/Users/CYZ20/Documents/单细胞测序');run=root/'results/HUMAN_CD8_ADT_CAI_02_v1'
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
specp=root/'reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_program_specification_v1a.json'
disc=root/'scripts/atlas/HUMAN_GSE253903_PhaseCD_v1.py'
pagap=root/'results/HUMAN_CD8_PAGA_DPT_01_v1/inputs/config.json'
spec=load(specp);pc=load(pagap)
programs={k:v['genes'] for k,v in pc['programs'].items()}
programs.update(effector_memory='GZMK CCL5 NKG7 GZMH'.split(),cycling='MKI67 TOP2A STMN1'.split())
cfg=dict(task='HUMAN-CD8-ADT-CAI-02',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),patients=spec['patient_order'],expected=[124,151,617,173,238,23],core_ADT=dict(PD1='CD279_PD-1_ADT',CD127='CD127_IL-7Ralpha_ADT',CD38='CD38_ADT',CD95='CD95_Fas_ADT'),RNA_pairs=dict(PD1='PDCD1',CD127='IL7R',CD38='CD38',CD95='FAS'),reference_ADT=dict(CD3='CD3_ADT',CD14='CD14_ADT',CD19='CD19_ADT',CD45RA='CD45RA_ADT'),old_programs=spec['RNA_programs'],discovery_programs=programs,normalization='ln(1+raw/exp(mean(ln(1+raw)))) across 274 non-isotype ADTs per cell; Vallejo scale CLR/ln(2)',RNA_normalization='ln(1+10000*gene_count/full_RNA_UMI)',score='frozen P_AB empirical midrank; >=80% measured, >=3 measured and variable; original ten scores reused and independently checked',fit_population='all published paired cells with ADT UMI>0 within each patient; scientific target frozen L_clear 1326',TR=dict(commit='9b639507d76e5348afda9ff633ca6c652bbd01b3',G=[1,2,3],epsilon=.01,maxit=1000,maxrestarts=10,seed=42,margin_den=.1,reference_markers=['CD3','CD14','CD19','CD45RA'],primary='native BIC eligible k2 mean+3SD; if unavailable eligible k3 mean+3SD; no gate if not eligible/viable'),Vallejo=dict(k=2,epsilon=1e-8,maxit=1000,maxrestarts=10,seed=42,include_zero=True,known_negative='NONE VALIDATED; isotypes diagnostics only',intersection='weighted adjacent normal densities, real root between means; no out-of-range root'),schemes=['TR_k2_2SD','TR_k2_3SD','TR_k2_intersection','TR_k3_2SD','TR_k3_3SD','TR_k3_intersection','Vallejo_intersection','TR_primary','relative_quantile'],upper_PD1='valid eligible k3 middle/high intersection above background where available; otherwise median within expression region operational',relative_fallback='all L_clear PD1 tertiles and CD127 median, ties unchanged; no biological positivity',stats=dict(cell='unpaired two-sided Wilcoxon rank sum, exact FALSE with continuity correction',patient='paired t on within-patient phenotype means; n<2 or zero difference SD => NA',comparisons='all unordered pairs among 4 binary or 6 three-level phenotypes for every fixed scheme and feature',BH='one family of all finite cell tests; separate family of all finite patient tests'),resources=dict(host='local',workers=2,inner_threads=1,reason='server project lacks paired expression and four method dependencies; local synthetic preflight passed'),limitations=['No FMO/validated negative populations','GMM component is not proven biological background','PD1/CD127 group defining ADT differences are circular, not validation','No PD1-int=Tpex or PD1-high terminal identity','No independent A/B gene signature found: reuse explicit discovery programs, do not invent from DE'])
cfgp=run/'config.json';assert not cfgp.exists();cfgp.write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
base=root/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'
raw=root/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
sources=[specp,disc,pagap,raw/'sample_mapping.json']
for pat in cfg['patients']:
 sources.extend(base/pat/n for n in ['bounded_extraction.rds','background_scales.rds','cell_RNA_ADT_evidence.csv.gz','ADT_panel.csv'])
for s in load(raw/'sample_mapping.json'):
 sources.extend(raw/'input'/u.split('/')[-1] for u in s['urls'])
rows=[]
for p in sources:
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 rows.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h))
(run/'input_manifest_pre.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copytree(Path(__file__).parent/'ADT_CAI_02_runtime/server_probe',run/'logs/server_probe',dirs_exist_ok=True)
print('CONFIG_FROZEN',len(rows),'inputs',len(programs),'discovery programs')
