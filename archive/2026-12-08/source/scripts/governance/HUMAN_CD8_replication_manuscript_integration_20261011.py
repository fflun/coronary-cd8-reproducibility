"""Document assembly only: frozen text/figures and existing summary CSV checks.
No expression input, model, scoring, scientific effect calculation or server use.
"""
from pathlib import Path
import re, json, hashlib, csv, shutil

ROOT = Path(__file__).resolve().parents[2]
REPORTS = ROOT / 'reports'
PREFIX = 'HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01'
TASK = 'HUMAN-CD8-REPLICATION-INTEGRATION-20261011'
OUT = ROOT / 'results' / 'HUMAN_CD8_REPLICATION_INTEGRATION_20261011_v1'
OUT.mkdir(exist_ok=True)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
def read(name): return (REPORTS / name).read_text(encoding='utf-8-sig')
def section(text, heading, level='###'):
    marker = level + ' ' + heading + '\n'
    start = text.index(marker)
    end = re.search(r'^#{1,' + str(len(level)) + r'} ', text[start+len(marker):], re.M)
    return text[start:start+len(marker)+end.start()] if end else text[start:]
def write(name, text):
    p = REPORTS / name
    assert not p.exists(), f'Preserve prior output: {p}'
    p.write_text(text, encoding='utf-8')
    return p

old = read(PREFIX + '_manuscript_v3.md')
oldfig = read(PREFIX + '_figures_v3.md')
new = read(TASK + '_new_sections_v1.md')
add = {m.group(1):m.group(2).strip()+'\n' for m in re.finditer(r'^## ([A-Z_]+)\n(.*?)(?=^## [A-Z_]+\n|\Z)',new,re.M|re.S)}
protected = {ROOT/'STATUS.md'}
for name in ['manuscript','figures','source_index','terminology_ledger']:
    protected.add(REPORTS/f'{PREFIX}_{name}_v3.md')
for task in ['HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01','HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01','HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01']:
    protected.add(REPORTS/(task+'_controller_acceptance_v1.md'))
protected.add(REPORTS/'HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_controller_acceptance_v1a.md')
protected.add(REPORTS/'HUMAN-CD8-TRANSCRIPTIONAL-STATE-MANUSCRIPT-FRAMING-20261009_v1.md')
fixed = ROOT/'results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv'
protected.add(fixed)
rows = list(csv.DictReader(fixed.open(encoding='utf-8-sig')))
assert len(rows)==19
evals = [r for r in rows if r['reason']=='EVALUABLE']
assert len(evals)==17
assert all(float(r['original_logFC'])*float(r['P8_logFC'])>0 for r in evals)
assert all(abs(float(r['P8_logFC']))<abs(float(r['original_logFC'])) for r in evals)
assert {r['gene'] for r in evals if float(r['P8_FDR_fixed853'])<.05}=={'GZMA','CST7','CCL4','HLA-DRB1'}
assert {r['gene'] for r in rows if r['reason']!='EVALUABLE'}=={'XCL1','XCL2'}

# Reuse original caption blocks and panel files; only editorial numbering changes.
blocks = {m.group(1):m.group(2) for m in re.finditer(r'^## (.*?)\n(.*?)(?=^## |\Z)',oldfig,re.M|re.S)}
def block(prefix): return next(v for k,v in blocks.items() if k.startswith(prefix+' |'))
def caption(prefix):
    return re.sub(r'!\[.*?\]\(.*?\)', '', block(prefix).split('\n### ')[0]).strip().replace('Panels a–b concern only', 'Main Fig. 2a–b concerns only')
def imgs(prefix): return re.findall(r'!\[.*?\]\((.*?)\)',block(prefix))
def absolute(s): return (ROOT/s).resolve() if not s.startswith(('C:','../')) else ((REPORTS/s).resolve() if s.startswith('../') else Path(s))
panels=[]
figdocs=['# Main and supplementary figure book · v4\n\n11 October 2026. Four main figures assemble existing scientific panels without changing their pixels, axes or data. Panels are displayed sequentially at readable width, not shrunk into a single plate. Main-text numbering is editorial and replaces v3 only in this new package. Old versions remain unchanged.\n']
def addfig(label,title,cap,paths,place='main'):
    figdocs.append(f'## {label} | {title}\n\n{cap}\n')
    for i,s in enumerate(paths):
        p=absolute(s); assert p.exists(),p; protected.add(p)
        tag=chr(97+i) if len(paths)>1 else ''
        ident=label.replace('Supplementary Fig. ','S').replace('Fig. ','F')+tag
        lab=label+tag
        figdocs.append(f'### {lab}\n\n![{lab}]({p.as_posix()})\n\n[Original full-resolution panel]({p.as_posix()})\n')
        panels.append(dict(id=ident,label=lab,title=title,caption=cap,source=str(p),placement=place))

addfig('Fig. 1','Carotid CD8 states and operational RNA candidate patterns',caption('Fig. 2'),imgs('Fig. 2'))
cap2=caption('Fig. 3').split(' (c) Patient-level')[0] + ' All 33 FDR-significant features and the fixed 19 effect-size subset remain in the source tables. This contrast covers 143/312 candidates, not the entire A/B population.'
addfig('Fig. 2','Within-patient candidate-associated transcript differences',cap2,imgs('Fig. 3')[:2])
cap3='(a) '+caption('Supplementary Fig. 8')+' (b) '+caption('Supplementary Fig. 7')
addfig('Fig. 3','Reference dependence and unresolved depth selection',cap3,imgs('Supplementary Fig. 8')+imgs('Supplementary Fig. 7'))
cap4='(a) Original seven-patient C1 effects and external eight-patient effects for all 19 fixed genes; symbols are log2 fold-change point estimates, not confidence intervals. The external contrast contains 1,578 candidates and 636 references within the author IL7R background; it is an adapted rule/background comparison, not exact C1 or candidate-identity replication. Seventeen genes are evaluable, all same direction with smaller absolute effects; XCL1/XCL2 are low-expression NA. FDR uses the fixed 853-feature family, not 19 genes. GZMA, CST7, HLA-DRB1 and CCL4 meet primary FDR < 0.05; the other 13 are direction-only uncertain. (b) Patient and predefined sensitivity directions relative to the original effect. Patient summaries are not independent cell-level tests; omission and depth analyses are dependent sensitivities, not additional cohorts. GZMA/CST7 are 8/8 patient-concordant, HLA-DRB1/CCL4 6/8. Twelve genes meet the frozen directional stability rule, five are omission-sensitive and two unavailable; this is not a significance count. CCL4 U7 FDR is 0.166, and its same-seven-patient C+U baseline is already nonsignificant (0.128). Range-supported depth analyses do not establish balance. All panels reuse accepted v1a outputs; no new estimates or intervals were calculated.'
addfig('Fig. 4','Partial transcriptional replication in an adapted external background',cap4,[f'results/figures/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_0{i}_{n}_v1a.png' for i,n in [(1,'fixed19_effects'),(2,'fixed19_stability')]])
for n in range(1,7):
    key=next(k for k in blocks if k.startswith(f'Supplementary Fig. {n} |'))
    addfig(f'Supplementary Fig. {n}',key.split(' | ')[1],caption(f'Supplementary Fig. {n}'),imgs(f'Supplementary Fig. {n}'),'supplement')
addfig('Supplementary Fig. 7','Restricted gene-set context',caption('Fig. 4'),imgs('Fig. 4'),'supplement')
addfig('Supplementary Fig. 8','Earlier external module context — same cohort',caption('Fig. 5')+' This uses the same external study as Fig. 4, not a second independent validation cohort.',imgs('Fig. 5'),'supplement')
addfig('Supplementary Fig. 9','Exploratory symptom proportions', '(Original Fig. 3c.) '+caption('Fig. 3').split('(c) ')[1],imgs('Fig. 3')[2:],'supplement')
addfig('Supplementary Fig. 10','Full fixed-family external effect concordance','Original versus external candidate-minus-reference log2 fold changes for all 827 jointly evaluable features of the fixed 853 family. Spearman rho = 0.383, 543/827 same direction. Both axes share the original scale. No gene-independence P value was calculated; mapped but untestable genes remain in the complete source table, not plotted as zero. This is a secondary descriptive summary of the same paired models used in Fig. 4.', ['results/figures/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_03_fixed853_scatter_v1a.png'],'supplement')
addfig('Supplementary Fig. 11','Existing experimentally sorted competitive-reference comparison','Unchanged four-panel summary of the saved six-patient C1 U-reference effect vector versus experimental sorted blood-reference axes. There are 18 libraries from five donors, not 18 patients; TEM has only three donors. Correlations concern contrast rankings, not absolute cell identity. Common-three-donor comparisons did not establish TPEX-specific explanatory advantage. Tissue/platform differences, heterogeneous U references and depth selection remain. These results do not prove all candidates are ordinary memory or exclude all Tpex biology.', ['results/figures/HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_summary_v1a.png'],'supplement')
addfig('Supplementary Fig. 12','Historical architecture — superseded external role label',caption('Fig. 1')+' This original schematic predates paired replication. Its external module-only label is historical; Fig. 4 and current Table 1 document the newly accepted eight-patient paired result. Do not read the old label as current authority.',imgs('Fig. 1'),'supplement')

snapshot=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(protected)]
shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md')
(OUT/'input_snapshot.json').write_text(json.dumps(snapshot,indent=2,ensure_ascii=False),encoding='utf-8')

intro=section(old,'Three data layers addressed distinct questions').replace('(Fig. 1; Table 1)','(Table 1; Supplementary Fig. 12)').replace('an external module-context layer','an external comparison layer with distinct module-context and adapted paired endpoints').replace('excluded from the external module analysis','excluded from both external analyses')
state=section(old,'An independent carotid CD8 partition captured heterogeneous RNA states').replace('Fig. 2a,b','Fig. 1a,b').replace('Fig. 2c','Fig. 1c')
local=section(old,'Within-patient C1 comparisons identified candidate-associated transcript differences')
base,sens=local.split('Restricting the comparator',1)
sens,sym=sens.split('The separate symptom endpoint',1)
base=base.replace('Fig. 3a,b','Fig. 2a,b')
sens='### Reference restriction attenuated most effects but retained selected associations\n\nRestricting the comparator'+sens
sens=sens.replace('Supplementary Figs. 7–8','Fig. 3a,b')
sym='### Symptom proportions did not establish a clinical association\n\nThe separate symptom endpoint'+sym
sym=sym.replace('Fig. 3c','Supplementary Fig. 9')
pathway=section(old,'Restricted gene-set analysis supported directions, not established mechanisms').replace('Fig. 4a','Supplementary Fig. 7a').replace('Fig. 4b','Supplementary Fig. 7b')
module=section(old,'An external cohort supported the module direction in a different state contrast').replace('(Fig. 5)','(Supplementary Fig. 8)').replace('### An external cohort','### Earlier analysis of the same external cohort')
methods=old.split('## Methods\n',1)[1].split('## Discussion:',1)[0]
methods=methods.replace('### Evidence hierarchy and reproducibility',add['EXTERNAL_METHODS']+'\n### Evidence hierarchy and reproducibility')
methods=methods.replace('and independently sourced evidence for a different state contrast','independently sourced module context, and adapted within-patient replication in that same external cohort')
discussion=old.split('## Discussion:',1)[1].split('## Table 1',1)[0]
discussion=discussion.replace(' interpretation of the reference-composition sensitivity','### Interpretation of the reference-composition sensitivity')
table=section(old,'Table 1 | Data roles and denominators','##').rstrip()+'\n'
table+='|GSE246315 adapted paired replication|Eight patients; 1,578/636 primary; seven patients 1,550/605 U; 17/19 testable; 827/853 testable|Paired patient; overlapping with prior module cohort|Partial transcriptional replication; not exact C1, numerical-cutoff or identity replication|\n'
manuscript=f'''# Within-patient transcriptional differences in memory-related CD8 candidate states across human carotid plaque cohorts

**Methods, complete Results and bounded Discussion · v4 · 11 October 2026**

Writing and figure assembly only. The accepted eight-patient external paired result is integrated without new scientific calculations. Earlier manuscript v1–v3 and all scientific inputs are preserved. This is not a complete submission package. [Main and supplementary figures]({PREFIX}_figures_v4.md) · [Sources]({PREFIX}_source_index_v4.md) · [Terminology]({PREFIX}_terminology_ledger_v4.md) · [Chinese novelty review]({TASK}_novelty_review_v1.md).

## Results

'''+intro+state+base+sens+add['EXTERNAL_RESULTS']+'\n'+pathway+module+add['COMPETITION_RESULTS']+'\n'+sym+'\n## Methods\n\n'+methods+'## Discussion\n\n'+discussion+'\n'+add['DISCUSSION_ADDENDUM']+'\n'+table+'''\n## Editorial status

The four main figures follow population definition, within-patient discovery, reference sensitivity and external partial replication. Source papers are credited in the Discussion; source data and unabridged results remain linked. Literature positioning is targeted, not exhaustive. No "first discovery", new Tpex identity or clinical prediction is claimed. Introduction, abstract, author/ethics declarations and journal formatting remain author decisions. No Word/PDF or new scientific analysis is implied by this HTML/Markdown review package.
'''
write(PREFIX+'_manuscript_v4.md',manuscript)
write(PREFIX+'_figures_v4.md','\n'.join(figdocs))
ledger=read(PREFIX+'_terminology_ledger_v3.md').replace('写作术语锁 v3','写作术语锁 v4').replace('2026-10-08。','2026-10-11。')
ledger+='\n## Added for external paired replication\n\n|Canonical term|Meaning|Not equivalent to|\n|---|---|---|\n|adapted paired replication|8 new source patients, author IL7R background, transferred relative A/B algorithm|exact C1 or original numerical-cutoff validation|\n|partial transcriptional replication support|17 evaluable directions, 4 primary FDR-supported genes, attenuated effects|19 validated genes or Tpex identity|\n|external U7 sensitivity|7 patients, 1550 candidates/605 references|a second independent external cohort|\n|direction-only uncertain|same fitted sign, no fixed-family FDR support|biological absence or a confirmed effect|\n'
write(PREFIX+'_terminology_ledger_v4.md',ledger)
index=read(PREFIX+'_source_index_v3.md').replace('index · v3','index · v4')
index+='\n## SuppTable10 · Accepted external paired replication (CL11)\n\n'
for p in sorted((ROOT/'results/tables').glob('HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_*v1a.csv')):
    index+=f'- [{p.name}](../results/tables/{p.name})\n'
index+='\n- [Controller acceptance](HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_controller_acceptance_v1.md)\n- [Executed methods and all parameter receipts](HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_executor_evidence_v1a.md)\n'
index+='\n## SuppTable11 · Competitive reference (CL12)\n\n- [Accepted methods, numeric result and complete output manifest](HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_controller_acceptance_v1.md)\n'
index+='\n## SuppTable12 · RNA–ADT limitations (CL13)\n\n- [Accepted comparisons and background/coverage limits](HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_controller_acceptance_v1a.md)\n'
index+='\n## Editorial scope\n\nThe older claim maps remain point-in-time records. CL11–13 identify new manuscript links, not new analyses. Complete Results distinguish 33 FDR features, 19 reporting genes and 4 externally supported genes. The accepted seven-patient and six-patient findings are not overwritten. Symptoms-program results awaiting controller review are not promoted to accepted findings in this version.\n'
write(PREFIX+'_source_index_v4.md',index)
docs=[dict(id='manuscript',source=str(REPORTS/f'{PREFIX}_manuscript_v4.md'),title='Results and Methods · v4'),dict(id='sources',source=str(REPORTS/f'{PREFIX}_source_index_v4.md'),title='Source tables'),dict(id='terminology',source=str(REPORTS/f'{PREFIX}_terminology_ledger_v4.md'),title='Terminology'),dict(id='novelty',source=str(REPORTS/f'{TASK}_novelty_review_v1.md'),title='中文结论与创新性审查')]
(OUT/'render_config.json').write_text(json.dumps(dict(root=str(ROOT),run=str(OUT),docs=docs,panels=panels),ensure_ascii=False,indent=2),encoding='utf-8')
assert all(sha(ROOT/r['path'])==r['sha256'] for r in snapshot)
(OUT/'assembly_receipt.json').write_text(json.dumps(dict(protected_files=len(snapshot),unchanged=True,main_figures=4,main_panels=sum(p['placement']=='main' for p in panels),total_panels=len(panels),summary_transcription_checks='19 rows /17 evaluable /17 same direction /17 attenuated /4 FDR-supported /2 NA; no effects recomputed',new_scientific_analysis=False),indent=2),encoding='utf-8')
print(json.dumps(dict(documents=6,panels=len(panels),protected_files=len(snapshot))))
