"""Seal completed input audit and source receipt without modifying prior project state."""
import csv,json,hashlib,shutil,sys
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
PREFIX='HUMAN-GSE253902-TPEX-ORTHOGONAL-INPUT-FEASIBILITY-01'
RUN=ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
TAB=ROOT/'results/tables'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def csvout(p,rows):
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
inputs=[]
for rp in sorted((RUN/'input').glob('*.receipt.json')):
 r=json.loads(rp.read_text());p=rp.with_name(rp.name.removesuffix('.receipt.json'))
 assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
 inputs.append(dict(path=str(p.relative_to(ROOT)),source_url=r['url'],bytes=r['bytes'],sha256=r['sha256'],gzip_integrity=r['gzip_integrity'],attempt=r['attempt'],download_end=r['end']))
assert len(inputs)==18 and all(r['attempt']==1 for r in inputs)
csvout(TAB/f'{PREFIX}_input_manifest_v1.csv',inputs)
protected=json.loads((RUN/'protected_pre.json').read_text())
assert all(sha(ROOT/r['path'])==r['sha256'] for r in protected)
event=dict(time=datetime.now(timezone.utc).isoformat(),event='CONTROLLER_CLOSED',status='INPUT_FEASIBLE_FOR_BOUNDED_ORTHOGONAL_PHENOTYPE_DESIGN_WITH_LIMITATIONS',input_files_verified=18,protected_inputs_unchanged=10,new_target_calls=False,downstream_authorized=False)
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(event)+'\n')
log=ROOT/'logs'/f'{PREFIX}.log'
assert not log.exists();shutil.copy2(RUN/'execution.jsonl',log)
summary=json.loads((TAB/f'{PREFIX}_decision_v1.json').read_text())
patients=rd(TAB/f'{PREFIX}_patient_coverage_v1.csv')
overview=rd(TAB/f'{PREFIX}_protein_technical_overview_v1.csv')
receipt={'schemaVersion':1,'items':[
 {'id':'paired-input','title':'六患者真实RNA与ADT配对输入','queries':[{'id':'pairing','source':{'label':'GSE253902实际计数核验','files':[{'label':f'{PREFIX}_matrix_QC_v1.csv'},{'label':f'{PREFIX}_input_manifest_v1.csv'}],'caveats':['26,226为共矩阵barcode数量，不是CD8数量；其中1个非CD8代理细胞ADT总计数为零。','患者间裸barcode必须按患者命名空间区分；六对GSM不等于12患者。']},'summary':'六份完整处理矩阵均含36,601 RNA feature与283 ADT feature，使用同一列精确对应，无近似匹配。'}]},
 {'id':'cd8-coverage','title':'逐患者CD8检出覆盖，非正式入口','queries':[{'id':'coverage','source':{'label':'预定义多基因覆盖代理','files':[{'label':f'{PREFIX}_patient_coverage_v1.csv'},{'label':f'{PREFIX}_independent_readback_v1.csv'}],'caveats':['CD8AB代理要求至少2个T谱系基因检出，且CD8A和CD8B均检出；1,732个细胞不是冻结的纯净CD8入口。','CD8B支持代理共2,115个，包括CD8AB代理，不能相加。','存在gamma-delta及innate RNA边界；未删除或重新注释。']},'columns':['patient','n_T_evidence_proxy','n_CD8AB_proxy','n_CD8B_supported_proxy'],'rows':[{k:(int(v) if k.startswith('n_') else v) for k,v in r.items() if k in ['patient','n_T_evidence_proxy','n_CD8AB_proxy','n_CD8B_supported_proxy']} for r in patients]}]},
 {'id':'protein-feasibility','title':'关键蛋白真实测量，但阳性和身份未判定','queries':[{'id':'panel-signal','source':{'label':'固定panel与技术计数','files':[{'label':f'{PREFIX}_actual_ADT_panel_v1.csv'},{'label':f'{PREFIX}_protein_technical_overview_v1.csv'}],'caveats':['非零计数不等于可靠背景以上阳性，TIM-3零也不是确证阴性。','274个非isotype条目加9个isotype control构成283 ADT feature。','本轮未归一化、未组合筛选Tpex，也没有修改127或A90/B222。']},'summary':'PD-1、TIM-3和SLAMF6/CD352六患者均实际测量；CD62L及CD45RA稀疏限制naive/Tcm竞争解释。'}]}
]}
with (RUN/'sources_receipt.json').open('x',encoding='utf-8') as f:json.dump(receipt,f,ensure_ascii=False,indent=2)
paths=list(RUN.rglob('*'))+list(TAB.glob(PREFIX+'_*'))+[log,ROOT/'reports'/f'{PREFIX}_controller_report_v1.md',ROOT/'reports/tasks'/f'{PREFIX}_scope_v1.md']+list((ROOT/'scripts/atlas').glob('HUMAN_GSE253902*.py'))
rows=[]
for p in sorted(set(x for x in paths if x.is_file())):rows.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
manifest=TAB/f'{PREFIX}_output_manifest_v1.csv';csvout(manifest,rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
print(json.dumps(dict(status=event['status'],manifest_files=len(rows),manifest_sha256=sha(manifest),input_bytes=sum(r['bytes'] for r in inputs),scope_sha256=sha(ROOT/'reports/tasks'/f'{PREFIX}_scope_v1.md')),indent=2))
