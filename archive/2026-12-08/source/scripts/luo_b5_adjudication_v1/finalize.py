"""Independent CSV arithmetic verification and administrative stage closeout."""
from pathlib import Path
import csv,gzip,json,hashlib,statistics,re,shutil
ROOT=Path(__file__).resolve().parents[2]
R=ROOT/'results/LUO_B5_ADJUDICATION_v1/run01';T=ROOT/'results/tables/LUO_B5_ADJUDICATION_v1'
P=ROOT/'reports/B5_CD8身份与naive边界审定_20261115_v1'
F=ROOT/'results/figures/LUO_B5_ADJUDICATION_v1'
assert not (R/'delivery_complete.json').exists()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def read(p,ids=None,key='barcode'):
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt',encoding='utf-8-sig',newline='') as f:
  return [r for r in csv.DictReader(f) if ids is None or r[key] in ids]
def flag(v):return str(v).lower() in ['true','1','t']
manifest=json.loads((R/'input_manifest.json').read_text())
assert all(sha(ROOT/v['path'])==v['sha256'] for v in manifest.values())
a=read(T/'B5_independent_annotation_829.csv');d={r['barcode']:r for r in a}
n=read(T/'named_TCF7hi_CD8_807.csv');h=read(T/'held_identity_or_QC_22.csv')
ni={r['barcode'] for r in n};hi={r['barcode'] for r in h}
assert len(d)==829 and len(ni)==807 and len(hi)==22 and ni.isdisjoint(hi) and ni|hi==set(d)
original=read(ROOT/manifest['score_source']['path'],set(d));scores={r['barcode']:float(r['scrublet_score']) for r in original}
parent=read(ROOT/manifest['parent']['path'],set(d));parent={r['barcode']:r for r in parent}
expected=set()
for bc,r in parent.items():
 supported=float(r['RNAcounts_CD8A'])+float(r['RNAcounts_CD8B'])>0 or flag(r['relative_CD8_protein_review'])
 if supported and scores[bc]<=.2:expected.add(bc)
 assert abs(float(d[bc]['recovered_scrublet_score'])-scores[bc])<1e-12
assert expected==ni
flow=read(T/'annotation_flow_by_sample.csv')
assert sum(int(r['cells']) for r in flow)==829
assert all(not flag(r['specific_stemlike_identity_established']) and not flag(r['formal_atlas_replaced']) for r in a)
raw=read(ROOT/manifest['counts']['path'],ni)
markers=read(T/'state_marker_summary.csv')
for gene in ['TCF7','CCR7','SELL','CD44']:
 count=sum(float(r[gene])>0 for r in raw)
 row=next(r for r in markers if r['group']=='B5_identity_supported_no_QC_flag' and r['feature']==gene)
 assert abs(count/807*100-float(row['detected_pct']))<1e-10
# Independent sample medians from original cell exports, without pandas aggregation.
cw=read(ROOT/manifest['crosswalk']['path']);b6={r['barcode'] for r in cw if r['BASE_cluster']=='LUO_V1_C6'}
both=ni|b6
samples={r['barcode']:r['sample_batch'] for r in cw if r['barcode'] in both}
pr=read(ROOT/manifest['parent']['path'],both);extra=read(ROOT/manifest['protein']['path'],both)
old=read(ROOT/manifest['existing_programs']['path'],both,'cell_key')
vals={r['barcode']:{'CLR_CD45RA':float(r['CLR_CD45RA'])} for r in pr}
for r in extra:vals[r['barcode']]['CLR_CD45RO']=float(r['CLR_CD45RO'])
for r in old:vals[r['cell_key']]['ADT_CLR_CD95']=float(r['ADT_CLR_CD95'])
pair=read(T/'sample_paired_evidence.csv');checked=0
for r in pair:
 if r['target']!='B5_identity_supported_no_QC_flag' or r['reference']!='B6_boundary' or r['feature'] not in ['CLR_CD45RA','CLR_CD45RO','ADT_CLR_CD95']:continue
 sample=r['sample_batch'];f=r['feature']
 aa=[vals[b][f] for b in ni if samples[b]==sample];bb=[vals[b][f] for b in b6 if samples[b]==sample]
 assert len(aa)>=10 and len(bb)>=10
 assert abs(statistics.median(aa)-float(r['value_B5']))<1e-10
 assert abs(statistics.median(bb)-float(r['value_reference']))<1e-10
 checked+=1
assert checked==51
for fn in ['01_existing_UMAP_annotation_overlay','02_naive_boundary_paired_protein']:
 for ext in ['png','svg']:assert (F/f'{fn}.{ext}').stat().st_size>1000
for file in P.glob('*.html'):
 for target in re.findall(r'(?:src|href)="([^"]+)"',file.read_text(encoding='utf-8')):
  if not target.startswith('http'):assert (P/target).exists(),target
assert sha(ROOT/'AGENTS.md')==sha(R/'administrative_before/AGENTS.md')
qa={'status':'PASS','cells_exact_partition':'807+22=829; no overlap or missing barcodes',
 'original_score_pairs_verified':829,'sample_protein_medians_independently_verified':102,
 'paired_feature_samples_verified':51,'core_marker_detection_checked':4,
 'all_input_hashes_unchanged':True,'no_established_specific_stemlike_claim':True,
 'visual_review':'Both PNGs inspected: original coordinates retained; labels/captions readable; paired protein axes correctly labeled; no protein positivity thresholds.',
 'formal_objects_or_annotations_replaced':False,'server_connections':0}
dump(R/'delivery_QA.json',qa)
entry='''## 2026-11-15 B5 CD8身份与naive边界审定：complete with limits

LUO_B5_ADJUDICATION_v1/run01。用户授权完成两项审定并按罗对应定义命名。复用固定BASE B5 829细胞、父T/NK、RNA/ADT、原始Scrublet分数和现有程序，未重聚类/重做UMAP。当地实际环境合成接口预检PASS；2线程/4GiB预算，无服务器连接。

已验证：817有保留的CD8 RNA或既有蛋白支持；12身份未决。原始Scrublet分数逐键恢复829项，与既有恢复附表一致；11个既有>0.2审计高分与身份未决重叠1个。保守独立命名807，待定22（身份11、QC10、两者1），不是确证双细胞剔除。源Fibroblast1标签冲突及8个稀疏T RNA病例均另表保全。

807独立工作名称为“TCF7hi CD8 T（罗人源stem-like转录定义）”，图名TCF7hi CD8 T；19个样本各≥10。该名称只到图3.11群体转录定义，当前上游仍H30适配，非作者完整流程。naive边界审定：17个同样本B6对照，CD45RA 16/17高、CD45RO 17/17低、CD95 16/17低；支持naive/早期记忆偏向，未建立排除naive后的特异stem-like名单。各细胞specific_stemlike_identity_established均为false；不能将807作为纯Tscm/Tpex/功能性干性终点计数。补充蛋白未作为罗原始硬门。

已交付829逐细胞独立注释、807工作名单、22待定名单、样本流转、具体疑点审定、两图及QA。原始输入SHA保全，807/22独立分区复核、4核心检出率、51个样本蛋白配对/102中位数核验通过。正式对象、旧细胞名单和注释未替换。建议在图件采用TCF7hi主标签并附定义范围，后续状态比较与旧A/B终点分开；未启动新阶段。

[审定报告与图](reports/B5_CD8身份与naive边界审定_20261115_v1/00_审定结果与独立注释.html) · [命名范围](reports/B5_CD8身份与naive边界审定_20261115_v1/审定结论与命名范围.md) · [逐细胞注释](results/tables/LUO_B5_ADJUDICATION_v1/B5_independent_annotation_829.csv)

'''
current=ROOT/'PROJECT_CURRENT.md';status=ROOT/'STATUS.md'
assert 'LUO_B5_ADJUDICATION_v1/run01' not in current.read_text(encoding='utf-8')[:2500]
current.write_text(entry+current.read_text(encoding='utf-8'),encoding='utf-8')
with status.open('a',encoding='utf-8') as f:f.write('\n\n'+entry)
after=R/'administrative_after';after.mkdir(exist_ok=True)
for fn in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/fn,after/fn)
outputs=[p for folder in [R,T,P,F] for p in folder.rglob('*') if p.is_file()]
dump(R/'output_manifest.json',[{'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in outputs])
dump(R/'delivery_complete.json',{'status':'COMPLETE_WITH_LIMITS','date':'2026-11-15','named_transcriptomic':807,'held':22,'specific_stemlike_vs_naive':'UNRESOLVED','QA':'PASS','formal_replacement':False,'pending_processes':False})
print(json.dumps(qa,ensure_ascii=False))
