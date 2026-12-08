"""Read existing exports and package a read-only review. No expression calculation."""
from pathlib import Path
import csv, hashlib, json, shutil, html, re
import pymupdf

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/罗论文与导师会议核查_20261023_v1'
TABLE = ROOT / 'results/tables/LUO_MEETING_REVIEW_20261023_v1'
EXT = Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output')
RUN = ROOT / 'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01'
FIG = ROOT / 'results/figures/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01'
TRANS = Path('C:/Users/CYZ20/Downloads/20261022230016-转写_陈雨洲的快速会议-逐字稿文本-1.md')
sources = [ROOT/'AGENTS.md', ROOT/'PROJECT_CURRENT.md', ROOT/'STATUS.md', TRANS,
 ROOT/'references/403007220014_罗仁飞_学位论文.pdf',
 ROOT/'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/state_evidence_summary.csv',
 ROOT/'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/Luo_state_annotation_layer_v1.csv',
 RUN/'inputs/markers_new_snn.csv',RUN/'remote/cell_scores.csv',
 ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/cell_evidence.csv',
 ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_group.csv',
 EXT/'annotation_v2/working_group_annotations_v2.csv',EXT/'markers_resume_v2/completion.json',
 ROOT/'reports/CD8-GATE-01_orchestrator_review_and_freeze.md',ROOT/'scripts/audit/freeze_cd8_entry_reviewed_v1.R']
reports=['HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_controller_acceptance.md',
 'HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_controller_acceptance.md',
 'HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md',
 'HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_controller_acceptance.md',
 'HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01_controller_acceptance.md',
 'HUMAN-GSE314596-SNN10-CLINICAL-CONTEXT-01_controller_acceptance.md',
 'HUMAN-GSE314596-SNN10-GZMK-CLINICAL-GAP-01_controller_acceptance.md',
 'HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_controller_acceptance.md']
sources += [ROOT/'reports'/r for r in reports]
images=[EXT/'figures_v2/01_snn_groups_reused_umap.png',FIG/'01_Luo_marker_dotplot.png',FIG/'04_existing_UMAP_markers.png']
sources += images
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
before={str(p):digest(p) for p in sources}
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def writecsv(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
OUT.mkdir(exist_ok=True);TABLE.mkdir(parents=True,exist_ok=True)
(OUT/'原图').mkdir(exist_ok=True);(OUT/'evidence').mkdir(exist_ok=True)
shutil.copy2(TRANS,OUT/'会议逐字稿_原件副本.md')
for i,p in enumerate(images,1): shutil.copy2(p,OUT/'原图'/f'{i:02d}_{p.name}')
summary=read(sources[5]); layer=read(sources[6]); ann=read(EXT/'annotation_v2/working_group_annotations_v2.csv')
markers=read(RUN/'inputs/markers_new_snn.csv')
bygroup={r['working_cluster']:r for r in read(ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_group.csv')}
assert len(summary)==15 and sum(int(r['cells']) for r in summary)==16323
assert len(read(RUN/'remote/cell_scores.csv'))==16323
# Read existing cell records solely for key integrity; do not generate new scientific scores or subsets.
cells=read(ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/cell_evidence.csv')
assert len(cells)==6240 and len({r['barcode'] for r in cells})==6240
assert {r['working_cluster'] for r in cells}=={f'SNN_WORK_{i}' for i in [0,3,6,10,13]}
closest=['人源效应背景/GZMK记忆效应','效应记忆背景＋早期响应','TCF7lo侧效应/细胞毒背景','人源效应背景/GZMK记忆效应','效应相关背景；未定','记忆伴细胞毒；不能仅凭IL7R归hi','naive/Tcm相关参照；不满足纯naive','记忆伴细胞毒；不能仅凭IL7R归hi','最接近TCF7lo强细胞毒参照','增殖叠加；不是论文prolif.DP的直接对应','TCF7相关记忆伴效应候选解释','效应记忆＋反馈响应','效应背景＋IFN叠加','部分记忆伴效应；高复杂度未定','效应相关背景；低检出未定']
correction=['不标纯终末效应；不与旧NN同号群等同','不把应激marker当独立谱系或抗原特异反应','HLA-II/耗竭分数不等于Tpex','不因与0接近就强拆新亚型','不因TRAC低改标NK；不强塞hi/lo','IL7R阳性不是原文完整记忆组合','撤回纯CD44阴性naive措辞；889/1292检出CD44','可与5共享宽状态；不能据此合并成员','NKG7高不是NK身份；不宣称实际杀伤','增殖不证明DP，也不自动否定前体','不把245细胞、81共检或旧127互换；不称1:1复刻','保留反馈背景，不重复命名一个新记忆群','不以IFN/耗竭高命名Tpex或Toxhi','不并入10；不单凭复杂度判doublet','零分/低检出不是生物学阴性；不删除']
rows=[]
for i,s in enumerate(summary):
 k=s['working_cluster']; a=next(x for x in ann if x['working_cluster']==k); l=next(x for x in layer if x['working_cluster']==k)
 mm=[x['gene'] for x in markers if x['cluster']==k and float(x['avg_log2FC'])>0][:8]
 co=bygroup.get(k)
 existing_co=(f"TCF7+IL7R+GZMK+HLA-DRB1={co['TCF7_IL7R_GZMK_HLADRB1_n']}/{co['n']}；既有组合无CD44，非完整原文AND门" if co else '当前共检审核未覆盖该群的完整原文组合；不能以群均值代替')
 rows.append({'群':k,'细胞数':s['cells'],'原文参照及页码':closest[i]+'；PDF40/48–50','既有描述':l['Luo_comparison_description'],
 '既有前列阳性marker_原表顺序':';'.join(mm),
 'TCF7_SELL_CCR7_IL7R_CD44_NKG7_GZMB检出百分比':' / '.join(f"{float(s[g+'_pct']):.2f}" for g in ['TCF7','SELL','CCR7','IL7R','CD44','NKG7','GZMB']),
 '已有逐细胞证据':existing_co,'来源细胞数_非独立患者':a['sources'],
 '可复用': '原成员、原UMAP、原marker与四UCell；'+l['reference_suggestion'],
 '应修正':correction[i], '待确认':l['limitation']+'；DP/混合谱系不能由本表彻底排除',
 '证据等级':'数值/产物已验证；状态对应为暂定解释，待老师确认','改名单':'否'})
writecsv(TABLE/'15群原文定义对照表.csv',rows)
# Compare previously extracted page text with the actual local PDF, ignoring whitespace only.
doc=pymupdf.open(sources[4]);checks=[]
for n in [30,31,32,33,38,39,40,41,48,49,50,51]:
 txt=doc[n-1].get_text();p=ROOT/f'reports/HUMAN-CD8-LUO-METHOD-REPLICATION-REVIEW-01/evidence/page_{n:03d}.txt'
 (OUT/'evidence'/f'PDF_{n:03d}_本次原文.txt').write_text(txt,encoding='utf-8')
 old=p.read_text(encoding='utf-8-sig') if p.exists() else ''
 old=re.sub(r'^PDF page \d+\s*','',old)
 checks.append({'PDF页':n,'原文正文页':n-16,'旧提取文件存在':p.exists(),'去空白文本一致':''.join(txt.split())==''.join(old.split()),'本次依据':'直接从原PDF读取并核关键图页'})
writecsv(OUT/'evidence/逐页文本对照.csv',checks)
md=['# 全部15群：原文定义与现有证据对照','', '2026-10-23，只读材料。所有数值直接读自既有CSV；没有重算表达、打分或聚类。检出率依次为TCF7/SELL/CCR7/IL7R/CD44/NKG7/GZMB；统计单位为细胞，非患者。','', '|群|n|最接近原文状态|既有marker|7项检出率(%)|应修正|待确认|','|---|---:|---|---|---|---|---|']
for r in rows: md.append('|'+ '|'.join([r['群'],r['细胞数'],r['原文参照及页码'],r['既有前列阳性marker_原表顺序'],r['TCF7_SELL_CCR7_IL7R_CD44_NKG7_GZMB检出百分比'],r['应修正'],r['待确认']])+'|')
md+=['','完整可复用、来源、逐细胞证据和证据等级列见[CSV](../../results/tables/LUO_MEETING_REVIEW_20261023_v1/15群原文定义对照表.csv)。','', 'marker为现行SNN固定3000HVG描述性FindAllMarkers输出中的前列阳性行，非本轮新检验，不能将未返回的基因视为不表达。既有参数：Wilcoxon，min.pct=0.1，logfc.threshold=0.25，only.pos=TRUE，max.cells.per.ident=2000，seed=1，Bonferroni背景13777基因；Seurat5.5.1/R4.5.3。47基因面板及UCell导出另行覆盖非HVG标记。旧供者unknown字段不覆盖较新临床桥。']
(OUT/'15群定义对照表.md').write_text('\n'.join(md),encoding='utf-8')
index='''<!doctype html><html lang="zh"><meta charset="utf-8"><title>罗论文与导师会议核查</title><style>body{font-family:"Microsoft YaHei",sans-serif;max-width:1350px;margin:36px auto;padding:0 24px;line-height:1.7;color:#203047}h1,h2{color:#163e5b}img{width:100%;height:auto}section{margin:36px 0;border-top:1px solid #ccd7e0;padding-top:20px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{border:1px solid #d5dce4;padding:9px;vertical-align:top}th{background:#eaf1f7}a{color:#17659a}.note{background:#f0f5fa;padding:18px}.scroll{overflow-x:auto}</style><h1>先统一定义，再决定是否补算</h1><p>2026-10-23 · 罗仁飞论文与导师会议 · 只读核查资料包</p><div class="note">研究对象：TCF7相关、记忆与效应特征并存的CD8转录状态。现有群10是候选解释，群6不是纯naive；不预先把群号或旧名单当论文标签。本轮未改变任何成员、阈值或嵌入。</div><p><a href="核查结论与最小计划.md">完整核查、会议分析、待确认问题与停止点</a> · <a href="15群定义对照表.md">15群定义表</a> · <a href="../../results/tables/LUO_MEETING_REVIEW_20261023_v1/15群原文定义对照表.csv">完整CSV</a> · <a href="会议逐字稿_原件副本.md">会议全文</a></p>'''
captions=[('01 全CD8图谱与来源','16323细胞，现行SNN15群；五来源GSE131778/184073/198750/314596/317680。2026-10-11 figures_v2既有图，复用冻结cd8_umap_harmony坐标。群号是成员键。它不是旧NN11群图，也不是全组织图。问题：连续状态与来源差异是否足以解释相邻群？'),('02 原文组合marker点图','2026-10-21 Luo状态注释v1，全部15群，分母为各群全部细胞。点大小为RNA检出比例，颜色为平均LogNormalize表达；无患者显著性检验。问题：6的CD44并非阴性，10是否可作为记忆伴效应暂定状态？'),('03 关键marker原UMAP','同一16323细胞、原坐标；TCF7/CD44/IL7R/NKG7为既有LogNormalize表达，基因间色标不同，不能据色深横向比较。问题：需要生物学重新分类，还是仅需清楚标注原图？')]
for i,(title,cap) in enumerate(captions,1):
 name=f'{i:02d}_{images[i-1].name}'
 index+=f'<section><h2>{title}</h2><p>{cap}</p><a href="原图/{name}"><img src="原图/{name}" alt="{title}"></a></section>'
index+='<section><h2>15群定义速览</h2><p>完整表含来源、可复用项目、原文页码和逐细胞证据；以下为审阅摘要。数值已验证，注释是待确认的解释。</p><div class="scroll"><table><tr>'+''.join('<th>'+x+'</th>' for x in ['群','细胞数','最接近的状态','已有marker','应修正'])+'</tr>'
for r in rows: index+='<tr>'+''.join('<td>'+html.escape(r[k])+'</td>' for k in ['群','细胞数','原文参照及页码','既有前列阳性marker_原表顺序','应修正'])+'</tr>'
index+='</table></div></section><p>现有证据可解释：6/10/8的状态对照，0/3及5/7的竞争解释，响应/增殖/IFN叠加。需要批准后才可计算：DP入口旁路描述或证据支持的局部重聚类。当前未证明4/13/14必须重聚类。</p></html>'
(OUT/'00_图与定义表入口.html').write_text(index,encoding='utf-8')
after={str(p):digest(p) for p in sources};assert before==after
writecsv(OUT/'来源与保全清单.csv',[{'source':str(p),'bytes':p.stat().st_size,'sha256_before':before[str(p)],'sha256_after':after[str(p)],'unchanged':True} for p in sources])
for i,p in enumerate(images,1): assert digest(p)==digest(OUT/'原图'/f'{i:02d}_{p.name}')
assert digest(TRANS)==digest(OUT/'会议逐字稿_原件副本.md')
(OUT/'核验回执.json').write_text(json.dumps({'date':'2026-10-23','scope':'existing outputs readback and document packaging only','clusters':15,'cells':16323,'source_files_unchanged':len(sources),'images_byte_identical':3,'transcript_byte_identical':True,'new_scientific_calculation':False,'server_connection':False,'STATUS_or_PROJECT_CURRENT_changed':False,'pdf_text_checks':checks},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'output':str(OUT),'rows':len(rows),'preserved':len(sources),'page_matches':sum(x['去空白文本一致'] for x in checks)},ensure_ascii=False))
