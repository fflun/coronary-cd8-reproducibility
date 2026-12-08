"""Register the completed plan; preserve scientific inputs and admin history."""
from pathlib import Path
import hashlib,json
import pypdfium2 as pdf
from zipfile import ZipFile
from lxml import etree

ROOT=Path(__file__).resolve().parents[1]
REP=ROOT/'reports/C2独立疾病验证_生信项目书_20261208_v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
qa=json.loads((REP/'交付核验.json').read_text(encoding='utf-8'))
assert all(sha(ROOT/p)==h for p,h in qa['source_sha256'].items())
docx=REP/qa['document'];assert sha(docx)==qa['document_sha256']
d=pdf.PdfDocument(REP/'_render/项目书_排版核验.pdf')
assert len(d)==9
page_text=[p.get_textpage().get_text_range() for p in d]
assert all(len(t)>500 for t in page_text)
assert '一页概览' in page_text[0]
with ZipFile(docx) as z:
    x=etree.fromstring(z.read('word/document.xml'))
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    assert len(x.findall('.//w:hyperlink',ns))==18
entry='''## 2026-12-08 C2独立疾病验证：后续生信项目书完成，新增队列尚未启动

最新授权：用户要求继续挖掘生信，并为下一阶段编写项目书。本轮已完成9页Word、一页通俗概览及完整Markdown，逐页渲染检查通过。

已验证：复用当前完整C2、患者级CD127主结果、六组Memory刺激参考方向核验、颈动脉外部表型及空间候选资料；未改旧科学输入、细胞名单、正式注释、结果图或PPT。原六组是发现后的验证假说来源，不回写发现阶段原预设。

计划：先做一次限定范围的独立疾病RNA队列资格筛选，确定一个优先队列；随后身份与患者资格冻结、患者pseudobulk/固定六组程序验证，以及同患者C2−GZMK的RNA解释性对照。优先问题匹配的独立血管/心衰队列，GSE289422作为CAD PBMC延伸候选；GSE217494不当作已认证独立重复。新队列按项目规则另行建立明确执行任务。本轮未下载新队列表达矩阵、未运行新疾病分析。

待验证：新队列供体独立性、C2覆盖、合适疾病设计及外部结果。患者RNA资格10/20细胞等为项目书中的拟议适配，需结合选定队列在新结果前锁定，不冒充已实施标准。原C2a/C2b、空间候选与正式C2不互换。

[一页概览](reports/C2独立疾病验证_生信项目书_20261208_v1/00_先看这一页.md) · [完整项目书](reports/C2独立疾病验证_生信项目书_20261208_v1/01_后续生信项目书.md) · [Word](reports/C2独立疾病验证_生信项目书_20261208_v1/C2独立疾病验证_后续生信项目书.docx)

'''
snapshot=REP/'administrative_before';snapshot.mkdir(exist_ok=True)
admin=[]
for name in ('PROJECT_CURRENT.md','STATUS.md'):
    p=ROOT/name; raw=p.read_bytes()
    if entry.splitlines()[0].encode() in raw:
        continue
    snap=snapshot/name
    assert not snap.exists(),str(snap)
    snap.write_bytes(raw)
    if name=='PROJECT_CURRENT.md':
        bom=b'\xef\xbb\xbf' if raw.startswith(b'\xef\xbb\xbf') else b''
        updated=bom+entry.encode('utf-8')+raw[len(bom):]
    else:updated=raw+b'\n\n'+entry.encode('utf-8')
    tmp=p.with_name(p.name+'.c2plan.tmp');tmp.write_bytes(updated);tmp.replace(p)
    admin.append({'path':name,'before_sha256':sha(snap),'after_sha256':sha(p),'change':'Plan registration only; history retained'})
qa.update({
    'status':'PASS_PLAN_DELIVERED','visual_review':'All 9 final pages inspected: no blank page, clipping, overlap or missing Chinese glyphs.',
    'render_pages':9,'render_pdf_sha256':sha(REP/'_render/项目书_排版核验.pdf'),
    'renderer':'Native Microsoft Word read-only PDF export; bundled pypdfium2 page images',
    'administrative_changes':admin,'all_source_hashes_unchanged':True,
    'files':{name:sha(REP/name) for name in ['00_先看这一页.md','01_后续生信项目书.md',qa['document']]},
    'technical_fix':'Replaced separate page-break paragraphs with next-heading pageBreakBefore to remove one blank appendix page.',
    'new_science_started':False
})
(REP/'交付核验.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'status':qa['status'],'pages':9,'source_files_preserved':len(qa['source_sha256']),'admin_records':len(admin),'new_cohort_analysis':False},ensure_ascii=False))
