from pathlib import Path
import hashlib,json,re,zipfile,xml.etree.ElementTree as E
from pypdf import PdfReader
root=Path('C:/Users/CYZ20/Documents/单细胞测序/reports/导师汇报_20261021_v1')
work=root/'制作_20261021'; out=root/'成品_20261021'
deck=out/'单细胞科研全流程汇报_20261021_放映版.pptx'
sha=lambda b:hashlib.sha256(b).hexdigest()
inputs=json.loads((work/'input_snapshot.json').read_text('utf-8-sig'))
for row in inputs:row['unchanged']=sha((root/row['file']).read_bytes())==row['sha256']
figs=json.loads((work/'figure_source_hashes.json').read_text('utf-8-sig'))
with zipfile.ZipFile(deck) as z:
    slidefiles=[n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+.xml',n)]
    notesfiles=[n for n in z.namelist() if re.fullmatch(r'ppt/notesSlides/notesSlide\d+.xml',n)]
    texts=lambda n:'\n'.join(E.fromstring(z.read(n)).itertext())
    notes='\n'.join(texts(n) for n in notesfiles)
    mediahashes={sha(z.read(n)) for n in z.namelist() if n.startswith('ppt/media/')}
    native_tables=sum(z.read(n).count(b'<a:tbl>') for n in slidefiles)
    for f in figs:f['source_unchanged']=sha(Path(f['path']).read_bytes())==f['sha256'];f['embedded_exact']=f['sha256'] in mediahashes
    with zipfile.ZipFile(out/'单细胞科研全流程汇报_20261021_v1.pptx') as old:
        unchanged_main=all(list(E.fromstring(z.read(f'ppt/slides/slide{i}.xml')).itertext())==list(E.fromstring(old.read(f'ppt/slides/slide{i}.xml')).itertext()) for i in range(1,19))
qids=[f'Q{i:02}' for i in range(1,43)]
guide=(out/'讲稿_方法与42问备答.html').read_text('utf-8')
receipt=json.loads((work/'finalizer_receipt_final.json').read_text('utf-8-sig'))
result={'slides':len(slidefiles),'notes':len(notesfiles),'native_tables':native_tables,'pdf_pages':len(PdfReader(out/'单细胞科研全流程汇报_20261021_放映版.pdf').pages),'inputs':inputs,'figures':figs,'q_in_notes':{q:q in notes for q in qids},'q_in_guide':{q:q in guide for q in qids},'main_slides_unchanged_from_reviewed_v1':unchanged_main,'native_png_count':len(list((work/'powerpoint_render_final').glob('slide_*.png'))),'layout_findings':receipt['presentationLayout']['finding_count'],'layout_warnings':receipt['presentationLayout']['warning_count'],'pptx_hash_matches_finalizer':sha(deck.read_bytes())==receipt['finalSha256'],'science_rerun':False}
assert result['slides']==result['notes']==result['pdf_pages']==result['native_png_count']==45
assert all(x['unchanged'] for x in inputs)
assert all(x['source_unchanged'] and x['embedded_exact'] for x in figs)
assert all(result['q_in_guide'].values())
assert result['layout_findings']==result['layout_warnings']==0
assert result['pptx_hash_matches_finalizer']
(work/'delivery_qa.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['inputs','figures','q_in_notes','q_in_guide']},ensure_ascii=False))
print('Questions missing from notes:',[q for q,v in result['q_in_notes'].items() if not v])
assert unchanged_main
assert all(result['q_in_notes'].values())
