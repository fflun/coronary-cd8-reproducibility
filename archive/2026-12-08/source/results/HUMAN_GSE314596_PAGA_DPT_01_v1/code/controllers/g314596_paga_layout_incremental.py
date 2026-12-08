from pathlib import Path
import ast
W=Path('HUMAN_GSE314596_PAGA_DPT_01_v1')
s=(W/'code/layout_v2.py').read_text()
s=s.replace("OUT=RUN/'layout_v2'","OUT=RUN/'layout_v3'")
s=s.replace('native_heatmaps_layout_v2.pdf','native_heatmaps_layout_v3.pdf')
s=s.replace("o.mkdir(parents=True,exist_ok=False)","o.mkdir(parents=True,exist_ok=False)")
s=s.replace("OUT.mkdir(exist_ok=False)","OUT.mkdir(exist_ok=True)\n jobs=[tuple(map(int,x.split(':'))) for x in sys.argv[2:]] if len(sys.argv)>2 else list(itertools.product([15,30],[1,2,3]))")
s=s.replace("pool.map(render,itertools.product([15,30],[1,2,3]))","pool.map(render,jobs)")
ast.parse(s);dest=W/'code/layout_v3.py';assert not dest.exists();dest.write_text(s,encoding='utf8');print(dest)
