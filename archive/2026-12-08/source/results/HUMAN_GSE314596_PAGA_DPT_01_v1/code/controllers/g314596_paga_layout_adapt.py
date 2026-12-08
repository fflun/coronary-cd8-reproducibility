from g314596_paga_control import W
import ast
s=(W/'code/old_layout_closeout.py').read_text(encoding='utf8')
s=s.replace("ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1';A=RUN/'remote/analysis';OUT=RUN/'layout_v2'","import sys\nRUN=Path(sys.argv[1]);A=RUN/'remote/analysis';OUT=RUN/'layout_v2'\nCFG=json.loads((RUN/'inputs/config.json').read_text());STATES=CFG['state_ids']")
s=s.replace("'#888888']","'#888888','#DDAA33','#44AA99','#882255','#999933']")
s=s.replace('all2698_dpt.csv','all13330_dpt.csv').replace('GSE253903','GSE314596')
s=s.replace('np.repeat(int(n),count)','np.repeat(STATES.index(n),count)').replace('vmax=6.5','vmax=len(STATES)-.5')
s=s.replace('assert len(where)==len(entries)==len(new.pages)==60','assert len(where)==len(entries)==len(new.pages) and len(entries)>0')
s=s.replace('assert len(PdfReader(dest).pages)==len(original.pages)==170','assert len(PdfReader(dest).pages)==len(original.pages)')
s=s.replace('pages=170,replaced_layout_pages=60','pages=len(original.pages),replaced_layout_pages=len(entries)').replace('return dict(k=k,root=r,pages=170)','return dict(k=k,root=r,pages=len(original.pages))')
ast.parse(s);(W/'code/layout_v2.py').write_text(s,encoding='utf8')
print('LAYOUT_ONLY_ADAPTED')
