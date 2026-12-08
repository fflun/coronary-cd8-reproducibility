from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import os,html,shutil,json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[2];out=root/'reports/发表论文原图与本项目CD8并排_20261104_v1';a=out/'assets'
def local(pattern):return next(root.glob(pattern))
def copy(src,name):shutil.copyfile(src,a/name);return a/name
copy(local('reports/其他AI交接*/证据/**/图16_ATVB2023_图4.jpg'),'sun.jpg')
copy(local('reports/罗仁飞论文_全文精读*/assets/fig_3_18.png'),'luo.png')
# Rectangles refer to the full publisher figure and preserve the complete point cloud.
items=[
 ('dep','Depuydt 等 · Fig. 3a','Nature Cardiovascular Research · 2023','人颈动脉斑块＋配对外周血 · CD8','同层级','dep.png',(0,0,.292,.345),'右上与顶部有辨认度高的小群。下方多个颜色区域沿弧形主体相接。和我们的图一样，外围比中心更容易划界；论文中央的几个区域轮廓更明显。','https://www.nature.com/articles/s44161-022-00208-4/figures/3'),
 ('luo','罗仁飞 · 图 3.18A 中','学位论文 · 单列对照','人冠脉周围脂肪组织 · CD8','同层级','luo.png',(.337,.005,.643,.29),'中间五个计算簇中，上方大块和下方突出部分较好辨认，连接处仍有点。右侧归纳为三种状态。我们中央并列显示的细簇更多。',''),
 ('fan','Fan 等 · Fig. 2c 左','Cell Research · 2024','人斑块＋外周血 · 全 T 细胞，40,985 个','较宽层级','fan2.jpg',(.551,.163,.802,.358),'左边可见分支，多个颜色在中央会合，右侧也有相邻色块。这一面板同时含 CD4 和 CD8，并未形成每种颜色各一座岛。','https://www.nature.com/articles/s41422-024-00945-0/figures/2'),
 ('sun','Sun 等 · Fig. 4A','ATVB · 2023','以小鼠血管模型为主 · T/NK','较宽层级','sun.jpg',(0,0,.299,.142),'几个块之间的白隙比我们大，在这组对照中视觉差别明显。图例包含 CD4、CD8 和 NK 等群，物种和分群范围都不同。','https://pubmed.ncbi.nlm.nih.gov/37589134/'),
 ('immune','Barcia Durán 等 · Fig. 1b','Nature Cardiovascular Research · 2024','人颈动脉斑块 · CD45⁺ 免疫细胞，69,442 个','大类图','immune.png',(.34,0,.65,.18),'能看到明显分离的小岛，也能看到上方多种 T 细胞颜色相接。适合看大类之间的距离，与 CD8 内部的边界属于不同层级。','https://www.nature.com/articles/s44161-024-00563-4/figures/1')]
for key,_,__,___,____,fn,rect,*rest in items:
 im=Image.open(a/fn);w,h=im.size;im.crop(tuple(round(q*t) for q,t in zip(rect,(w,h,w,h)))).convert('RGB').save(a/(key+'_panel.png'))
d=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv').set_index('barcode')
m=pd.read_csv(root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv').set_index('barcode').loc[d.index]
assert len(d)==15681 and d.index.is_unique
uv=d.iloc[:,1:3].to_numpy(); cl=m.new_cluster.str.removeprefix('LUO_V1_').to_numpy();order=np.random.default_rng(20260827).permutation(len(d))
fig,ax=plt.subplots(figsize=(4.9,4.2));pal=plt.get_cmap('tab20').colors;ax.scatter(*uv[order].T,c=[pal[int(k[1:])] for k in cl[order]],s=2.6,alpha=.73,linewidths=0)
for k in np.unique(cl):
 p=np.median(uv[cl==k],axis=0);ax.text(*p,k,fontsize=7,ha='center',bbox=dict(facecolor='white',alpha=.72,linewidth=0,pad=.4))
ax.set_aspect('equal');ax.axis('off');fig.tight_layout(pad=.15);fig.savefig(a/'our.png',dpi=185);plt.close(fig)
font='C:/Windows/Fonts/msyh.ttc';bold='C:/Windows/Fonts/msyhbd.ttc'
def fo(sz,b=False):return ImageFont.truetype(bold if b else font,sz)
board=Image.new('RGB',(1692,1050),'#f1f4f6');pen=ImageDraw.Draw(board);pen.text((32,17),'我们的 CD8 图与发表原图',font=fo(35,True),fill='#163249')
pen.text((32,74),'上排为人 CD8 内部对照。下排逐步扩大细胞范围。每幅图保留自己的配色和比例。',font=fo(23),fill='#405d69')
cards=[('我们的基线 · 13 个原簇','五个人血管队列 · 15,681 个 CD8','our.png')]+[(x[1],x[2],x[0]+'_panel.png') for x in items]
for i,(title,sub,fn) in enumerate(cards):
 x=22+(i%3)*552;y=120+(i//3)*450
 pen.rounded_rectangle((x,y,x+540,y+435),radius=12,fill='white')
 pen.text((x+17,y+10),title,font=fo(25,True),fill='#15374b');pen.text((x+17,y+48),sub,font=fo(18),fill='#49616d')
 im=Image.open(a/fn).convert('RGB');im.thumbnail((504,341),Image.Resampling.LANCZOS) if im.width>504 or im.height>341 else None
 scale=min(504/im.width,341/im.height);im=im.resize((round(im.width*scale),round(im.height*scale)),Image.Resampling.LANCZOS)
 board.paste(im,(x+(540-im.width)//2,y+84+(341-im.height)//2))
board.save(out/'01_六图总览.png')
opts=''.join(f'<option value="p{i}">{html.escape(it[1])} ｜ {it[4]}</option>' for i,it in enumerate(items))
panels=''
for i,(key,title,journal,scope,kind,fn,rect,note,url) in enumerate(items):
 source=f'<a href="{url}" target="_blank">论文出处 ↗</a>' if url else ''
 panels+=f'<article id="p{i}" class="ref" {"hidden" if i else ""}><small>{journal} ｜ {kind}</small><h2>{title}</h2><p>{scope}</p><a href="assets/{key}_panel.png"><img src="assets/{key}_panel.png"></a><details><summary>看图提示</summary><p>{note}</p></details><footer><a href="assets/{fn}" target="_blank">完整原图 ↗</a>　{source}</footer></article>'
page=out/'00_并排看原图.html'
page.write_text(f"""<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CD8 聚类原图对照</title><style>*{{box-sizing:border-box}}body{{margin:auto;max-width:1240px;padding:3vw;color:#173649;background:#f2f5f6;font:17px/1.55 system-ui}}h1,h2,p{{margin:.35em 0}}header{{margin-bottom:1.3em}}main{{display:grid;grid-template-columns:1fr 1fr;gap:16px}}article{{padding:18px;background:white;border-radius:14px}}article img{{width:100%;height:365px;object-fit:contain}}small,footer{{color:#526974}}a{{color:#176482}}select{{font:inherit;padding:.35em}}summary{{cursor:pointer}}footer{{margin-top:.8em}}@media(max-width:650px){{main{{grid-template-columns:1fr}}article img{{height:260px}}}}</style><header><h1>我的 CD8 聚类，和论文差多少？</h1><p>左边固定为我们的图，右边切换论文。先看中央各颜色间是否有白隙，再看外围是否有独立小岛。点击图可放大。</p><a href="01_六图总览.png">查看六图总览 ↗</a>　 <label>选择对照　<select onchange="document.querySelectorAll('.ref').forEach(e=>e.hidden=e.id!==this.value)">{opts}</select></label></header><main><article><small>本项目 ｜ 人 CD8，五个血管队列</small><h2>我们的 H30 基线</h2><p>15,681 个细胞 · 全局 2,000 HVG · 固定 λ=1</p><a href="assets/our.png"><img src="assets/our.png"></a><details><summary>看图提示</summary><p>C8 在外围较独立，C7 在边缘聚集并与主体相接。C1/C3、C2/C5 和 C9 附近缺少清楚空隙。</p></details><footer>暂排疑似 CD4 后的既有 UMAP 坐标，按原 H30 的 C0–C12 着色。</footer></article>{panels}</main><p>各图展示真实散点。论文面板从完整原图截取，保留纵横比例。不同颜色和编号只在各自图内有意义。不同点径、细胞数和组织构成限制空隙大小的定量比较。</p></html>""",encoding='utf8')
for fn in ['our.png',*(x[0]+'_panel.png' for x in items),*(x[5] for x in items)]:Image.open(a/fn).verify()
print('OK',[(x[0],Image.open(a/(x[0]+'_panel.png')).size) for x in items])
