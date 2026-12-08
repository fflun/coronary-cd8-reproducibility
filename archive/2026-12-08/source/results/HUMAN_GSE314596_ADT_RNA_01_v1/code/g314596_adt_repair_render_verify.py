from g314596_adt_control import W,put
from g314596_adt_local_run import RS,env
from concurrent.futures import ThreadPoolExecutor
import subprocess
p=W/'code/adt_figures_reused.R';s=p.read_text(encoding='utf8');s=s.replace("z<-MASS::kde2d(x,y,n=65);contour(z,add=TRUE,drawlabels=FALSE,col='#888888',lwd=.7)","z<-tryCatch(MASS::kde2d(x,y,n=65),error=function(e){cat('CONTOUR_UNAVAILABLE',title,conditionMessage(e),'\\n');NULL});if(!is.null(z))contour(z,add=TRUE,drawlabels=FALSE,col='#888888',lwd=.7)");p.write_text(s,encoding='utf8')
# Keep the first interrupted PDF as failure evidence before retrying the rendering.
fd=W/'figures/full_cd8';(W/'failed_render').mkdir(exist_ok=True)
for q in fd.glob('*.pdf'):q.rename(W/'failed_render'/q.name)
def figures():
 for n in ['adt_figures_reused.R','adt_figures_ABCU.R']:
  with (W/'logs'/(n+'_full_cd8_retry.log')).open('xb') as h:r=subprocess.run([RS,'--vanilla',str(W/'code'/n),str(W),'full_cd8'],env=env,stdout=h,stderr=subprocess.STDOUT)
  print(n,r.returncode,flush=True);assert r.returncode==0
 return dict(stage='full_cd8_render_retry',exit=0)
def verify():
 with (W/'logs/independent_intervals_retry.log').open('xb') as h:r=subprocess.run([RS,'--vanilla',str(W/'code/adt_verify_intervals.R'),str(W)],env=env,stdout=h,stderr=subprocess.STDOUT)
 print('interval_verify',r.returncode,flush=True);return dict(stage='interval_verify',exit=r.returncode)
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=2) as ex:res=list(ex.map(lambda f:f(),[figures,verify]))
 put(W/'receipts/render_verify_recovery.json',res)
