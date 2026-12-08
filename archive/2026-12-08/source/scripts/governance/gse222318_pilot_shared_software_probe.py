"""Read-only bounded scan of common shared software locations, not other users."""
from pathlib import Path
import os,json,shutil,subprocess,time
def run(args):
    try:
        p=subprocess.run(args,capture_output=True,text=True,timeout=8)
        return dict(args=args,exit=p.returncode,stdout=p.stdout[:5000],stderr=p.stderr[:500])
    except Exception as e:return dict(args=args,error=str(e))
top={}
for d in ["/home","/opt","/usr/local","/data","/mnt","/home/data"]:
    p=Path(d)
    if p.is_dir():
        # Public container names only; never descend into unrelated user accounts.
        try:top[d]=[x.name for x in p.iterdir() if x.is_dir() and (d!="/home/data" or any(k in x.name.lower() for k in ["soft","share","public","ref","tool","bio"]))]
        except OSError as e:top[d]=type(e).__name__
roots=[Path(x) for x in [
 "/home/software","/home/biosoft","/home/apps","/home/share","/home/shared","/home/public",
 "/home/reference","/home/references","/home/data/software","/home/data/biosoft","/home/data/public",
 "/home/data/share","/home/data/reference","/data/software","/data/biosoft","/data/reference",
 "/opt","/usr/local/bin","/usr/local/share","/usr/share/modules","/etc/modulefiles",
 "/home/data/t130627/soft","/home/data/t130627/biosoft","/home/data/t130627/ref",
 "/home/data/t130627/references"]]
hits=[];errors=[];stack=[(p,0) for p in roots if p.is_dir()];seen=set();start=time.monotonic()
while stack and len(seen)<2500 and time.monotonic()-start<20:
    p,depth=stack.pop()
    if str(p) in seen:continue
    seen.add(str(p))
    try:children=list(p.iterdir())
    except OSError as e:errors.append(dict(path=str(p),error=type(e).__name__));continue
    for c in children:
        n=c.name.lower()
        if "cellranger" in n or "refdata" in n:
            hits.append(dict(path=str(c),resolved=str(c.resolve()),is_dir=c.is_dir(),symlink=c.is_symlink()))
        if c.is_dir() and not c.is_symlink() and depth<4 and not n.startswith(".") and n not in ["node_modules","pkgs","site-packages","doc","man","include"]:
            stack.append((c,depth+1))
print(json.dumps(dict(top_level_shared_locations=top,roots_checked=[str(p) for p in roots if p.is_dir()],
 hits=hits,errors=errors,scan_truncated=bool(stack),directories_scanned=len(seen),
 modulecmd=shutil.which("modulecmd"),cellranger_login_path=run(["bash","-lc","command -v cellranger || true"]))))
