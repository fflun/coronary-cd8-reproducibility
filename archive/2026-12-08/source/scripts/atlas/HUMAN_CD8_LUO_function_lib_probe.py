import subprocess,json,socket
assert socket.gethostname()=='staru06-server'
p=subprocess.run(['find','/home/data/t130627','-maxdepth','11','-type','d','(','-name','clusterProfiler','-o','-name','org.Hs.eg.db','-o','-name','AnnotationDbi','-o','-name','GO.db',')'],capture_output=True,text=True,timeout=45)
print(json.dumps({'exit':p.returncode,'paths':p.stdout.splitlines(),'stderr':p.stderr[:2000]}))
