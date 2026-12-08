"""Toy-only repair: overdispersed synthetic counts replace degenerate Poisson toy."""
import json,sys,hashlib
from pathlib import Path
ROOT=Path(sys.argv[1]);OUT=Path.cwd();src=ROOT/'prepare/HUMAN_GSE253903_prepare.py';text=src.read_text()
prefix=text[:text.index("meta=json.loads")];exec(compile(prefix,str(src),'exec'))
py=str(ROOT/'private_env/bin/python')
tail=text[text.index("code=r'''import json"):text.index("(OUT/'receipt.json').write_text")]
old='rng=np.random.RandomState(20260919);x=rng.poisson(.15,(400,1200));x[:200,:100]+=rng.poisson(2,(200,100));x[200:,100:200]+=rng.poisson(2,(200,100))'
new='rng=np.random.RandomState(20260919);rates=rng.gamma(.7,2,1200);x=rng.poisson(rates[None,:]*rng.lognormal(0,.9,(400,1200)));x[:200,:100]+=rng.poisson(3,(200,100));x[200:,100:200]+=rng.poisson(3,(200,100))'
assert old in tail;tail=tail.replace(old,new)
exec(compile(tail,str(src)+'::toy_repair','exec'))
(OUT/'receipt.json').write_text(json.dumps(dict(status='ENVIRONMENT_PASS',synthetic_only=True,expression_read=False,python=py,repair='Synthetic Poisson toy had zero selected variable genes. Overdispersed synthetic input tests unchanged Scrublet API; no scientific parameter changes.',source_sha256=hashlib.sha256(src.read_bytes()).hexdigest()),indent=2))
