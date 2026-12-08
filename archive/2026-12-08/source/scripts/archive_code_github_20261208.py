"""Create a source-only GitHub backup without changing scientific source files.

This tool inventories text source, strips notebook outputs in the export only,
and reports suspicious credential literals by location (never by value).
"""
from pathlib import Path
import os, re, json, csv, hashlib, argparse, collections, base64, ast

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'staging/github_code_backup_20261208_v1'
REPO=WORK/'repository'
DEST=REPO/'archive/2026-12-08'
REPORT=ROOT/'reports/GitHub代码归档_20261208_v1'
EXT={'.py','.r','.rmd','.qmd','.ipynb','.ps1','.sh','.bash','.cmd','.bat',
     '.mjs','.cjs','.js','.ts','.tsx','.jsx','.vue','.css','.scss','.sql','.patch'}
TOPS={'scripts','config','tools','exploratory','audit','reports','references','results'}
SKIP={'.git','.venv','venv','node_modules','__pycache__','private_packages','site-packages',
      'library','staging','tmp','weichatdata','renv','work','r_libs','r_lib','rlib',
      'rlibs','r_library','packages','vendor','packrat','python_packages','r_packages',
      'local_site','private_plot_packages','python_lib','r-library','pyarrow'}
EMBEDDED=re.compile(r'(?<![A-Za-z0-9+/=])[A-Za-z0-9+/]{1024,}={0,2}(?![A-Za-z0-9+/=])')
SAFE_SOURCE_HASHES=set()
SUPPORT_NAMES={'requirements.txt','pyproject.toml','package.json','package-lock.json',
 'renv.lock','environment.yml','environment.yaml','environment_versions.json',
 'run_config.json','plan.json','config.json','description','namespace','citation'}
RULES={
 'github_token':re.compile(r'\b(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,})\b'),
 'provider_token':re.compile(r'\bsk-(?:proj-|ant-)?[A-Za-z0-9_-]{25,}\b'),
 'private_key':re.compile(r'-----BEGIN (?:OPENSSH |RSA |EC |DSA )?PRIVATE KEY-----[\s\S]*?-----END (?:OPENSSH |RSA |EC |DSA )?PRIVATE KEY-----'),
 'credential_url':re.compile(r'(?i)https?://[^\s/@:]+:[^\s/@]{4,}@'),
 'literal_secret':re.compile(r'''(?im)(?:["']?(?:password|passwd|pwd|api[_-]?key|access[_-]?token|auth[_-]?token|secret[_-]?key|client[_-]?secret|bearer[_-]?token)["']?\s*[:=]\s*)(["'])([^"'\r\n]{6,})\1'''),
}
PLACEHOLDER=re.compile(r'(?i)(example|placeholder|redacted|your[_ -]|changeme|dummy|synthetic|test[_ -]|mock|<|\$\{|os\.environ|password|api_key|api-key|\.get\(|needs?|none|token)')
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def selected():
 for top in sorted(TOPS):
  for base,dirs,files in os.walk(ROOT/top):
   dirs[:]=sorted(d for d in dirs if d.lower() not in SKIP and not d.lower().startswith(('renv_library','private_r_','private_py_')))
   for name in sorted(files):
    p=Path(base)/name
    if p.is_symlink():continue
    if p.suffix.lower() in EXT or name.lower() in SUPPORT_NAMES or name.lower().startswith(('license','licence','copying')) or (top in {'scripts','config'} and p.suffix.lower() in {'.json','.yaml','.yml','.toml','.md','.txt'}):
     if name.lower().startswith(('.env','id_rsa','id_ed25519')):continue
     if name.lower().endswith(('.log','.log.txt')):continue
     yield p
def export_bytes(p,b):
 if p.suffix.lower()!='.ipynb':
  changes=[]
  # Generated remote launchers may carry encoded tables or binaries. Keep the
  # launcher logic, but remove opaque payloads from this source-only export.
  t=b.decode('utf-8-sig')
  def strip_payload(m):
   try:decoded=base64.b64decode(m.group(0),validate=True)
   except Exception:return m.group(0)
   if sha(decoded) in SAFE_SOURCE_HASHES:return m.group(0)
   changes.append('embedded_base64_payload_omitted:'+sha(decoded))
   return 'LOCAL_PAYLOAD_OMITTED_RESTORE_FROM_ORIGINAL'
  t=EMBEDDED.sub(strip_payload,t)
  if changes:
   return t.encode('utf-8'),changes
  return b,[]
 j=json.loads(b.decode('utf-8-sig'));changes=['notebook_outputs_and_nonessential_metadata_removed']
 for cell in j.get('cells',[]):
  if cell.get('cell_type')=='code':cell['outputs']=[];cell['execution_count']=None
  cell['metadata']={}
  cell.pop('attachments',None)
 j['metadata']={k:v for k,v in j.get('metadata',{}).items() if k in {'kernelspec','language_info'}}
 return (json.dumps(j,ensure_ascii=False,indent=1)+'\n').encode('utf-8'),changes
def findings(b):
 try:t=b.decode('utf-8-sig')
 except UnicodeDecodeError:return [{'rule':'non_utf8_review','line':0}]
 out=[]
 for rule,pat in RULES.items():
  for m in pat.finditer(t):
   value=m.group(2) if rule=='literal_secret' else m.group(0)
   if rule=='literal_secret' and (PLACEHOLDER.search(value) or not any(c.isalnum() for c in value)):continue
   out.append({'rule':rule,'line':t.count('\n',0,m.start())+1,'length':len(value)})
 return out
def main():
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['inventory','build']);args=ap.parse_args()
 paths=list(selected())
 for p in paths:
  if p.suffix.lower() in EXT- {'.ipynb'}:
   b=p.read_bytes()
   try:t=b.decode('utf-8-sig')
   except UnicodeDecodeError:continue
   if not EMBEDDED.search(t) and not findings(b):SAFE_SOURCE_HASHES.add(sha(b))
 rows=[];flags=[];errors=[];counts=collections.Counter();size=0
 approved=json.loads((REPORT/'review_decisions.json').read_text(encoding='utf-8')) if args.mode=='build' else {}
 for p in paths:
  rel=p.relative_to(ROOT).as_posix();b=p.read_bytes()
  try:out,changes=export_bytes(p,b)
  except Exception as e:errors.append({'path':rel,'reason':type(e).__name__});continue
  ff=findings(out)
  row={'source_path':rel,'source_bytes':len(b),'source_sha256':sha(b),'export_bytes':len(out),'export_sha256':sha(out),'transformations':';'.join(changes),'credential_review_flags':len(ff)}
  rows.append(row);counts[p.parts[len(ROOT.parts)]]+=1;size+=len(out)
  flags.extend(dict(path=rel,**f) for f in ff)
  if args.mode=='build':
   action=approved.get(rel,'copy' if not ff else 'hold')
   if action=='hold':row['status']='HELD_LOCAL_SECURITY_REVIEW';continue
   if action=='redact':
    t=out.decode('utf-8-sig')
    for rule,pat in RULES.items():
     if rule=='literal_secret':
      t=pat.sub(lambda m:m.group(0) if PLACEHOLDER.search(m.group(2)) else m.group(0)[:m.start(2)-m.start()]+'REDACTED_CONFIGURE_LOCALLY'+m.group(0)[m.end(2)-m.start():],t)
     else:t=pat.sub('REDACTED_CONFIGURE_LOCALLY',t)
    out=t.encode('utf-8');row['transformations']+=';credential_literals_redacted_export_only';row['export_bytes']=len(out);row['export_sha256']=sha(out)
   target=DEST/'source'/rel;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(out);row['status']='EXPORTED'
 dump(REPORT/'inventory_summary.json',{'files':len(rows),'export_bytes':size,'by_root':dict(counts),'security_flags':len(flags),'flagged_files':len(set(f['path'] for f in flags)),'errors':errors,'mode':args.mode})
 dump(REPORT/'security_locations_only.json',flags)
 dump(REPORT/'source_inventory.json',rows)
 if args.mode=='build':
  prov=DEST/'provenance';prov.mkdir(parents=True,exist_ok=True)
  with (prov/'source_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 print(json.dumps({'files':len(rows),'MB':round(size/1e6,2),'flagged_files':len(set(f['path'] for f in flags)),'flags':len(flags),'errors':errors,'by_root':dict(counts)},ensure_ascii=False))
if __name__=='__main__':main()
