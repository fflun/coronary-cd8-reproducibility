
import sys,tarfile,hashlib,json,os,datetime
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01')
expected={x['file']:x for x in [{'file': 'GSE222318_Raw_gene_counts_matrix.csv.gz', 'bytes': 257796927, 'md5_actual': '8f0148c431f52b0c8d558b9330bc0ff5', 'md5_publisher': None, 'sha256': 'f0175f017c9d665889caddbf39afa9d29559025ab5c55818d5959b08178d7776', 'gzip_crc': 'PASS', 'source_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222318/suppl/GSE222318_Raw_gene_counts_matrix.csv.gz'}, {'file': 'SRR22999300_2.fastq.gz', 'bytes': 1897639299, 'md5_actual': 'da7b8bbf50c1b29b4fa0755a6971d1f2', 'md5_publisher': 'da7b8bbf50c1b29b4fa0755a6971d1f2', 'sha256': '98c48dad64bb489137abd67d6fbd404059d71608ddddbface47d97718899e232', 'gzip_crc': 'PASS', 'source_url': 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR229/000/SRR22999300/SRR22999300_2.fastq.gz'}, {'file': 'SRR22999300_1.fastq.gz', 'bytes': 1973258398, 'md5_actual': '04123b5fb109ad7ce67e9cff147b61b1', 'md5_publisher': '04123b5fb109ad7ce67e9cff147b61b1', 'sha256': 'a24b37c04e281b656a3f6c839106b497f03348a3340642c0223eab03be8a249a', 'gzip_crc': 'PASS', 'source_url': 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR229/000/SRR22999300/SRR22999300_1.fastq.gz'}, {'file': 'refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz', 'bytes': 3370702, 'md5_actual': '65b5b033723b07fc1bb5375e5645761c', 'sha256': '69270be9a8765336888c1a3f4e4718a5b491b4cd91d123592d3ce810549d409a'}, {'file': 'AZ_AT3_RNA_COLUMN_BRIDGE.csv', 'bytes': 479421, 'md5_actual': 'f709f0d681917634e55cdd0d0f7f7acf', 'sha256': 'e7fb35c78085e7b888254f4e5b513a99a3c617c0a4d59691ae52c9bfe70d09a4'}]}
assert not (root/'runs/AZ_AT3_CR501_REF710').exists()
assert not (root/'receipts/INPUT_TRANSFER_COMPLETE.json').exists()
for name in expected:
 assert not (root/'inputs'/name).exists()
 assert not (root/'inputs'/(name+'.transfer.partial')).exists()
results=[]
with tarfile.open(fileobj=sys.stdin.buffer,mode='r|') as tf:
 for member in tf:
  assert member.isfile() and member.name in expected
  assert member.name not in [x['file'] for x in results]
  exp=expected[member.name];assert member.size==exp['bytes']
  dst=root/'inputs'/(member.name+'.transfer.partial')
  md5=hashlib.md5();sha=hashlib.sha256();n=0
  with tf.extractfile(member) as inp,dst.open('xb') as out:
   while True:
    b=inp.read(8388608)
    if not b:break
    out.write(b);md5.update(b);sha.update(b);n+=len(b)
   out.flush();os.fsync(out.fileno())
  receipt=dict(file=member.name,bytes=n,md5=md5.hexdigest(),sha256=sha.hexdigest())
  receipt['pass']=n==exp['bytes'] and receipt['md5']==exp['md5_actual'] and receipt['sha256']==exp['sha256']
  (root/'receipts'/(member.name+'.TRANSFER.json')).write_text(json.dumps(receipt,indent=2))
  print(json.dumps(receipt),flush=True)
  assert receipt['pass']
  dst.rename(root/'inputs'/member.name);results.append(receipt)
assert len(results)==len(expected)
receipt=dict(status='PASS',time=datetime.datetime.utcnow().isoformat()+'Z',files=results)
(root/'receipts/INPUT_TRANSFER_COMPLETE.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt),flush=True)
