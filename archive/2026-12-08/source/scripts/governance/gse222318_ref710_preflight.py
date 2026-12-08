from pathlib import Path
import os,json,hashlib,tarfile,subprocess,datetime,shutil
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1")
run=root/"run_ref710_01"
c=json.loads((run/"RUN_CONFIG.json").read_text())
assert (run/"receipts/INPUT_TRANSFER_COMPLETE.json").exists()
assert not (run/"runs"/c["run_id"]).exists()
ps=subprocess.run(["ps","-u",str(os.getuid()),"-o","pid=,comm=,args="],capture_output=True,text=True,timeout=8)
hits=[]
for line in ps.stdout.splitlines():
 fields=line.strip().split(None,2)
 if len(fields)==3 and any(x in fields[1].lower() for x in ["cellranger","mrp","vdj_asm"]) and str(root) in fields[2]:hits.append(line)
assert not hits,hits
ref=Path(c["reference_path"])
assert not ref.exists(),"Existing reference: inspect without overwrite"
a=run/"inputs/refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz"
assert hashlib.md5(a.read_bytes()).hexdigest()==c["expected_reference_md5"]
with tarfile.open(a,"r:gz") as tf:
 members=tf.getmembers()
 for m in members:
  assert not m.name.startswith("/") and ".." not in Path(m.name).parts
  assert not m.issym() and not m.islnk() and (m.isfile() or m.isdir())
  target=(run/"reference"/m.name).resolve()
  assert str(target).startswith(str((run/"reference").resolve())+"/")
 tf.extractall(run/"reference")
assert (ref/"reference.json").exists()
pre=run/"preflight";pre.mkdir(exist_ok=False)
checker=pre/"reference_format_check.py";checker.write_text('"""Prepared, not executed: run with the installed Cell Ranger 5.0.1 Python.\n\nReads only the explicitly supplied candidate reference. This checks Python\nreference parsing and primer preflight, not Rust assembly or output equivalence.\nUsage: python gse222318_reference_format_check.py REFERENCE_DIR NEW_RECEIPT_JSON\n"""\nfrom __future__ import print_function\nimport collections\nimport hashlib\nimport json\nimport os\nimport sys\nimport cellranger.vdj.reference as reference\nimport cellranger.vdj.preflight as preflight\n\nassert len(sys.argv) == 3\nref = os.path.realpath(sys.argv[1])\noutput = os.path.realpath(sys.argv[2])\nassert not os.path.exists(output), "Preserve previous receipts"\nmeta_path = os.path.join(ref, "reference.json")\nwith open(meta_path) as handle:\n    metadata = json.load(handle)\nassert str(metadata.get("version")) in ("7.1", "7.1.0"), "Inspect unexpected version; do not relabel"\npreflight.check_refdata(ref, False)\nfeatures = list(reference.get_vdj_feature_iter(ref))\nassert features and len(set(f.feature_id for f in features)) == len(features)\nassert all(f.sequence for f in features)\npreflight.check_inner_enrichment_primers(None, ref)\npreflight.check_chain("TR")\nhashes = {}\nfor relative in ("reference.json", "fasta/regions.fa"):\n    digest = hashlib.sha256()\n    with open(os.path.join(ref, relative), "rb") as handle:\n        while True:\n            chunk = handle.read(1048576)\n            if not chunk:\n                break\n            digest.update(chunk)\n    hashes[relative] = digest.hexdigest()\nresult = dict(\n    status="PYTHON_REFERENCE_FORMAT_AND_PRIMER_CHECK_PASS",\n    reference_path=ref,\n    metadata=metadata,\n    sha256=hashes,\n    features=len(features),\n    chains=dict(collections.Counter(f.chain for f in features)),\n    regions=dict(collections.Counter(f.region_type for f in features)),\n    full_vdj_pipeline_tested=False,\n    rust_assembler_tested=False,\n    real_research_reads=0,\n    equivalence_to_reference_5_0_0_tested=False,\n)\n# Python 2.7-compatible exclusive creation.\nfd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)\nwith os.fdopen(fd, "w") as handle:\n    json.dump(result, handle, indent=2, sort_keys=True)\nprint(json.dumps(result, sort_keys=True))\n')
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
install=Path(c["software_executable"]).parent
argv=["bash","--noprofile","--norc","-c",'source "$1"; python "$2" "$3" "$4"',"preflight",str(install/"sourceme.bash"),str(checker),str(ref),str(pre/"REFERENCE_FORMAT_PASS.json")]
p=subprocess.run(argv,capture_output=True,text=True,timeout=30,env=env)
(pre/"reference_format.stdout").write_text(p.stdout);(pre/"reference_format.stderr").write_text(p.stderr)
previous=json.loads((root/"run01/software/preflight/INSTALL_RECEIPT.json").read_text())
r=dict(time=datetime.datetime.utcnow().isoformat()+"Z",exit_code=p.returncode,reference_preflight_stdout=p.stdout,reference_preflight_stderr=p.stderr,previous_synthetic_interfaces=previous.get("synthetic"),loadavg=os.getloadavg(),cpu_count=os.cpu_count(),memory_info=Path("/proc/meminfo").read_text().splitlines()[:4],disk_free_bytes=shutil.disk_usage(run).free,existing_task_processes=hits,software=c["software_executable"],config=c)
r["status"]="PASS_REFERENCE_FORMAT_AND_PREVIOUS_SYNTHETIC_INTERFACES" if p.returncode==0 and previous.get("synthetic",{}).get("status")=="PASS" else "FAILED"
r["full_vdj_pipeline_compatibility"]="TO_BE_TESTED_BY_AUTHORIZED_PILOT"
(run/"receipts/REFERENCE_PREFLIGHT.json").write_text(json.dumps(r,indent=2))
print(json.dumps(r))
