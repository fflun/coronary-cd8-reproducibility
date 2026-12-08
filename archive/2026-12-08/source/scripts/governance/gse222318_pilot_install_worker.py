"""Task-private official archive installation and synthetic interface checks only."""
from pathlib import Path
import datetime
import hashlib
import json
import os
import subprocess
import traceback

TASK = Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01")
SOFT = TASK / "software"
OUT = SOFT / "preflight"

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def run(name, argv, timeout=60, env=None):
    with (OUT / (name + ".stdout")).open("xb") as stdout, (OUT / (name + ".stderr")).open("xb") as stderr:
        proc = subprocess.run(argv, cwd=OUT, stdout=stdout, stderr=stderr, timeout=timeout, env=env)
    result = dict(name=name, argv=argv, exit_code=proc.returncode)
    (OUT / (name + ".json")).write_text(json.dumps(result, indent=2))
    assert proc.returncode == 0, result
    return result

result = dict(start=now(), status="RUNNING", real_research_reads=0, real_vdj_runs=0,
              reference_compatibility="NOT_TESTED_REFERENCE_UNAVAILABLE")
try:
    OUT.mkdir(exist_ok=False)
    archive = SOFT / "packages/cellranger-5.0.1.tar.gz"
    with archive.open("rb") as source:
        md5 = hashlib.file_digest(source, "md5").hexdigest()
    assert md5 == "8b9d217c160d52902ebcde8608765119"
    install = SOFT / "cellranger-5.0.1"
    assert not install.exists(), "Existing installation: inspect before re-extracting"
    result["archive_md5"] = md5
    result["commands"] = [run("extract", ["tar", "-xzf", str(archive), "-C", str(SOFT)], timeout=300)]
    executable = str(install / "cellranger")
    result["commands"].append(run("version", [executable, "--version"]))
    assert "5.0.1" in (OUT / "version.stdout").read_text()
    result["commands"].append(run("vdj_help", [executable, "vdj", "--help"]))
    help_text = (OUT / "vdj_help.stdout").read_text()
    assert all(flag in help_text for flag in ["--reference", "--fastqs", "--sample", "--localcores", "--localmem"])
    synthetic = OUT / "synthetic_interfaces.py"
    synthetic.write_text("""import gzip,json,sys
import numpy,scipy,pysam,h5py
import cellranger.vdj.preflight as preflight
import cellranger.vdj.reference
import cellranger.vdj.annotations
from cellranger.preflight import PreflightException
from tenkit.seq import get_rev_comp
preflight.check_chain('TR')
try:
    preflight.check_chain('invalid_synthetic_chain')
except PreflightException:
    pass
else:
    raise AssertionError('invalid chain accepted')
assert get_rev_comp('ACGT') == 'ACGT'
with gzip.open('synthetic.fastq.gz','wt') as f:
    f.write('@synthetic_1\\nACGTACGT\\n+\\nIIIIIIII\\n')
with pysam.FastxFile('synthetic.fastq.gz') as f:
    records=list(f)
assert len(records)==1 and records[0].sequence=='ACGTACGT'
print(json.dumps(dict(status='PASS',real_research_reads=0,full_vdj_pipeline=False,
    reference_compatibility_tested=False,python=sys.version,
    versions={m.__name__:m.__version__ for m in [numpy,scipy,pysam,h5py]},
    checks=['VDJ Python imports','TR chain validation','invalid chain rejection','reverse complement','synthetic gzip FASTQ parse'])))
""")
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    result["commands"].append(run(
        "synthetic_interfaces",
        ["bash", "--noprofile", "--norc", "-c", 'source "$1"; python "$2"', "preflight",
         str(install / "sourceme.bash"), str(synthetic)], env=env))
    result["synthetic"] = json.loads((OUT / "synthetic_interfaces.stdout").read_text().splitlines()[-1])
    result["installation_path"] = str(install)
    result["status"] = "SOFTWARE_INTERFACES_PASS_REFERENCE_COMPATIBILITY_PENDING"
except Exception as error:
    result.update(status="FAILED", error=str(error), traceback=traceback.format_exc())
finally:
    result["end"] = now()
    OUT.mkdir(exist_ok=True)
    (OUT / "INSTALL_RECEIPT.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result), flush=True)
