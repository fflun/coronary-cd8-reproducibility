"""Run the frozen single-sample VDJ command once; summarize technical overlap only."""
from pathlib import Path
import collections, csv, datetime, hashlib, json, os, subprocess, traceback

RUN = Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01")
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def write_json(name, value):
    path=RUN/"receipts"/name
    with path.open("x") as handle: json.dump(value,handle,indent=2)
def truth(value): return str(value).lower() in ("true","1")

result=dict(start=now(),status="STARTED",biological_comparisons_performed=False)
try:
    config=json.loads((RUN/"RUN_CONFIG.json").read_text())
    preflight=json.loads((RUN/"receipts/REFERENCE_PREFLIGHT.json").read_text())
    assert preflight["status"]=="PASS_REFERENCE_FORMAT_AND_PREVIOUS_SYNTHETIC_INTERFACES"
    assert not (RUN/"runs"/config["run_id"]).exists()
    assert config["resources"]==dict(localcores=8,localmem_GB=48,nested_threads=1)
    assert config["sample"]=="AZ-AT3" and config["tcr_run"]=="SRR22999300"
    assert not config["gex_rebuild_authorized"] and not config["biological_analysis_authorized"]
    for source,destination in config["fastq_filename_adapters"].items():
        src=RUN/"inputs"/source;dst=RUN/"fastqs"/destination
        assert src.is_file() and not dst.exists()
        dst.symlink_to(src)
    env=os.environ.copy()
    env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
    argv=config["vdj_argv"]
    with (RUN/"logs/vdj.stdout").open("xb") as stdout,(RUN/"logs/vdj.stderr").open("xb") as stderr:
        process=subprocess.Popen(argv,cwd=config["vdj_workdir"],env=env,
                                 stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr)
        result.update(vdj_pid=process.pid,argv=argv)
        write_json("VDJ_PROCESS_STARTED.json",dict(result,worker_pid=os.getpid()))
        returncode=process.wait()
    result["exit_code"]=returncode
    assert returncode==0,"Cell Ranger returned %s; inspect retained logs, no automatic rerun"%returncode
    outs=RUN/"runs"/config["run_id"]/"outs"
    result["outputs"]=dict((p.name,p.stat().st_size) for p in outs.iterdir() if p.is_file())
    usedref=outs/"vdj_reference"
    if usedref.exists():
        refcheck={}
        for relative in ["reference.json","fasta/regions.fa"]:
            actual=usedref/relative;source=Path(config["reference_path"])/relative
            assert actual.exists(),str(actual)
            same=hashlib.sha256(actual.read_bytes()).hexdigest()==hashlib.sha256(source.read_bytes()).hexdigest()
            assert same,"Output reference differs: "+relative
            refcheck[relative]=dict(sha256=hashlib.sha256(actual.read_bytes()).hexdigest(),matches_input=same)
        result["output_reference_verification"]=refcheck
    else:
        result["output_reference_verification"]="No vdj_reference output directory in this software output; frozen argv and preflight receipt retain reference identity"
    tabledir=RUN/"tables";tabledir.mkdir(exist_ok=False)
    bridge=list(csv.DictReader((RUN/"inputs/AZ_AT3_RNA_COLUMN_BRIDGE.csv").open()))
    rna={row["raw_10x_barcode"] for row in bridge}
    assert len(bridge)==len(rna)==6030
    filtered=list(csv.DictReader((outs/"filtered_contig_annotations.csv").open()))
    all_contigs=list(csv.DictReader((outs/"all_contig_annotations.csv").open()))
    filtered_barcodes={r["barcode"] for r in filtered}
    all_barcodes={r["barcode"] for r in all_contigs}
    called_barcodes={r["barcode"] for r in all_contigs if truth(r.get("is_cell",""))}
    productive=collections.defaultdict(set)
    contigs=collections.Counter()
    for row in filtered:
        contigs[row["barcode"]]+=1
        if truth(row.get("productive","")) and truth(row.get("full_length","")):
            productive[row["barcode"]].add(row.get("chain",""))
    paired={b for b,chains in productive.items() if {"TRA","TRB"}.issubset(chains)}
    fields=list(bridge[0])+["vdj_any_contig","vdj_is_cell","vdj_filtered_contig",
                         "vdj_filtered_contig_count","vdj_productive_full_length_TRA_TRB"]
    with (tabledir/"AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv").open("x",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
        for row in bridge:
            b=row["raw_10x_barcode"]
            writer.writerow(dict(row,vdj_any_contig=b in all_barcodes,vdj_is_cell=b in called_barcodes,
                vdj_filtered_contig=b in filtered_barcodes,vdj_filtered_contig_count=contigs[b],
                vdj_productive_full_length_TRA_TRB=b in paired))
    overlap=dict(rna_author_cells=len(rna),all_contig_barcodes=len(all_barcodes),
        vdj_is_cell_barcodes=len(called_barcodes),filtered_contig_barcodes=len(filtered_barcodes),
        productive_full_length_TRA_TRB_barcodes=len(paired),
        rna_and_any_contig=len(rna&all_barcodes),rna_and_vdj_is_cell=len(rna&called_barcodes),
        rna_and_filtered_contig=len(rna&filtered_barcodes),
        rna_and_productive_full_length_TRA_TRB=len(rna&paired),
        rna_without_filtered_contig=len(rna-filtered_barcodes),
        filtered_contig_without_rna=len(filtered_barcodes-rna),
        barcode_rule="Exact raw 10x barcode including -1; author key removes only terminal _2; AZ-AT3 only",
        denominator_note="RNA author inclusion and VDJ cell calling are different selection procedures; no matched-cell identity beyond barcode within this exact sample is inferred",
        source_all_contigs=str(outs/"all_contig_annotations.csv"),
        source_filtered_contigs=str(outs/"filtered_contig_annotations.csv"),
        software_version="5.0.1",reference_version="7.1.0",biological_inference=False)
    write_json("RNA_TCR_TECHNICAL_OVERLAP.json",overlap)
    result["overlap"]=overlap
    result["metrics"]=list(csv.DictReader((outs/"metrics_summary.csv").open()))
    hashes={}
    for p in [outs/"metrics_summary.csv",outs/"filtered_contig_annotations.csv",
              outs/"all_contig_annotations.csv",tabledir/"AZ_AT3_RNA_TCR_TECHNICAL_BRIDGE.csv"]:
        sha=hashlib.sha256()
        with p.open("rb") as handle:
            for chunk in iter(lambda:handle.read(8388608),b""):sha.update(chunk)
        hashes[str(p.relative_to(RUN))]=sha.hexdigest()
    result.update(status="VDJ_AND_TECHNICAL_OVERLAP_COMPLETE",output_sha256=hashes)
except Exception as exc:
    result.update(status="FAILED_INSPECT_BEFORE_RESTART",error=str(exc),traceback=traceback.format_exc())
finally:
    result["end"]=now()
    write_json("VDJ_WORKER_COMPLETED.json",result)
    print(json.dumps(result),flush=True)
