"""Minimal explicit Cell Ranger CSV adapter; no Cell Ranger rerun."""
from pathlib import Path
import csv, json, hashlib, sys, collections, datetime, traceback

def positive(v):return str(v).lower() in ("true","1")
def chain_info(rows):
    good=[r for r in rows if r["chain"] in ("TRA","TRB") and
          all(positive(r[k]) for k in ("is_cell","high_confidence","productive","full_length"))]
    identities=sorted(set((r["chain"],r["v_gene"],r["j_gene"],r["cdr3_nt"].upper()) for r in good))
    complete=all(all(x) for x in identities)
    a=[x for x in identities if x[0]=="TRA"];b=[x for x in identities if x[0]=="TRB"]
    eligible=complete and len(b)==1 and 1<=len(a)<=2
    canonical=json.dumps(identities,separators=(",",":"))
    clone="AZ-AT3|paired|"+hashlib.sha256(canonical.encode()).hexdigest()[:20] if eligible else ""
    beta="AZ-AT3|TRB|"+hashlib.sha256(json.dumps(b,separators=(",",":")).encode()).hexdigest()[:20] if eligible else ""
    return dict(n_distinct_TRA=len(a),n_distinct_TRB=len(b),double_alpha=len(a)==2,
                multi_beta=len(b)>1,chain_identity_complete=complete,paired_candidate=eligible,
                paired_clone_id=clone,trb_clone_id=beta,paired_identity=canonical,
                cdr3_aa=";".join(sorted(set(r["chain"]+":"+r["cdr3"] for r in good))),
                native_clonotype_ids=";".join(sorted(set(r["raw_clonotype_id"] for r in good if r["raw_clonotype_id"]))))

def main(root):
    root=Path(root)
    assert json.loads((root/"preflight/RESULT.json").read_text())["status"]=="PASS"
    base=dict(is_cell="True",high_confidence="True",productive="True",full_length="True",v_gene="V",j_gene="J",cdr3="AA",raw_clonotype_id="test")
    a=dict(base,chain="TRA",cdr3_nt="AAA");b=dict(base,chain="TRB",cdr3_nt="CCC")
    assert chain_info([a,b,a])["paired_candidate"]
    a2=dict(a,cdr3_nt="AAG")
    assert chain_info([a,a2,b])["paired_candidate"] and chain_info([a,a2,b])["double_alpha"]
    assert not chain_info([a,b,dict(b,cdr3_nt="CCG")])["paired_candidate"]
    (root/"preflight/TCR_ADAPTER.json").write_text(json.dumps({"status":"PASS","research_objects_read":False}))
    old=root.parent/"HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
    p=old/"runs/AZ_AT3_CR501_REF710/outs/filtered_contig_annotations.csv"
    sha=hashlib.sha256(p.read_bytes()).hexdigest()
    assert sha=="4142c4b64c7812056c30d82ed01733ab7daa150d7081e845c998c41c70d3b134"
    contigs=list(csv.DictReader(p.open()))
    by=collections.defaultdict(list)
    for c in contigs:by[c["barcode"]].append(c)
    meta=list(csv.DictReader((root/"inputs/AZ_AT3_METADATA_BARCODE_BRIDGE.csv").open()))
    out=[]
    for m in meta:
        rows=by[m["raw_10x_barcode"]]
        out.append(dict(sample=m["sample"],author_cell_key=m["author_cell_key"],raw_10x_barcode=m["raw_10x_barcode"],
                        filtered_vdj=bool(rows),**chain_info(rows)))
    assert len(out)==6030 and len(set(r["author_cell_key"] for r in out))==6030
    with (root/"tables/TCR_ALL_RNA_BRIDGE.csv").open("w",newline="") as h:
        w=csv.DictWriter(h,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    # Verify candidate identifiers cannot hide distinct definitions.
    keys=collections.defaultdict(set)
    for r in out:
        if r["paired_candidate"]:keys[r["paired_clone_id"]].add(r["paired_identity"])
    assert all(len(v)==1 for v in keys.values())
    receipt=dict(status="PASS",RNA_cells=len(out),RNA_with_filtered=sum(r["filtered_vdj"] for r in out),
                 paired_candidates=sum(r["paired_candidate"] for r in out),double_alpha=sum(r["double_alpha"] for r in out),
                 multi_beta=sum(r["multi_beta"] for r in out),native_filtered_sha256=sha,
                 interpretation="Technical candidates before RNA QC, doublet removal and CD8 annotation; not a CD8 count.",
                 time=datetime.datetime.now(datetime.timezone.utc).isoformat())
    (root/"receipts/TCR_BRIDGE_COMPLETE.json").write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    try:main(sys.argv[1])
    except Exception as e:
        (Path(sys.argv[1])/"receipts/TCR_BRIDGE_FAILED.json").write_text(json.dumps({"error":str(e),"traceback":traceback.format_exc()}))
        raise
