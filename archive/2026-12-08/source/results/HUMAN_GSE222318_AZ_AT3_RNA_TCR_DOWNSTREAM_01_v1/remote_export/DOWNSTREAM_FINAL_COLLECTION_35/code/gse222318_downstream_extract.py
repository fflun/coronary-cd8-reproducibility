"""Select only frozen AZ-AT3 columns; validate counts and reconcile submitted QC."""
from pathlib import Path
import csv, gzip, json, hashlib, sys, io, math, datetime, resource, os, traceback

def integer_count(s):
    v = float(s)
    if not math.isfinite(v) or v < 0 or not v.is_integer():
        raise ValueError("Invalid nonnegative integer count")
    return int(v)

def main(root):
    root = Path(root)
    assert json.loads((root/"preflight/RESULT.json").read_text())["status"] == "PASS"
    # Standalone parser test before any study count matrix is opened.
    syn = list(csv.reader(io.StringIO('gene,c1,c2\nMT-X,1,0\nG,2.0,3\n')))
    assert [sum(integer_count(r[i]) for r in syn[1:]) for i in (1,2)] == [3,3]
    for bad in ("-1", "0.5", "nan"):
        try: integer_count(bad)
        except ValueError: pass
        else: raise AssertionError("Parser accepted invalid count")
    (root/"preflight/PARSER.json").write_text(json.dumps({"status":"PASS","research_objects_read":False}))
    resource.setrlimit(resource.RLIMIT_AS, (32*1024**3,32*1024**3))
    os.sched_setaffinity(0, set(sorted(os.sched_getaffinity(0))[:4]))
    source = root.parent/"HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01/inputs"
    inp = source/"GSE222318_Raw_gene_counts_matrix.csv.gz"
    rows = list(csv.DictReader((source/"AZ_AT3_RNA_COLUMN_BRIDGE.csv").open()))
    meta = {r["author_cell_key"]:r for r in csv.DictReader((root/"inputs/AZ_AT3_METADATA_BARCODE_BRIDGE.csv").open())}
    assert len(rows)==len(meta)==6030
    cols=[int(r["csv_column_index_zero_based_including_gene_column"]) for r in rows]
    keys=[r["author_cell_key"] for r in rows]
    assert len(set(cols))==len(set(keys))==6030 and set(keys)==set(meta)
    expected_sha="f0175f017c9d665889caddbf39afa9d29559025ab5c55818d5959b08178d7776"
    digest=hashlib.sha256()
    with inp.open("rb") as h:
        for block in iter(lambda:h.read(8*1024**2),b""): digest.update(block)
    assert digest.hexdigest()==expected_sha,"Count matrix identity mismatch"
    stat_before=(inp.stat().st_size,inp.stat().st_mtime_ns)
    totals=[0]*6030;features=[0]*6030;mt=[0]*6030;genes=[];seen=set();nnz=0
    body=root/"inputs/AZ_AT3_matrix.body.tsv"
    assert not body.exists() and not (root/"inputs/AZ_AT3_counts.mtx.gz").exists()
    with gzip.open(inp,"rt",newline="") as h, body.open("x") as out:
        reader=csv.reader(h);header=next(reader)
        assert len(header)==124902 and [header[i] for i in cols]==keys
        for gi,row in enumerate(reader,1):
            assert len(row)==len(header),f"Wrong row width at gene {gi}"
            gene=row[0];assert gene and gene not in seen,f"Duplicate or blank gene: {gene}"
            seen.add(gene);genes.append(gene)
            is_mt=gene.upper().startswith("MT-")
            for ci,idx in enumerate(cols):
                value=integer_count(row[idx])
                if value:
                    out.write(f"{gi} {ci+1} {value}\n")
                    nnz+=1;totals[ci]+=value;features[ci]+=1
                    if is_mt:mt[ci]+=value
            if gi%2000==0:
                progress={"status":"RUNNING","genes":gi,"nonzeros":nnz,"time":datetime.datetime.now(datetime.timezone.utc).isoformat()}
                (root/"receipts/EXTRACTION_PROGRESS.json").write_text(json.dumps(progress))
                print(json.dumps(progress),flush=True)
    assert stat_before==(inp.stat().st_size,inp.stat().st_mtime_ns)
    assert all(t>0 for t in totals)
    with gzip.open(root/"inputs/AZ_AT3_counts.mtx.gz","wt") as out,body.open() as h:
        out.write(f"%%MatrixMarket matrix coordinate integer general\n% AZ-AT3 only, submitted raw counts\n{len(genes)} 6030 {nnz}\n")
        for block in iter(lambda:h.read(8*1024**2),""):out.write(block)
    (root/"inputs/AZ_AT3_genes.tsv").write_text("\n".join(genes)+"\n")
    (root/"inputs/AZ_AT3_barcodes.tsv").write_text("\n".join(keys)+"\n")
    qc=[];maxdiff=0
    for i,key in enumerate(keys):
        m=meta[key];pct=100*mt[i]/totals[i]
        dc=totals[i]-int(m["nCount_RNA"]);df=features[i]-int(m["nFeature_RNA"])
        dp=pct-float(m["percent_mt"]);maxdiff=max(maxdiff,abs(dp))
        qc.append(dict(m,computed_nCount=totals[i],computed_nFeature=features[i],computed_percent_mt=pct,
                       count_delta=dc,feature_delta=df,mt_delta=dp,
                       qc_pass=800<features[i]<6000 and pct<10))
    with (root/"tables/RNA_COUNT_QC_RECONCILIATION.csv").open("w",newline="") as h:
        w=csv.DictWriter(h,fieldnames=list(qc[0]));w.writeheader();w.writerows(qc)
    assert all(r["count_delta"]==r["feature_delta"]==0 for r in qc),"Count or feature QC differs from submitted metadata"
    assert maxdiff<1e-6,"MT identity/QC mismatch requires investigation"
    result={"status":"PASS","sample":"AZ-AT3","genes":len(genes),"cells":6030,"nonzero_counts":nnz,
            "matrix_sha256":expected_sha,"qc_pass":sum(r["qc_pass"] for r in qc),"max_mt_delta":maxdiff,
            "mt_gene_count":sum(g.upper().startswith("MT-") for g in genes),"time":datetime.datetime.now(datetime.timezone.utc).isoformat()}
    (root/"receipts/EXTRACTION_COMPLETE.json").write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    try:main(sys.argv[1])
    except Exception as e:
        (Path(sys.argv[1])/"receipts/EXTRACTION_FAILED.json").write_text(json.dumps({"error":str(e),"traceback":traceback.format_exc()}))
        raise
