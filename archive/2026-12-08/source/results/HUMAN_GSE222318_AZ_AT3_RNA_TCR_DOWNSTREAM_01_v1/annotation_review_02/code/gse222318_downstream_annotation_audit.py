"""One bounded local marker extraction and descriptive annotation audit; no models/gates."""
from pathlib import Path
import csv,gzip,json,hashlib,datetime,collections,math,io,traceback
R=Path(__file__).resolve().parents[2]
T=R/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
O=T/"annotation_review_02"
for name in ["tables","receipts","code"]:(O/name).mkdir(parents=True,exist_ok=True)
def rd(name):return list(csv.DictReader((T/"tables"/name).open(encoding="utf-8-sig")))
def write(name,rows):
    with (O/"tables"/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    assert not (O/"receipts/EXTRACTION_COMPLETE.json").exists(),"Completed audit input should not be re-extracted"
    # Syntax/interface precheck only, with no study object.
    line='"CD4",0,2,1\n'
    assert next(csv.reader([line]))==["CD4","0","2","1"]
    meta=rd("CD8_RNA_TCR_METADATA.csv")
    existing={x["cell"]:x for x in rd("CD8_MARKER_RAW_COUNTS.csv")}
    cells=[x["cell"] for x in meta]
    assert len(set(cells))==1331 and set(cells)==set(existing)
    extra="ZBTB7B RUNX3 CD40LG GATA3 FOXP3 IL2RA CTLA4 IL2 CCR4 CCR6 LTB MAL AQP3 TRBC1 TRBC2 TRGC1 TRGC2 TRDV1 TRDV2 KLRD1 GNLY TYROBP LYZ MS4A1 CD79A CD247".split()
    base=[k for k in next(iter(existing.values())) if k not in ["cell","CD8_state"]]
    panel=sorted(set(base+extra))
    source=R/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01/inputs/GSE222318_Raw_gene_counts_matrix.csv.gz"
    expected="f0175f017c9d665889caddbf39afa9d29559025ab5c55818d5959b08178d7776"
    with source.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    assert sha==expected
    status={"status":"RUNNING","start":datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "scope":"Single pass cached local CSV for named marker rows and frozen1331 columns; no new model or cell filtering.",
            "source_sha256":sha,"requested_markers":panel}
    (O/"receipts/EXTRACTION_STARTED.json").write_text(json.dumps(status,indent=2))
    found={};nrows=0
    with gzip.open(source,"rt",newline="") as f:
        header=next(csv.reader([next(f)]));index={k:i for i,k in enumerate(header)}
        assert len(header)==124902 and all(c in index for c in cells)
        indices=[index[c] for c in cells]
        for line in f:
            nrows+=1
            gene=line.split(",",1)[0].strip('"')
            if gene not in panel:continue
            row=next(csv.reader([line]));assert len(row)==len(header)
            values=[]
            for i in indices:
                x=float(row[i]);assert x>=0 and x.is_integer();values.append(int(x))
            assert gene not in found;found[gene]=values
    assert all(g in found for g in base)
    mismatch=0
    for j,c in enumerate(cells):
        for g in base:mismatch+=int(found[g][j]!=int(existing[c][g]))
    assert mismatch==0,"New extraction must exactly reproduce previously exported marker counts"
    out=[]
    for j,m in enumerate(meta):
        row=dict(cell=m["cell"],CD8_state=m["CD8_state"],paired_primary=m["paired_primary"],
                 paired_clone_id=m["paired_clone_id"],nCount_RNA=m["nCount_RNA"],nFeature_RNA=m["nFeature_RNA"])
        row.update({g:found[g][j] for g in panel if g in found});out.append(row)
    write("MARKER_COUNTS_EXTENDED.csv",out)
    states=sorted({x["CD8_state"] for x in out})
    summary=[]
    for s in states:
        a=[x for x in out if x["CD8_state"]==s]
        for g in panel:
            if g not in found:
                summary.append(dict(state=s,gene=g,cells=len(a),detected="",percent="",mean_log1p_CP10K="",availability="NOT_IN_INPUT"))
            else:
                n=sum(x[g]>0 for x in a)
                summary.append(dict(state=s,gene=g,cells=len(a),detected=n,percent=100*n/len(a),
                    mean_log1p_CP10K=sum(math.log1p(10000*x[g]/float(x["nCount_RNA"])) for x in a)/len(a),
                    availability="AVAILABLE"))
    write("MARKER_STATE_SUMMARY.csv",summary)
    patterns=[];flags=[]
    for x in out:
        pos=lambda g:x.get(g,0)>0
        # These are evidence flags, NOT new inclusion/exclusion gates or cell type labels.
        flag=dict(cell=x["cell"],state=x["CD8_state"],
            CD3D_CD3E_codetected=pos("CD3D") and pos("CD3E"),
            CD8A_CD8B_codetected=pos("CD8A") and pos("CD8B"),
            CD8A_or_CD8B_detected=pos("CD8A") or pos("CD8B"),
            CD4_detected=pos("CD4"),
            CD4_detected_CD8AB_undetected=pos("CD4") and not(pos("CD8A") or pos("CD8B")),
            CD4_CD40LG_codetected=pos("CD4") and pos("CD40LG"),
            CD4_GATA3_codetected=pos("CD4") and pos("GATA3"),
            TRDC_TRGC_codetected=pos("TRDC") and (pos("TRGC1") or pos("TRGC2")),
            LST1_FCER1G_codetected=pos("LST1") and pos("FCER1G"),
            TCF7_LEF1_CCR7_codetected=pos("TCF7") and pos("LEF1") and pos("CCR7"),
            TCF7_PDCD1_TOX_codetected=pos("TCF7") and pos("PDCD1") and pos("TOX"))
        flags.append(flag)
    write("CELL_MARKER_EVIDENCE_FLAGS.csv",flags)
    for s in states:
        a=[x for x in flags if x["state"]==s]
        patterns.append(dict(state=s,cells=len(a),**{k:sum(x[k] for x in a) for k in a[0] if k not in ["cell","state"]}))
    write("STATE_MULTIMARKER_PATTERNS.csv",patterns)
    status.update(status="PASS",end=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  scanned_gene_rows=nrows,markers_found=len(found),missing_markers=sorted(set(panel)-set(found)),
                  cells=1331,existing_marker_values_rechecked=len(base)*len(cells),mismatches=mismatch,
                  reannotation_performed=False,filtering_performed=False,models_fit=0)
    (O/"receipts/EXTRACTION_COMPLETE.json").write_text(json.dumps(status,indent=2))
    print(json.dumps({"status":"PASS","patterns":patterns,"markers_found":len(found),"missing":status["missing_markers"]}),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        (O/"receipts/FAILED.json").write_text(json.dumps({"error":str(e),"traceback":traceback.format_exc()},indent=2));raise
