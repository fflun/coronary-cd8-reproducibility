"""Independent arithmetic and artifact checks; no new statistical models."""
from pathlib import Path
import csv,json,collections,hashlib,math,shutil,datetime,importlib.util
from PIL import Image,ImageDraw
ROOT=Path(__file__).resolve().parents[2]
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
export=TASK/"remote_export/DOWNSTREAM_FINAL_COLLECTION_35"
for folder in ["code","tables","figures","reports","receipts","preflight"]:
    for p in (export/folder).rglob("*"):
        if p.is_file():
            dst=TASK/p.relative_to(export);dst.parent.mkdir(parents=True,exist_ok=True)
            if dst.exists():assert dst.read_bytes()==p.read_bytes(),f"Unexpected local difference: {dst}"
            else:shutil.copy2(p,dst)
def table(name):return list(csv.DictReader((TASK/"tables"/name).open(encoding="utf-8-sig")))
def yes(v):return str(v).lower()=="true"
checks=[]
def check(name,ok,details=None):
    checks.append({"check":name,"pass":bool(ok),"details":details})
    assert ok,name
z=table("CD8_RNA_TCR_METADATA.csv");paired=[x for x in z if yes(x["paired_primary"])]
ledger=table("ALL_RNA_EXCLUSION_LEDGER.csv");qc=table("RNA_COUNT_QC_RECONCILIATION.csv")
check("unique_all_RNA_denominator",len(ledger)==len({x["author_cell_key"] for x in ledger})==6030)
check("QC_formula",sum(800<int(x["computed_nFeature"])<6000 and float(x["computed_percent_mt"])<10 for x in qc)==4711)
check("submitted_QC_reconciled",all(int(x["count_delta"])==int(x["feature_delta"])==0 and abs(float(x["mt_delta"]))<1e-6 for x in qc))
check("RNA_CD8_includes_without_TCR",len(z)==1331 and len(paired)==849 and len(z)-len(paired)==482)
check("all_CDs_recorded_in_ledger",{x["cell"] for x in z}=={x["author_cell_key"] for x in ledger if x["final_stage"]=="CD8_RNA"})
size=collections.Counter(x["paired_clone_id"] for x in paired)
trb=collections.Counter(x["trb_clone_id"] for x in paired)
clone_states=collections.defaultdict(collections.Counter)
for x in paired:clone_states[x["paired_clone_id"]][x["CD8_state"]]+=1
ct=table("PAIRED_CD8_CLONES.csv")
check("paired_clone_sizes",dict(size)=={x["clone_id"]:int(x["n_cells"]) for x in ct})
check("clone_totals",len(size)==476 and sum(v>=2 for v in size.values())==111 and sum(v for v in size.values() if v>=2)==484)
check("state_sharing_totals",sum(len(v)>1 for v in clone_states.values())==82)
check("TRB_sensitivity",len(trb)==456 and sum(v for v in trb.values() if v>=2)==507)
bridge={x["author_cell_key"]:x for x in table("TCR_ALL_RNA_BRIDGE.csv")}
check("exact_TCR_identity_and_eligibility",all(x["paired_clone_id"]==bridge[x["cell"]]["paired_clone_id"] and yes(x["paired_primary"])==yes(bridge[x["cell"]]["paired_candidate"]) for x in z))
check("no_multi_beta_in_primary",all(int(x["n_distinct_TRB"])==1 and 1<=int(x["n_distinct_TRA"])<=2 for x in paired))
states=sorted(set(x["CD8_state"] for x in z))
for row in table("CD8_STATE_TCR_COVERAGE.csv"):
    st=row["state"];cells=[x for x in z if x["CD8_state"]==st];p=[x for x in paired if x["CD8_state"]==st]
    check("coverage_"+st,int(row["RNA_CD8"])==len(cells) and int(row["paired_CD8"])==len(p) and
          int(row["expanded_cells"])==sum(size[x["paired_clone_id"]]>=2 for x in p) and
          abs(float(row["coverage_percent"])-100*len(p)/len(cells))<1e-10)
for row in table("PAIRED_STATE_SHARING.csv"):
    a={x["paired_clone_id"] for x in paired if x["CD8_state"]==row["stateA"]}
    b={x["paired_clone_id"] for x in paired if x["CD8_state"]==row["stateB"]}
    check("sharing_"+row["stateA"]+"_"+row["stateB"],int(row["shared_clones"])==len(a&b) and
          abs(float(row["jaccard"])-len(a&b)/len(a|b))<1e-12)
def entropy(values):
    vals=list(values);total=sum(vals)
    return -sum((x/total)*math.log2(x/total) for x in vals if x)
for row in table("STARTRAC_CLUSTER_RAW.csv"):
    state=row["majorCluster"]
    counts=collections.Counter(x["paired_clone_id"] for x in paired if x["CD8_state"]==state)
    expa=1-entropy(counts.values())/math.log2(len(counts))
    tran=sum(n/sum(counts.values())*entropy(clone_states[k].values()) for k,n in counts.items())
    check("official_STARTRAC_entropy_"+state,abs(expa-float(row["expa"]))<1e-12 and abs(tran-float(row["tran"]))<1e-12,
          {"expa":expa,"tran":tran})
raw=table("CD8_MARKER_RAW_COUNTS.csv")
for row in table("CD8_TCF7_CHECKPOINT_CODETECTION.csv"):
    cells=[x for x in raw if x["CD8_state"]==row["state"]]
    calc=lambda genes:sum(all(int(x[g])>0 for g in genes) for x in cells)
    check("TCF7_codetection_"+row["state"],int(row["TCF7_detected"])==calc(["TCF7"]) and
          int(row["TCF7_PDCD1_TOX_codetected"])==calc(["TCF7","PDCD1","TOX"]))
# Original native outputs and locked source files, excluding large raw reads.
frozen=json.loads((ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01/quality_audit_01/FROZEN_OUTPUT_VERIFICATION.json").read_text())
for row in frozen["files"]:
    p=ROOT/row["path"]
    check("frozen_"+p.name,hashlib.sha256(p.read_bytes()).hexdigest()==row["expected"])
for name in ["DoubletFinder","STARTRAC"]:
    d=json.loads((TASK/"sources"/(name+"_PROVENANCE.json")).read_text())
    for row in d["files"]:
        p=TASK/"sources"/name/row["path"]
        check("source_"+name+"_"+row["path"],hashlib.sha256(p.read_bytes()).hexdigest()==row["sha256"])
figs=[]
for p in sorted((TASK/"figures").glob("*.png")):
    with Image.open(p) as im:
        im.load();alpha=im.convert("RGBA").getchannel("A").getextrema()
        check("png_"+p.name,im.width>=800 and im.height>=600 and alpha==(255,255))
        figs.append({"file":p.name,"width":im.width,"height":im.height})
pdfs=[]
pdf_parser=importlib.util.find_spec("pypdf") is not None
if pdf_parser:from pypdf import PdfReader
for p in sorted((TASK/"figures").glob("*.pdf")):
    if pdf_parser:ok=len(PdfReader(str(p)).pages)==1
    else:
        data=p.read_bytes();ok=data.startswith(b"%PDF-") and b"%%EOF" in data[-2048:]
    check("pdf_"+p.name,ok);pdfs.append(p.name)
check("PNG_PDF_pairs",{x["file"][:-4] for x in figs}=={x[:-4] for x in pdfs})
qa={"status":"PASS","time":datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "checks":checks,"figures":figs,"pdf_parser":"pypdf" if pdf_parser else "header/EOF only",
    "numeric_checks_are_recalculations_not_new_models":True,
    "visual_inspection":"PENDING separate visual review","frozen_files":len(frozen["files"])}
(TASK/"receipts/INDEPENDENT_LOCAL_QA.json").write_text(json.dumps(qa,indent=2),encoding="utf-8")
# Contact sheet solely for visual review; scientific PNG/PDF originals are untouched.
thumbs=[]
for item in figs:
    im=Image.open(TASK/"figures"/item["file"]).convert("RGB");im.thumbnail((600,390))
    tile=Image.new("RGB",(620,430),"white");tile.paste(im,((620-im.width)//2,30))
    ImageDraw.Draw(tile).text((8,8),item["file"],fill="black");thumbs.append(tile)
sheet=Image.new("RGB",(620*3,430*math.ceil(len(thumbs)/3)),"#dddddd")
for i,im in enumerate(thumbs):sheet.paste(im,((i%3)*620,(i//3)*430))
(TASK/"reports/qa").mkdir(exist_ok=True)
sheet.save(TASK/"reports/qa/FIGURE_CONTACT_SHEET.jpg")
print(json.dumps({"status":"PASS","checks":len(checks),"PNG":len(figs),"PDF":len(pdfs),
                  "frozen_files":len(frozen["files"]),"pdf_parser":qa["pdf_parser"]}))
