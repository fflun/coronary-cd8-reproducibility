"""Read-only verification of the November 24 delivery. Run from any directory."""
from pathlib import Path
from hashlib import sha256
from html.parser import HTMLParser
import json
import re
import sys
import xml.etree.ElementTree as ET
from urllib.parse import unquote

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))
import numpy as np
import pandas as pd
from scipy import stats
from PIL import Image

tag = "LUO_CLOSURE_ERRATA_v2"
r = root / "results" / tag / "run01"
t = root / "results/tables" / tag
f = root / "results/figures" / tag
prior = "LUO_NICHE_REGULON_CLOSURE_v1"
old = root / "results/tables" / prior
disc = root / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
handoff = root / "reports/收官勘误与GPT交接验收_20261124_v2"
audit = {}

def read(base, pat):
    return pd.read_csv(next(base.glob(pat)))

def obj(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def digest(path):
    h = sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def check_manifest(base, rows, name):
    bad = []
    for row in rows:
        path = base / row[name]
        if not path.is_file() or path.stat().st_size != row["bytes"] or digest(path) != row["sha256"]:
            bad.append(row[name])
    return {"checked":len(rows),"mismatch":bad}

def verify_integrity():
    qa = obj(r / "delivery_QA.json")
    checks = {}
    for label, base in [("curated_tables", t), ("figures", f)]:
        checks[label] = check_manifest(base, [dict(file=k, **v) for k,v in qa[label].items()], "file")
    checks["collected"] = check_manifest(r / "remote", obj(r / "collect_receipt.json")["manifest"], "name")
    checks["frozen_inputs"] = check_manifest(root, obj(r / "input_manifest.json"), "path")
    text = next(handoff.glob("*.md")).read_text(encoding="utf-8-sig")
    listed = re.findall(r"- `([^`]+)`: `([0-9a-f]{64})`", text)
    checks["handoff_six"] = {k:digest(t / k) == value for k,value in listed}
    checks["rules_before_after_current_equal"] = len({digest(path / "AGENTS.md") for path in (root, r / "administrative_before", r / "administrative_after")}) == 1
    checks["status_headers"] = {k: (root / k).read_text("utf-8-sig").splitlines()[0] for k in ("PROJECT_CURRENT.md","STATUS.md")}
    for task in ("LUO_DISCOVERY_REFINEMENT_v1",prior):
        v1 = obj(root / "results" / task / "run01/delivery_QA.json")
        for k in ("figures","tables"):
            checks[task+"_"+k] = check_manifest(root / "results" / k / task, v1[k],"file")
    checks["pure_entry_manifest"] = check_manifest(root, obj(root / "results/LUO_PURE_ENTRY_v1/run01/DELIVERY_MANIFEST.json")["files"], "path")
    checks["archived_remote_rds_flag"] = obj(r / "remote/r_compute_done.json")["source_objects_unchanged"]
    checks["preflights"] = {p.name:[obj(p)["status"],obj(p)["real_data_read"]] for p in [r / "local_preflight.json",r / "remote/py_preflight.json",r / "remote/r_preflight.json"]}
    checks["handoff_txt_identical_to_md"] = (next(handoff.glob("*.txt")).read_text("utf-8-sig").strip()==text.strip())
    return checks

def tcr_test():
    base = root / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables"
    cells = read(base,"IDENTITY_STATE_TCR_JOIN.csv").merge(read(base,"MARKER_COUNTS.csv"),on="cell",validate="one_to_one")
    nt = cells[["CD3D","CD3E","TRAC"]].gt(0).sum(axis=1)
    cd8 = cells[["CD8A","CD8B"]].gt(0).any(axis=1)
    eligible = cd8 & cells.CD4.eq(0) & ~cells.CD4_multimarker_conflict & ~cells.gamma_delta_conflict & cells.paired
    cyto = cells[["GZMB","GNLY","PRF1"]].gt(0).any(axis=1)
    memory4 = cells[["TCF7","LEF1","CCR7","SELL"]].gt(0).any(axis=1)
    cells["s3"] = cyto
    cells["s1"] = ~cyto & (memory4 | cells.IL7R.gt(0))
    cells["four"] = ~cyto & memory4
    cells["one"] = ~cyto & cells.TCF7.gt(0)
    def summarize(sel,key):
        counts = sel.groupby(key).agg(n=("cell","size"),s1=("s1","sum"),s3=("s3","sum"),four=("four","sum"),one=("one","sum"))
        exp = counts[counts.n >= 2]
        return {"cells":len(sel),"clones":len(counts),"expanded":len(exp),**{c:[int(((exp[c]>0)&(exp.s3>0)).sum()),int((exp[c]>0).sum())] for c in ("s1","four","one")}}
    fixed = cells[eligible & nt.gt(0)]
    stats_by_tier = {k:summarize(sel, key) for k,sel,key in [("old_gate", cells[eligible & nt.eq(1)],"clone_id"),("corrected",fixed,"clone_id"),("TRB",fixed,"trb_clone_id")]}
    matched = cells.in_original_1331 & cells.paired & cells.clone_id.isin(fixed.clone_id)
    state = np.where(fixed.s3,2,np.where(fixed.s1,0,1))
    idx = pd.Categorical(fixed.clone_id).codes.astype(int)
    count = np.bincount(3*idx+state,minlength=3*(idx.max()+1)).reshape(-1,3)
    pair = count[:,[0,2]]
    prob = pair / pair.sum(axis=0)
    pairsum = pair.sum(axis=1)
    nz = pairsum > 0
    entropy_index = np.average(stats.entropy(pair[nz].T,base=2,axis=0),weights=pairsum[nz])
    def expansion(v):
        v=v[v>0]
        ent=stats.entropy(v,base=2)
        return [float(1-ent/np.log2(len(v))),float(1-ent/np.log2(v.sum()))]
    rng = np.random.default_rng(20261124)
    perm = np.empty(10000)
    for i in range(len(perm)):
        y = rng.permutation(state)
        perm[i] = len(np.intersect1d(idx[y==0],idx[y==2]))
    s5 = read(t,"S5*").iloc[0]
    return {**stats_by_tier,"rows":len(cells),"count_distribution":nt.value_counts().sort_index().to_dict(),"raw_mismatch":int(nt.ne(cells.T_marker_detected).sum()),"matched_Tier4_Tzero_CD8zero":[int(matched.sum()),int((matched & nt.eq(0)).sum()),int((matched & ~cd8).sum())],"perm_mean_upper_lower":[perm.mean(),(1+sum(perm>=47))/10001,(1+sum(perm<=47))/10001],"published_s5":[s5.paired_TRA_TRB_cells,s5.shared_S1_and_S3_Cytotoxic_clones,s5.expanded_S1_StemMemory_clones,s5.strict_TCF7only_noncyto_to_S3_clones,s5.strict_TCF7only_noncyto_exp_clones],"Bhattacharyya_published_as_STARTRAC":float(np.sqrt(prob[:,0]*prob[:,1]).sum()),"STARTRAC_author_formula_pIndex_tran":float(entropy_index),"STARTRAC_expa_by_state_order_official_then_v2":[expansion(v) for v in count.T]}

def data_checks():
    a = read(t,"N1_whole*summary*").set_index("fine_compartment").cells
    eco = read(t,"N1_coronary_26*").set_index("sample_batch")
    m = read(r,"m1_pure*")
    expected = m[m.refined_6state.eq("ISG+ CD8+ T")].groupby("sample_batch").size().reindex(eco.index,fill_value=0)
    six = read(t,"R1*6state*").set_index("TF")
    tfcells = m[["barcode","LODO_prob_Y1_Core6","refined_6state"]].merge(read(old,"R1*key_TF*").filter(regex="^(barcode$|ULM_)"),on="barcode",validate="one_to_one")
    controls={}
    for gene in ["STAT1","IRF1"]:
        if "ULM_"+gene in tfcells:
            controls[gene]=float(tfcells.loc[tfcells.refined_6state.eq("ISG+ CD8+ T"),"ULM_"+gene].mean())
    audit["tissue_and_TF"]={"groups":len(a),"cells":int(a.sum()),"all_28_by_sample_totals_match":bool(eco[a.index].sum(axis=1).eq(eco.total_coronary_cells_150k).all()),"individual_group_totals_match":bool(eco[a.index].sum().eq(a).all()),"sample_denominators_matching":int(eco.total_cells.eq(eco.total_coronary_cells_150k).sum()),"ISG_sample_matches":int(expected.eq(eco.CD8_ISG).sum()),"counts":a[["CD8_ISG","CD8_C2b_TrStem","cDC1_XCR1_CLEC9A"]].to_dict(),"TFs":len(six),"ISG_missing":six.filter(like="_ISG").isna().sum().to_dict(),"ISG_controls_from_summary":six.loc[["STAT1","IRF1"],["ULM_mean_ISG","ULM_mean_C2b_TrStem"]].to_dict(),"independent_cell_means_when_available":controls,"r_receipt_has_null":'null' in (r/'remote/r_compute_done.json').read_text()}
    nets={}
    for tag0,pat in [("GSE314596","N2*all_significant*"),("GSE131778","N3*significant*")]:
        net=read(t,pat)
        result={"exported":len(net)}
        for suffix in ["global","donor_strat"]:
            p=net["pval_"+suffix].dropna()
            exceed=net.loc[p.index,"exceed_"+suffix]
            result[suffix]={"available":len(p),"min":float(p.min()) if len(p) else None,"zeros":int(p.eq(0).sum()),"formula_matches":bool(np.allclose(p,(exceed+1)/1001,rtol=0,atol=1e-12)) if len(p) else None,"p_le_05":int(p.le(.05).sum()),"FDR_le_05":int(net["fdr_"+suffix].le(.05).sum())}
        if tag0=="GSE314596":
            groups=sorted(set(net.source)|set(net.target))
            result["sampled_inputs_groups_cells_capped"]=[len(groups),int(a[groups].sum()),int(a[groups].clip(upper=1500).sum())]
            axes = net[((net.source=="Lymphatic")&(net.target=="CD8_C2b_TrStem") & net.interaction_name.isin(["IL7_IL7R_IL2RG","CCL21_CCR7","LAMA4_ITGA6_ITGB1"])) | ((net.source=="CD8_C2b_TrStem") & (net.target=="cDC1_XCR1_CLEC9A") & net.interaction_name.isin(["XCL1_XCR1","FLT3L_FLT3"]))]
            result["five_axes"]=axes.set_index("interaction_name")[["n_donors_both_expressed","n_donors_both_present","n_donors_ge3cells_both_expr","pval_donor_strat","fdr_donor_strat"]].to_dict("index")
        nets[tag0]=result
    audit["network_filtered_exports"]=nets
    def auc(y,x):
        n=y.sum()
        return float((stats.rankdata(x)[y].sum()-n*(n+1)/2)/(n*(len(y)-n)))
    aucs={}
    for gene in ["FOXO1","LEF1","TCF7"]:
        y=tfcells["ULM_"+gene]>1.96
        aucs[gene]=[int(y.sum()),auc(y,tfcells.LODO_prob_Y1_Core6)]
    ext=read(disc,"*zeroshot*")
    ext=ext[ext.carotid_target=="Y_Luo_Stem_RNA_Rule"].set_index("coronary_trained_source").external_zero_shot_AUC
    r3=read(t,"R3*")
    p=r3.paired_ttest_p.to_numpy()
    order=np.argsort(p)
    q=np.empty_like(p)
    q[order]=np.minimum.accumulate((len(p)*p[order]/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    audit["surface_clinical_external"]={"core6_TF_positive_count_and_AUC":aucs,"external_weights_table":ext.to_dict(),"carotid_FDR":r3.loc[r3.paired_ttest_FDR.lt(.05),["TF","paired_ttest_FDR"]].to_dict("records"),"all_R3_FDR_match":bool(np.allclose(q,r3.paired_ttest_FDR)),"R3_tests":len(p)}
    s1=read(t,"S1*")
    audit["GSE184073"]=s1.loc[s1.condition_detail.isin(["Plaque_ACS","Plaque_SAP"]),["condition_detail","n_sample_batches","M3_RPCA_PureStem_C6_pct","RNA_stem_rule_pct"]].to_dict("records")
    tech=read(old,"N1_donor26*")
    d=read(old,"S4*").merge(tech[["sample_batch","C2b_mean_pct_mt","C2b_mean_UMI"]],on="sample_batch",validate="one_to_one")
    ols={}
    for key in ["C2pure","C2b"]:
        ycol=key+"_prog_OXPHOS_Core"
        mt=key+"_mean_pct_mt"
        umi=key+"_mean_UMI"
        for scope,mask in [("all",pd.Series(True,index=d.index)),("unique",d.composite_unique_22),("HF",d.HF_group!="Donor"),("unique_HF",d.composite_unique_22 & (d.HF_group!="Donor"))]:
            sub=d[mask].dropna(subset=[ycol,mt,umi,"MI","Age","Sex"])
            x=np.column_stack([np.ones(len(sub)),sub.MI,sub.Age,sub.Sex.eq("M").astype(int),np.log10(sub[umi]),sub[mt]]).astype(float)
            y=sub[ycol].values
            beta=np.linalg.lstsq(x,y,rcond=None)[0]
            df=len(y)-np.linalg.matrix_rank(x)
            se=np.sqrt(np.sum((y-x@beta)**2)/df*np.linalg.inv(x.T@x)[1,1])
            ols[key+"_"+scope]=[len(sub),int(sub.MI.sum()),float(beta[1]),float(2*stats.t.sf(abs(beta[1]/se),df))]
    audit["OLS_n_MI_beta_p"]=ols
    audit["four_nonunique"]=d.loc[~d.composite_unique_22,["sample_batch","HF_group","MI"]].to_dict("records")

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.references=[]
    def handle_starttag(self,tag,attrs):
        for k,value in attrs:
            if k in ("href","src"):
                self.references.append((k,value))

def figures():
    webpage=next(handoff.glob("*.html"))
    document=Links()
    document.feed(webpage.read_text("utf8"))
    pictures=[v for k,v in document.references if k=="src"]
    missing=[v for k,v in document.references if not (handoff / unquote(v)).exists()]
    specs={}
    for p in sorted(f.glob("*.png")):
        with Image.open(p) as im:
            specs[p.name]=[im.size,im.info.get("dpi")]
            im.verify()
        ET.parse(p.with_suffix(".svg"))
    return {"image_count":len(pictures),"existing_image_count":sum((handoff / v).is_file() for v in pictures),"broken_reference_occurrences":len(missing),"broken_filenames":sorted(set(Path(v).name for v in missing)),"PNG_specs_SVG_parse_pass":specs}

if __name__ == "__main__":
    audit["files"]=verify_integrity()
    audit["TCR"]=tcr_test()
    data_checks()
    audit["figures"]=figures()
    print(json.dumps(audit,ensure_ascii=False,indent=2,default=lambda x:x.item(),allow_nan=False))

