"""Read-only independent v3 audit. Print the evidence receipt as JSON."""
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import unquote

import verify_luo_closure_errata_20261124 as prior
from PIL import Image
import numpy as np
import pandas as pd
from scipy.special import xlogy
from scipy.stats import entropy, kruskal

root = prior.root
v3 = "LUO_CLOSURE_ERRATA_v3"
tables = root / "results/tables" / v3
figures = root / "results/figures" / v3
run = root / "results" / v3 / "run01"
gallery = root / "reports/收官勘误最终闭环与复核交接_20261124_v3"

def tcr():
    source = root / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables"
    cells = prior.read(source, "IDENTITY_STATE_TCR_JOIN.csv").merge(prior.read(source, "MARKER_COUNTS.csv"), on="cell", validate="one_to_one")
    bridge = prior.read(root / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables","TCR_ALL_RNA_BRIDGE.csv")[["author_cell_key","cdr3_aa"]]
    cells = cells.merge(bridge.rename(columns={"author_cell_key":"cell"}), on="cell", how="left", validate="one_to_one")
    def beta_amino_acids(text):
        if pd.isna(text):
            return None
        segments = [seg for seg in text.split(";") if seg.startswith("TRB:")]
        return ";".join(sorted(segments)) or None
    cells["v3_beta_aa"] = cells.cdr3_aa.map(beta_amino_acids)
    t_count = cells[["CD3D","CD3E","TRAC"]].gt(0).sum(axis=1)
    assert t_count.eq(cells.T_marker_detected).all()
    eligible = cells[["CD8A","CD8B"]].gt(0).any(axis=1) & cells.CD4.eq(0) & ~cells.CD4_multimarker_conflict & ~cells.gamma_delta_conflict
    cyto = cells[["GZMB","PRF1","GNLY"]].gt(0).any(axis=1)
    memory4 = cells[["TCF7","LEF1","CCR7","SELL"]].gt(0).any(axis=1)
    cells["state"] = np.select([cyto, memory4 | cells.IL7R.gt(0)],["S3","S1"],"S2")
    cells["strict_four"] = ~cyto & memory4
    cells["strict_one"] = ~cyto & cells.TCF7.gt(0)
    cells["any_TCF7"] = cells.TCF7.gt(0)
    gates = {"Tier1":eligible & t_count.gt(0), "Tier2":cells.broad_CD8, "Tier3":cells.strict_CD8, "Tier4":cells.in_original_1331, "Legacy":eligible & t_count.eq(1)}
    version = prior.read(tables, "L2*STARTRAC*")
    output = []
    for (label,key), entries in version.groupby(["lineage_tier","clone_definition"]):
        table_key = key
        if key=="trb_clone_id":
            key="v3_beta_aa"
        subset = cells[gates[label.split("_")[0]] & cells.paired].dropna(subset=[key])
        count = pd.crosstab(subset[key],subset.state).reindex(columns=["S1","S2","S3"],fill_value=0)
        exp = count[count.sum(axis=1).ge(2)]
        pairs = {}
        for rec in entries.itertuples():
            s1,s2 = [s.split("_")[0] for s in rec.pair.split(" <-> ")]
            pair = count[[s1,s2]].to_numpy()
            pair = pair[pair.sum(axis=1)>0]
            weights = pair.sum(axis=1)
            fractions = pair/weights[:,None]
            tran = np.average(-xlogy(fractions,fractions).sum(axis=1)/np.log(2),weights=weights)
            relative = pair/pair.sum(axis=0)
            overlap = np.sqrt(relative.prod(axis=1)).sum()
            assert abs(tran-rec.STARTRAC_pIndex_tran_author_formula)<5.01e-7, (label,key,s1,s2,len(subset),tran,rec.STARTRAC_pIndex_tran_author_formula)
            assert abs(overlap-rec.Bhattacharyya_overlap_coef)<5.01e-7
            for state in count:
                v=count.loc[count[state]>0,state]
                assert abs(1-entropy(v,base=2)/np.log2(len(v))-getattr(rec,"STARTRAC_expa_author_"+state))<5.01e-5
            pairs[s1+"_"+s2]=[float(tran),float(overlap)]
        first=entries.iloc[0]
        denominators={"s1":exp.index[exp.S1.gt(0)]}
        for var in ["strict_four","strict_one","any_TCF7"]:
            pos=subset.groupby(key)[var].any()
            denominators[var]=exp.index.intersection(pos.index[pos])
        shared={var:[int(exp.loc[ids,"S3"].gt(0).sum()),len(ids)] for var,ids in denominators.items()}
        assert len(subset)==first.paired_cells and len(count)==first.unique_clones and len(exp)==first.expanded_clones_ge2
        assert shared["s1"]==[first.expanded_S1_clones_shared_with_S3,first.expanded_S1_clones]
        for var,prefix in [("strict_four","strict4_noncyto"),("strict_one","strict_TCF7only_noncyto"),("any_TCF7","any_TCF7pos")]:
            assert shared[var]==[first[prefix+"_to_S3_clones"],first[prefix+"_exp_clones"]]
        record={"tier":label,"table_clone_key":table_key,"effective_clone_key":key,"cells":len(subset),"unique_clonotypes":len(count),"shared":shared,"entropy_and_overlap":pairs}
        if key=="v3_beta_aa":
            ref=pd.crosstab(subset.trb_clone_id,subset.state)
            exp_ref=ref[ref.sum(axis=1).ge(2) & ref.S1.gt(0)]
            block=ref[["S1","S3"]].loc[ref.S1.add(ref.S3).gt(0)].to_numpy()
            record["frozen_TRB_V_J_CDR3nt"]={"clones":len(ref),"s1_s3_shared":[int(exp_ref.S3.gt(0).sum()),len(exp_ref)],"tran":float(np.average(entropy(block.T,axis=0,base=2),weights=block.sum(axis=1)))}
        output.append(record)
    return output

def proteins_and_samples():
    cells = prior.read(prior.r,"m1_pure*")
    c2 = cells[cells.new_cluster.eq("LUO_V1_C2")]
    truth=c2.refined_6state.str.startswith("C2b:")
    threshold=prior.read(prior.disc,"M1_CITEseq_GMM_thresholds.csv").set_index("marker").applied_CLR
    gates = {}
    for label,a,b in [("E1_display",2.06,1.95),("archived_thresholds",threshold["CD69.1_residency"],threshold["FAS.1_CD95_memory"])]:
        select=c2["ADT_CD69.1"].ge(a) & c2["ADT_FAS.1"].ge(b)
        gates[label]={"threshold":[a,b],"selected":int(select.sum()),"mismatch_vs_original":int(select.ne(truth).sum()),"affected_sample_batches":sorted(c2.loc[select.ne(truth),"sample_batch"].unique())}
    donors=prior.read(prior.disc,"M1_donor26_C2a_C2b_clinical*")
    sample=donors.dropna(subset=["C2b_prog_OXPHOS_Core"])
    groups=sample.groupby("HF_group")
    kw=kruskal(*[g.C2b_prog_OXPHOS_Core for _,g in groups]).pvalue
    broad=prior.read(root/"results/tables/LUO_PURE_ENTRY_v1","LUO_CD8AB_cluster_summary.csv")
    matched=broad[broad.short_id.eq("C2")].iloc[0]
    assert matched.TCF7_pct==broad.TCF7_pct.max()
    carotid=prior.read(prior.disc,"L3_GSE159677_paired*")
    adt=prior.read(prior.disc,"M1_ADT279*")
    cd45=adt[adt.adt_feature.str.contains("CD45RO")][["contrast","n_paired_donors","pos_donors"]]
    return {"C2b_gates":gates,"C2_three_way":c2.c2_3way.value_counts().to_dict(),"C2_RNA":matched[["cells","samples_any","samples_ge10","TCF7_pct","CCR7_pct","SELL_pct","CD44_pct"]].to_dict(),"C2b_samples":c2[truth].sample_batch.nunique(),"C2b_CD45RO":cd45.to_dict("records"),"paired_carotid":carotid[["patient","PA_TCF7_pct","AC_TCF7_pct"]].to_dict("records"),"Fig05A_actual":groups.size().to_dict(),"Fig05A_KW":kw,"Fig05A_source":'M1_donor26_C2a_C2b_clinical_multimodal.csv'}

def regulons():
    r1 = prior.read(prior.t,"R1*6state*").set_index("TF")
    cov = prior.read(tables,"R1*").set_index("column_or_TF")
    defs = prior.read(prior.r/"resources","dorothea*")
    target_count = defs[defs.mor>0].groupby("source").target.nunique()
    for name in r1.filter(regex="^(ULM_|AUCell_)"):
        assert r1[name].count()==cov.loc[name,"evaluable_TFs"]
        assert r1[name].isna().sum()==cov.loc[name,"missing_NaN_TFs"]
    missing = sorted(cov[cov.record_type.eq("AUCell_Not_Returned_TF_25")].index)
    for name in r1.filter(like="AUCell"):
        assert missing == sorted(r1.index[r1[name].isna()])
    for tf in missing:
        assert cov.loc[tf,"dorothea_pos_MoR_targets"]==target_count.get(tf,0)<5
    return {"columns_checked":len(r1.filter(regex="^(ULM_|AUCell_)").columns),"missing_AUCell_in_each_state":missing,"positive_reference_target_counts":{tf:int(target_count.get(tf,0)) for tf in missing}}

def delivery():
    qa=prior.obj(run/"delivery_QA_v3.json")
    evidence={}
    for label,base in [("v3_curated_tables",tables),("v3_figures",figures)]:
        entries=[dict(file=key,**rec) for key,rec in qa[label].items()]
        evidence[label]=prior.check_manifest(base,entries,"file")
    html=next(gallery.glob("*.html"))
    links=prior.Links()
    links.feed(html.read_text(encoding="utf-8"))
    images=[v for k,v in links.references if k=="src"]
    broken=[v for _,v in links.references if not (gallery/unquote(v)).is_file()]
    for link in images:
        path=gallery/unquote(link)
        with Image.open(path) as im:
            im.verify()
        with Image.open(path) as im:
            im.load()
            if "v3_" in path.name:
                assert all(abs(d-300)<.01 for d in im.info["dpi"])
                ET.parse(path.with_suffix(".svg"))
    before=run/"administrative_before/AGENTS.md"
    after=run/"administrative_after/AGENTS.md"
    evidence.update({"html_local_links":len(links.references),"nine_distinct_images":len(set(images)),"broken":broken,"md_txt_equal":next(gallery.glob("*.md")).read_bytes()==next(gallery.glob("*.txt")).read_bytes(),"v3_agents_unchanged":prior.digest(before)==prior.digest(after)==prior.digest(root/"AGENTS.md"),"v3_receipt_v1_counts":qa["scoped_preservation_verified"]["v1_manifest_files_verified"],"v3_preflight":prior.obj(run/"local_preflight.json")})
    return evidence

def main():
    # Reuse the existing independent checks on the frozen v2 source tables and legacy manifests.
    prior.data_checks()
    out={"v3_delivery":delivery(),"prior_manifests":prior.verify_integrity(),"tcr_all_tiers":tcr(),"frozen_Tier1_counts_and_permutation":prior.tcr_test(),"biological_scopes":proteins_and_samples(),"ULM_AUCell":regulons(),"network_on_frozen_exports":prior.audit["network_filtered_exports"],"OLS_on_frozen_inputs":prior.audit["OLS_n_MI_beta_p"],"clinical_crosswalk":prior.audit["four_nonunique"]}
    print(json.dumps(out,ensure_ascii=False,indent=2,default=lambda x:x.item(),allow_nan=False))

if __name__=="__main__":
    main()
