from pathlib import Path
import pandas as pd,numpy as np,hashlib,json
root=Path(__file__).resolve().parents[2]/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1";v1=root.parent/"HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1";t=root/"tables"
z=pd.read_csv(t/"IDENTITY_STATE_TCR_JOIN.csv");r=pd.read_csv(t/"RNA_IDENTITY_STATE_FROZEN.csv");s=pd.read_csv(t/"SET_SUMMARY.csv");checks=[]
def check(name,value):
 checks.append({"check":name,"pass":bool(value)})
check("2190_unique_RNA_cells",len(z)==2190 and z.cell.is_unique)
check("TCR_join_preserves_RNA_order",z.cell.tolist()==r.cell.tolist())
check("strict_subset_broad",(~z.strict_CD8 | z.broad_CD8).all())
check("strict_no_lineage_conflict",(~z.strict_CD8 | ~(z.CD4_multimarker_conflict | z.gamma_delta_conflict)).all())
check("strict_multimarker",(~z.strict_CD8 | ((z.T_marker_detected>=2)&(z.CD8_marker_detected>=2))).all())
check("candidate_subset_strict",(~z.stemlike_operational_candidate | z.strict_CD8).all())
for n,mask in {"original_v1":z.in_original_1331,"strict_in_v1":z.strict_CD8 & z.in_original_1331,"strict_all":z.strict_CD8,"broad_all":z.broad_CD8}.items():
 a=z[mask];p=a[a.paired];ss=s[s.set==n].iloc[0];cl=p.groupby("clone_id").size();state="old_state" if n in ["original_v1","strict_in_v1"] else "reference_state"
 for key,value in {"RNA_cells":len(a),"paired_cells":len(p),"clones":len(cl),"expanded_cells":int(cl[cl>=2].sum()),"cross_state_clones":int((p.groupby("clone_id")[state].nunique()>=2).sum())}.items():check(n+"_"+key,int(ss[key])==value)
ss=s[s.set=="original_v1"].iloc[0]
check("V1_exact_reproduction",[int(ss[x])for x in ["RNA_cells","paired_cells","clones","expanded_cells","cross_state_clones"]]==[1331,849,476,484,82])
inv=pd.read_csv(t/"PERMUTATION_INVARIANTS.csv");check("200_permutations_preserve_clone_and_state_sizes",(inv.permutations.eq(200)&inv.clone_sizes_preserved&inv.state_sizes_preserved).all())
cov=pd.read_csv(t/"PROGRAM_GENE_COVERAGE.csv");check("all_programs_sufficient_feature_coverage",cov.groupby("program").present.mean().ge(.8).all())
old=json.loads((root/"receipts/V1_PRESERVATION_BEFORE.json").read_text());changes=[]
for rel,h in old.items():
 p=v1/rel
 if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=h:changes.append(rel)
check("V1_267_files_preserved",len(changes)==0)
for p in (root/"figures").glob("*.png"):
 from PIL import Image
 im=Image.open(p);check(p.name+"_nonempty",im.width>500 and im.height>300)
(root/"receipts/LOCAL_QA.json").write_text(json.dumps({"status":"PASS" if all(x["pass"]for x in checks)else"FAIL","checks":checks,"old_changes":changes},indent=2),encoding="utf-8")
print(json.dumps({"checks":len(checks),"failed":[x for x in checks if not x["pass"]],"old_changes":changes}))
assert all(x["pass"]for x in checks)
