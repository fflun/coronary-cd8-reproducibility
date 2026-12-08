from pathlib import Path
import json,hashlib,shutil,datetime
R=Path(__file__).resolve().parents[1];D=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
proc=json.loads((D/'remote_final_process_check.json').read_text())
assert len(proc['phases'])==5 and all(not x['task_process_still_running'] and x['exit']['exit']==0 for x in proc['phases'])
assert json.loads((D/'receipts/FINAL_QA.json').read_text())['all_passed']
assert not (D/'receipts/COMPLETE.json').exists(),'Already finalized; do not duplicate administrative update'
note='''## 当前完成／科学入口HOLD：2026-10-19 HUMAN-CD8-GSE196943-VALIDATION-01 R2

- 用户明确“启动”授权R2有限补注释，已实施；此条替代下方R1“R2未启动”的历史状态。实际服务器合成环境预检PASS，原counts SHA保持，23858基因全量导出且首基因保留；无新增细胞QC或双细胞检测。
- 已验证：21991发表精确成员上下文及9380宽CD8/10患者完成固定Seurat PCA/SNN/Louvain补注释，主res0.4与固定0.2/0.6敏感性证据导出。发现按患者完全分开的GNB2L1/RACK1、ATP5E/ATP5F1E同基因符号行；未擅自合并特征或更换参考。
- 已验证：8771临时T/CD8富集、487低谱系/mt富集记忆信号、122 T/B或T/髓系混合转录细胞；这不是已验收常规CD8或新增QC排除。记忆信号群存在D单患者、低谱系或混合身份限制，未锁定可比参照。最终常规CD8、参照、AB及配对数均NA；真实AB/edgeR/GSEA=0，原5/10/6及df5不变。
- 499项来源/算术检查PASS（同一执行者，非独立审计）；原193与R1的282件SHA保持。5个服务器阶段均exit0、任务进程退出。当前为ANNOTATION_EVIDENCE_COMPLETE / ENTRY_AND_REFERENCE_HOLD / STOPPED；GSE234077仍WAITING_AUTHOR_METADATA。
- [R2结果](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2/reports/RESULTS.md) · [逐群证据](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2/tables/CD8_cluster_manual_review.csv) · [患者准备](results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R2/tables/patient_readiness.csv)。待验证：基因身份可比性、常规CD8纯度及跨患者参照。建议下一步审定有界基因身份映射/合并规则后，决定是否仅重做注释与参照核查；未启动该修订或IFN验证。

'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=R/name;old=p.read_bytes();snapshot=D/'administrative_before'/('before_final_'+name);snapshot.write_bytes(old)
 text=old.decode('utf-8-sig')
 new=note+text if name=='PROJECT_CURRENT.md' else text+'\n\n'+note
 p.write_text(new,encoding='utf-8')
 changes.append(dict(path=name,before_sha256=hashlib.sha256(old).hexdigest(),after_sha256=sha(p),snapshot=str(snapshot.relative_to(D)),kind='administrative_update_scientific_inputs_unchanged'))
save(D/'receipts/ADMINISTRATIVE_CHANGES.json',changes)
save(D/'receipts/VISUAL_QA.json',dict(checked=['remote/cd8/UMAP_patient.png','remote/cd8/marker_dotplot.png','figures/symbol_split.png'],finding='Patient separation and lineage patterns reviewed; symbol heatmap axis spacing corrected before finalization',purpose='annotation evidence and layout only; not biological acceptance'))
save(D/'receipts/COMPLETE.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='ANNOTATION_EVIDENCE_COMPLETE_ENTRY_AND_REFERENCE_HOLD_STOPPED',context_cells=21991,broad_CD8_candidate_cells=9380,patients=10,formal_conventional_CD8=None,memory_reference=None,paired_patients=None,AB_starts=0,edgeR_starts=0,GSEA_starts=0,thresholds=dict(candidate_min=5,reference_min=10,pairs_min=6,df_min=5),technical_checks=499,all_task_processes_exited=True,scientific_block=['PATIENT_SPLIT_GENE_SYMBOL_FEATURES','CONVENTIONAL_CD8_AND_COMPARABLE_MEMORY_REFERENCE_UNRESOLVED'],next='Targeted revision decision on gene identity mapping and finite annotation only; no formal IFN validation'))
for p in (R/'scripts').glob('gse196943_r2_*'):
 if p.is_file():shutil.copy2(p,D/'code'/p.name)
manifest=[dict(path=str(p.relative_to(D)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(D.rglob('*')) if p.is_file() and p.name!='MANIFEST.json']
save(D/'MANIFEST.json',manifest)
assert all(sha(D/x['path'])==x['sha256'] for x in manifest)
print(json.dumps(dict(finalized=True,artifacts=len(manifest),state='ENTRY_AND_REFERENCE_HOLD',processes_exited=5)))
