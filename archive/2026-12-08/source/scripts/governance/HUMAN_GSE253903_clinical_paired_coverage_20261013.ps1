param([string]$ProjectRoot='C:/Users/CYZ20/Documents/单细胞测序')
$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest
$task='HUMAN-GSE253903-CLINICAL-PAIRED-COVERAGE-01'
$run=Join-Path $ProjectRoot 'results/HUMAN_GSE253903_CLINICAL_PAIRED_COVERAGE_01_v1'
$reportPath=Join-Path $ProjectRoot "reports/${task}_coverage_review_v1.md"
if(Test-Path (Join-Path $run 'completion_receipt.json')){throw 'Completed output exists; do not overwrite.'}
New-Item -ItemType Directory -Path $run -Force | Out-Null
$sources=[ordered]@{
 metadata='results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'
 whole='results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_patient_coverage_v1.csv'
 state='results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_patient_cluster_reference_availability_v1.csv'
 primary='results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_library_design_v1.csv'
 depth='results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_S1_library_design_v1.csv'
 u='results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_six_patient_denominators_v1.csv'
 delta_header='results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_all_feature_patient_descriptive_delta_v1.csv.gz'
 u_delta_header='results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_patient_paired_logCPM_delta_v1.csv'
 common_report='reports/HUMAN-GSE253903-C1-COMMON-SUPPORT-IDENTIFIABILITY-01_completion_v1.md'
}
$hashes=@(foreach($key in $sources.Keys){$p=Join-Path $ProjectRoot $sources[$key];[pscustomobject]@{key=$key;path=$sources[$key];sha256=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLower()}})
$controls=@(foreach($name in @('PROJECT_CURRENT.md','STATUS.md')){[pscustomobject]@{path=$name;sha256=(Get-FileHash (Join-Path $ProjectRoot $name)).Hash.ToLower()}})
function ReadSource($key){@(Import-Csv -LiteralPath (Join-Path $ProjectRoot $sources[$key]))}
$meta=ReadSource 'metadata';$whole=ReadSource 'whole';$state=ReadSource 'state';$primary=ReadSource 'primary';$depth=ReadSource 'depth';$u=ReadSource 'u'
$checks=[Collections.Generic.List[object]]::new()
function AssertCheck([bool]$passed,[string]$name){$checks.Add([pscustomobject]@{check=$name;passed=$passed});if(-not $passed){throw $name}}
AssertCheck ($meta.Count -eq 12) '12 patient metadata rows'
AssertCheck (@($meta.patient_unit_id|Select-Object -Unique).Count -eq 12) 'Unique patient keys'
AssertCheck (@($meta.gsm|Select-Object -Unique).Count -eq 12) 'Unique GSM keys'
$rows=@(foreach($m in $meta){
 $w=@($whole|Where-Object patient_unit_id -eq $m.patient_unit_id)
 $c=@($state|Where-Object { $_.patient_unit_id -eq $m.patient_unit_id -and $_.cluster -eq '1'})
 AssertCheck ($w.Count -eq 1 -and $c.Count -eq 1) "One-to-one join $($m.author_sample_id)"
 AssertCheck ($w[0].gsm -eq $m.gsm -and $c[0].gsm -eq $m.gsm -and $w[0].symptom -eq $m.symptom) "GSM and symptom agreement $($m.author_sample_id)"
 AssertCheck ([int]$w[0].n_core -eq [int]$m.n_core) "Whole core agreement $($m.author_sample_id)"
 $p=@($primary|Where-Object patient_unit_id -eq $m.patient_unit_id);$d=@($depth|Where-Object patient_unit_id -eq $m.patient_unit_id);$ur=@($u|Where-Object patient_unit_id -eq $m.patient_unit_id)
 $ab=[int]$c[0].n_AB;$ref=[int]$c[0].n_potential_reference;$uc=[int]$c[0].n_U
 AssertCheck ($ref -eq ([int]$c[0].n_C + $uc) -and [int]$c[0].n_core -eq $ab+$ref) "C1 arm closure $($m.author_sample_id)"
 $primaryUsed=($p.Count -eq 2);$uUsed=($ur.Count -eq 1)
 AssertCheck ($primaryUsed -eq ($ab -ge 5 -and $ref -ge 5)) "Existing primary eligibility $($m.author_sample_id)"
 AssertCheck ($uUsed -eq ($ab -ge 5 -and $uc -ge 10)) "Existing U eligibility $($m.author_sample_id)"
 $depthAB=$null;$depthRef=$null;$uDepthAB=$null;$uDepthRef=$null;$uDepthEligible=$null
 if($primaryUsed){
  $pc=@($p|Where-Object candidate_status -eq 'Candidate');$pr=@($p|Where-Object candidate_status -eq 'Reference')
  AssertCheck ($pc.Count -eq 1 -and $pr.Count -eq 1 -and [int]$pc[0].n_cells -eq $ab -and [int]$pr[0].n_cells -eq $ref) "Frozen library counts $($m.author_sample_id)"
  $dc=@($d|Where-Object candidate_status -eq 'Candidate');$dr=@($d|Where-Object candidate_status -eq 'Reference')
  AssertCheck ($dc.Count -eq 1 -and $dr.Count -eq 1) "Existing S1 pair $($m.author_sample_id)"
  $depthAB=[int]$dc[0].n_cells;$depthRef=[int]$dr[0].n_cells
 }
 if($uUsed){
  AssertCheck ([int]$ur[0].AB -eq $ab -and [int]$ur[0].U -eq $uc -and [int]$ur[0].old_mixed_reference -eq $ref) "Frozen U counts $($m.author_sample_id)"
  $uDepthAB=[int]$ur[0].S_depth_AB;$uDepthRef=[int]$ur[0].S_depth_U;$uDepthEligible=$ur[0].S_depth_eligible -eq 'TRUE'
 }
 $reason=if($primaryUsed){'原配对表达差值已保存'}elseif($ab -lt 5 -and $ref -lt 5){'C1候选与参照均不足原门槛'}else{'C1候选不足原5细胞门槛'}
 [pscustomobject]@{patient=$m.author_sample_id;patient_unit_id=$m.patient_unit_id;gsm=$m.gsm;symptom=$m.symptom;symptom_zh=$(if($m.symptom -eq 'Symptomatic'){'有症状'}else{'无症状'});age=[int]$m.age_years;sex=$m.sex;core=[int]$m.n_core;AB_all=[int]$w[0].n_AB;C1_total=[int]$c[0].n_core;C1_AB=$ab;C1_CU_reference=$ref;C1_U_reference=$uc;C1_C_reference=[int]$c[0].n_C;primary_pair_available=$primaryUsed;U_pair_available=$uUsed;S1_AB=$depthAB;S1_reference=$depthRef;U_depth_AB=$uDepthAB;U_depth_reference=$uDepthRef;U_depth_eligible=$uDepthEligible;availability_note=$reason;medication=$m.medication;stenosis_degree=$m.stenosis_degree;event_subtype=$m.event_subtype;event_date=$m.event_date;processing_date=$m.processing_date;pooling_status=$m.pooling_status}
})
AssertCheck (($rows|Measure-Object core -Sum).Sum -eq 2698 -and ($rows|Measure-Object AB_all -Sum).Sum -eq 312) 'Frozen 2698 and 312 closure'
$active=@($rows|Where-Object primary_pair_available);$activeU=@($rows|Where-Object U_pair_available)
AssertCheck ($active.Count -eq 7 -and ($active|Measure-Object C1_AB -Sum).Sum -eq 143 -and ($active|Measure-Object C1_CU_reference -Sum).Sum -eq 467) 'Primary 7 patient 143/467 closure'
AssertCheck ($activeU.Count -eq 6 -and ($activeU|Measure-Object C1_AB -Sum).Sum -eq 136 -and ($activeU|Measure-Object C1_U_reference -Sum).Sum -eq 237) 'U 6 patient 136/237 closure'
# Only the header of existing expression-effect summary files is inspected. No effect values are read or recomputed.
$f=[IO.File]::OpenRead((Join-Path $ProjectRoot $sources.delta_header));$gz=[IO.Compression.GzipStream]::new($f,[IO.Compression.CompressionMode]::Decompress);$sr=[IO.StreamReader]::new($gz)
try{$header=$sr.ReadLine()}finally{$sr.Dispose();$gz.Dispose();$f.Dispose()}
$primaryKeys=@($header.Split(',')|Select-Object -Skip 1|ForEach-Object {$_.Trim('"')})
$uHeader=Get-Content -LiteralPath (Join-Path $ProjectRoot $sources.u_delta_header) -TotalCount 1
$uKeys=@($uHeader.Split(',')|Select-Object -Skip 1|ForEach-Object {$_.Trim('"')})
AssertCheck (@(Compare-Object ($active.patient_unit_id|Sort-Object) ($primaryKeys|Sort-Object)).Count -eq 0) 'Saved primary patient delta columns match 7 patients'
AssertCheck (@(Compare-Object ($activeU.patient_unit_id|Sort-Object) ($uKeys|Sort-Object)).Count -eq 0) 'Saved U patient delta columns match 6 patients'
$summary=@(foreach($group in @('Symptomatic','Asymptomatic')){
 $all=@($rows|Where-Object symptom -eq $group);$p=@($all|Where-Object primary_pair_available);$ur=@($all|Where-Object U_pair_available)
 [pscustomobject]@{group=$group;all_patients=$all.Count;primary_patients=$p.Count;primary_candidates=($p|Measure-Object C1_AB -Sum).Sum;primary_reference=($p|Measure-Object C1_CU_reference -Sum).Sum;S1_patients=@($p|Where-Object {$_.S1_AB -ge 5 -and $_.S1_reference -ge 5}).Count;S1_candidates=($p|Measure-Object S1_AB -Sum).Sum;U_patients=$ur.Count;U_candidates=($ur|Measure-Object C1_AB -Sum).Sum;U_reference=($ur|Measure-Object C1_U_reference -Sum).Sum;U_depth_eligible_patients=@($ur|Where-Object U_depth_eligible -eq $true).Count}
})
foreach($h in $hashes){AssertCheck ((Get-FileHash (Join-Path $ProjectRoot $h.path)).Hash.ToLower() -eq $h.sha256) "Input unchanged $($h.key)"}
foreach($h in $controls){AssertCheck ((Get-FileHash (Join-Path $ProjectRoot $h.path)).Hash.ToLower() -eq $h.sha256) "Control unchanged $($h.path)"}
$coverage=[ordered]@{task=$task;scope='Existing metadata and coverage joins only; no new statistical inference';patients=$rows;group_coverage=$summary;sources=$hashes;checks=$checks;controls=$controls}
$utf8=[Text.UTF8Encoding]::new($false)
[IO.File]::WriteAllText((Join-Path $run 'clinical_candidate_reference_coverage.json'),($coverage|ConvertTo-Json -Depth 10),$utf8)
$lines=[Collections.Generic.List[string]]::new()
$lines.Add('# 临床分组与同患者候选—参照覆盖')
$lines.Add('')
$lines.Add('2026-10-13。仅整理GSE253903现有冻结表及检查已存差值表的患者列。没有读取表达矩阵、计算新效应/P值、改变候选或门槛；PROJECT_CURRENT与STATUS保持不变。')
$lines.Add('')
$lines.Add('## 结论')
$lines.Add('')
$lines.Add('**能做有限的小样本探索：原C1同患者比较有3位有症状、4位无症状；U参照比较有3位对3位。不能据此承诺稳定的症状关联，更不适合作为风险预测或疾病机制主结论。**')
$lines.Add('')
$lines.Add('已保存每位患者的候选减参照表达差值，具备后续画逐患者图及比较组间幅度的基础。本次只核表头/患者覆盖，未读取或比较这些差值大小。后续若授权，应事先固定少量非定义性端点及比较尺度，不重跑选群，不用全部细胞冒充独立患者。')
$lines.Add('')
$lines.Add('## 全部12位患者')
$lines.Add('')
$lines.Add('C1内参照来自同患者、同冻结C1。C+U为既有非候选参照，U为其中未定模式层，不是已认证的纯普通记忆。候选数不足者仍留在冻结全集，不因本表删细胞。')
$lines.Add('')
$lines.Add('|患者|临床组|core CD8|全core A+B|C1 A+B|C1 C+U参照|C1 U参照|已有C+U配对|已有U配对|')
$lines.Add('|---|---|---:|---:|---:|---:|---:|---|---|')
foreach($r in $rows){$yes=if($r.primary_pair_available){'有'}else{'无：候选/参照不足'};$uy=if($r.U_pair_available){'有'}else{'无'};$lines.Add("|$($r.patient)|$($r.symptom_zh)|$($r.core)|$($r.AB_all)|$($r.C1_AB)|$($r.C1_CU_reference)|$($r.C1_U_reference)|$yes|$uy|")}
$lines.Add('')
$lines.Add('原C+U配对沿用每患者候选≥5、参照≥5的既有覆盖；U分支沿用候选≥5、U≥10。本表不新增或降低门槛。这些是已有分析的测量覆盖要求，不是“≥3患者就保证统计可靠”的临床门禁。')
$lines.Add('')
$lines.Add('|可用比较|有症状|无症状|说明|')
$lines.Add('|---|---|---|---|')
$lines.Add('|原C1 C+U参照|3患者，31候选/165参照|4患者，112候选/302参照|既有患者差值列齐全；适合小样本探索|')
$lines.Add('|原C+U深度范围S1|同3患者，27候选/165参照|同4患者，104候选/302参照|已有模型，不是深度影响已消除|')
$lines.Add('|U参照|3患者，31候选/83参照|3患者，105候选/154参照|依赖性敏感性，不是另一队列|')
$lines.Add('|U参照深度范围资格|2患者合格|3患者合格|carotid_9仅剩4候选；原六患者深度模型未运行，不在本轮补跑|')
$lines.Add('')
$lines.Add('有症状C1患者：carotid_9、13、18。无症状：carotid_15、16、17、19；U分支因carotid_17只有8个U参照而不纳入。原12人6对6比例比较，与这里的3对4不是同一分析人群。')
$lines.Add('')
$lines.Add('## 能回答的新增问题')
$lines.Add('')
$lines.Add('以前比较的是候选比例，以及候选自身的程序强弱。这里可探索的是：**同一个患者里，候选比参照高/低多少，这个差距是否随症状分组不同？** 同患者对照减少某些患者共同背景差异，但并不会自动消除候选/参照的测序质量和状态组成差别。')
$lines.Add('')
$lines.Add('已有患者差值适合作为计划中的输入；不把“有症状组显著、无症状组不显著”当成两组差异。真正的问题是两个临床组的候选—参照差值之差，后续需一个明确的组间比较或等价交互项。本轮没有运行。')
$lines.Add('')
$lines.Add('## 还缺什么，哪些不需要重做')
$lines.Add('')
$lines.Add('- 不缺基础表达和患者配对：7人的现有全基因患者差值列与冻结文库表完全对应，6人的U差值列也对应。无需重新下载、重新QC、重聚类或重新筛A/B。')
$lines.Add('- 真正有限的是独立患者：3对4，U为3对3。总细胞不算太少，但很多细胞不能替代更多患者。可以描述和有限探索；不适合大量临床端点、多变量风险模型或稳定疾病效应宣称。')
$lines.Add('- 分组已明确：术前6个月卒中/TIA对无缺血事件史，两组都有颈动脉斑块。年龄、性别已记录；药物、狭窄程度、事件日期/细分、处理日期等在当前逐患者表中仍缺失，不能声称完全调整。')
$lines.Add('- 候选/参照质量与状态仍不完全一致。既有联合支持诊断在进一步限定质量、记忆/效应/细胞毒及近期激活后不足原六患者条件模型覆盖；它限制“排除这些因素后的独立效应”，不把所有描述性症状探索一律判死。')
$lines.Add('- 尚需冻结比较端点和尺度：若复用19个报告基因或CST7，它们已由同批RNA结果引起关注，后续临床检验必须标为探索性、限定多重检验范围，不能当盲法外部验证。不要先看症状方向再挑基因。')
$lines.Add('- 本轮不为增加人数纳入C1候选仅1–4个的患者，也不混入其他状态。其他GSE没有本表所需的同定义症状桥接，不能自动补成健康或无症状对照。')
$lines.Add('')
$lines.Add('## 唯一建议下一步（尚未执行）')
$lines.Add('')
$lines.Add('如决定继续，设计一个**7患者C1候选—参照差值的症状探索**：主口径保持原C+U，U为敏感性；先展示所有患者，再以预先固定的少量端点评价差异幅度及不确定性，不以显著为完成条件。已有数据足以开始这种有限探索；若目标升级为论文的稳健临床主结论，则需要更多临床分组明确、同状态两臂覆盖合格的患者及必要混杂资料。今天不启动、不生成执行许可。')
$lines.Add('')
$lines.Add('## 来源与核对')
$lines.Add('')
foreach($key in $sources.Keys){$rel='../'+$sources[$key];$lines.Add("- $($key)：[$([IO.Path]::GetFileName($sources[$key]))]($rel)")}
$lines.Add('')
$lines.Add("核对包括患者/GSM唯一键、临床标签一致、C1候选+参照闭合、2698/312全集、7患者143/467与6患者136/237闭合、已存差值表患者列、来源前后hash。通过$($checks.Count)项。只做表连接和计数整理，未增加科学统计。")
$lines.Add('')
$lines.Add('数据质量技能用于避免跨患者错配、混用全core和C1分母，以及将缺失协变量/未做敏感性误记成已完成；未扩成全项目审计。')
[IO.File]::WriteAllText($reportPath,($lines -join "`n")+"`n",$utf8)
$receipt=[ordered]@{task=$task;time=(Get-Date).ToString('o');status='COVERAGE ORGANIZED / LIMITED EXPLORATORY COMPARISON FEASIBLE / NO NEW STATISTICS';scientific_analysis_performed=$false;expression_read=$false;effect_values_read=$false;controls_unchanged=$true;checks_passed=$checks.Count;summary=$summary;report=$reportPath}
[IO.File]::WriteAllText((Join-Path $run 'completion_receipt.json'),($receipt|ConvertTo-Json -Depth 8),$utf8)
$manifest=@(foreach($f in @($reportPath,(Join-Path $run 'clinical_candidate_reference_coverage.json'),(Join-Path $run 'completion_receipt.json'),$PSCommandPath)){[pscustomobject]@{path=$f;bytes=(Get-Item $f).Length;sha256=(Get-FileHash $f).Hash.ToLower()}})
[IO.File]::WriteAllText((Join-Path $run 'output_manifest.json'),($manifest|ConvertTo-Json -Depth 4),$utf8)
$receipt | ConvertTo-Json -Depth 6
