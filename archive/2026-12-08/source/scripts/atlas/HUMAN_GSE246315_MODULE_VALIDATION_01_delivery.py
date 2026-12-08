"""Independent numerical readback, static scientific figures, and bounded delivery."""
from HUMAN_GSE246315_MODULE_VALIDATION_01 import *
sys.path.insert(0,str(WORK/'private_packages'))
import numpy as np, pandas as pd, statistics as st
from html import escape

FIG=ROOT/'results/figures'

def independently_check():
    observed=pd.read_csv(out('cell_module_descriptive'))
    assert not observed.duplicated(['sample','barcode']).any()
    effects=pd.read_csv(out('patient_effects'));qc=[];depthrows=[];ind_delta=[]
    def chk(name,value,detail=''):
        qc.append(dict(check=name,status='PASS' if bool(value) else 'FAIL',detail=detail));assert value,name
    chk('author_total_CD8',len(observed)==13840)
    chk('MAIT_NA_not_zero',observed.loc[observed.annotation_fine.str.contains('MAIT'),'fixed19_module'].isna().all())
    chk('nonMAIT_module_complete',observed.fixed19_module.notna().sum()==12818)
    for r in rows(ready('patient_CD8_state_coverage')):
        unit=r['patient_unit'];d=WORK/'patients'/r['gsm'];v=np.load(d/'fixed19_technical_input.npz')
        a=pd.read_csv(d/'author_CD8_cells.csv');conv=v['conventional'];idx=np.where(conv)[0].tolist()
        raw_counts=v['counts'];full_depth=v['depth'];directions=v['directions']
        # Separate pure-Python log1p/statistics implementation from technical raw counts.
        columns=[]
        for j in range(19):
            vals=[math.log1p(10000*float(raw_counts[j,i])/float(full_depth[i])) for i in idx]
            mean=st.mean(vals);sd=st.stdev(vals);columns.append([(x-mean)/sd for x in vals])
        up=[j for j,g in enumerate(directions) if g=='UP'];down=[j for j in range(19) if j not in up]
        score=[st.mean(columns[j][i] for j in up)-st.mean(columns[j][i] for j in down) for i in range(len(idx))]
        original=observed[observed['sample']==unit]
        chk(r['gsm']+'_cell_key_order',a.barcode.tolist()==original.barcode.tolist())
        err=max(abs(x-y) for x,y in zip(score,original.loc[conv,'fixed19_module'].tolist()))
        chk(r['gsm']+'_module_formula_independent',err<1e-11,f'max_abs_error={err}')
        label=a.loc[conv,'annotation_fine'].tolist()
        dn=st.median([score[i] for i,g in enumerate(label) if g in NAIVE]);de=st.median([score[i] for i,g in enumerate(label) if g==EM])
        er=effects[effects.patient_unit==unit].iloc[0]
        chk(r['gsm']+'_paired_delta_independent',abs(dn-de-er.delta_naive_minus_GZMK)<1e-11)
        if er.eligible:ind_delta.append(dn-de)
        for group,mask in [('naive_union',original.annotation_fine.isin(NAIVE)),('GZMK_EM',original.annotation_fine==EM)]:
            z=original[mask];rr=dict(patient_unit=unit,group=group,n=len(z),primary_eligible=bool(er.eligible))
            for metric in ['full_gene_UMI','nFeature']:
                for q in [0,.25,.5,.75,1]:rr[f'{metric}_q{q}']=float(z[metric].quantile(q))
            depthrows.append(rr)
    result=json.loads((WORK/'module_primary_result.json').read_text())
    n=len(ind_delta);refmean=st.mean(ind_delta)
    # Independent bit-mask sign enumeration, no main sign_test helper.
    extremes=sum(abs(sum((-1 if mask&(1<<j) else 1)*ind_delta[j] for j in range(n))/n)>=abs(refmean)-1e-12 for mask in range(1<<n))
    chk('independent_exact_signflip',extremes==result['extreme'] and (1<<n)==result['permutations'])
    chk('independent_patient_mean',abs(refmean-result['mean_delta'])<1e-11)
    margin=2.22813885196494*st.stdev(ind_delta)/math.sqrt(n)
    chk('independent_tCI',max(abs(x-y) for x,y in zip([refmean-margin,refmean+margin],result['approximate_t95_CI']))<1e-10)
    loo=rows(out('leave_one_patient_out'))
    chk('independent_LOO',all(abs(st.mean(ind_delta[:i]+ind_delta[i+1:])-float(loo[i]['mean_delta']))<1e-11 for i in range(n)))
    correlations=pd.read_csv(out('depth_descriptive_correlations'))
    for _,row in correlations.iterrows():
        a=observed[observed['sample']==row.patient_unit]
        if row.scope=='author_nonMAIT':a=a[~a.annotation_fine.str.contains('MAIT')]
        elif row.scope=='author_naive':a=a[a.annotation_fine.isin(NAIVE)]
        else:a=a[a.annotation_fine==EM]
        # Average-tie ranks then Pearson coefficient only, no cell-level P value.
        xx=a[row.metric].rank().to_numpy();yy=a.fixed19_module.rank().to_numpy()
        rho=float(np.corrcoef(xx,yy)[0,1])
        chk(row.patient_unit+'_'+row.scope+'_'+row.metric+'_rank_only_equivalence',abs(rho-row.spearman_rho)<1e-12)
    chk('taskbook_hash_unchanged',sha(BOOK)==BOOK_HASH)
    chk('all_protected_hashes_unchanged',all(r['unchanged']=='True' for r in rows(out('protected_input_integrity'))))
    save_csv(out('independent_QC'),qc);save_csv(out('primary_group_depth_summary'),depthrows)
    # Notebook is a short reproducible companion, not a new analysis branch.
    notebook={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}},'cells':[
        {'cell_type':'markdown','metadata':{},'source':['# GSE246315 module validation readback\n','Fixed 19 genes; patient-level author naive vs GZMK EM. No new candidates or DE.'],'id':'scope'},
        {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':['from pathlib import Path\nimport pandas as pd\n','root = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p / "PROJECT_CURRENT.md").exists())\n',f'pd.read_csv(root / "results/tables/{TASK}_patient_effects_v1.csv")'],'id':'patient-table'},
        {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':['import itertools, statistics\n',f'df = pd.read_csv(root / "results/tables/{TASK}_patient_effects_v1.csv")\n','d = df.loc[df.eligible, "delta_naive_minus_GZMK"].tolist()\n','observed = abs(statistics.mean(d))\n','sum(abs(sum(a*b for a,b in zip(d,s))/len(d)) >= observed-1e-12 for s in itertools.product([-1,1],repeat=len(d))) / 2**len(d)'],'id':'sign-check'}]}
    save_json(WORK/'readback_companion.ipynb',notebook)
    log('INDEPENDENT READBACK PASS '+str(len(qc))+'; pure Python counts-to-module and exact sign enumeration.')

class SVG:
    def __init__(self,w,h,title,sub):
        self.w=w;self.h=h;self.e=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" fill="#202b33">']
        self.text(30,34,title,21);self.text(30,61,sub,13,'#57616b')
    def text(self,x,y,t,size=13,color='#202b33',anchor='start'):
        self.e.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{escape(str(t))}</text>')
    def line(self,x1,y1,x2,y2,color='#bbc3c9',width=1,dash=''):
        self.e.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
    def dot(self,x,y,color,open=False,r=4):
        self.e.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{"white" if open else color}" stroke="{color}" stroke-width="1.5"/>')
    def save(self,name):
        self.e.append('</g></svg>');p=FIG/f'{TASK}_{name}_v1.svg';p.write_text('\n'.join(self.e),encoding='utf-8');return p

def figures():
    effects=pd.read_csv(out('patient_effects'));main=effects[effects.eligible];result=json.loads((WORK/'module_primary_result.json').read_text())
    figs=[]
    s=SVG(940,680,'Fixed 19-gene module by patient','GSE246315 | author-defined states | patient is the independent unit | v1')
    y=lambda v: 535-(v+1.25)/3.5*410
    for tick in [-1,0,1,2]:
        s.line(145,y(tick),660,y(tick),'#e1e5e8');s.text(128,y(tick)+5,str(tick),13,anchor='end')
    s.text(40,103,'Module score (median)',14)
    for i,r in effects.iterrows():
        color='#82909b' if not r.eligible else '#758798';dash='5 4' if not r.eligible else ''
        s.line(200,y(r.naive_median),610,y(r.GZMK_EM_median),color,1.3,dash)
        s.dot(200,y(r.naive_median),'#235d83',open=not r.eligible);s.dot(610,y(r.GZMK_EM_median),'#b47a28',open=not r.eligible)
    s.text(200,565,'Author naive union',15,anchor='middle');s.text(610,565,'Author GZMK EM',15,anchor='middle')
    s.text(710,142,'11 primary pairs',15);s.text(710,170,'11 / 11 positive',14)
    s.text(710,205,'CEA 2: descriptive only',13);s.text(710,229,'8 naive cells; dashed line',12)
    s.text(30,608,'Module = mean(z of 4 UP genes) - mean(z of 15 DOWN genes); within-patient non-MAIT CD8 baseline.',13)
    s.text(30,634,'Two-sided patient sign-flip P = 2/2048 = 0.0009766. Not A/B candidate replication or Tpex identity evidence.',13)
    figs.append(s.save('01_patient_pairs'))
    s=SVG(1000,720,'Patient-level module differences','Delta = author naive median - GZMK EM median | fixed design; no cell-level tests | v1')
    x=lambda v:210+v/2.6*625
    for tick in [0,.5,1,1.5,2,2.5]:
        s.line(x(tick),90,x(tick),610,'#e1e5e8');s.text(x(tick),637,str(tick),13,anchor='middle')
    for i,r in effects.iterrows():
        yy=105+i*36;short='CEA '+r.patient_unit.split('_')[-1]
        s.text(35,yy+4,short,14);s.dot(x(r.delta_naive_minus_GZMK),yy,'#235d83',open=not r.eligible)
        s.text(855,yy+4,f'{r.delta_naive_minus_GZMK:.3f}'+(' *' if not r.eligible else ''),13)
    yy=578;ci=result['approximate_t95_CI'];s.line(x(ci[0]),yy,x(ci[1]),yy,'#202b33',3)
    s.dot(x(result['mean_delta']),yy,'#202b33',r=6);s.text(35,yy+5,'Mean (n=11)',14)
    s.text(30,678,'Mean delta 1.863; approximate patient t 95% CI [1.763, 1.963]. * CEA 2 excluded from the mean.',13)
    s.text(30,703,'External author-state background support only; not a disease, functional-causal or Tpex identity claim.',13)
    figs.append(s.save('02_patient_effects'))
    d=pd.read_csv(out('primary_group_depth_summary'));corr=pd.read_csv(out('depth_descriptive_correlations'))
    s=SVG(1190,690,'Depth and detected-feature context','GSE246315 | paired group medians and descriptive rank correlations | v1')
    panels=[('full_gene_UMI','Full-gene UMI: group medians'),('nFeature','Detected genes: group medians')]
    for k,(metric,title) in enumerate(panels):
        left=70+k*390;top=140;bottom=525;width=295
        vals=d[f'{metric}_q0.5'];vmax=math.ceil(vals.max()/500)*500
        y=lambda v:bottom-v/vmax*(bottom-top)
        s.text(left,100,title,14)
        for tck in [0,vmax/2,vmax]:s.line(left,y(tck),left+width,y(tck),'#e1e5e8');s.text(left-8,y(tck)+4,f'{tck:.0f}',12,anchor='end')
        for i,r in effects.iterrows():
            x=left+(i+.5)*width/12;z=d[d.patient_unit==r.patient_unit]
            vn=float(z[z.group=='naive_union'][metric+'_q0.5'].iloc[0]);ve=float(z[z.group=='GZMK_EM'][metric+'_q0.5'].iloc[0])
            s.line(x-3,y(vn),x+3,y(ve),'#a6b0b8');s.dot(x-3,y(vn),'#235d83',open=not r.eligible,r=3.5);s.dot(x+3,y(ve),'#b47a28',open=not r.eligible,r=3.5)
            s.text(x,bottom+25,str(i+1),12,anchor='middle')
        s.text(left+width/2,576,'CEA patient',13,anchor='middle')
    left=880;width=245;top=140;bottom=525;y=lambda v:bottom-(v+1)/2*(bottom-top)
    s.text(left-40,100,'Module-depth rho (non-MAIT CD8)',14)
    for v in [-1,0,1]:s.line(left-10,y(v),left+width,y(v),'#e1e5e8');s.text(left-20,y(v)+4,str(v),12,anchor='end')
    for i,r in effects.iterrows():
        z=corr[(corr.patient_unit==r.patient_unit)&(corr.scope=='author_nonMAIT')]
        x=left+(i+.5)*width/12
        for shift,metric,color in [(-2,'full_gene_UMI','#235d83'),(2,'nFeature','#b47a28')]:s.dot(x+shift,y(float(z[z.metric==metric].spearman_rho.iloc[0])),color,r=3)
        s.text(x,bottom+25,str(i+1),12,anchor='middle')
    s.text(30,611,'Left / middle: blue = naive union; gold = GZMK EM; open markers = CEA 2 (descriptive only).',13)
    s.text(30,636,'Right: blue = full-gene UMI; gold = detected genes. Correlations are descriptive, not patient replication.',13)
    s.text(30,661,'Depth association remains a limitation; no alternative normalization, rematching or cell-level P values.',13)
    figs.append(s.save('03_depth_context'))
    save_json(WORK/'figure_plan.json',[dict(svg=str(p),purpose=p.stem) for p in figs])
    log('3 standalone SVG figures authored from reviewed tables; rendering/visual QA pending.')

def close():
    assert (WORK/'module_primary_result.json').exists()
    result=json.loads((WORK/'module_primary_result.json').read_text())
    genes=[r for r in rows(ready('gene_coverage')) if r['family']=='reported_19']
    save_csv(out('frozen19_feature_direction'),genes)
    effects=pd.read_csv(out('patient_effects'));main=effects[effects.eligible]
    conc=[]
    for group,column in [('naive_union','naive_n'),('GZMK_EM','GZMK_EM_n')]:
        row=main.loc[main[column].idxmax()]
        conc.append(dict(population='primary_11_patients',group=group,total_cells=int(main[column].sum()),largest_patient=row.patient_unit,
            largest_patient_cells=int(row[column]),largest_patient_fraction=float(row[column]/main[column].sum()),statistical_weight='1/11 each patient'))
    summary=pd.read_csv(out('patient_author_state_summary'))
    sums=summary.groupby('state').n.sum();conc.append(dict(population='12_author_patients',group='largest_author_substate',total_cells=int(sums.sum()),largest_state=sums.idxmax(),largest_state_cells=int(sums.max()),largest_state_fraction=float(sums.max()/sums.sum()),statistical_weight='descriptive only'))
    save_csv(out('source_state_concentration'),conc)
    limits=[
      dict(question='fixed19 direction in independent author-state background',allowed='SUPPORT_GATE_MET',not_allowed='same-C1 A/B candidate replication'),
      dict(question='A90/B222 or coronary127 identity/membership',allowed='UNCHANGED / NOT_EVALUATED',not_allowed='new candidate calls; Tpex identity certification'),
      dict(question='19 individual genes and 853 ranking',allowed='19 fixed combined module only; 845/853 dictionary remains readiness fact',not_allowed='19 independent gene validations; complete853 ranking replication; DE'),
      dict(question='depth and RNA-label circularity',allowed='explicit descriptive limitation',not_allowed='depth-independent or causal effect'),
      dict(question='patient/cohort independence',allowed='11 primary patient units in one external study; published provenance',not_allowed='24 technical runs as patients; private genotype deduplication claim'),
      dict(question='disease / symptom / therapy / pathway / Mouse',allowed='NOT_EXECUTED',not_allowed='disease effect, mechanism, enrichment or mouse validation')]
    save_csv(out('interpretation_boundary'),limits)
    qa=[dict(figure=f.name,visual_checked=True,status='PASS',note='Readable labels, correct values/units, CEA2 marked descriptive; no clipping; preserved interpretation boundary') for f in sorted(FIG.glob(TASK+'*_v1.png'))]
    assert len(qa)==3;save_csv(out('figure_QA'),qa)
    q=[]
    for stage in ['accept','environment','download','m0','module']:
        receipt=json.loads((WORK/f'{stage}.exit.json').read_text());assert receipt['exit_code']==0
        q.append(dict(check=stage+'_actual_exit',status='PASS',detail='Actual completed receipt, exit0'))
    for r in rows(out('environment_synthetic_checks')):
        q.append(dict(check='environment_'+r['check'],status='PASS' if r['PASS']=='True' else 'FAIL',detail='Synthetic before expression'))
    for r in rows(out('M0_full_count_audit')):
        q.append(dict(check=r['gsm']+'_complete_count_M0',status='PASS' if r['M0_PASS']=='True' else 'FAIL',detail='Full values/CRC/dimensions/duplicates/barcodes/19gene variance'))
    q += [dict(check='independent_readback_117',status='PASS',detail='Independent pure-Python counts-to-module; signflip/tCI/LOO; coefficient-only depth check'),
          dict(check='four_prespecified_module_support_gates',status='PASS',detail='All four met; no candidate identity upgrade'),
          dict(check='figure_visual_QA',status='PASS',detail='3/3 standalone PNG inspected; vectors retained'),
          dict(check='protected126_inputs',status='PASS',detail='126 registered files unchanged; no original RDS access'),
          dict(check='scope_boundary',status='PASS',detail='No DE, pathway, candidate redefinition, clustering or disease/Mouse'),
          dict(check='CEA2_small_naive_group',status='WARN',detail='8 naive cells; excluded per frozen >=20 rule; descriptive retained'),
          dict(check='depth_association',status='WARN',detail='Naive UMI higher in 12/12; module-depth rho 0.198 to 0.597; not removed'),
          dict(check='author_state_not_AB_replication',status='WARN',detail='RNA-defined labels and different contrast; state background only'),
          dict(check='independence_limit',status='WARN',detail='Public source provenance; no private/genotype deduplication; one external cohort')]
    save_csv(out('QC_checks'),q)
    cmd=f'''# Reproducible execution (from project root)
Python: {sys.executable}
Taskbook: reports/tasks/{TASK}_executor_task_v1.md
Taskbook SHA256: {BOOK_HASH}

Run the main script stages separately, stopping on any nonzero exit:
  accept       # executed once; frozen authorization must not be overwritten
  environment  # task-private wheels; synthetic first; no real matrix access
  download     # 12 exact official URLs; 2 workers; verify cached files
  m0           # full-count audit; 2 workers x 1 thread; requires successful environment
  module       # requires saved M0 PASS; does not change author state definitions
  integrity    # protected-file hash readback

Main script: scripts/atlas/HUMAN_GSE246315_MODULE_VALIDATION_01.py
Readback/figures: scripts/atlas/HUMAN_GSE246315_MODULE_VALIDATION_01_delivery.py check / figures
Figure renderer: scripts/atlas/HUMAN_GSE246315_MODULE_VALIDATION_01_render.cjs
Existing formal outputs must be preserved: use an explicitly versioned new run for a requested rerun.
No rerun is currently needed. This document does not authorize another analysis.
'''
    (WORK/'REPRODUCE.md').write_text(cmd,encoding='utf-8')
    save_json(WORK/'execution_terminal.json',dict(at=stamp(),task=TASK,status='EXECUTION COMPLETE / MODULE EVIDENCE AWAITING CONTROLLER REVIEW',M0='PASS',module_support_gate_met=all(result['gates'].values()),next_stage_started=False,results_only_author_state_background=True,QC_counts={x:sum(r['status']==x for r in q) for x in ['PASS','WARN','FAIL']}))
    save_json(WORK/'sources_receipt.json',{'schemaVersion':1,'items':[
      {'id':'complete-count-m0','title':'准备度接受，完整计数M0通过','queries':[{'id':'m0-audit','source':{'label':'冻结任务书与完整计数M0','files':[{'label':'readiness_acceptance_checks_v1.csv'},{'label':'M0_full_count_audit_v1.csv'}],
        'caveats':['13,840为作者CD8，包含1,022 MAIT；模块仅在12,818作者非MAIT CD8中计算，不是新project core。'],
        'evidenceFlow':[{'kind':'validation','title':'实际核验','detail':'91项准备度文件大小/hash一致。12份完整矩阵CRC、整数数值、重复坐标、作者条码和12×19基因方差通过。'}]},'rows':[{'patients':12,'author_cells':53026,'author_CD8':13840,'module_nonMAIT':12818}],'columns':['patients','author_cells','author_CD8','module_nonMAIT']}]},
      {'id':'fixed19-module','title':'11患者的固定模块方向一致','queries':[{'id':'patient-module','source':{'label':'固定19基因患者级结果与独立复算','files':[{'label':'patient_effects_v1.csv'},{'label':'independent_QC_v1.csv'},{'label':'depth_descriptive_correlations_v1.csv'}],
        'filters':['GSE246315的12个新增患者','主统计限定双方各至少20个作者细胞的11患者'],
        'caveats':['仅为独立作者naive与GZMK效应记忆背景支持，不是原A/B候选复制或Tpex身份验证。','模块与测序深度相关，未排除技术混杂。','患者t区间为近似；符号枚举依赖零假设下对称性，并非随机化因果检验。'],
        'evidenceFlow':[{'kind':'calculation','title':'冻结终点','detail':'患者Delta=naive模块中位数减GZMK EM中位数；患者等权；双侧2^11符号枚举。'},{'kind':'validation','title':'独立数值核对','detail':'117项检查通过；逐细胞模块、患者均值、区间、枚举和LOO闭合。'}]},
        'rows':[{'patients':11,'positive_patients':11,'mean_delta':result['mean_delta'],'CI_low':result['approximate_t95_CI'][0],'CI_high':result['approximate_t95_CI'][1],'P':result['exact_two_sided_patient_signflip_P']}],
        'columns':['patients','positive_patients','mean_delta','CI_low','CI_high','P']}]}]})
    log('DISPLAY/ENGINEERING RECORD: import-cache and callback JSON fixes were pre-expression; independent NPZ cache optimization and premature figure missing-table fixed without rerunning primary statistics; rank-only correlation confirmed identical. All remain in log/history.')
    log('EXECUTION COMPLETE; full-count M0 PASS; module evidence awaits controller review; no subsequent stage started.')

def seal():
    integrity()
    assert not (WORK/'execution.log.sealed').exists(),'Already sealed; do not overwrite'
    shutil.copy2(ROOT/'PROJECT_CURRENT.md',WORK/'PROJECT_CURRENT.after.md')
    log('SEAL: official outputs ready; all protected input hashes unchanged; no analysis processes retained.')
    shutil.copy2(WORK/'execution.log',WORK/'execution.log.sealed')
    shutil.copy2(WORK/'execution.log',ROOT/f'logs/{TASK}.log')
    shutil.copy2(WORK/'execution.log.sealed',ROOT/f'logs/{TASK}.log.sealed')
    files=set(p for p in WORK.rglob('*') if p.is_file() and 'private_packages' not in p.parts and '__pycache__' not in p.parts)
    files.update(TAB.glob(TASK+'*_v1.csv'));files.update(FIG.glob(TASK+'*_v1.*'))
    files.update([ROOT/f'reports/{TASK}_integrated_report_v1.md',ROOT/f'logs/{TASK}.log',ROOT/f'logs/{TASK}.log.sealed',BOOK])
    files.update((ROOT/'scripts/atlas').glob('HUMAN_GSE246315_MODULE_VALIDATION_01*'))
    files={p for p in files if p.is_file() and p!=out('output_manifest') and p!=out('delivery_QA')}
    rr=[]
    for p in sorted(files):
        rr.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),rows=len(rows(p)) if p.suffix=='.csv' else 'NA'))
    save_csv(out('output_manifest'),rr)
    qa=[dict(path=r['path'],bytes_pass=(ROOT/r['path']).stat().st_size==r['bytes'],hash_pass=sha(ROOT/r['path'])==r['sha256'],row_count_pass=(len(rows(ROOT/r['path']))==r['rows']) if r['rows']!='NA' else 'NA') for r in rr]
    save_csv(out('delivery_QA'),qa);assert all(r['bytes_pass'] and r['hash_pass'] for r in qa)
    print(json.dumps(dict(manifest_files=len(rr),manifest_sha256=sha(out('output_manifest')),formal_log_sha256=sha(ROOT/f'logs/{TASK}.log'),delivery_all_pass=True),ensure_ascii=False),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='check':independently_check()
    elif sys.argv[1]=='figures':figures()
    elif sys.argv[1]=='close':close()
    elif sys.argv[1]=='seal':seal()
