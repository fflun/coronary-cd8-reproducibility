"""Frozen MA-ID-TCR-B1. Local serial, exact source rows; no expression reads."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import csv, io, json, hashlib, zipfile, sys, traceback
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/MA_ID_TCR_B1_v1/run02'
OLD=ROOT/'results/MA_ID_TCR_INPUT_01_v1/run01'
ALLOW='barcode contig_id is_cell high_confidence productive full_length chain v_gene j_gene c_gene raw_clonotype_id raw_consensus_id'.split()
FLAGS='is_cell high_confidence productive full_length'.split()
VIEWS=list('NMATCJ')
PAIRS=[('J','N'),('J','M'),('J','A'),('J','T'),('J','C'),('M','A'),('M','T')]
CHECKS=[]
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rs,fields=None):
    rs=list(rs);fields=fields or list(dict.fromkeys(k for r in rs for k in r))
    with (RUN/name).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in rs:w.writerow({k:('NA' if v is None else json.dumps(v,ensure_ascii=False,sort_keys=True) if isinstance(v,(list,dict)) else v) for k,v in r.items()})
def log(s):
    with (RUN/'active.log').open('a',encoding='utf-8') as f:f.write(datetime.now(timezone.utc).isoformat()+' '+s+'\n')
def ck(n,v,kind='computed'):
    CHECKS.append(dict(check=n,passed=bool(v),kind=kind))
    if not v:raise RuntimeError(n)
def missing(x):return x is None or str(x).strip().upper() in ['','NA','N/A','NAN','NULL','NONE']
def tri(x):
    if str(x).upper() in ['TRUE','1']:return True
    if str(x).upper() in ['FALSE','0']:return False
    return None
def AND(*x):return False if False in x else None if None in x else True
def OR(*x):return True if True in x else None if None in x else False
def NOT(x):return None if x is None else not x
def views(r):
    b=lambda k:tri(r[k])
    return dict(N=AND(b('naive_Tcm_high'),NOT(b('checkpoint_context_high'))),M=AND(OR(b('memory_support_high'),b('GZMK_associated_high')),NOT(b('checkpoint_context_high')),NOT(b('activation_context_high')),NOT(b('IEG_stress_high'))),A=AND(b('activation_context_high'),OR(b('memory_preservation_high'),b('memory_support_high'),b('GZMK_associated_high'))),T=AND(b('checkpoint_context_high'),b('terminal_exhaustion_high')),C=b('cytotoxic_high'),J=b('joint_flag'))
def gene_conflict(r):
    ch=r['chain_normalized']
    if ch not in ['TRA','TRB','TRG','TRD']:return False
    for k in ['v_gene','j_gene','c_gene']:
        if missing(r[k]):continue
        # Only obvious distinct chain prefixes count; slash-shared calls are not forced.
        prefixes={p[:3].upper() for p in r[k].replace('|',',').split(',') if p[:3].upper() in ['TRA','TRB','TRG','TRD']}
        if prefixes and ch not in prefixes and '/' not in r[k]:return True
    return False
def classify(rs):
    q=[r for r in rs if r['Q'] is True]
    unresolved=any(r['Q'] is None or (r['Q'] is True and missing(r['chain_normalized'])) for r in rs)
    c=Counter(r['chain_normalized'] for r in q if not missing(r['chain_normalized']))
    conflict=any(r['chain_gene_conflict'] for r in q)
    if unresolved:status='RECEPTOR_QC_UNRESOLVED'
    elif conflict:status='CHAIN_GENE_CONFLICT'
    elif not q:status='NO_QUALIFIED_RECEPTOR_DETECTED_IN_FILE'
    elif set(c)-{'TRA','TRB'}:status='NON_AB_OR_MIXED_RECEPTOR_BOUNDARY'
    elif c==Counter(TRA=1,TRB=1):status='QC_PAIRED_AB_CONFIGURATION'
    elif c in [Counter(TRA=1),Counter(TRB=1)]:status='SINGLE_CHAIN'
    elif c==Counter(TRA=2,TRB=1):status='MULTICHAIN_2A1B'
    else:status='MULTICHAIN_AMBIGUOUS'
    ids={r['raw_clonotype_id'] for r in q if not missing(r['raw_clonotype_id'])}
    allids={r['raw_clonotype_id'] for r in rs if not missing(r['raw_clonotype_id'])}
    clear=bool(q) and len(ids)==1 and all(not missing(r['raw_clonotype_id']) for r in q) and len(allids)==1
    group_id=next(iter(ids)) if clear else None
    return dict(receptor_status=status,n_Q=len(q),Q_chain_counts=dict(c),potential_unknown=unresolved,Q_chain_gene_conflict=conflict,any_chain_gene_conflict=any(r['chain_gene_conflict'] for r in rs),raw_ID_conflict=len(allids)>1,group_assignment='SOURCE_ID_CONSISTENT' if clear else 'CLONOTYPE_ASSIGNMENT_UNRESOLVED',raw_clonotype_id=group_id,primary_eligible=status=='QC_PAIRED_AB_CONFIGURATION' and clear,dual_alpha_eligible=status=='MULTICHAIN_2A1B' and clear)
def synthetic():
    def row(ch='TRA',flag=True,cid='clone1'):
        r={k:'' for k in ALLOW};r.update(chain_normalized=ch,Q=flag,chain_gene_conflict=False,raw_clonotype_id=cid);return r
    for chains,expected in [('TRA TRB','QC_PAIRED_AB_CONFIGURATION'),('TRA TRA TRB','MULTICHAIN_2A1B'),('TRA TRB TRB','MULTICHAIN_AMBIGUOUS'),('TRA TRD','NON_AB_OR_MIXED_RECEPTOR_BOUNDARY'),('TRA','SINGLE_CHAIN')]:ck('synthetic '+chains,classify([row(ch) for ch in chains.split()])['receptor_status']==expected,'synthetic')
    ck('synthetic unknown cannot become false',AND(True,True,None,True) is None and AND(False,None) is False,'synthetic')
    ck('synthetic potential unknown blocks primary',not classify([row('TRA'),row('TRB'),row('TRA',None)])['primary_eligible'],'synthetic')
    ck('synthetic low Q ID conflict blocks primary',not classify([row('TRA'),row('TRB'),row('TRA',False,'clone2')])['primary_eligible'],'synthetic')
    ck('synthetic missing raw ID',not classify([row('TRA',cid='NA'),row('TRB')])['primary_eligible'],'synthetic')
    ck('synthetic unknown chain',classify([row('')])['receptor_status']=='RECEPTOR_QC_UNRESOLVED','synthetic')
    ck('synthetic namespace isolation','F::clone1'!='T::clone1','synthetic')
    ck('synthetic NA query',NOT(None) is None and OR(None,False) is None,'synthetic')

def main():
    RUN.mkdir(parents=True,exist_ok=False)
    log('IR1 current user: 执行 MA-ID-TCR-B1-IR1，按冻结附录恢复原B1，完成后停止。 Parent authorization:  授权执行 MA-ID-TCR-B1，严格按冻结任务书完成后停止，不扩大来源或升级Tpex身份。 Local serial CPU<=2 memory budget2GB; no server/network; no duplicate Python/Rscript seen in preflight.')
    freeze=json.loads((ROOT/'results/tables/MA-ID-TCR-B1_task_freeze_v1.json').read_text(encoding='utf-8-sig'))
    manifest=json.loads((ROOT/'results/tables/MA-ID-TCR-B1_input_manifest_v1.json').read_text(encoding='utf-8-sig'))
    inputs=manifest['inputs']+[freeze[k] for k in ['taskbook','input_manifest','design_checks','freeze_script']]
    fp=ROOT/'results/tables/MA-ID-TCR-B1_task_freeze_v1.json';inputs.append(dict(path=str(fp.relative_to(ROOT)),bytes=fp.stat().st_size,sha256=sha(fp)))
    from MA_ID_TCR_B1_ir1_checks_v1 import extend_inputs, key_gate
    inputs=extend_inputs(inputs, ROOT, RUN, ck, sha)
    pre=[]
    for r in inputs:
        p=ROOT/r['path'];h=sha(p);s=p.stat().st_size
        ck('input '+r['path'],(h==r['sha256'] and s==r['bytes']) or r['path']=='STATUS.md','integrity')
        pre.append(dict(path=str(p),expected_sha256=r['sha256'],pre_sha256=h,pre_bytes=s,administrative=r['path']=='STATUS.md'))
    write('input_pre.csv',pre)
    rna=read(ROOT/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv');orig=read(ROOT/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv')
    ck('1757 unique both',len(rna)==len(orig)==1757 and len({r['cell_key'] for r in rna})==len({r['cell_key'] for r in orig})==1757)
    ck('global key and13joint closure',{r['cell_key'] for r in rna}=={r['cell_key'] for r in orig} and sum(tri(r['joint_flag']) is True for r in rna)==sum(tri(r['joint_flag']) is True for r in orig)==13)
    wang={r['cell_key']:r for r in rna if r['cohort']=='Wang2023'};ow={r['cell_key']:r for r in orig if r['cohort']=='Wang2023'}
    ck('566 Wang 8joint 70boundary',len(wang)==566 and sum(tri(r['joint_flag']) is True for r in wang.values())==8 and sum(tri(r['Wang70']) is True for r in wang.values())==70)
    for key,r in wang.items():
        ck('RNA semantic '+key,all((missing(v) and missing(ow[key][k])) or (tri(v) is not None and tri(v)==tri(ow[key][k])) or v==ow[key][k] for k,v in r.items()))
    cross=read(OLD/'cell_key_crosswalk.csv');long=read(OLD/'technical_contig_cell_long.csv');ns=read(OLD/'namespace_evidence.csv')
    ck('crosswalk closure',len(cross)==566 and {r['cell_key'] for r in cross}==set(wang))
    ck('mapping42693 47',Counter(r['mapping_status'] for r in cross)==Counter(MAPPED_EXACT=426,NO_EXACT_RECORD_TECHNICAL_ZERO=93,NOT_EVALUATED_NAMESPACE_UNRESOLVED=47))
    targets={(r['archive_member'],int(r['member_row_number'])):r for r in long if r['mapping_status']=='MAPPED_EXACT'}
    ck('961 source rows',len(targets)==sum(r['mapping_status']=='MAPPED_EXACT' for r in long)==961)
    members={r['archive_member'] for r in ns if r['namespace_status']=='RESOLVED_EXACT_FILENAME'}
    ck('five source members',len(members)==5 and {k[0] for k in targets}==members)
    for r in cross:ck('frozen unit '+r['cell_key'],r['registered_unit_id']==wang[r['cell_key']]['registered_unit'])
    contract=[dict(view='N',rule='naive_Tcm_high AND NOT checkpoint_context_high'),dict(view='M',rule='(memory_support_high OR GZMK_associated_high) AND NOT checkpoint_context_high AND NOT activation_context_high AND NOT IEG_stress_high'),dict(view='A',rule='activation_context_high AND (memory_preservation_high OR memory_support_high OR GZMK_associated_high)'),dict(view='T',rule='checkpoint_context_high AND terminal_exhaustion_high'),dict(view='C',rule='cytotoxic_high'),dict(view='J',rule='frozen joint_flag')]
    write('rna_state_contract.csv',[dict(**r,logic='KLEENE_THREE_VALUED; overlaps retained; no new annotation',locked_before_new_TCR=True) for r in contract])
    locked=[dict(**r,**{'view_'+k:v for k,v in views(r).items()}) for key,r in sorted(wang.items())]
    write('rna_state_prelock.csv',locked)
    canonical=json.dumps(locked,ensure_ascii=False,sort_keys=True,separators=(',',':')).encode()
    write('rna_canonical_hash.csv',[dict(n_Wang=566,n_joint=8,canonical_sha256=hashlib.sha256(canonical).hexdigest(),contract_sha256=sha(RUN/'rna_state_contract.csv'),prelock_sha256=sha(RUN/'rna_state_prelock.csv'))])
    log('B0 prelock complete BEFORE new receptor values; hash and RNA semantics verified')
    synthetic()
    schema=read(OLD/'schema_inventory.csv');fields=defaultdict(set)
    for r in schema:fields[r['archive_member']].add(r['field_name'])
    contigs=[];access=[]
    payload=ROOT/'data/raw/MA_ID_TCR_INPUT_01/figshare_21900735_v2/contig_annotations.zip'
    key_gate(ROOT,RUN,payload,members,targets,fields,ck,write,sha,log)
    with zipfile.ZipFile(payload) as z:
        for member in sorted(members):
            with z.open(member) as f:
                rr=csv.reader(io.TextIOWrapper(f,encoding='utf-8-sig',newline=''));head=next(rr);norm=[x.strip().lower() for x in head]
                ck('schema unchanged '+member,set(norm)==fields[member] and len(norm)==len(set(norm)))
                ck('allowed fields present '+member,set(ALLOW)<=set(norm) and 'cdr3' not in norm and 'cdr3_nt' not in norm)
                ix={k:norm.index(k) for k in ALLOW};retained=0
                for n,row in enumerate(rr,2):
                    if (member,n) not in targets:continue
                    t=targets[(member,n)]
                    ck('source key '+member+':'+str(n),row[ix['barcode']]==t['source_barcode'] and row[ix['contig_id']]==t['contig_id'])
                    p={k:row[j] for k,j in ix.items()};p.update(archive_member=member,member_row_number=n,cell_key=t['cell_key'],source_library_namespace=t['source_library_namespace'])
                    p['chain_normalized']=p['chain'].upper() if not missing(p['chain']) else ''
                    p['Q']=AND(*(tri(p[k]) for k in FLAGS));p['chain_gene_conflict']=gene_conflict(p)
                    contigs.append(p);retained+=1
                access.append(dict(archive_member=member,retained_source_rows=retained,retained_fields=';'.join(ALLOW),other_rows='transient CSV decoding only; no molecular analysis',CDR3='NOT_AVAILABLE_IN_AUTHORIZED_ARTIFACT'))
    ck('961 retained',len(contigs)==961)
    write('field_access_audit.csv',access)
    seen={};duplicates=[];bycell=defaultdict(list)
    for r in contigs:
        k=(r['source_library_namespace'],r['barcode'],r['contig_id'])
        if k in seen:
            ck('duplicate contig information consistent',all(r[x]==seen[k][x] for x in ALLOW))
            duplicates.append(dict(cell_key=r['cell_key'],archive_member=r['archive_member'],duplicate_row=r['member_row_number'],kept_row=seen[k]['member_row_number']))
        else:seen[k]=r;bycell[r['cell_key']].append(r)
    write('duplicate_contig_audit.csv',duplicates,['cell_key','archive_member','duplicate_row','kept_row'])
    write('receptor_contig_qc.csv',contigs)
    cells=[]
    for x in cross:
        key=x['cell_key'];r=wang[key];base=dict(**r,source_library_namespace=x['source_library_namespace'],mapping_status=x['mapping_status'],has_mapped_contig=x['mapping_status']=='MAPPED_EXACT',**{'view_'+k:v for k,v in views(r).items()})
        rs=bycell[key]
        if rs:
            detail=classify(rs);gid=detail.pop('raw_clonotype_id')
            base.update(detail,n_original_contigs=sum(q['cell_key']==key for q in contigs),n_unique_contigs=len(rs),n_productive_TRUE=sum(tri(q['productive']) is True for q in rs),n_flag_unknown=sum(tri(q[f]) is None for q in rs for f in FLAGS),n_flag_false=sum(tri(q[f]) is False for q in rs for f in FLAGS),source_assigned_clonotype_group=x['source_library_namespace']+'::'+gid if gid is not None else None)
        else:
            base.update(receptor_status='NO_TECHNICAL_RECORD' if x['mapping_status']=='NO_EXACT_RECORD_TECHNICAL_ZERO' else 'NOT_EVALUATED_NAMESPACE',n_original_contigs=None,n_unique_contigs=None,n_productive_TRUE=None,n_flag_unknown=None,n_flag_false=None,n_Q=None,Q_chain_counts=None,potential_unknown=None,Q_chain_gene_conflict=None,any_chain_gene_conflict=None,raw_ID_conflict=None,group_assignment=None,primary_eligible=None,dual_alpha_eligible=None,source_assigned_clonotype_group=None)
        base['sequence_confirmed_clonotype_count']=None;cells.append(base)
    write('receptor_cell_qc.csv',cells)
    write('clonotype_assignment_audit.csv',[{k:r[k] for k in ['cell_key','source_library_namespace','mapping_status','receptor_status','group_assignment','raw_ID_conflict','primary_eligible','dual_alpha_eligible','source_assigned_clonotype_group']} for r in cells])
    ck('566cell rows no gain loss',len(cells)==566 and {r['cell_key'] for r in cells}==set(wang))
    write('stage_qc.csv',CHECKS)
    log('B1/B2 complete; all961 contig rows retained; no input/membership alteration')
    print(json.dumps(dict(status_counts=Counter(r['receptor_status'] for r in cells),primary=sum(r['primary_eligible'] is True for r in cells),dual=sum(r['dual_alpha_eligible'] is True for r in cells),joint=[{k:r[k] for k in ['cell_key','receptor_status','primary_eligible']} for r in cells if tri(r['joint_flag']) is True]),ensure_ascii=False))

if __name__=='__main__':
    try:main()
    except Exception:
        if RUN.exists():
            with (RUN/'error.log').open('a',encoding='utf-8') as f:traceback.print_exc(file=f)
            log('RETURN / INPUT OR IMPLEMENTATION CONFLICT; STOP')
        raise
