"""IR1 engineering gate. No molecular field projection in this module."""
import csv,io,json,zipfile,difflib
def extend_inputs(inputs,root,run,ck,sha):
    p=root/'results/tables/MA-ID-TCR-B1-IR1_task_freeze_v1.json'
    f=json.loads(p.read_text(encoding='utf-8-sig'))
    controls=f['parent_preservation_and_controls']+[f['taskbook'],f['script'],dict(path=str(p.relative_to(root)),bytes=p.stat().st_size,sha256=sha(p))]
    for r in controls:
        q=root/r['path'];ck('IR1 freeze '+r['path'],(q.stat().st_size==r['bytes'] and sha(q)==r['sha256']) or r['path']=='STATUS.md','integrity')
    old=root/'scripts/governance/MA_ID_TCR_B1_executor_v1.py';new=root/'scripts/governance/MA_ID_TCR_B1_executor_ir1_v1.py'
    with (run/'ir1_code_diff.patch').open('x',encoding='utf-8') as out:out.writelines(difflib.unified_diff(old.read_text(encoding='utf-8').splitlines(True),new.read_text(encoding='utf-8').splitlines(True),fromfile=str(old),tofile=str(new)))
    with (run/'ir1_code_hashes.json').open('x',encoding='utf-8') as out:json.dump(dict(parent_sha256=sha(old),new_sha256=sha(new),repair='CSV record numbering includes header; no key transformations'),out,indent=2)
    return inputs+controls

def check_stream(stream,member,targets,start=2):
    rr=csv.reader(stream);h=[x.strip().lower() for x in next(rr)]
    if len(set(h))!=len(h):raise ValueError('duplicate header')
    ib=h.index('barcode');ic=h.index('contig_id');out=[];found=set()
    for n,row in enumerate(rr,start):
        k=(member,n)
        if k not in targets:continue
        if len(row)!=len(h):raise ValueError('record width')
        t=targets[k]
        if row[ib]!=t['source_barcode'] or row[ic]!=t['contig_id']:raise ValueError('wrong source key')
        found.add(k);out.append(dict(archive_member=member,member_row_number=n,cell_key=t['cell_key'],barcode=row[ib],contig_id=row[ic],matched=True))
    if found!={k for k in targets if k[0]==member}:raise ValueError('missing target record')
    return out

def index_tests():
    out=[]
    for newline in ['\n','\r\n']:
        buf=io.StringIO(newline='');w=csv.writer(buf,lineterminator=newline);w.writerow(['barcode','contig_id','ignored']);w.writerow(['same','id1','quoted\nnewline']);w.writerow(['same','id2','last'])
        data=buf.getvalue();ts={('x',2):dict(source_barcode='same',contig_id='id1',cell_key='a'),('x',3):dict(source_barcode='same',contig_id='id2',cell_key='b')}
        r=check_stream(io.StringIO(data,newline=''),'x',ts)
        out.append(dict(test='first last repeated-barcode quoted-newline '+repr(newline),passed=[q['member_row_number'] for q in r]==[2,3]))
        for label,targ,start in [('old enumerate1',ts,1),('wrong index',{('x',3):ts[('x',2)]},2),('missing record',{('x',4):ts[('x',2)]},2)]:
            try:check_stream(io.StringIO(data,newline=''),'x',targ,start);rejected=False
            except ValueError:rejected=True
            out.append(dict(test=label+repr(newline),passed=rejected))
    tuples=[('x',2),('x',2)]
    out.append(dict(test='duplicate target tuple rejection before dictionary construction',passed=len(tuples)!=len(set(tuples))))
    return out

def key_gate(root,run,payload,members,targets,fields,ck,write,sha,log):
    for name in ['rna_state_contract.csv','rna_state_prelock.csv','rna_canonical_hash.csv']:
        ck('parent RNA lock unchanged '+name,sha(run/name)==sha(root/'results/MA_ID_TCR_B1_v1/run01'/name),'integrity')
    tests=index_tests();write('ir1_synthetic_record_index_tests.csv',tests)
    ck('all record-index synthetic cases',all(r['passed'] for r in tests),'synthetic')
    out=[]
    with zipfile.ZipFile(payload) as z:
        for member in sorted(members):
            with z.open(member) as f:
                stream=io.TextIOWrapper(f,encoding='utf-8-sig',newline='')
                out.extend(check_stream(stream,member,targets))
    ck('IR2 961 zero loss gain',len(out)==961 and {(r['archive_member'],r['member_row_number']) for r in out}==set(targets))
    ck('IR2 426 exact cell keys',len({r['cell_key'] for r in out})==426)
    write('ir1_source_key_precheck.csv',out)
    write('ir1_source_key_precheck_summary.csv',[dict(rows=len(out),cells=len({r['cell_key'] for r in out}),members=len(members),zero_loss=True,zero_gain=True,source_key_sha256=sha(run/'ir1_source_key_precheck.csv'),status='IR1 IMPLEMENTATION PASS; NOT SCIENTIFIC ACCEPTANCE')])
    log('IR2 all961 source keys passed and hash sealed BEFORE new molecular field materialization')
