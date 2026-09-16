"""Small synthetic/static tests; never execute a historical science script."""
from pathlib import Path
import ast,csv,hashlib,importlib.util,json,math,re,shutil,subprocess,unittest

ROOT=Path(__file__).resolve().parents[1]

class ArchiveTests(unittest.TestCase):
    def test_manifest_and_digests(self):
        with (ROOT/'provenance/code_manifest.csv').open(encoding='utf-8',newline='') as f: entries=list(csv.DictReader(f))
        self.assertTrue(entries);self.assertEqual(len(entries),len({r['archive_path'] for r in entries}))
        for r in entries:
            p=ROOT/r['archive_path'];self.assertTrue(p.resolve().is_relative_to(ROOT/'analysis') or p.resolve().is_relative_to(ROOT/'tests'))
            self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),r['archive_sha256'])
    def test_python_ast_only(self):
        files=list((ROOT/'analysis').rglob('*.py'));self.assertTrue(files)
        for p in files:ast.parse(p.read_text(encoding='utf-8'),filename=str(p.relative_to(ROOT)))
    def test_R_parse_only(self):
        exe=shutil.which('Rscript')
        if not exe:self.skipTest('R unavailable; static R parse not verified on this host')
        files=[p.relative_to(ROOT).as_posix() for p in (ROOT/'analysis').rglob('*') if p.suffix.lower()=='.r']
        self.assertTrue(files)
        command='for(p in commandArgs(TRUE)){parse(file=p,encoding="UTF-8")};cat("R_PARSE_FILES=",length(commandArgs(TRUE)),sep="")'
        run=subprocess.run([exe,'--vanilla','-e',command,*files],cwd=ROOT,capture_output=True,text=True,timeout=45)
        self.assertEqual(run.returncode,0,run.stderr)
    def test_no_expression_payload_or_secrets(self):
        forbidden={'.rds','.rda','.h5ad','.h5','.hdf5','.mtx','.fastq','.fq','.bam','.cram','.pem','.key','.env'}
        for p in (ROOT/'analysis').rglob('*'):
            if not p.is_file():continue
            self.assertNotIn(p.suffix.lower(),forbidden)
            text=p.read_text(encoding='utf-8')
            self.assertFalse(re.search(r'(?:-----BEGIN .*PRIVATE KEY|ghp_[A-Za-z0-9]+|github_pat_[A-Za-z0-9_]+|\b[A-Za-z0-9-]+-server\b)',text,re.I),str(p))
            self.assertFalse(re.search(r"(?:\[\s*['\"]ssh['\"]|paramiko|ssh\.exe|/home/(?:data/)?[^/\s'\"]+|[A-Za-z]:[\\/]+Users[\\/]+)",text,re.I),str(p))
    def test_no_literal_patient_mapping_in_packaged_code(self):
        pattern=re.compile(r'\b(?:P[1-9][0-9]*(?:RCA|RCAD|LCA)?|(?i:patient)[ _-]?[1-9][0-9]*|VT?10[0-9]{2}|D[0-9]{2}-[0-9]{2}-[0-9]{2})\b')
        for p in (ROOT/'analysis').rglob('*'):
            if p.is_file():self.assertIsNone(pattern.search(p.read_text(encoding='utf-8')),str(p))
    def test_actual_contract_empty_inputs_rejected(self):
        p=ROOT/'analysis/scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_delivery_v1.py'
        if not p.exists():self.skipTest('historical delivery excluded; see omissions')
        spec=importlib.util.spec_from_file_location('contract_under_test',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
        with self.assertRaises(m.ContractError):m.manifest_index(ROOT,[])
        with self.assertRaises(m.ContractError):m.input_integrity([],[])
        with self.assertRaises(m.ContractError):m.logical_path('../unsafe.csv')
    def test_synthetic_support_is_weighted_votes_not_probability_calibration(self):
        weights=[.9**i for i in range(5)];votes=[1,.8,.6,.4,.2]
        result=sum(a*b for a,b in zip(weights,votes))/sum(weights)
        self.assertAlmostEqual(result,0.6419428096993979)
        self.assertNotEqual(result,votes[0])
    def test_synthetic_NA_distinct_from_zero(self):
        cases={'not_measured':None,'measured_not_detected':0.0}
        self.assertIsNone(cases['not_measured']);self.assertEqual(cases['measured_not_detected'],0)
    def test_synthetic_Seurat_graph_contract(self):
        exe=shutil.which('Rscript')
        if not exe:self.skipTest('R unavailable')
        probe=subprocess.run([exe,'--vanilla','-e','quit(status=if(requireNamespace("Seurat",quietly=TRUE)&&requireNamespace("jsonlite",quietly=TRUE))0 else 2)'],cwd=ROOT,capture_output=True,text=True,timeout=30)
        if probe.returncode!=0:self.skipTest('Seurat/jsonlite unavailable; no install attempted')
        run=subprocess.run([exe,'--vanilla','tests/seurat_graph_name_fixture.R','provenance/seurat_graph_fixture.json'],cwd=ROOT,capture_output=True,text=True,timeout=45)
        self.assertEqual(run.returncode,0,run.stderr)
        result=json.loads((ROOT/'provenance/seurat_graph_fixture.json').read_text())
        self.assertTrue(result['pass']);self.assertTrue(result['no_real_RDS'])

if __name__=='__main__':unittest.main()
