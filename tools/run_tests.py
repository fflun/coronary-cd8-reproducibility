"""Run only the archive's isolated tests and save a compact honest receipt."""
from pathlib import Path
import contextlib,io,json,os,platform,sys,unittest
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'))
stream=io.StringIO()
result=unittest.TextTestRunner(stream=stream,verbosity=2).run(suite)
safe_console=stream.getvalue().replace(str(ROOT),'<ARCHIVE_ROOT>').replace(ROOT.as_posix(),'<ARCHIVE_ROOT>')
receipt={'tests_run':result.testsRun,'failures':len(result.failures),'errors':len(result.errors),'skipped':len(result.skipped),'successful':result.wasSuccessful(),'Python':platform.python_version(),'coverage':'AST/R parse and synthetic/static checks only','RDS_reads':0,'SSH_calls':0,'formal_scientific_entries_executed':0,'full_end_to_end_rerun':'NOT_VERIFIED','console':safe_console}
(ROOT/'provenance/test_results.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(stream.getvalue());print(json.dumps({k:v for k,v in receipt.items() if k!='console'},indent=2))
sys.exit(0 if result.wasSuccessful() else 1)
