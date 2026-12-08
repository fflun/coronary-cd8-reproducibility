import json
from HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_transport import run_operation
probe=r'''
import subprocess,json
r="""lib<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/environment/R-library';.libPaths(c(lib,.libPaths()));suppressPackageStartupMessages(library(jsonlite));write_json(list(package='colorspace',DESCRIPTION_version=packageDescription('colorspace')$Version,packageVersion_character=as.character(packageVersion('colorspace')),numeric_equivalence=compareVersion(as.character(packageVersion('colorspace')),'2.1-3')==0,library_path=find.package('colorspace'),RDS_reads=0),stdout(),auto_unbox=TRUE)"""
p=subprocess.run(['/usr/local/bin/Rscript','-e',r],capture_output=True,text=True,timeout=45)
print(json.dumps({'event':'VERSION_PROBE','actual_exit':p.returncode,'stdout':p.stdout,'stderr':p.stderr}),flush=True)
'''
run_operation('dcf01_version_probe',probe)
