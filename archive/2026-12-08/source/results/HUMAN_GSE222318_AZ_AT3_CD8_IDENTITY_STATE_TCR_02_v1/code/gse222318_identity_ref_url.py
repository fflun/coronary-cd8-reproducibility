import subprocess,json
s='.libPaths(c("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library",.libPaths()));cat(gypsum::restUrl())'
p=subprocess.run(['Rscript','-e',s],capture_output=True,text=True,timeout=20)
print(json.dumps({'exit_code':p.returncode,'official_gypsum_rest_url':p.stdout,'stderr':p.stderr}))
