from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/"gse222318_identity_legacy_reference.R").read_text()
needle='setExperimentHubOption("CACHE",cache);setExperimentHubOption("ASK",FALSE)'
replacement=needle+'''
setExperimentHubOption("LOCAL",TRUE)
# Official cache API installs the downloaded label object; no HTTP occurs here.
bfc<-BiocFileCache::BiocFileCache(cache,ask=FALSE)
stopifnot(!any(BiocFileCache::bfcinfo(bfc)$rname=="EH3497 : 3513"))
BiocFileCache::bfcadd(bfc,rname="EH3497 : 3513",fpath=file.path(root,"sources/MONACO_coldata_EH3497.rds"),
                     rtype="local",action="copy")
'''
assert s.count(needle)==1
s=s.replace(needle,replacement)
s=s.replace('"receipts/LEGACY_REFERENCE_STOP.json"','"receipts/LEGACY_REFERENCE_OFFLINE_STOP.json"')
s=s.replace('official celldex::MonacoImmuneData(legacy=TRUE)','official celldex::MonacoImmuneData(legacy=TRUE), completed offline EH cache')
(p/"gse222318_identity_legacy_reference_offline.R").write_text(s)
print("Offline adapter prepared; official reference reader unchanged")
