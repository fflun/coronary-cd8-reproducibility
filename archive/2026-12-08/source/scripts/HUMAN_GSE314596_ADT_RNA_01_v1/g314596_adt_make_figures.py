from g314596_adt_control import W
s=(W/'code/old_adt02_figures.R').read_text(encoding='utf8')
head=s[:s.index("pdf(file.path(fd,'02_")]
block=s[s.index("pdf(file.path(fd,'03_"):s.index("pdf(file.path(fd,'05_")]
rna=s[s.index("pdf(file.path(fd,'06_"):s.index("pdf(file.path(fd,'07_")]
out=head+block+rna
out=out.replace("run<-file.path(root,'results/HUMAN_CD8_ADT_CAI_02_v1');td<-file.path(run,'tables');fd<-file.path(run,'figures')","run<-normalizePath(commandArgs(TRUE)[1]);scope<-commandArgs(TRUE)[2];td<-file.path(run,'tables',scope);fd<-file.path(run,'figures',scope);dir.create(fd,recursive=TRUE,showWarnings=FALSE)")
out=out.replace('frozen L_clear','frozen '+"',scope,'"+' CD8').replace('L_clear teal','frozen CD8 teal').replace('all paired black','source sample black').replace('P_AB midrank score','Patient CD8 midrank score').replace('P_AB score reference','patient frozen CD8 score reference')
out=out.replace("paste(s,'| Top:","paste(scope,s,'| Top:").replace("paste(s,'RNA programs:","paste(scope,s,'RNA programs:")
out=out.replace("z<-MASS::kde2d(x,y,n=65);contour(z,add=TRUE,drawlabels=FALSE,col='#888888',lwd=.7)","z<-tryCatch(MASS::kde2d(x,y,n=65),error=function(e){cat('CONTOUR_UNAVAILABLE',title,conditionMessage(e),'\\n');NULL});if(!is.null(z))contour(z,add=TRUE,drawlabels=FALSE,col='#888888',lwd=.7)")
(W/'code/adt_figures_reused.R').write_text(out,encoding='utf8')
print('FIGURE_ADAPTER_WRITTEN')
