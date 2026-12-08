from pathlib import Path
p=Path(__file__).parent/'adt02_figures.R';s=p.read_text(encoding='utf-8')
s=s.replace("par(mar=c(5,5,4,12),xpd=FALSE);density2","layout(matrix(1:2,1,2),widths=c(4,1.6));par(mar=c(5,5,4,1),xpd=FALSE);density2")
s=s.replace("legend('topright',inset=c(-.52,0),xpd=TRUE,legend=","mtext('All fixed schemes; target-cell density contours.',side=1,line=3.5,cex=.75);par(mar=c(1,0,4,1));plot.new();legend('topleft',legend=")
s=s.replace(";mtext('All fixed schemes; density contours describe target cells. Gates fitted on all paired published cells.',side=1,line=3.5,cex=.75)","")
s=s.replace("outline=FALSE,las=2,main=title","outline=FALSE,ylim=range(unlist(vals),finite=TRUE),las=2,main=title")
s=s.replace("for(f in coref)boxfeature(d,f,sub('ADT_CLR_|RNA_log_','',f))","for(f in coref)boxfeature(d,f,if(grepl('RNA_log_',f))cfg$RNA_pairs[[sub('RNA_log_','',f)]]else sub('ADT_CLR_','',f))")
p.write_text(s,encoding='utf-8');print('LAYOUT_FIXED_FULL_VALUE_RANGE')
