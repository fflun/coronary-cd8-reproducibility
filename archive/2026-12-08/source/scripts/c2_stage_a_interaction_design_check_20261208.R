# Synthetic metadata only. No expression, patient data, edgeR fit or Stage C.
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
d <- data.frame(patient=factor(rep(paste0('synthetic_',1:8),each=2)),
                state=factor(rep(c('GZMK','C2'),8),levels=c('GZMK','C2')),
                disease=factor(rep(c(rep('control',4),rep('case',4)),each=2),levels=c('control','case')))
d$interaction <- as.integer(d$state=='C2') * as.integer(d$disease=='case')
x_literal <- model.matrix(~patient+state+state:disease,d)
x_full <- model.matrix(~patient+state+interaction,d)
# Equivalent treatment-by-state interaction, with patient-specific intercepts.
x_saturated <- model.matrix(~patient+state*disease,d)
all_same_space <- qr(cbind(x_literal,x_full))$rank == qr(x_full)$rank
# Truth: C2-GZMK=2 in controls, =5 in cases; difference-in-differences=3.
d$synthetic_y <- rep(1:8,each=2)+2*as.integer(d$state=='C2')+3*d$interaction
b <- coef(lm(synthetic_y~patient+state+interaction,d))
res <- data.frame(check=c('literal_columns','literal_rank','full_rank_columns','full_rank_rank','equivalent_column_space','interaction_truth','interaction_recovered'),
                  value=c(ncol(x_literal),qr(x_literal)$rank,ncol(x_full),qr(x_full)$rank,all_same_space,3,unname(b['interaction'])))
stopifnot(qr(x_full)$rank==ncol(x_full),all_same_space,abs(b['interaction']-3)<1e-8)
write.csv(res,file.path(out,'T04_synthetic_interaction_design_check.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'synthetic_R_sessionInfo.txt'))
print(res)
