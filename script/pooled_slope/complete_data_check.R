# Complete-data slopes only: the October cells, two analysis models. No imputation.
suppressMessages(devtools::load_all(".", quiet = TRUE)); source("script/mi_gls/dgp_v2.R")
reps<-500L; out<-commandArgs(TRUE)[1]
one<-function(cell){ sp<-cell$tree$tip.label; R<-cov2cor(ape::vcv(cell$tree))[sp,sp]; e<-eigen(R,symmetric=TRUE); d<-cell$truth[sp,]
  X<-crossprod(e$vectors,cbind(1,d$x)); y<-crossprod(e$vectors,d$y); n<-length(y)
  fit<-function(l){v<-pmax(l*e$values+1-l,1e-10); A<-crossprod(X/v,X); b<-solve(A,crossprod(X/v,y)); r<-y-X%*%b; s2<-sum(r^2/v)/(n-2); list(b=b[2],se=sqrt(s2*solve(A)[2,2]),nll=.5*((n-2)*log(s2)+sum(log(v))+as.numeric(determinant(A)$modulus)))}
  l<-optimize(function(l)fit(l)$nll,c(0,1),tol=1e-5)$minimum; b1<-fit(1); bl<-fit(l)
  c(b1$b,b1$se,bl$b,bl$se,l)}
for(g in c(25L,26L,34L,38L)){ t0<-proc.time()[3]; r<-t(vapply(seq_len(reps),function(i)one(simulate_regime_cell(g,i)),numeric(5))); saveRDS(r,file.path(out,paste0("slope_complete_",g,".rds")))
 q<-qt(.975,regimes$n[regimes$regime_id==g]-2); for(a in 0:1){b<-r[,1+2*a];s<-r[,2+2*a]; cat(sprintf("regime %d lambda %.1f %-16s mean %.4f SD %.4f SEratio %.3f cover %.1f%% nbias %+.3f lam %.2f\n",g,if(g==25)1 else .5,c("lambda fixed 1","lambda estimated")[a+1],mean(b),sd(b),mean(s)/sd(b),100*mean(abs(b-.7)<=q*s),(mean(b)-.7)/sd(b),mean(r[,5])))}; cat("  sec",proc.time()[3]-t0,"\n")}
# check against nlme on one cell
cc<-simulate_regime_cell(26L,1L); d<-cc$truth; d$species<-rownames(d); f<-nlme::gls(y~x,data=d,correlation=ape::corBrownian(1,cc$tree,form=~species),method="ML"); print(summary(f)$tTable["x",1:2]); f<-nlme::gls(y~x,data=d,correlation=ape::corPagel(.5,cc$tree,form=~species),method="REML"); print(summary(f)$tTable["x",1:2]); print(one(cc))
