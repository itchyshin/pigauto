a<-commandArgs(TRUE); .libPaths(c(paste0("~/hsq_work/pigauto-recovery-tests-20261224/lib/",a[1]),.libPaths())); suppressMessages(library(pigauto)); n<-as.integer(a[2]); th<-as.integer(a[3]); m<-as.integer(a[4]); set.seed(1); tr<-ape::rcoal(n); tr$tip.label<-paste0("s",1:n)
bm<-function() as.numeric(scale(ape::rTraitCont(tr)[tr$tip.label])); f<-bm(); g<-function(r=.6) r*f+sqrt(1-r^2)*bm(); e<-function() .5*rnorm(n)
if(a[5]=="mix") {d<-data.frame(a=exp(f+e()),b=exp(g()+e()),k=rpois(n,exp(1.5+.5*g())),c=factor(c("x","y","z")[max.col(cbind(g()+e(),bm()+e(),bm()+e()))]),row.names=tr$tip.label)
} else if(a[5]=="two") {d<-data.frame(a=exp(f+e()),b=factor(ifelse(g(.4)+e()>0,"y","n")),row.names=tr$tip.label)
} else {d<-as.data.frame(lapply(1:11,function(j){x<-g()+e(); if(j<=4) x else factor(ifelse(x>0,"y","n"))})); names(d)<-paste0("t",1:11); rownames(d)<-tr$tip.label}
for(j in seq_along(d)) d[runif(n)<.3,j]<-NA
t<-system.time(r<-suppressWarnings(suppressMessages(multi_impute(d,tr,m=m,seed=1,threads=th,verbose=FALSE)))); mem<-as.numeric(sub("[^0-9]*([0-9]+).*","\\1",grep("VmHWM",readLines("/proc/self/status"),value=TRUE)))/1e6
if(a[5]=="two") q<-pool_mi(with_imputations(r,function(x) lm(log(a)~b,x))) else if(a[5]=="mix") q<-pool_mi(with_imputations(r,function(x) lm(log(a)~log(b)+c,x))) else q<-pool_mi(with_imputations(r,function(x) lm(t1~t2+t3+t5,x)))
cat("CPC",a,"| elapsed",round(t[[3]],1),"cpu",round(t[[1]]+t[[4]],1),"GB",round(mem,1),r$posterior$sampling$from,"moved",round(r$posterior$sampling$moved,2),"|",signif(q$estimate[2],6),signif(q$std.error[2],4),"md5",digest<-tools::md5sum({fn<-tempfile(); saveRDS(lapply(r$datasets,function(z) lapply(z,as.character)),fn,compress=FALSE); fn}),"\n")
