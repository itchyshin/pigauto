# Accuracy and 95% intervals of impute() in 0.14.0: all trait types, three kinds of gap
a<-commandArgs(TRUE); out<-a[1]; reps<-as.integer(a[2]); cores<-as.integer(a[3])
suppressMessages(library(pigauto)); stopifnot(packageVersion("pigauto")=="0.14.0")
one<-function(n,lambda,gaps,rho,i){
  set.seed(i); tr<-ape::rcoal(n); tr$tip.label<-paste0("s",seq_len(n)); L<-t(chol(ape::vcv(tr,corr=TRUE)+diag(1e-9,n))); p<-12L
  S<-t(chol(matrix(rho,p,p)+diag(1-rho,p))); z<-(sqrt(lambda)*L%*%matrix(rnorm(n*p),n)+sqrt(1-lambda)*matrix(rnorm(n*p),n))%*%t(S)
  sh<-exp(cbind(z[,10],z[,11],z[,12])*.8); sh<-sh/rowSums(sh)
  d<-data.frame(num=z[,1],num2=z[,2],count=rpois(n,exp(1.5+.6*z[,3])),share=plogis(z[,4]),yes=factor(ifelse(z[,5]>0,"yes","no")),
    ord=cut(z[,6],c(-Inf,-.67,0,.67,Inf),labels=c("a","b","c","d"),ordered_result=TRUE),cls=factor(c("x","y","w")[max.col(cbind(0,z[,7]*1.4,z[,8]*1.4),ties.method="first")]),
    zero=as.integer(ifelse(z[,9]>-.4,1+rpois(n,exp(1+.6*z[,3])),0)),p1=sh[,1],p2=sh[,2],p3=sh[,3],drv=z[,1]*.6+.8*z[,2],row.names=tr$tip.label)
  tr0<-d; hid<-list(); grp<-c("num","num2","count","share","yes","ord","cls","zero","comp")
  cl<-NULL; if(gaps=="clade"){ st<-ape::subtrees(tr); sz<-vapply(st,ape::Ntip,1L); ok<-which(sz>=max(4,.03*n)&sz<=.15*n) }
  for(g in grp){ cols<-if(g=="comp") c("p1","p2","p3") else g
    h<-if(gaps=="scattered") sample(n,round(.3*n)) else if(gaps=="dependent") order(d$drv+rnorm(n,0,.7),decreasing=TRUE)[seq_len(round(.3*n))] else {h<-integer(0); for(k in sample(ok,length(ok))) {if(length(h)>=.2*n) break; h<-union(h,match(st[[k]]$tip.label,tr$tip.label))}; h}
    hid[[g]]<-h }
  use<-setdiff(names(d),if(gaps!="dependent") "drv"); d<-d[use]; for(g in grp) d[hid[[g]],if(g=="comp") c("p1","p2","p3") else g]<-NA
  tt<-system.time(r<-suppressWarnings(suppressMessages(impute(d,tr,trait_types=c(share="proportion",zero="zi_count",count="count"),multi_proportion_groups=list(comp=c("p1","p2","p3")),log_transform=FALSE,seed=i,threads=1L,verbose=FALSE))))[[3]]
  f<-completed_data(r); lo<-r$prediction$interval_lower; up<-r$prediction$interval_upper; nm<-rownames(d)
  do.call(rbind,lapply(grp,function(g){ h<-hid[[g]]; if(!length(h)) return(NULL); obs<-setdiff(seq_len(n),h); cov<-wid<-NA
    if(g %in% c("yes","ord","cls")){ t0<-as.character(tr0[h,g]); er<-mean(as.character(f[h,g])==t0); ba<-mean(names(which.max(table(as.character(tr0[obs,g]))))==t0)
    } else if(g=="comp"){ T<-as.matrix(tr0[h,c("p1","p2","p3")]); P<-as.matrix(f[h,c("p1","p2","p3")]); M<-colMeans(tr0[obs,c("p1","p2","p3")]); er<-sum((P-T)^2); ba<-sum(sweep(T,2,M)^2)
    } else { tf<-switch(g,count=,zero=log1p,share=qlogis,identity); t0<-tf(tr0[h,g]); er<-sum((tf(f[h,g])-t0)^2); ba<-sum((mean(tf(tr0[obs,g]))-t0)^2) }
    if(g %in% c("num","num2","count","share","ord","zero")&&!is.null(lo)){ v<-if(g=="ord") as.integer(tr0[h,g])-1L else tr0[h,g]; k<-if(g=="zero") which(v>0) else seq_along(h)
      l<-lo[nm[h],g]; u<-up[nm[h],g]; if(is.character(l)||is.factor(l)){l<-as.integer(factor(l,levels(tr0$ord)));u<-as.integer(factor(u,levels(tr0$ord)))}
      cov<-mean((v>=l-1e-8&v<=u+1e-8)[k],na.rm=TRUE) }
    data.frame(n,lambda,gaps,rho,i,trait=g,hidden=length(h),err=er,base=ba,cover=cov,sec=tt) }))
}
J<-expand.grid(i=seq_len(reps),lambda=c(0,.1,.3,.7,1),n=c(100,300,1000),gaps=c("scattered","dependent","clade"),stringsAsFactors=FALSE); J$rho<-ifelse(J$i%%2,0,.5); J<-J[!(J$n==1000&J$i>reps/2),]
J<-J[order(-J$n),]; R<-parallel::mclapply(seq_len(nrow(J)),function(k) tryCatch(with(J[k,],one(n,lambda,gaps,rho,i)),error=function(e) data.frame(n=J$n[k],lambda=J$lambda[k],gaps=J$gaps[k],rho=J$rho[k],i=J$i[k],trait=paste("ERROR",conditionMessage(e)),hidden=NA,err=NA,base=NA,cover=NA,sec=NA)),mc.cores=cores,mc.preschedule=FALSE)
R<-do.call(rbind,R); saveRDS(R,out); cat("rows",nrow(R),"errors",sum(grepl("ERROR",R$trait)),"\n"); print(head(unique(R$trait[grepl("ERROR",R$trait)]))); print(aggregate(sec~n,R,median)); print(aggregate(cbind(cover)~trait+gaps,R,mean))
