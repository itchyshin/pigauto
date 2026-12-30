suppressMessages({library(pigauto); library(ape); library(parallel); library(MCMCglmm)}); options(warn=-1)
a<-commandArgs(TRUE); seeds<-1001:(1000+as.integer(a[1])); nitt<-as.integer(a[2])
e<-new.env(); data(list="avonet300",package="pigauto",envir=e); d<-get(ls(e)[1],e); e<-new.env(); data(list="tree300",package="pigauto",envir=e); tr<-get(ls(e)[1],e)
rownames(d)<-d$Species_Key; d$Species_Key<-NULL; sp<-intersect(tr$tip.label,rownames(d)); tr<-keep.tip(tr,sp); d<-d[tr$tip.label,]; n<-nrow(d)
p<-prop.part(tr); l<-lengths(p); grp<-lapply(p[l>=8 & l<=40], function(i) tr$tip.label[i])
tr$node.label<-NULL; tr<-makeNodeLabel(tr); A<-inverseA(tr, nodes="ALL", scale=TRUE)$Ainv
one<-function(i,trait,pattern){ set.seed(i); y<-setNames(d[[trait]],rownames(d)); m<-round(n*.1)
 hid<-if(pattern=="scattered") sample(rownames(d),m) else {h<-character(0); while(length(h)<m) h<-union(h,grp[[sample(length(grp),1)]]); h}; hid<-hid[!is.na(y[hid])]
 other<-setdiff(c("Trophic.Level","Primary.Lifestyle"),trait)
 z<-data.frame(y=droplevels(factor(as.character(y))), species=rownames(d), scale(log(d[,c("Mass","Beak.Length_Culmen","Tarsus.Length","Wing.Length")])), oth=factor(as.character(d[[other]])))
 z$y[match(hid,z$species)]<-NA; K<-nlevels(z$y); J<-K-1; IJ<-(diag(J)+matrix(1,J,J))/K
 pr<-list(R=list(V=IJ,fix=1), G=list(G1=list(V=diag(J),nu=J+1,alpha.mu=rep(0,J),alpha.V=diag(J)*7)), B=list(mu=rep(0,J*(1+4+nlevels(z$oth)-1)), V=diag(J*(1+4+nlevels(z$oth)-1))*7))
 f<-MCMCglmm(y ~ trait-1 + trait:(Mass+Beak.Length_Culmen+Tarsus.Length+Wing.Length+oth), random=~us(trait):species, rcov=~us(trait):units, ginverse=list(species=A), family="categorical", data=z, prior=pr, nitt=nitt, burnin=nitt/5, thin=nitt/2000, pl=TRUE, verbose=FALSE, trunc=TRUE)
 L<-f$Liab; idx<-match(hid,z$species); P<-sapply(1:J, function(j) NULL)
 lst<-lapply(idx, function(r){ M<-cbind(0, as.matrix(L[, r+(0:(J-1))*n, drop=FALSE])); tabulate(max.col(M,ties.method="first"),K)/nrow(M) }); P<-do.call(rbind,lst)
 c(seed=i, acc=mean(levels(z$y)[max.col(P,ties.method="first")]==as.character(y[hid]))) }
jobs<-expand.grid(i=seeds,t=c("Trophic.Level","Primary.Lifestyle"),p=c("scattered","groups"),stringsAsFactors=FALSE); dir.create("racc-mc",showWarnings=FALSE)
invisible(mclapply(seq_len(nrow(jobs)), function(j){ t0<-Sys.time(); r<-tryCatch(list(job=jobs[j,], acc=one(jobs$i[j],jobs$t[j],jobs$p[j])), error=function(e) list(job=jobs[j,], err=conditionMessage(e))); r$min<-as.numeric(Sys.time()-t0,units="mins"); saveRDS(r,file.path("racc-mc",paste0(j,".rds"))) }, mc.cores=as.integer(a[3]), mc.preschedule=FALSE)); cat("DONE\n")
