suppressMessages({library(pigauto); library(ape)})
for (big in c(FALSE,TRUE)) { e<-new.env(); data(list=if(big)"avonet_full" else "avonet300",package="pigauto",envir=e); d<-get(ls(e)[1],e); e<-new.env(); data(list=if(big)"tree_full" else "tree300",package="pigauto",envir=e); tr<-get(ls(e)[1],e)
 if ("Species_Key" %in% names(d)) rownames(d)<-d$Species_Key; sp<-intersect(tr$tip.label,rownames(d)); tr<-keep.tip(tr,sp); d<-d[tr$tip.label,]; D<-cophenetic(tr); diag(D)<-Inf
 mn<-apply(D,1,min); gen<-sub("_.*","",rownames(D))
 for (v in c("Trophic.Level","Primary.Lifestyle")) { y<-as.character(d[[v]]); ok<-!is.na(y)
   # nearest relative, ties shared
   agree<-sapply(seq_along(y), function(i){ j<-which(D[i,]<=mn[i]*(1+1e-8)); mean(y[j]==y[i], na.rm=TRUE)})
   hasg<-sapply(seq_along(y), function(i) any(gen[-i]==gen[i]))
   gg<-sapply(seq_along(y), function(i){ j<-setdiff(which(gen==gen[i]),i); if(!length(j)) NA else mean(y[j]==y[i],na.rm=TRUE)})
   cat(nrow(d), v, "nearest relative has another class:", round(1-mean(agree[ok],na.rm=TRUE),3), "| species with a congener:", round(mean(hasg),3), "| congeners with another class:", round(1-mean(gg[ok],na.rm=TRUE),3), "\n")
 }
 cat("median age to nearest relative / tree depth:", median(mn)/max(cophenetic(tr)), "\n") }
