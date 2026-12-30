# The comparison of what-to-measure-next, with 0.14.0 (code of the page, plus the seeds in parallel)
library(pigauto); options(warn=-1)
src<-readLines("vignettes/articles/what-to-measure-next.Rmd"); s<-grep("^```\\{r",src); e<-grep("^```$",src); ch<-function(k){a<-s[k]; src[(a+1):(min(e[e>a])-1)]}
lab<-sub("^```\\{r +([^,}]+).*","\\1",src[s]); print(lab)
for(k in seq_along(s)){ if(lab[k]=="comparison") break; if(lab[k]%in%c("setup")) next; x<-ch(k); if(any(grepl("ggplot|knitr",x))) next; try(suppressMessages(eval(parse(text=x),globalenv())),silent=TRUE) }
x<-ch(which(lab=="comparison")); eval(parse(text=x[seq_len(grep("^# for the",x)-1)]))
for(p in c("scattered","whole groups")){ r<-parallel::mclapply(1:60,function(i) compare_once(i,p),mc.cores=30); sc<-do.call(cbind,r); cat(p,"\n"); print(exp(sqrt(rowMeans(sc)))); print(c(top=sum(sc["top_ten",]<sc["random",]),one=sum(sc["one_at_a_time",]<sc["random",]))) }
cat("VERSION",as.character(packageVersion("pigauto")),dirname(system.file(package="pigauto")),"\n")
# diet and lifestyle: hide 120 or more values, pick ten one at a time by filling each pick with its predicted class
one<-function(i,p,tr){ set.seed(i); d<-measured; for(v in names(d)) if(is.character(d[[v]])) d[[v]]<-factor(d[[v]]); hid<-character(0); if(p=="scattered") hid<-sample(tree300$tip.label,120); while(length(hid)<120) hid<-union(hid,groups[[sample(length(groups),1)]])
 tru<-setNames(as.character(d[[tr]]),rownames(d)); d[hid,tr]<-NA; f<-function(x) impute(x,tree300,seed=1,verbose=FALSE); acc<-function(r) mean(as.character(completed_data(r)[hid,tr])==tru[hid]); ms<-function(b){x<-d; x[b,tr]<-tru[b]; acc(f(x))}
 r0<-f(d); x<-d; r<-r0; pk<-character(0); for(k in 1:10){ s<-suggest_next_observation(r,top_n=2000); s<-s[s$trait==tr,]; b<-s$species[1]; pk<-c(pk,b); x[b,tr]<-as.character(completed_data(r)[b,tr]); r<-f(x)}
 c(before=acc(r0),random=mean(replicate(6,ms(sample(hid,10)))),one=ms(pk)) }
data(avonet300,package="pigauto"); full<-avonet300; if("Species_Key"%in%names(full)){rownames(full)<-full$Species_Key; full$Species_Key<-NULL}; measured<-full
print(names(full)); for(tr in intersect(c("Trophic.Level","Primary.Lifestyle"),names(full))) for(p in c("scattered","whole groups")){ r<-parallel::mclapply(1:30,function(i) tryCatch(suppressMessages(one(i,p,tr)),error=function(e) conditionMessage(e)),mc.cores=30); ok<-vapply(r,is.numeric,NA); if(any(!ok)) print(r[[which(!ok)[1]]]); sc<-do.call(cbind,r[ok]); cat(tr,p,ncol(sc),"\n"); print(rowMeans(sc)); print(c(better=sum(sc["one",]>sc["random",]),same=sum(sc["one",]==sc["random",]))) }
