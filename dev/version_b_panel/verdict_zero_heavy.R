# verdict_zero_heavy.R <dir with all/ and more/>: shift and error of zero-heavy counts on the log scale
a <- commandArgs(TRUE); source("settings.R")
for (k in c("all","more")) { d <- do.call(rbind, lapply(list.files(file.path(a[1],k),"csv$",full.names=TRUE), read.csv)); d <- d[d$type=="zi_count" & d$metric%in%c("shift_log","error_log"),]
if(!nrow(d)) next
m<-aggregate(value~id+seed+metric+method,d,mean); w<-reshape(m,idvar=c("id","seed","metric"),timevar="method",direction="wide"); names(w)<-sub("value.","",names(w),fixed=TRUE)
se<-function(v) sd(v)/sqrt(length(v))
r<-do.call(rbind,lapply(split(w,list(w$id,w$metric),drop=TRUE),function(z){z<-z[complete.cases(z),];if(nrow(z)<2)return(NULL);B<-mean(z$B)
v<-if(z$metric[1]=="shift_log"){lim<-max(.05,abs(mean(z$exact)));if(abs(B)<=lim)"pass" else if(abs(B)-lim>2*se(z$B))"fail" else "unclear"} else {x<-z$B-z$old;if(mean(x)<=.02*mean(z$old))"pass" else if(mean(x)>2*se(x))"fail" else "unclear"}
cbind(panel_settings[z$id[1],],metric=z$metric[1],n=nrow(z),B=B,old=mean(z$old),exact=mean(z$exact),v=v)}))
cat("zero-heavy",k,"\n");print(table(r$metric,r$v));q<-r[r$v!="pass",];if(nrow(q))print(q,row.names=FALSE)}
