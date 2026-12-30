R<-readRDS("script/accuracy_0140/accuracy.rds"); cat("rows",nrow(R),"err",sum(grepl("ERROR",R$trait)),"\n"); print(unique(R$trait[grepl("ERROR",R$trait)])[1:3])
R<-R[!is.na(R$err),]; cl<-R$trait%in%c("yes","ord","cls"); R$g<-factor(R$gaps,c("scattered","dependent","clade")); R$cl<-cl
tb<-function(D){ s<-split(D,D$trait); sapply(s,function(x) if(x$cl[1]) sprintf("%.0f (%.0f)",100*mean(x$err),100*mean(x$base)) else sprintf("%.2f",sqrt(sum(x$err/x$base*x$hidden)/sum(x$hidden)))) }
rm2<-function(D){ s<-split(D,D$trait); sapply(s,function(x) if(x$cl[1]) sprintf("%.0f(%.0f)",100*mean(x$err),100*mean(x$base)) else sprintf("%.2f",sqrt(mean(x$err/x$hidden)/mean(x$base/x$hidden)))) }
cat("\nACC by lambda, scattered\n"); print(t(sapply(split(R[R$g=="scattered",],R$lambda[R$g=="scattered"]),rm2)),quote=FALSE)
cat("\nACC by lambda,gaps,n\n"); for(g in levels(R$g)) for(n in c(100,300,1000)){cat(g,n,"\n"); D<-R[R$g==g&R$n==n,]; print(t(sapply(split(D,D$lambda),rm2)),quote=FALSE)}
C<-R[!is.na(R$cover),]; k<-function(D) sprintf("%.1f",100*weighted.mean(D$cover,D$hidden))
cat("\nCOVER n x gaps\n"); print(sapply(levels(C$g),function(g) sapply(c(100,300,1000),function(n) k(C[C$g==g&C$n==n,]))),quote=FALSE)
cat("\nCOVER trait x gaps\n"); print(sapply(levels(C$g),function(g) sapply(split(C[C$g==g,],C$trait[C$g==g]),k)),quote=FALSE)
cat("\nCOVER lambda x gaps\n"); print(sapply(levels(C$g),function(g) sapply(split(C[C$g==g,],C$lambda[C$g==g]),k)),quote=FALSE)
S<-aggregate(cbind(cover*hidden,hidden)~trait+gaps+n+lambda,C,sum); S$c<-100*S$V1/S$hidden; cat("\nrange of setting x trait\n"); print(summary(S$c)); print(S[order(S$c),][1:12,]); print(aggregate(sec~n,R,median)); print(aggregate(hidden~n+gaps,C,function(x) length(x)))
cat("
no signal: error for numbers by correlation of the traits
"); if ("rho" %in% names(R)) print(sapply(split(R[R$g=="scattered"&R$lambda==0&!R$cl,],R$rho[R$g=="scattered"&R$lambda==0&!R$cl]),function(x) round(sqrt(mean(x$err/x$hidden)/mean(x$base/x$hidden)),2)))
