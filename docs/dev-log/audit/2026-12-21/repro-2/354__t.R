suppressMessages(pkgload::load_all(file.path(Sys.getenv("D"),"src2"), quiet=TRUE))
set.seed(1); n<-40; tree<-ape::rcoal(n,tip.label=paste0("s",1:n))
sp<-rep(tree$tip.label,each=3)
liab<-drop(crossprod(chol(cov2cor(ape::vcv(tree))),rnorm(n)))[match(sp,tree$tip.label)]
df<-data.frame(species=sp,y=factor(as.integer(liab>0)),x=liab+rnorm(length(sp),sd=.5))
df$y[sample(nrow(df),30)]<-NA
r<-try(suppressMessages(suppressWarnings(impute(df,tree,species_col="species",gnn=FALSE,calibrate_probabilities=TRUE,verbose=FALSE))))
print(class(r)); if(!inherits(r,"try-error")) print(r$fit$probability_calibration)
print(dim(r$prediction$probabilities$y)); print(length(r$prediction$probabilities$y)); print(nrow(r$fit$X_scaled)); print(length(r$fit$species_names))
