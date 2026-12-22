# Run from the package root: Rscript script/tutorials_20261221/covariates-used-or-not.R
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(pigauto.device = "cpu", width = 110, digits = 4)
L <- "."
suppressMessages(suppressWarnings(pkgload::load_all(L, quiet = TRUE)))
data(avonet300, tree300, ctmax_sim, package = "pigauto", envir = environment())
set.seed(3); n<-300; sp<-tree300$tip.label; t<-runif(n,0,30)
bm<-function() as.numeric(scale(ape::rTraitCont(tree300)))
D<-data.frame(num=bm()+0.15*t+20,num2=bm()+10,cnt=as.integer(round(exp(bm()*.5+0.05*t+1))),pro=plogis(bm()+.1*(t-15)),bin=factor(ifelse(bm()+.15*(t-15)>0,"y","n")),cat=factor(sample(letters[1:3],n,TRUE)),ord=ordered(cut(bm()+.15*(t-15),3,labels=c("l","m","h"))),row.names=sp)
X<-D; for(v in names(X)) X[[v]][sample(n,60)]<-NA; C<-data.frame(temp=t,row.names=sp)
chk<-function(v,...) { ww<-0L; f<-function(...) withCallingHandlers(impute(X[v],tree300,seed=1,verbose=FALSE,...),warning=function(w){ if(grepl("omitted from the selected",conditionMessage(w))) ww<<-ww+1L; invokeRestart("muffleWarning")},message=function(m)invokeRestart("muffleMessage"))
 a<-f(...); b<-f(covariates=C,...); same<-sapply(v,function(k) isTRUE(all.equal(completed_data(a)[[k]],completed_data(b)[[k]]))); la <- isTRUE(all.equal(a$prediction$imputed_latent,b$prediction$imputed_latent)); cat(paste(v,collapse="+")," ignored:",paste(same,collapse=" "),"latent same",la,"joint warning:",ww>0,"\n") }
chk("num");chk("cnt");chk("pro",trait_types=c(pro="proportion"));chk("bin");chk("cat");chk("ord");chk(c("num","num2"));chk(c("num","cat"));chk(c("num","bin"));chk(c("num","ord"));chk(c("bin","cat"));chk(c("num","num2","cat"))

# With a composition in the table
b <- avonet300; rownames(b) <- b$Species_Key; b <- b[tree300$tip.label, ]
first <- ctmax_sim[!duplicated(ctmax_sim$species), ]; rownames(first) <- first$species
set.seed(1); g <- matrix(rgamma(900, 2), 300); g <- g / rowSums(g)
D <- data.frame(CTmax = first[tree300$tip.label, "CTmax"], a = g[, 1], b = g[, 2], c = g[, 3], row.names = tree300$tip.label)
D[sample(300, 40), c("a", "b", "c")] <- NA
z <- function(...) suppressMessages(suppressWarnings(impute(D, tree300, multi_proportion_groups = list(comp = c("a", "b", "c")), seed = 1, verbose = FALSE, ...)))
x <- z(); y <- z(covariates = first["acclim_temp"])
cat("composition: CTmax same", identical(completed_data(x)$CTmax, completed_data(y)$CTmax), " shares same", identical(completed_data(x)$a, completed_data(y)$a), "\n")
