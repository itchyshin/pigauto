suppressMessages({library(pigauto); library(ape); library(parallel); library(ranger); library(nnet)}); options(warn=-1)
a <- commandArgs(TRUE); big <- a[1]=="full"; seeds <- as.integer(strsplit(a[2],":")[[1]]); seeds <- seeds[1]:seeds[2]; fr <- as.numeric(a[3]); cores <- as.integer(a[4])
get1 <- function(nm) { e <- new.env(); data(list=nm, package="pigauto", envir=e); get(ls(e)[1], e) }
d <- get1(if (big) "avonet_full" else "avonet300"); tr <- get1(if (big) "tree_full" else "tree300")
if ("Species_Key" %in% names(d)) { rownames(d) <- d$Species_Key; d$Species_Key <- NULL }; for (v in names(d)) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
sp <- intersect(tr$tip.label, rownames(d)); tr <- keep.tip(tr, sp); d <- d[tr$tip.label, ]; n <- nrow(d); num <- names(d)[sapply(d, is.numeric)]
D <- cophenetic(tr); D <- D[rownames(d), rownames(d)]; top <- max(D)
p <- prop.part(tr); l <- lengths(p); grp <- lapply(p[l>=8 & l<=40], function(i) tr$tip.label[i])
if (!big) { e <- eigen(1-D/top, symmetric=TRUE); pcs <- e$vectors[,1:40] %*% diag(sqrt(pmax(e$values[1:40],0)))
  big_cl <- lapply(p[l>=10 & l<=150], function(i) tr$tip.label[i]); cd <- sapply(big_cl, function(s) rowMeans(D[,s])/top) } else {
  # large table: clade membership as features
  big_cl <- p[l>=60 & l<=2000]; cd <- sapply(big_cl, function(i) as.numeric(seq_len(n) %in% match(tr$tip.label[i], rownames(d)))) }
colnames(cd) <- paste0("cl", seq_len(ncol(cd))); if (!big) colnames(pcs) <- paste0("pc", 1:40)
H <- c(.003,.006,.012,.025,.05,.1,.2,.4)
share <- function(Y, use, h, rows) { W <- exp(-D[rows,use,drop=FALSE]/(top*h)); idx <- match(use, rownames(D)[rows]); k <- which(!is.na(idx)); W[cbind(idx[k], k)] <- 0
  P <- W %*% Y; s <- rowSums(P); P <- P/pmax(s,1e-300); if (any(s==0)) P[s==0,] <- rep(colMeans(Y), each=sum(s==0)); P }
one <- function(i, trait, pattern, frac) {
  set.seed(i); y <- setNames(d[[trait]], rownames(d)); m <- round(n*frac)
  hid <- if (pattern=="scattered") sample(rownames(d), m) else { h <- character(0); while (length(h)<m) h <- union(h, grp[[sample(length(grp),1)]]); h }; hid <- hid[!is.na(y[hid])]
  use <- setdiff(names(y)[!is.na(y)], hid); lv <- levels(droplevels(factor(as.character(y[use])))); yu <- factor(as.character(y[use]), levels=lv)
  truth <- as.character(y[hid]); acc <- function(p) mean(as.character(p)==truth); am <- function(P) lv[max.col(P, ties.method="first")]; o <- numeric(0); tm <- Sys.time()
  g <- d; g[hid,trait] <- NA
  Yu <- model.matrix(~yu-1); colnames(Yu) <- lv
  # folds: random, or whole clades when the gaps are whole clades
  fold <- if (pattern=="scattered") setNames(sample(rep(1:5, length.out=length(use))), use) else { f <- setNames(integer(length(use)), use); gf <- sample(rep(1:5, length.out=length(grp))); for (k in sample(length(grp))) { s <- intersect(grp[[k]], use); s <- s[f[s]==0]; f[s] <- gf[k] }; z <- which(f==0); f[z] <- sample(rep(1:5,length.out=length(z))); f }
  # distance-weighted vote, width chosen by cross-validation
  cv <- sapply(H, function(h) { ok <- 0; ll <- 0; for (k in 1:5) { tr_ <- use[fold!=k]; te <- use[fold==k]; P <- share(Yu[fold!=k,,drop=FALSE], tr_, h, match(te,rownames(d))); ok <- ok+sum(am(P)==as.character(y[te])) }; ok })
  hb <- H[which.max(cv)]; Pv <- share(Yu, use, hb, match(hid,rownames(d))); o["vote, CV width"] <- acc(am(Pv))
  X <- d[setdiff(names(d),trait)]; X[num] <- log(X[num]); for (v in names(X)) if (anyNA(X[[v]])) X[[v]] <- if (is.numeric(X[[v]])) ifelse(is.na(X[[v]]), median(X[[v]],na.rm=TRUE), X[[v]]) else factor(ifelse(is.na(X[[v]]),"none",as.character(X[[v]])))
  Hs <- c(.006,.025,.1,.4); S <- do.call(cbind, lapply(seq_along(Hs), function(k) { z <- share(Yu, use, Hs[k], seq_len(n)); colnames(z) <- paste0("s",k,"_",seq_along(lv)); z }))
  F <- data.frame(X, S, cd); if (!big) F <- data.frame(F, pcs); rownames(F) <- rownames(d)
  tune <- function(F, nt) { pf <- ncol(F); gr <- expand.grid(mtry=unique(pmax(2,round(c(sqrt(pf), pf/8, pf/3)))), node=c(1,5,15)); if (big) gr <- expand.grid(mtry=unique(pmax(2,round(c(sqrt(pf), 3*sqrt(pf))))), node=c(1,10))
    gr <- unique(transform(gr, mtry=pmin(mtry,pf))); fits <- lapply(1:nrow(gr), function(k) ranger(y=yu, x=F[use,], num.trees=nt, mtry=gr$mtry[k], min.node.size=gr$node[k], probability=TRUE, num.threads=1, seed=i))
    f <- fits[[which.min(sapply(fits, function(f) f$prediction.error))]]; P <- predict(f, F[hid,], num.threads=1)$predictions; P[,lv,drop=FALSE] }
  Pf <- tune(F, if (big) 500 else 1000); o["tuned forest"] <- acc(am(Pf)); o["tuned forest, traits only"] <- acc(am(tune(X, if (big) 500 else 1000)))
  # multinomial regression and small networks on traits + CV-width share
  Sb <- share(Yu, use, hb, seq_len(n)); M <- cbind(model.matrix(~.-1, X), log(Sb+.01), if (!big) pcs[,1:10]); sdv <- apply(M,2,sd); M <- scale(M[,sdv>0]); rownames(M) <- rownames(d)
  dat <- data.frame(y=yu, M[use,]); mn <- multinom(y~., dat, decay=1, maxit=500, trace=FALSE, MaxNWts=1e5); Pm <- predict(mn, data.frame(M[hid,]), type="probs"); if (is.null(dim(Pm))) Pm <- cbind(1-Pm,Pm); o["multinomial reg"] <- acc(am(Pm))
  Pn <- Reduce("+", lapply(1:if (big) 3 else 10, function(k) { set.seed(i*100+k); f <- nnet(M[use,], Yu, size=if (big) 12 else 5, softmax=TRUE, decay=if (big) 1 else .5, maxit=if (big) 300 else 500, trace=FALSE, MaxNWts=1e5); predict(f, M[hid,]) })); o["neural nets"] <- acc(am(Pn))
  if (!big) { z <- data.frame(y=factor(as.character(y), levels=lv), X, S, pcs[,1:20]); z[hid,"y"] <- NA; rownames(z) <- rownames(d); set.seed(i); mf <- missForest::missForest(z, ntree=300, maxiter=3)$ximp; o["missForest"] <- acc(mf[hid,"y"]) }
  # pigauto
  pig <- function(g, target, ...) { r <- suppressMessages(impute(g, tr, seed=i, verbose=FALSE, ...)); P <- r$prediction$probabilities[[trait]]; rn <- if (is.null(rownames(P))) rownames(d) else rownames(P); list(cls=as.character(completed_data(r)[target,trait]), P=P[match(target,rn),lv,drop=FALSE]) }
  pg <- pig(g, hid); o["pigauto"] <- acc(pg$cls)
  Poo <- matrix(NA, length(use), length(lv), dimnames=list(use,lv))
  for (k in 1:5) { te <- use[fold==k]; g2 <- g; g2[te,trait] <- NA; Poo[te,] <- pig(g2, te)$P }
  # stack: pigauto probabilities with the traits
  lg <- function(P) { L <- log(P+.005); colnames(L) <- paste0("p",seq_along(lv)); L }
  A <- matrix(NA, n, length(lv), dimnames=list(rownames(d), paste0("p",seq_along(lv)))); A[use,] <- lg(Poo[use,]); A[hid,] <- lg(pg$P)
  F2 <- data.frame(X, A); rownames(F2) <- rownames(d)
  o["stack: forest on pigauto probs + traits"] <- acc(am(tune(F2, if (big) 500 else 1000)))
  M2 <- cbind(model.matrix(~.-1, X), A); rownames(M2) <- rownames(d); M2 <- M2[c(use,hid),]; s2 <- apply(M2,2,sd); M2 <- scale(M2[,s2>0])
  mn2 <- multinom(y~., data.frame(y=yu, M2[use,]), decay=1, maxit=500, trace=FALSE, MaxNWts=1e5); P2 <- predict(mn2, data.frame(M2[hid,]), type="probs"); if (is.null(dim(P2))) P2 <- cbind(1-P2,P2); o["stack: regression on pigauto probs + traits"] <- acc(am(P2))
  o["average pigauto & forest probs"] <- acc(am(pg$P+Pf)); o["average pigauto & multinomial"] <- acc(am(pg$P+Pm))
  # would cross-validation choose between them?
  if (!big) { o["pigauto gnn=TRUE"] <- tryCatch(acc(pig(g, hid, gnn=TRUE)$cls), error=function(e) NA) }
  o["cv: pigauto out-of-fold"] <- mean(lv[max.col(Poo)]==as.character(y[use]))
  attr(o,"min") <- as.numeric(Sys.time()-tm, units="mins")
  list(acc=o, seed=i, trait=trait, pattern=pattern, frac=frac, maxp=apply(pg$P,1,max), ok=pg$cls==truth) }
jobs <- expand.grid(i=seeds, t=c("Trophic.Level","Primary.Lifestyle"), p=c("scattered","groups"), stringsAsFactors=FALSE)
if (length(a) > 4) jobs <- jobs[jobs$p==a[5],]; out <- paste0("racc-out-", a[1], "-", a[3], if (length(a) > 4) paste0("-", a[5])); dir.create(out, showWarnings=FALSE)
invisible(mclapply(seq_len(nrow(jobs)), function(j) { r <- tryCatch(one(jobs$i[j], jobs$t[j], jobs$p[j], fr), error=function(e) list(err=conditionMessage(e), call=deparse(conditionCall(e)))); saveRDS(r, file.path(out, paste0(j,".rds"))) }, mc.cores=cores, mc.preschedule=FALSE))
cat("DONE\n")
