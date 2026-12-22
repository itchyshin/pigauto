# M3-3: fit_baseline(model =) has no effect beyond a message.
pkgload::load_all(".", quiet = TRUE)
cat("Rphylopars installed:", requireNamespace("Rphylopars", quietly = TRUE), "\n")
set.seed(55); n <- 30
tr <- ape::rtree(n); tr$tip.label <- paste0("o", 1:n)
df <- data.frame(a = ape::rTraitCont(tr, "OU", alpha = 3, sigma = 1), row.names = tr$tip.label)
df$a[sample(n, 8)] <- NA
pd <- preprocess_traits(df, tr)
bm <- fit_baseline(pd, tr, model = "BM")
ou <- withCallingHandlers(fit_baseline(pd, tr, model = "OU"),
        message = function(m) { cat("message:", conditionMessage(m)); invokeRestart("muffleMessage") })
zz <- withCallingHandlers(fit_baseline(pd, tr, model = "brownian-ish"),
        message = function(m) { cat("message:", conditionMessage(m)); invokeRestart("muffleMessage") })
cat("OU identical to BM:", identical(bm$mu, ou$mu) && identical(bm$se, ou$se),
    "  nonsense identical to BM:", identical(bm$mu, zz$mu) && identical(bm$se, zz$se), "\n")
zj <- fit_baseline(pd, tr, model = "OU", joint_solver = "rphylopars")
cat("OU + joint_solver='rphylopars' identical to BM:", identical(bm$mu, zj$mu), "\n")
