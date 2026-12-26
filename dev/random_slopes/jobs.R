# Writes jobs.txt (one line per run) and results/plan.rds (cell, rep, method launched). Rscript jobs.R <reps fast> <reps gnn> <reps mcmc> <reps bace>
a <- as.integer(commandArgs(TRUE)); source("settings.R"); s <- settings; one <- s$cell[s$K == 1]
v <- s$vP + s$vS; n1 <- s$cell[s$S == 200 & v > .19 & s$kind %in% c("main", "both", "rho0")]; net <- s$cell[s$cell %in% n1 | (s$kind == "main" & s$lam == .3 & v != .05) | s$kind %in% c("raw", "twotrait", "curved", "ed", "small", "xconst")]   # every setting of gate N1, and one of each kind
fast <- "default,joint,proto,common,lmer,full,rows,mi_slopes,mi_common"
g <- rbind(expand.grid(cell = s$cell, rep = seq_len(a[1]), m = fast), expand.grid(cell = net, rep = seq_len(a[2]), m = "gnn"), expand.grid(cell = n1, rep = seq_len(a[2]), m = "jointgnn"),
  expand.grid(cell = one, rep = seq_len(a[3]), m = "mcmc"), expand.grid(cell = s$cell[s$S == 200 & s$n == 8 & s$kind == "main"], rep = seq_len(a[4]), m = "bace"))
g$m <- as.character(g$m); g <- g[order(g$rep, g$m == "gnn" | g$m == "jointgnn"), ]
writeLines(sprintf("%d %d raw %s %s", g$cell, g$rep, g$m, sub(",.*", "", g$m)), "jobs.txt")
dir.create("results", FALSE); saveRDS(do.call(rbind, lapply(split(g, g$m), function(d) merge(d[c("cell", "rep")], data.frame(method = strsplit(d$m[1], ",")[[1]])))), "results/plan.rds"); cat(nrow(g), "runs; network settings:", length(net), "and", length(n1), "\n")
