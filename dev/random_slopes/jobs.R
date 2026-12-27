# Writes jobs.txt (one line per run) and results/plan.rds (cell, rep, method launched). Rscript jobs.R <reps fast> <reps network with w and xb> <reps mcmc> <reps network, Ed-like setting>
a <- as.integer(commandArgs(TRUE)); source("settings.R"); s <- settings; one <- s$cell[s$K == 1]
v <- s$vP + s$vS; n1 <- s$cell[s$S == 200 & v > .19 & s$kind %in% c("main", "both", "rho0")]; net <- s$cell[s$cell %in% n1 | (s$kind == "main" & s$lam == .3 & v != .05) | s$kind %in% c("raw", "twotrait", "curved", "ed", "small", "xconst")]   # every setting of gate N1, and one of each kind
fast <- "default,joint,proto,common,lmer,full,rows,mi_slopes,mi_common"
g <- rbind(expand.grid(cell = s$cell, rep = seq_len(a[1]), m = fast), expand.grid(cell = n1, rep = seq_len(a[2]), m = "gnn_split"), expand.grid(cell = one, rep = seq_len(a[3]), m = "mcmc"), expand.grid(cell = 56, rep = seq_len(a[4]), m = "gnn"))
kept <- list.files("raw", "gnn|bace"); if (length(kept)) g <- unique(rbind(g, data.frame(cell = as.integer(substr(kept, 2, 3)), rep = as.integer(substr(kept, 6, 8)), m = sub(".rds", "", sub("^c.._r..._", "", kept)))))   # network (x only) and BACE runs kept from the first run
g$m <- as.character(g$m); g <- g[order(g$rep, grepl("gnn", g$m)), ]
writeLines(sprintf("%d %d raw %s %s", g$cell, g$rep, g$m, sub(",.*", "", g$m)), "jobs.txt")
dir.create("results", FALSE); saveRDS(do.call(rbind, lapply(split(g, g$m), function(d) merge(d[c("cell", "rep")], data.frame(method = strsplit(d$m[1], ",")[[1]])))), "results/plan.rds"); cat(nrow(g), "runs\n")
