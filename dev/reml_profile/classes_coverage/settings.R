# full factorial (32): n x lambda x r x type x gaps; ids 1-16 and 17-32 differ only in gaps
S <- expand.grid(n = c(100, 300), lam = c("0.5", "mixed"), r = c(.6, .3), type = c("yesno", "count"), stringsAsFactors = FALSE)
S <- merge(S, data.frame(gaps = c("random", "dep")), by = NULL, sort = FALSE)
write.csv(S, "rowsreml/covclass/settings.csv", row.names = FALSE); print(S)
