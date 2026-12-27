# DESIGN.src.md + parts.md -> DESIGN.md. Every {{expression}} is computed from results/all.rds. With --check: gate A3.
x <- readRDS("results/all.rds"); k2 <- readRDS("results/k2.rds"); dr <- readRDS("results/draws.rds"); dr <- dr[!dr$method %in% c("proto", "common"), ]
# the two-trait settings (54, 56) were run again with gaps made in the right order; the old rows are not used. draws.rds adds intervals from draws and models with one slope part
bind <- function(a, b) { for (n in setdiff(names(b), names(a))) a[[n]] <- NA; for (n in setdiff(names(a), names(b))) b[[n]] <- NA; rbind(a, b[names(a)]) }
x <- bind(bind(x[!x$cell %in% c(54, 56), ], k2), dr); x$ok <- as.numeric(x$gate < 1.05 & x$ess >= 200)
x$v <- round(x$vP + x$vS, 3); x$cc <- as.numeric(x$b_cov); x$be <- x$b - .5; x$ve <- x$v_tot - x$v; x$ty <- ifelse(x$v == 0, "none", ifelse(x$vS == 0, "tree", ifelse(x$vP == 0, "non", "both")))
pick <- function(...) { k <- list(...); d <- x; for (n in names(k)) d <- d[d[[n]] %in% k[[n]], ]; d }
M <- function(col, dg = 2, ..., pct = FALSE, with = NULL) { d <- pick(...); for (w in with) d <- d[paste(d$cell, d$rep) %in% paste(x$cell, x$rep)[x$method == w], ]; stopifnot(nrow(d) > 0); a <- mean(tapply(d[[col]], d$cell, mean, na.rm = TRUE), na.rm = TRUE); if (pct) formatC(100 * a, digits = dg, format = "f") else formatC(a, digits = dg, format = "f") }   # settings count equally
P <- function(col, ..., dg = 1) M(col, dg, ..., pct = TRUE)
cells <- unique(x$cell[x$method == "gnn_split"]); N <- function(col, m, with = NULL) M(col, 2, cell = cells, method = m, with = with)   # the settings of gate N1
src <- paste(readLines("DESIGN.src.md"), collapse = "\n"); pt <- paste(readLines("parts.md"), collapse = "\n"); pt <- strsplit(paste0("\n", pt), "\n@@", fixed = TRUE)[[1]][-1]
for (p in pt) { nm <- sub("@@.*", "", p); bd <- sub("^[A-Z]+@@\n*", "", p); src <- sub(paste0("@@", nm, "@@"), gsub("\\", "\\\\", trimws(bd), fixed = TRUE), src) }
repeat { m <- regexpr("\\{\\{.*?\\}\\}", src, perl = TRUE); if (m < 0) break; e <- substr(src, m, m + attr(m, "match.length") - 1); src <- sub(e, as.character(eval(parse(text = substr(e, 3, nchar(e) - 2)))), src, fixed = TRUE) }
if (grepl("@@", src)) stop("a part is missing")
if ("--check" %in% commandArgs(TRUE)) {
  typed <- gsub("\\{\\{.*?\\}\\}", "", paste(readLines("parts.md"), collapse = "\n"), perl = TRUE); hit <- regmatches(typed, gregexpr("[0-9]+[.,][0-9]+|[0-9]+%|[0-9]{3,}", typed))[[1]]   # result numbers must come from an expression
  bad <- setdiff(hit, readLines("typed_ok.txt")); if (length(bad)) { cat("typed numbers in parts.md:", bad, "\nA3 FAIL\n"); quit(status = 1) }
  if (identical(src, paste(readLines("DESIGN.md"), collapse = "\n"))) cat("A3 PASS\n") else { cat("A3 FAIL\n"); quit(status = 1) } } else writeLines(src, "DESIGN.md")
