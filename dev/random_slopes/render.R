# DESIGN.src.md + parts.md -> DESIGN.md. Every {{expression}} is computed from results/all.rds. With --check: gate A3.
x <- readRDS("results/all.rds"); x$v <- x$vP + x$vS; x$cc <- as.numeric(x$b_cov); x$be <- x$b - .5; x$ve <- x$v_tot - x$v; x$ty <- ifelse(x$v == 0, "none", ifelse(x$vS == 0, "tree", ifelse(x$vP == 0, "non", "both")))
pick <- function(...) { k <- list(...); d <- x; for (n in names(k)) d <- d[d[[n]] %in% k[[n]], ]; d }
M <- function(col, dg = 2, ..., pct = FALSE) { d <- pick(...); stopifnot(nrow(d) > 0); a <- mean(tapply(d[[col]], d$cell, mean, na.rm = TRUE), na.rm = TRUE); if (pct) formatC(100 * a, digits = dg, format = "f") else formatC(a, digits = dg, format = "f") }   # settings count equally
P <- function(col, ..., dg = 1) M(col, dg, ..., pct = TRUE)
src <- paste(readLines("DESIGN.src.md"), collapse = "\n"); pt <- paste(readLines("parts.md"), collapse = "\n"); pt <- strsplit(paste0("\n", pt), "\n@@", fixed = TRUE)[[1]][-1]
for (p in pt) { nm <- sub("@@.*", "", p); bd <- sub("^[A-Z]+@@\n*", "", p); src <- sub(paste0("@@", nm, "@@"), gsub("\\", "\\\\", trimws(bd), fixed = TRUE), src) }
repeat { m <- regexpr("\\{\\{.*?\\}\\}", src, perl = TRUE); if (m < 0) break; e <- substr(src, m, m + attr(m, "match.length") - 1); src <- sub(e, as.character(eval(parse(text = substr(e, 3, nchar(e) - 2)))), src, fixed = TRUE) }
if (grepl("@@", src)) stop("a part is missing")
if ("--check" %in% commandArgs(TRUE)) { if (identical(src, paste(readLines("DESIGN.md"), collapse = "\n"))) cat("A3 PASS\n") else { cat("A3 FAIL\n"); quit(status = 1) } } else writeLines(src, "DESIGN.md")
