src <- readLines("mp.R"); e<-new.env()
i0<-grep("^\\.mip_split_chains",src); i1<-grep("^\\.mip_diagnostics",src)-2
eval(parse(text=src[(i0-2):i1]),e)
set.seed(27); ch<-matrix(rnorm(65536*4),65536)
print(system.time(r<-try(e$.mip_ess_bulk(ch)))); print(r/length(ch))
m<-matrix(rnorm(4000),1000,4); print(e$.mip_ess_bulk(m))
