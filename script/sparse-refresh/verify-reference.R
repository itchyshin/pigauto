# Independent dense conditional predictive check and exact disabled-mode replay.
# Run from the repository root with the experimental package installed.
library(pigauto)
cpp <- tempfile(fileext = ".cpp")
source_lines <- readLines("src/tree_draws.cpp")
wrapper <- r"(
 // [[Rcpp::export]]
Rcpp::NumericMatrix check_refresh_leaf(Eigen::MatrixXd Z, Rcpp::IntegerVector seen,
 Rcpp::IntegerVector parent,Rcpp::IntegerVector child,Rcpp::NumericVector edge,
 Rcpp::NumericVector depth,double lambda,int draws){
  int n=Z.rows(),N=child.size()+1;
  VectorXd t(N),prec(N);
  MatrixXd stats(N,3);
  std::vector<int> observed(seen.begin(),seen.end()),active(n,1);
  for(int e=0;e<N-1;e++){
    int b=child[e]-1;
    t[b]=lambda*edge[e]+(b<n?(1-lambda)*depth[b]*depth[b]:0);
  }
  Rcpp::NumericMatrix out(draws,n);
  for(int i=0;i<draws;i++){
    refresh_continuous(Z,observed,active,t,parent,child,depth,4,stats,prec);
    for(int j=0;j<n;j++) out(i,j)=Z(j,0);
  }
  return out;
}
)"
writeLines(c(source_lines[!grepl("Rcpp::export", source_lines, fixed = TRUE)], wrapper), cpp)
Rcpp::sourceCpp(cpp)
original_cpp <- tempfile(fileext = ".cpp")
baseline <- "7e059384e33b23f033189fcb28f0590add911a6c"
original <- system2("git", c("show", paste0(baseline, ":src/tree_draws.cpp")), stdout = TRUE)
stopifnot(length(original) > 0L, is.null(attr(original, "status")))
writeLines(sub("tree_draws_cpp", "release_tree_draws_cpp", original, fixed = TRUE), original_cpp)
Rcpp::sourceCpp(original_cpp)
set.seed(4682)
tree <- ape::rtree(14)
top <- getFromNamespace(".sparse_tree_topology","pigauto")(tree)
n <- length(tree$tip.label)
lambda <- .87
R <- lambda*cov2cor(ape::vcv(top$tree)[tree$tip.label,tree$tip.label])+(1-lambda)*diag(n)
Z <- matrix(rnorm(n*2),n,2)
obs <- c(1L,3L,5L,9L,11L)
miss <- setdiff(seq_len(n),obs)
X <- cbind(1,Z[,2])
W <- solve(R[obs,obs])
V <- solve(crossprod(X[obs,],W%*%X[obs,])+diag(c(0,1)))
m <- V%*%crossprod(X[obs,],W%*%Z[obs,1])
df <- 4+length(obs)-1
s <- drop(1+crossprod(Z[obs,1],W%*%Z[obs,1])-crossprod(m,solve(V,m)))
C <- R[miss,obs]%*%W
D <- X[miss,]-C%*%X[obs,]
mu <- drop(C%*%Z[obs,1]+D%*%m)
cov_expected <- s/(df-2)*(R[miss,miss]-C%*%R[obs,miss]+D%*%V%*%t(D))
draw <- check_refresh_leaf(Z,as.integer(seq_len(n)%in%obs),top$parent,top$child,
                           top$edge_length,top$sqrt_depth,lambda,60000L)
stopifnot(all(sweep(draw[,obs],2,Z[obs,1])==0))
mean_error <- max(abs(colMeans(draw[,miss])-mu)/sqrt(diag(cov_expected)))
cov_error <- max(abs((cov(draw[,miss])-cov_expected)/sqrt(outer(diag(cov_expected),diag(cov_expected)))))
stopifnot(mean_error<.025,cov_error<.045)
cat("PASS dense reference:",mean_error,"max standardized mean error;",cov_error,"max standardized covariance error\n")
# Off must reproduce the checked release kernel exactly.
input <- Z; input[miss,1] <- NA; input[,2] <- as.numeric(Z[,2]>0)
a <- list(input,0:1,top$parent,top$child,top$edge_length,top$sqrt_depth,20L,80L,1L,c(20L,80L),.4)
set.seed(779); original <- do.call(release_tree_draws_cpp,a)
set.seed(779); control <- do.call(getFromNamespace("tree_draws_cpp","pigauto"),c(a,list(0L)))
stopifnot(identical(original,control))
cat("PASS baseline trace and generated draws identical with refresh disabled\n")
