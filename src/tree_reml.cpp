// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <vector>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Restricted likelihood and score via Gaussian elimination on a rooted tree.
// Whiten each branch by the trait Cholesky A. Tip observations select rows
// of A and use the original root-to-tip scale. A message has precision J
// and right hand sides H for [response, design]. Only small blocks are dense.
// [[Rcpp::export]]
Rcpp::List tree_reml_cpp(Eigen::Map<Eigen::MatrixXd> y,
                          Eigen::Map<Eigen::MatrixXd> A,
                          Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                          Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                          double lambda, bool predict) {
  const int n=y.rows(), k=y.cols(), N=child.size()+1, p=k+1;
  if(n<2 || k<1 || N<=n || A.rows()!=k || A.cols()!=k ||
     parent.size()!=N-1 || edge.size()!=N-1 || depth.size()!=n ||
     !(lambda>0 && lambda<1)) Rcpp::stop("Invalid tree likelihood dimensions or lambda");
  const MatrixXd I=MatrixXd::Identity(k,k);
  std::vector<MatrixXd> J(N), H(N);
  std::vector<double> len(N), deriv(N);
  MatrixXd G=MatrixXd::Zero(p,p);
  double logdet=0;
  int count=0;
  Eigen::LLT<MatrixXd> chol;
  for(int e=N-2;e>=0;--e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    int a=parent[e]-1, b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || !(edge[e]>0))
      Rcpp::stop("Invalid tree edge");
    double d2=b<n ? depth[b]*depth[b] : 0;
    double t=len[b]=lambda*edge[e]+(1-lambda)*d2;
    deriv[b]=(edge[e]-d2)/t;
    if(b<n) {
      std::vector<int> obs;
      for(int j=0;j<k;++j) if(std::isfinite(y(b,j))) obs.push_back(j);
      int q=obs.size();
      if(!q) continue;
      MatrixXd F(q,k), D=MatrixXd::Zero(q,p);
      for(int i=0;i<q;++i) {
        int j=obs[i];
        F.row(i)=A.row(j);
        D(i,0)=depth[b]*y(b,j);
        D(i,j+1)=depth[b];
      }
      chol.compute(t*(F*F.transpose()));
      if(chol.info()!=Eigen::Success) Rcpp::stop("Singular tip covariance");
      logdet+=2*chol.matrixLLT().diagonal().array().log().sum()-2*q*std::log(depth[b]);
      count+=q;
      MatrixXd L=chol.matrixL().solve(F), R=chol.matrixL().solve(D);
      J[b].noalias()=L.transpose()*L;
      H[b].noalias()=L.transpose()*R;
      G.noalias()+=R.transpose()*R;
    } else {
      if(!J[b].size()) continue;
      chol.compute(I+t*J[b]);
      if(chol.info()!=Eigen::Success) Rcpp::stop("Singular branch covariance");
      logdet+=2*chol.matrixLLT().diagonal().array().log().sum();
      MatrixXd h=chol.solve(H[b]);
      G.noalias()-=t*H[b].transpose()*h;
      H[b].swap(h);
      J[b]=chol.solve(J[b]).eval();
    }
    if(!J[a].size()) {J[a]=J[b]; H[a]=H[b];}
    else {J[a]+=J[b]; H[a]+=H[b];}
  }
  chol.compute(G.bottomRightCorner(k,k));
  if(chol.info()!=Eigen::Success) Rcpp::stop("Unidentified trait means");
  MatrixXd V=chol.solve(I);
  VectorXd beta=chol.solve(G.bottomLeftCorner(k,1));
  logdet+=2*chol.matrixLLT().diagonal().array().log().sum();
  double objective=.5*(logdet+G(0,0)-G.row(0).tail(k).dot(beta)
                        +(count-k)*std::log(2*std::acos(-1.0)));
  VectorXd c(p); c(0)=1; c.tail(k)=-beta;
  MatrixXd W=c*c.transpose();
  W.bottomRightCorner(k,k)+=V;
  MatrixXd score=MatrixXd::Zero(k,k), mu, var;
  if(predict) {mu=y; var=MatrixXd::Zero(n,k);}
  double dl=0;
  // Overwrite parent messages with conditional state covariance and its
  // linear response to [y,X]. Root is fixed at zero. Integrating beta adds
  // the GLS estimation penalty to both the score and prediction variance.
  J[n]=MatrixXd::Zero(k,k); H[n]=MatrixXd::Zero(k,p);
  for(int e=0;e<N-1;++e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    int a=parent[e]-1, b=child[e]-1;
    if(!J[b].size() && !predict) continue;
    if(!H[a].size()) Rcpp::stop("Tree edges must be in preorder");
    double t=len[b];
    if(!J[b].size()) {
      if(!predict) continue;
      J[b]=MatrixXd::Zero(k,k); H[b]=MatrixXd::Zero(k,p);
    }
    MatrixXd B=I-t*J[b], U=H[b]-J[b]*H[a];
    // Conditional second moment of whitened branch change / t, minus I.
    // The J V J term retains cross-trait and parent-child covariances.
    MatrixXd T=t*((U*W)*U.transpose()+(J[b]*J[a])*J[b].transpose()-J[b]);
    score+=T;
    dl+=T.trace()*deriv[b];
    if(b<n && !predict) continue;
    H[b]=H[a]+t*U;
    J[b]=t*B+(B*J[a])*B.transpose();
    if(b<n) {
      MatrixXd M=(A*H[b])/depth[b];
      M.rightCols(k)-=I;
      VectorXd pred=M*c;
      MatrixXd D=M.rightCols(k);
      MatrixXd C=(A*J[b])*A.transpose()/(depth[b]*depth[b])+(D*V)*D.transpose();
      for(int j=0;j<k;++j) if(!std::isfinite(y(b,j))) {
        mu(b,j)=pred(j);
        var(b,j)=C(j,j);
      }
    }
  }
  MatrixXd grad=A.transpose().triangularView<Eigen::Upper>().solve(-score);
  return Rcpp::List::create(Rcpp::_["nll"]=objective,Rcpp::_["grad"]=grad,
    Rcpp::_["lambda_grad"]=-.5*dl,Rcpp::_["beta"]=beta,Rcpp::_["mu"]=mu,
    Rcpp::_["var"]=var);
}
