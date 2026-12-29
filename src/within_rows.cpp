// [[Rcpp::depends(RcppEigen)]]
#include "coverage_build.h"
#include <RcppEigen.h>
#include <map>
#include <vector>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Covariance of the traits within a row, from rows with gaps.
//
//   row r of species s:  x_r = m_s + e_r,  e_r ~ N(0, W),  m_s free (flat)
//
// Restricted maximum likelihood by EM. All rows are used at once, so W is
// always a covariance matrix; correlations taken pair by pair from different
// rows need not go together. `X`: rows x traits (values in gaps are ignored),
// `seen`: 1 = measured, `sp`: species of the row (0-based), W: start. `prior`:
// weight, in rows, of independent traits with variance 1, so scale the traits
// first. Rows of species with one row say nothing about W: leave them out.
// [[Rcpp::export]]
Rcpp::List within_rows_cpp(const Eigen::Map<Eigen::MatrixXd> X,
                           const Eigen::Map<Eigen::MatrixXi> seen,
                           const Rcpp::IntegerVector sp, int n,
                           Eigen::MatrixXd W, double prior, int maxit, double tol) {
  const int N=X.rows(), K=X.cols();
  // rows with the same traits measured
  std::map<std::vector<int>, std::vector<int> > pat;
  for(int r=0;r<N;++r) {
    std::vector<int> o; for(int j=0;j<K;++j) if(seen(r,j)) o.push_back(j);
    if(!o.empty()) pat[o].push_back(r);
  }
  std::vector<std::vector<int> > rows_of(n);
  int used=0;
  for(const auto& g:pat) for(int r:g.second) { rows_of[sp[r]].push_back(r); ++used; }
  int species=0; for(int s=0;s<n;++s) species+=!rows_of[s].empty();
  std::vector<int> pat_of(N,-1);
  { int g=0; for(const auto& p:pat) { for(int r:p.second) pat_of[r]=g; ++g; } }
  std::vector<std::vector<int> > obs; for(const auto& p:pat) obs.push_back(p.first);
  const int G=obs.size();
  std::vector<MatrixXd> P(G), T(G); std::vector<int> cnt(G);
  int it=0; double change=R_PosInf; bool ok=true;
  for(;it<maxit&&change>tol;++it) {
    Rcpp::checkUserInterrupt();
    for(int g=0;g<G;++g) {
      const auto& o=obs[g]; const int q=o.size(); MatrixXd M(q,q);
      for(int a=0;a<q;++a) for(int b=0;b<q;++b) M(a,b)=W(o[a],o[b]);
      P[g]=M.llt().solve(MatrixXd::Identity(q,q)); T[g].setZero(q,q); cnt[g]=0;
    }
    for(int s=0;s<n;++s) {
      if(rows_of[s].empty()) continue;
      MatrixXd L=MatrixXd::Zero(K,K); VectorXd eta=VectorXd::Zero(K);
      for(int r:rows_of[s]) {
        const auto& o=obs[pat_of[r]]; const MatrixXd& p=P[pat_of[r]]; const int q=o.size();
        for(int a=0;a<q;++a) for(int b=0;b<q;++b) { L(o[a],o[b])+=p(a,b); eta(o[a])+=p(a,b)*X(r,o[b]); }
      }
      // a trait without a row in this species plays no part in what follows
      for(int j=0;j<K;++j) if(L(j,j)<=0) L(j,j)=1;
      const MatrixXd V=L.llt().solve(MatrixXd::Identity(K,K)); const VectorXd m=V*eta;
      for(int r:rows_of[s]) {
        const int g=pat_of[r]; const auto& o=obs[g]; const int q=o.size(); ++cnt[g];
        for(int a=0;a<q;++a) for(int b=0;b<q;++b)
          T[g](a,b)+=(X(r,o[a])-m(o[a]))*(X(r,o[b])-m(o[b]))+V(o[a],o[b]);
      }
    }
    MatrixXd S=prior*MatrixXd::Identity(K,K);
    for(int g=0;g<G;++g) {
      const auto& o=obs[g]; const int q=o.size(); MatrixXd Wo(K,q);
      for(int a=0;a<q;++a) Wo.col(a)=W.col(o[a]);
      const MatrixXd B=Wo*P[g];
      S.noalias()+=B*T[g]*B.transpose()+cnt[g]*(W-B*Wo.transpose());
    }
    // The longer step is the whole way at once when nothing is missing.
    const MatrixXd plain=S/(used+prior);
    MatrixXd next=W+(plain-W)*((used+prior)/(used+prior-species));
    next=(0.5*(next+next.transpose())).eval();
    Eigen::LLT<MatrixXd> f(next);
    if(f.info()!=Eigen::Success||f.matrixLLT().diagonal().minCoeff()<1e-6) next=0.5*(plain+plain.transpose());
    if(!next.allFinite()) { ok=false; break; }
    const VectorXd d=next.diagonal().cwiseMax(1e-300).cwiseSqrt();
    change=((next-W).cwiseAbs().array()/(d*d.transpose()).array()).maxCoeff();
    W=next;
  }
  return Rcpp::List::create(Rcpp::Named("W")=W,Rcpp::Named("iterations")=it,
                            Rcpp::Named("converged")=ok&&change<=tol);
}
