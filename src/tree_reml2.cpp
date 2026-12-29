// [[Rcpp::depends(RcppEigen)]]
// One thread: the tree pass is small dense algebra, and callers run many fits side by side.
#define EIGEN_DONT_PARALLELIZE
#include "coverage_build.h"
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <random>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Covariate effects (all columns of the design but the first) have the prior
// N(0, 2.5^2). With traits and covariates in SDs it is weak, but it keeps an
// effect finite that the measured cells of a trait say nothing about, or that
// separates the classes of a trait perfectly. A factor has a column for every
// level, 1/sqrt(2) in place of 1, so the difference between any two levels has
// this prior too. Adds its precision to the block
// of the normal equations that starts at row `from`.
template<class M> static void add_effect_prior(M& G, int from, int k, int r_x) {
  for(int j=0;j<k;++j) for(int c=1;c<r_x;++c) G(from+j*r_x+c,from+j*r_x+c)+=1/6.25;
}

// Restricted likelihood, exact scores and fills for
//
//   Var(vec Y) = Sigma_P (x) R + Sigma_E (x) I
//
// by Gaussian elimination on the rooted tree (issue 379, version B).
//
// Adapted from tree_reml_cpp() of the Sparse Joint preview (branch
// codex/sparse-joint-preview, src/tree_reml.cpp). That function has ONE
// covariance and folds the non-tree part into the tip branches through a
// shared lambda. Taken from it: the traversal, the message algebra
// (precision J and right-hand sides H for [response, design], whitening by
// the Cholesky factor A of Sigma_P), the downward pass that turns messages
// into conditional moments, the score for A and the treatment of the means.
// New here: a tip observes its state with error Sigma_E on its measured
// traits, so every branch (tip branches included) has covariance
// Sigma_P * length; the exact score for Sigma_E; and fills that use the
// measured traits of the same species through Sigma_E.
//
// y       n x k, non-finite at hidden cells, rows = tips 1..n of the tree
// A       k x k lower Cholesky factor of Sigma_P
// E       k x k Sigma_E (positive definite)
// parent, child, edge   edges in preorder (cladewise), root = n + 1
// depth   square root of the root-to-tip distance. Tip i is observed on the
//         correlation scale: y_i = mu + a_i / depth_i + e_i.
// Returns nll (minus the restricted log-likelihood), grad_A = d nll / d A
// (use the lower triangle), grad_E = d nll / d Sigma_E (symmetric matrix G
// with d nll = sum(G * dSigma_E)), beta (GLS means) and, with predict, the
// fills and their variances (uncertainty of the means included).
static Rcpp::List reml2_core(const Eigen::Map<Eigen::MatrixXd>& y,
                             const Eigen::Map<Eigen::MatrixXd>& A,
                             const Eigen::Map<Eigen::MatrixXd>& E,
                             const MatrixXd& noise,
                             const MatrixXd& nfull,
                             const MatrixXd& X,
                             const Rcpp::IntegerVector& parent,
                             const Rcpp::IntegerVector& child,
                             const Rcpp::NumericVector& edge,
                             const Rcpp::NumericVector& depth, bool predict) {
  // X: design of the mean, the same for every trait (first column ones);
  // trait j has coefficients 1 + j*r ... 1 + j*r + r - 1.
  const int n=y.rows(), k=y.cols(), N=child.size()+1, r_x=X.cols(), km=k*r_x, p=km+1;
  if(n<2 || k<1 || N<=n || A.rows()!=k || A.cols()!=k || E.rows()!=k ||
     E.cols()!=k || noise.rows()!=n || noise.cols()!=k ||
     (nfull.rows() && (nfull.rows()!=n || nfull.cols()!=k*k)) || X.rows()!=n || r_x<1 || parent.size()!=N-1 || edge.size()!=N-1 || depth.size()!=n)
    Rcpp::stop("Invalid tree likelihood dimensions");
  const MatrixXd I=MatrixXd::Identity(k,k);
  std::vector<MatrixXd> J(N), H(N);
  std::vector<double> len(N);
  MatrixXd G=MatrixXd::Zero(p,p);
  double logdet=0;
  int count=0;
  Eigen::LLT<MatrixXd> chol;
  auto observed=[&](int b) {
    std::vector<int> obs;
    for(int j=0;j<k;++j) if(std::isfinite(y(b,j))) obs.push_back(j);
    return obs;
  };
  // Rows of A for the measured traits, [depth * y, depth * design], and the
  // covariance of the scaled error, depth^2 * Sigma_E[obs, obs].
  auto tip_blocks=[&](int b, const std::vector<int>& obs, MatrixXd& F,
                      MatrixXd& D, MatrixXd& S) {
    int q=obs.size();
    F.resize(q,k); D=MatrixXd::Zero(q,p); S.resize(q,q);
    for(int i=0;i<q;++i) {
      int j=obs[i];
      F.row(i)=A.row(j);
      D(i,0)=depth[b]*y(b,j);
      for(int c=0;c<r_x;++c) D(i,1+j*r_x+c)=depth[b]*X(b,c);
      for(int h=0;h<q;++h) S(i,h)=depth[b]*depth[b]*E(j,obs[h]);
      S(i,i)+=depth[b]*depth[b]*noise(b,j);
      // (errors of the measurements of one species that go together)
      if(nfull.rows()) for(int h=0;h<q;++h) if(h!=i) S(i,h)+=depth[b]*depth[b]*nfull(b,j+k*obs[h]);
    }
  };
  const bool block=nfull.rows()>0;
  for(int e=N-2;e>=0;--e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    int a=parent[e]-1, b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || !(edge[e]>=0))
      Rcpp::stop("Invalid tree edge");
    double t=len[b]=edge[e];
    if(b<n) {
      if(!(depth[b]>0)) Rcpp::stop("Invalid tip depth");
      std::vector<int> obs=observed(b);
      int q=obs.size();
      if(!q) continue;
      MatrixXd F, D, S;
      tip_blocks(b,obs,F,D,S);
      chol.compute(S);
      if(chol.info()!=Eigen::Success) Rcpp::stop("Singular non-tree covariance");
      logdet+=2*chol.matrixLLT().diagonal().array().log().sum()-2*q*std::log(depth[b]);
      count+=q;
      MatrixXd L=chol.matrixL().solve(F), R=chol.matrixL().solve(D);
      J[b].noalias()=L.transpose()*L;
      H[b].noalias()=L.transpose()*R;
      G.noalias()+=R.transpose()*R;
    } else if(!J[b].size()) continue;
    // Integrate the branch above b: whitened change ~ N(0, t I).
    chol.compute(I+t*J[b]);
    if(chol.info()!=Eigen::Success) Rcpp::stop("Singular branch covariance");
    logdet+=2*chol.matrixLLT().diagonal().array().log().sum();
    MatrixXd h=chol.solve(H[b]);
    G.noalias()-=t*H[b].transpose()*h;
    H[b].swap(h);
    J[b]=chol.solve(J[b]).eval();
    if(!J[a].size()) {J[a]=J[b]; H[a]=H[b];}
    else {J[a]+=J[b]; H[a]+=H[b];}
  }
  add_effect_prior(G,1,k,r_x);
  chol.compute(G.bottomRightCorner(km,km));
  if(chol.info()!=Eigen::Success) Rcpp::stop("Unidentified trait means");
  MatrixXd V=chol.solve(MatrixXd::Identity(km,km));
  VectorXd beta=chol.solve(G.bottomLeftCorner(km,1));
  logdet+=2*chol.matrixLLT().diagonal().array().log().sum();
  double objective=.5*(logdet+G(0,0)-G.row(0).tail(km).dot(beta)
                        +(count-km)*std::log(2*std::acos(-1.0)));
  VectorXd c(p); c(0)=1; c.tail(km)=-beta;
  MatrixXd W=c*c.transpose();
  W.bottomRightCorner(km,km)+=V;
  MatrixXd score=MatrixXd::Zero(k,k), gradE=MatrixXd::Zero(k,k), mu, var, lat_mu, lat_cov;
  if(predict) {mu=y; var=MatrixXd::Zero(n,k);}
  if(predict && block) {lat_mu=MatrixXd::Zero(n,k); lat_cov=MatrixXd::Zero(n,k*k);}
  MatrixXd Vfull=MatrixXd::Zero(p,p);
  Vfull.bottomRightCorner(km,km)=V;
  // Downward pass: overwrite the messages with the conditional covariance of
  // the state and its linear response to [y, X]. The root is fixed at zero.
  // Integrating the means adds the GLS penalty to scores and variances.
  J[n]=MatrixXd::Zero(k,k); H[n]=MatrixXd::Zero(k,p);
  for(int e=0;e<N-1;++e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    int a=parent[e]-1, b=child[e]-1;
    if(!J[b].size() && !predict) continue;
    if(!H[a].size()) Rcpp::stop("Tree edges must be in preorder");
    double t=len[b];
    if(!J[b].size()) {
      J[b]=MatrixXd::Zero(k,k); H[b]=MatrixXd::Zero(k,p);
    }
    MatrixXd B=I-t*J[b], U=H[b]-J[b]*H[a];
    // Conditional second moment of the whitened branch change / t, minus I.
    score+=t*((U*W)*U.transpose()+(J[b]*J[a])*J[b].transpose()-J[b]);
    H[b]=H[a]+t*U;
    J[b]=t*B+(B*J[a])*B.transpose();
    if(b>=n) continue;
    std::vector<int> obs=observed(b);
    int q=obs.size();
    MatrixXd F, D, S, Sinv;
    if(q) {
      // Score for Sigma_E: 1/2 depth^2 (S^-1 - S^-1 M S^-1), M the
      // conditional second moment of the scaled error D c - F z.
      tip_blocks(b,obs,F,D,S);
      chol.compute(S);
      Sinv=chol.solve(MatrixXd::Identity(q,q));
      MatrixXd r=D-F*H[b];
      MatrixXd M=(r*W)*r.transpose()+(F*J[b])*F.transpose();
      MatrixXd g=.5*depth[b]*depth[b]*(Sinv-Sinv*M*Sinv);
      for(int i=0;i<q;++i) for(int h=0;h<q;++h) gradE(obs[i],obs[h])+=g(i,h);
      // Cells seen through a Gaussian site (noise > 0): conditional mean and
      // variance of the latent value itself, y - site error. The site error
      // is noise * (E + noise)^-1 times the total error of the measured
      // cells, plus what that regression leaves.
      if(predict) {
        bool any=false;
        for(int i=0;i<q;++i) if(noise(b,obs[i])>0) any=true;
        if(any) {
          VectorXd nhat=r*c;
          MatrixXd Cn=(r*Vfull)*r.transpose()+(F*J[b])*F.transpose();
          MatrixXd SCS=Sinv*Cn*Sinv;
          VectorXd Sn=Sinv*nhat;
          double d2=depth[b]*depth[b];
          // Covariance of the site errors of this species (diagonal unless
          // the errors go together).
          MatrixXd Nq=MatrixXd::Zero(q,q);
          for(int i=0;i<q;++i) {
            Nq(i,i)=noise(b,obs[i]);
            if(block) for(int h=0;h<q;++h) if(h!=i) Nq(i,h)=nfull(b,obs[i]+k*obs[h]);
          }
          VectorXd shiftn=Nq*Sn;
          MatrixXd NS=Nq*Sinv, NC=Nq*SCS;
          for(int i=0;i<q;++i) {
            double v=noise(b,obs[i]);
            if(!(v>0)) continue;
            mu(b,obs[i])=y(b,obs[i])-depth[b]*shiftn(i);
            var(b,obs[i])=v-d2*NS.row(i).dot(Nq.row(i))+d2*NC.row(i).dot(Nq.row(i));
          }
        }
      }
    }
    // All traits of the species at once, with their covariance: the value
    // of the species (mean + tree part + non-tree part) given everything.
    if(predict && block) {
      MatrixXd Kg(k,q), Qa=A, Da=MatrixXd::Zero(k,km), Ca=E;
      VectorXd sh=VectorXd::Zero(k);
      for(int j=0;j<k;++j) for(int c2=0;c2<r_x;++c2) Da(j,j*r_x+c2)=X(b,c2);
      if(q) {
        MatrixXd Eo(k,q);
        for(int j=0;j<k;++j) for(int h=0;h<q;++h) Eo(j,h)=E(j,obs[h]);
        Kg=Eo*Sinv*(depth[b]*depth[b]);
        Qa-=Kg*F;
        Ca-=Kg*Eo.transpose();
        for(int h=0;h<q;++h) {
          for(int c2=0;c2<r_x;++c2) Da.col(obs[h]*r_x+c2)-=Kg.col(h)*X(b,c2);
          sh+=Kg.col(h)*y(b,obs[h]);
        }
      }
      MatrixXd Ma=(Qa*H[b])/depth[b];
      Ma.rightCols(km)-=Da;
      VectorXd pa=Ma*c+sh;
      MatrixXd Dm2=Ma.rightCols(km);
      MatrixXd Cv2=Ca+(Qa*J[b])*Qa.transpose()/(depth[b]*depth[b])+(Dm2*V)*Dm2.transpose();
      for(int j=0;j<k;++j) {
        lat_mu(b,j)=pa(j);
        for(int h=0;h<k;++h) lat_cov(b,j+k*h)=Cv2(j,h);
      }
    }
    if(!predict || q==k) continue;
    std::vector<int> mis;
    for(int j=0;j<k;++j) if(!std::isfinite(y(b,j))) mis.push_back(j);
    int m=mis.size();
    // Hidden traits: mean + state / depth + regression of their error on the
    // errors of the measured traits of the same species.
    MatrixXd Q(m,k), Db=MatrixXd::Zero(m,km), C(m,m);
    for(int i=0;i<m;++i) {
      Q.row(i)=A.row(mis[i]);
      for(int c2=0;c2<r_x;++c2) Db(i,mis[i]*r_x+c2)=X(b,c2);
      for(int h=0;h<m;++h) C(i,h)=E(mis[i],mis[h]);
    }
    VectorXd shift=VectorXd::Zero(m);
    if(q) {
      MatrixXd Emo(m,q);
      for(int i=0;i<m;++i) for(int h=0;h<q;++h) Emo(i,h)=E(mis[i],obs[h]);
      MatrixXd Bm=Emo*Sinv*(depth[b]*depth[b]);
      Q-=Bm*F;
      C-=Bm*Emo.transpose();
      for(int h=0;h<q;++h) {
        for(int c2=0;c2<r_x;++c2) Db.col(obs[h]*r_x+c2)-=Bm.col(h)*X(b,c2);
        shift+=Bm.col(h)*y(b,obs[h]);
      }
    }
    MatrixXd Mm=(Q*H[b])/depth[b];
    Mm.rightCols(km)-=Db;
    VectorXd pred=Mm*c+shift;
    MatrixXd Dm=Mm.rightCols(km);
    MatrixXd Cv=C+(Q*J[b])*Q.transpose()/(depth[b]*depth[b])+(Dm*V)*Dm.transpose();
    for(int i=0;i<m;++i) {
      mu(b,mis[i])=pred(i);
      var(b,mis[i])=Cv(i,i);
    }
  }
  MatrixXd grad=A.transpose().triangularView<Eigen::Upper>().solve(-score);
  return Rcpp::List::create(Rcpp::_["nll"]=objective,Rcpp::_["grad_A"]=grad,
    Rcpp::_["grad_E"]=gradE,Rcpp::_["beta"]=beta,Rcpp::_["mu"]=mu,
    Rcpp::_["var"]=var,Rcpp::_["lat_mu"]=lat_mu,Rcpp::_["lat_cov"]=lat_cov);
}

// [[Rcpp::export]]
Rcpp::List tree_reml2_cpp(Eigen::Map<Eigen::MatrixXd> y,
                           Eigen::Map<Eigen::MatrixXd> A,
                           Eigen::Map<Eigen::MatrixXd> E,
                           Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                           Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                           bool predict) {
  MatrixXd noise=MatrixXd::Zero(y.rows(),y.cols());
  MatrixXd X=MatrixXd::Ones(y.rows(),1);
  return reml2_core(y,A,E,noise,MatrixXd(),X,parent,child,edge,depth,predict);
}

// The same with Gaussian sites: cell (i, j) with noise(i, j) > 0 is not a
// measurement of the latent value but y(i, j) = latent + N(0, noise(i, j)).
// Used for threshold traits, whose class information is carried by such a
// site (expectation propagation). For those cells mu and var return the
// conditional mean and variance of the latent value.
// [[Rcpp::export]]
Rcpp::List tree_reml2_sites_cpp(Eigen::Map<Eigen::MatrixXd> y,
                                 Eigen::Map<Eigen::MatrixXd> A,
                                 Eigen::Map<Eigen::MatrixXd> E,
                                 Eigen::Map<Eigen::MatrixXd> noise,
                                 Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                 Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                                 bool predict) {
  MatrixXd nz=noise;
  MatrixXd X=MatrixXd::Ones(y.rows(),1);
  return reml2_core(y,A,E,nz,MatrixXd(),X,parent,child,edge,depth,predict);
}

// The same with covariates in the mean of every trait: X has one row per
// species and a first column of ones. beta holds, trait after trait, the
// coefficients of the columns of X.
// [[Rcpp::export]]
Rcpp::List tree_reml2_design_cpp(Eigen::Map<Eigen::MatrixXd> y,
                                  Eigen::Map<Eigen::MatrixXd> A,
                                  Eigen::Map<Eigen::MatrixXd> E,
                                  Eigen::Map<Eigen::MatrixXd> noise,
                                  Eigen::Map<Eigen::MatrixXd> X,
                                  Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                  Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                                  bool predict) {
  MatrixXd nz=noise, Xd=X;
  return reml2_core(y,A,E,nz,MatrixXd(),Xd,parent,child,edge,depth,predict);
}

// The same when the errors of the measurements of one species go together
// (rows of a species whose traits are correlated within a row): nfull has
// one row per species, the k x k covariance of its errors column by column,
// with the diagonal as in noise. With predict, lat_mu and lat_cov hold for
// every species the conditional mean and covariance (k x k, column by
// column) of its values of all traits.
// [[Rcpp::export]]
Rcpp::List tree_reml2_block_cpp(Eigen::Map<Eigen::MatrixXd> y,
                                 Eigen::Map<Eigen::MatrixXd> A,
                                 Eigen::Map<Eigen::MatrixXd> E,
                                 Eigen::Map<Eigen::MatrixXd> noise,
                                 Eigen::Map<Eigen::MatrixXd> nfull,
                                 Eigen::Map<Eigen::MatrixXd> X,
                                 Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                 Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                                 bool predict) {
  MatrixXd nz=noise, nf=nfull, Xd=X;
  return reml2_core(y,A,E,nz,nf,Xd,parent,child,edge,depth,predict);
}

// Likelihood and scores only: the same numbers as reml2_core() from about
// half of the algebra, for the searches, which call it thousands of times.
//  - A tip is integrated together with its branch, in the measured traits:
//    M = depth^2 (Sigma_E + errors) + t Sigma_P, one factorisation of q x q.
//  - Once the means are known the responses to [y, design] are turned to
//    [conditional mean, root of its covariance from the means], so the
//    second moments need no product with W.
//  - The product (message precision x conditional covariance) is used both
//    for the score and for the covariance of the child.
// K is the number of traits when known at compile time (2, for the fits by
// pairs), else Eigen::Dynamic, and Kmax the largest number the matrices have room
// for. With a Kmax there is no memory allocation in the loops. (A version for each
// K up to 8 is a little faster still, but needed about 7 GB of memory to compile, not 3.5 GB.)
// Also returned: mu, the conditional mean of every cell that is hidden or
// seen through an error (as in reml2_core()), and var, the conditional
// variance of the cells seen through an error (0 at all others).
// With `value` only nll, which needs no way down.
//
// The work space is kept between calls: a search makes thousands of passes, and asking the system for it
// anew took a good part of each (300 MB with 100,000 species and 11 traits). R's own thread only.
static std::vector<double> kept_store, kept_inv;
template <int K, int Kmax>
static Rcpp::List reml2_score(const Eigen::Map<Eigen::MatrixXd>& y,
                              const Eigen::Map<Eigen::MatrixXd>& A_,
                              const Eigen::Map<Eigen::MatrixXd>& E_,
                              const Eigen::Map<Eigen::MatrixXd>& noise,
                              const Eigen::Map<Eigen::MatrixXd>& nfull,
                              const Eigen::Map<Eigen::MatrixXd>& X,
                              const Rcpp::IntegerVector& parent,
                              const Rcpp::IntegerVector& child,
                              const Rcpp::NumericVector& edge,
                              const Rcpp::NumericVector& depth, bool value) {
  const int Dy=Eigen::Dynamic;
  const int P1=K==Dy?Dy:K+1, PK=K==Dy?Dy:2*K+1;    // (K or Kmax known: one design column)
  const int P1m=Kmax==Dy?Dy:Kmax+1, PKm=Kmax==Dy?Dy:2*Kmax+1;
  typedef Eigen::Matrix<double,K,K,0,Kmax,Kmax> MatK;
  typedef Eigen::Matrix<double,K,PK,0,Kmax,PKm> MatM;    // [response to (y, design) | K x K]
  typedef Eigen::Matrix<double,Dy,Dy,0,Kmax,PKm> MatQ;   // at most K rows
  typedef Eigen::Matrix<double,Dy,Dy,0,Kmax,Kmax> MatQQ;
  typedef Eigen::Matrix<double,P1,P1,0,P1m,P1m> MatP;
  const int n=y.rows(), k=y.cols(), N=child.size()+1, r_x=X.cols(), km=k*r_x, p=km+1;
  const bool block=nfull.rows()>0;
  if(n<2 || k<1 || N<=n || A_.rows()!=k || A_.cols()!=k || E_.rows()!=k ||
     E_.cols()!=k || noise.rows()!=n || noise.cols()!=k ||
     (block && (nfull.rows()!=n || nfull.cols()!=k*k)) || X.rows()!=n || r_x<1 ||
     parent.size()!=N-1 || edge.size()!=N-1 || depth.size()!=n)
    Rcpp::stop("Invalid tree likelihood dimensions");
  const MatK A=A_, E=E_, Sp=A*A.transpose(), I=MatK::Identity(k,k);
  // One block per inner node, k x (p + k).
  const int w=p+k;
  std::vector<double>& store=kept_store;
  store.assign((size_t)(N-n)*k*w,0.0);
  auto node=[&](int a) {return Eigen::Map<MatM>(store.data()+(size_t)(a-n)*k*w,k,w);};
  std::vector<char> has(N,0);
  MatP G=MatP::Zero(p,p);
  double logdet=0;
  int count=0, q=0;
  std::vector<int> obs(k), mis(k);
  MatQQ M, Mi, g;
  Eigen::LLT<MatQQ> cM;
  Eigen::LLT<MatK> cK;
  // Measured and hidden traits of tip b.
  auto cells=[&](int b) {
    q=0; int m=0;
    for(int j=0;j<k;++j) if(std::isfinite(y(b,j))) obs[q++]=j; else mis[m++]=j;
  };
  auto factor=[&](int b, double t) {
    const double d2=depth[b]*depth[b];
    M.resize(q,q);
    for(int h=0;h<q;++h) {
      for(int i=0;i<q;++i) M(i,h)=d2*E(obs[i],obs[h])+t*Sp(obs[i],obs[h]);
      if(block) for(int i=0;i<q;++i) if(i!=h) M(i,h)+=d2*nfull(b,obs[i]+k*obs[h]);
      M(h,h)+=d2*noise(b,obs[h]);
    }
    cM.compute(M);
    if(cM.info()!=Eigen::Success) Rcpp::stop("Singular non-tree covariance");
  };
  MatQ Z, R, FS;
  MatM T;
  Eigen::Matrix<double,Dy,1,0,Kmax,1> s, My;
  std::vector<double>& inv=kept_inv;
  if(inv.size()<(size_t)n*k*k) inv.resize((size_t)n*k*k);
  for(int e=N-2;e>=0;--e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    const int a=parent[e]-1, b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || !(edge[e]>=0)) Rcpp::stop("Invalid tree edge");
    const double t=edge[e];
    Eigen::Map<MatM> Ma=node(a);
    if(b<n) {
      if(!(depth[b]>0)) Rcpp::stop("Invalid tip depth");
      cells(b);
      if(!q) continue;
      factor(b,t);
      logdet+=2*cM.matrixLLT().diagonal().array().log().sum()-2*q*std::log(depth[b]);
      count+=q;
      // M^-1 is kept for the way down; F = rows of A of the measured traits.
      M=cM.solve(MatQQ::Identity(q,q));
      std::copy(M.data(),M.data()+q*q,inv.data()+(size_t)b*k*k);
      Z.resize(q,k); s.resize(q);
      for(int i=0;i<q;++i) {
        s(i)=depth[b]*y(b,obs[i]);
        for(int j=0;j<k;++j) Z(i,j)=A(obs[i],j);
      }
      FS.noalias()=M*Z;                             // M^-1 F
      My.noalias()=M*s;
      G(0,0)+=s.dot(My);
      Ma.col(0).noalias()+=FS.transpose()*s;
      Ma.rightCols(k).noalias()+=Z.transpose()*FS;
      for(int i=0;i<q;++i) for(int c=0;c<r_x;++c) {
        const int at=1+obs[i]*r_x+c; const double x=depth[b]*X(b,c);
        Ma.col(at)+=x*FS.row(i).transpose();
        G(at,0)+=x*My(i);
        for(int h=0;h<q;++h) for(int c2=0;c2<r_x;++c2)
          G(at,1+obs[h]*r_x+c2)+=x*depth[b]*X(b,c2)*M(i,h);
      }
      has[a]=1;
    } else if(has[b]) {
      Eigen::Map<MatM> Mb=node(b);
      cK.compute(I+t*Mb.rightCols(k));
      if(cK.info()!=Eigen::Success) Rcpp::stop("Singular branch covariance");
      logdet+=2*cK.matrixLLT().diagonal().array().log().sum();
      T=Mb;
      cK.solveInPlace(T);
      G.noalias()-=t*(Mb.leftCols(p).transpose()*T.leftCols(p));
      Mb=T; Ma+=T; has[a]=1;
    }
  }
  add_effect_prior(G,1,k,r_x);
  Eigen::LLT<MatrixXd> cG(MatrixXd(G.bottomRightCorner(km,km)));
  if(cG.info()!=Eigen::Success) Rcpp::stop("Unidentified trait means");
  const VectorXd beta=cG.solve(VectorXd(G.col(0).tail(km)));
  logdet+=2*cG.matrixLLT().diagonal().array().log().sum();
  const double objective=.5*(logdet+G(0,0)-G.col(0).tail(km).dot(beta)
                             +(count-km)*std::log(2*std::acos(-1.0)));
  if(value) return Rcpp::List::create(Rcpp::_["nll"]=objective);
  // c c' + V = turn turn', V the covariance of the means.
  MatP turn=MatP::Zero(p,p);
  turn(0,0)=1; turn.col(0).tail(km)=-beta;
  turn.bottomRightCorner(km,km)=MatrixXd(cG.matrixU().solve(MatrixXd::Identity(km,km)));
  MatK score=MatK::Zero(k,k), gradE=MatK::Zero(k,k), gradP=MatK::Zero(k,k), KJ(k,k);
  MatrixXd mu=y, var=MatrixXd::Zero(n,k);
  Eigen::Matrix<double,K,P1,0,Kmax,P1m> U(k,p);
  // Downward: each block becomes [responses, turned | conditional covariance].
  node(n).setZero();
  for(int e=0;e<N-1;++e) {
    if(e%4096==0) Rcpp::checkUserInterrupt();
    const int a=parent[e]-1, b=child[e]-1;
    const double t=edge[e];
    const Eigen::Map<MatM> Sa=node(a);
    if(b>=n) {
      Eigen::Map<MatM> Mb=node(b);
      if(!has[b]) {Mb=Sa; Mb.rightCols(k).diagonal().array()+=t; continue;}
      const MatK Jb=Mb.rightCols(k);
      U.noalias()=Mb.leftCols(p)*turn;
      T.noalias()=Jb*Sa;
      U-=T.leftCols(p);
      KJ.noalias()=T.rightCols(k)*Jb;
      score.noalias()+=t*(U*U.transpose());
      score+=t*(KJ-Jb);
      Mb.leftCols(p)=Sa.leftCols(p)+t*U;
      Mb.rightCols(k)=Sa.rightCols(k)-t*(T.rightCols(k)+T.rightCols(k).transpose())+(t*t)*(KJ-Jb);
      Mb.rightCols(k).diagonal().array()+=t;
      continue;
    }
    cells(b);
    const double d=depth[b];
    if(q) {
      // Residual of the measured cells given the parent, its second moment,
      // and the score for M: 1/2 (M^-1 - M^-1 Q M^-1).
      Z.resize(q,k); R.resize(q,p);
      for(int i=0;i<q;++i) {
        for(int j=0;j<k;++j) Z(i,j)=A(obs[i],j);
        R.row(i).setZero(); R(i,0)=d*y(b,obs[i]);
        for(int c=0;c<r_x;++c) R.row(i)+=d*X(b,c)*turn.row(1+obs[i]*r_x+c);
      }
      FS.noalias()=Z*Sa;
      R-=FS.leftCols(p);
      Mi.noalias()=R*R.transpose();
      Mi.noalias()+=FS.rightCols(k)*Z.transpose();
      M=Eigen::Map<MatrixXd>(inv.data()+(size_t)b*k*k,q,q);
      g.noalias()=Mi*M;
      Mi=.5*M; Mi.noalias()-=.5*(M*g);
      s=M*R.col(0);
      for(int h=0;h<q;++h) for(int i=0;i<q;++i) {
        gradE(obs[i],obs[h])+=d*d*Mi(i,h); gradP(obs[i],obs[h])+=t*Mi(i,h);
      }
      for(int i=0;i<q;++i) {
        const double v=noise(b,obs[i]);
        if(!(v>0)) continue;
        // y minus the conditional mean of its error; Nb = covariance of the
        // errors of this species.
        double e1=0, e2=0;
        auto Nb=[&](int h) {return h==i?v:(block?nfull(b,obs[i]+k*obs[h]):0.0);};
        for(int h=0;h<q;++h) {
          const double nh=Nb(h); if(nh==0) continue;
          e1+=nh*s(h);
          for(int l=0;l<q;++l) {const double nl=Nb(l); if(nl!=0) e2+=nh*nl*(2*Mi(h,l)+s(h)*s(l));}
        }
        mu(b,obs[i])=y(b,obs[i])-d*e1;
        var(b,obs[i])=v-d*d*e2;
      }
    }
    for(int i=0;i<k-q;++i) {
      const int j=mis[i];
      double m=A.row(j).dot(Sa.col(0))/d;
      for(int c=0;c<r_x;++c) m+=X(b,c)*beta(j*r_x+c);
      for(int h=0;h<q;++h) m+=(d*E(j,obs[h])+t/d*Sp(j,obs[h]))*s(h);
      mu(b,j)=m;
    }
  }
  MatrixXd grad=2*gradP*A;
  grad-=MatrixXd(A_.transpose().triangularView<Eigen::Upper>().solve(MatrixXd(score)));
  return Rcpp::List::create(Rcpp::_["nll"]=objective,Rcpp::_["grad_A"]=grad,
    Rcpp::_["grad_E"]=MatrixXd(gradE),Rcpp::_["beta"]=beta,Rcpp::_["mu"]=mu,
    Rcpp::_["var"]=var);
}

// [[Rcpp::export]]
Rcpp::List tree_reml2_score_cpp(Eigen::Map<Eigen::MatrixXd> y,
                                 Eigen::Map<Eigen::MatrixXd> A,
                                 Eigen::Map<Eigen::MatrixXd> E,
                                 Eigen::Map<Eigen::MatrixXd> noise,
                                 Eigen::Map<Eigen::MatrixXd> nfull,
                                 Eigen::Map<Eigen::MatrixXd> X,
                                 Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                 Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                                 bool value = false) {
  if(y.cols()==2 && X.cols()==1)
    return reml2_score<2,2>(y,A,E,noise,nfull,X,parent,child,edge,depth,value);
  if(y.cols()<=12 && X.cols()==1)
    return reml2_score<Eigen::Dynamic,12>(y,A,E,noise,nfull,X,parent,child,edge,depth,value);
  return reml2_score<Eigen::Dynamic,Eigen::Dynamic>(y,A,E,noise,nfull,X,parent,child,edge,depth,value);
}

// Curvature of the likelihood in all parameters at once, for about the price
// of a few dozen score passes (differences of scores take one pass for each
// parameter: 812 with 28 traits).
//
// Parameter j changes the two covariances by dP_j and dE_j: column j of D
// holds the lower triangle of dP_j, column by column, and below it that of
// dE_j. With u = P y (P the inverse covariance after the means are taken
// out) and v the tree-weighted sums of u, the data move as if by
// r_j = v dP_j + u dE_j. Returned:
//   H  1/2 r_i' P r_j, the average information (Gilmour, Thompson & Cullis
//      1995): the mean of the observed and the expected information.
//      Second derivatives of the covariances themselves are not in it.
//   G  exact derivatives of the conditional means of the hidden cells
//      (in the order of which(is.na(y))), when `fills`.
// With `expected`, y says only which cells are measured: the data are drawn
// from the model itself, so that H estimates the expected information. The
// average information is far too small where a fitted variance is far too
// large, as it can be at the start of a search. The draw is made of signs
// from a generator of its own with a fixed seed, so it is always the same and
// leaves the random numbers of R alone.
// All r_j go through the tree together, `width` at a time.
// [[Rcpp::export]]
Rcpp::List tree_reml2_info_cpp(Eigen::Map<Eigen::MatrixXd> y,
                                Eigen::Map<Eigen::MatrixXd> A,
                                Eigen::Map<Eigen::MatrixXd> E,
                                Eigen::Map<Eigen::MatrixXd> noise,
                                Eigen::Map<Eigen::MatrixXd> nfull,
                                Eigen::Map<Eigen::MatrixXd> X,
                                Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                                Eigen::Map<Eigen::MatrixXd> D, bool fills,
                                bool expected) {
  const int n=y.rows(), k=y.cols(), N=child.size()+1, r_x=X.cols(), km=k*r_x;
  const int np=k*(k+1)/2, m_all=D.cols(), width=64;
  const bool block=nfull.rows()>0;
  if(n<2 || k<1 || N<=n || A.rows()!=k || A.cols()!=k || E.rows()!=k || E.cols()!=k ||
     noise.rows()!=n || noise.cols()!=k || (block && (nfull.rows()!=n || nfull.cols()!=k*k)) ||
     X.rows()!=n || r_x<1 || parent.size()!=N-1 || edge.size()!=N-1 || depth.size()!=n ||
     D.rows()!=2*np)
    Rcpp::stop("Invalid tree likelihood dimensions");
  const MatrixXd Sp=A*A.transpose(), I=MatrixXd::Identity(k,k);
  // Factors, once: M^-1 and M^-1 F of every tip, (I + t J)^-1 of every branch.
  std::vector<std::vector<int> > obs(n);
  std::vector<MatrixXd> Mi(n), FS(n), F(n), Ti(N-n), J(N-n);
  Eigen::LLT<MatrixXd> chol;
  for(int e=N-2;e>=0;--e) {
    const int a=parent[e]-1, b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || !(edge[e]>=0)) Rcpp::stop("Invalid tree edge");
    const double t=edge[e];
    if(b<n) {
      const double d2=depth[b]*depth[b];
      std::vector<int>& o=obs[b];
      for(int j=0;j<k;++j) if(std::isfinite(y(b,j))) o.push_back(j);
      const int q=o.size();
      if(!q) continue;
      MatrixXd M(q,q); F[b].resize(q,k);
      for(int h=0;h<q;++h) {
        for(int i=0;i<q;++i) M(i,h)=d2*E(o[i],o[h])+t*Sp(o[i],o[h])+
          (block && i!=h ? d2*nfull(b,o[i]+k*o[h]) : 0.0);
        M(h,h)+=d2*noise(b,o[h]);
        F[b].row(h)=A.row(o[h]);
      }
      chol.compute(M);
      if(chol.info()!=Eigen::Success) Rcpp::stop("Singular non-tree covariance");
      Mi[b]=chol.solve(MatrixXd::Identity(q,q));
      FS[b].noalias()=Mi[b]*F[b];
      if(!J[a-n].size()) J[a-n]=MatrixXd::Zero(k,k);
      J[a-n].noalias()+=F[b].transpose()*FS[b];
    } else if(J[b-n].size()) {
      chol.compute(I+t*J[b-n]);
      if(chol.info()!=Eigen::Success) Rcpp::stop("Singular branch covariance");
      Ti[b-n]=chol.solve(I);
      if(!J[a-n].size()) J[a-n]=MatrixXd::Zero(k,k);
      J[a-n].noalias()+=Ti[b-n]*J[b-n];
    }
  }
  // Solve for m right-hand sides. In: R, k x (m n), the cells of species b in
  // columns b m ... b m + m - 1. Out: W = V^-1 R at measured cells (0 at
  // others) and, with `fills`, C, the conditional mean of the hidden cells (0 at others).
  std::vector<MatrixXd> h(N-n);
  auto solve=[&](const MatrixXd& R, int m, MatrixXd& W, MatrixXd& C) {
    std::vector<char> has(N-n,0);
    for(int a=0;a<N-n;++a) h[a].setZero(k,m);
    MatrixXd Rb, Wb, tmp(k,m), zb;
    auto rows=[&](int b) {
      const std::vector<int>& o=obs[b];
      Rb.resize(o.size(),m);
      for(int j=0;j<m;++j) for(size_t i=0;i<o.size();++i) Rb(i,j)=depth[b]*R(o[i],(Eigen::Index)b*m+j);
    };
    for(int e=N-2;e>=0;--e) {
      const int a=parent[e]-1, b=child[e]-1;
      if(b<n) {
        if(obs[b].empty()) continue;
        rows(b);
        h[a-n].noalias()+=FS[b].transpose()*Rb; has[a-n]=1;
      } else if(has[b-n]) {
        tmp.noalias()=Ti[b-n]*h[b-n]; h[a-n]+=tmp; has[a-n]=1;
      }
    }
    // Downward: h becomes the state of the node.
    h[0].setZero();
    W.setZero(k,(Eigen::Index)m*n); if(fills) C.setZero(k,(Eigen::Index)m*n);
    for(int e=0;e<N-1;++e) {
      const int a=parent[e]-1, b=child[e]-1;
      const double t=edge[e];
      const MatrixXd& za=h[a-n];
      if(b>=n) {
        if(!has[b-n]) {h[b-n]=za; continue;}
        tmp=za+t*h[b-n]; h[b-n].noalias()=Ti[b-n]*tmp;
        continue;
      }
      const std::vector<int>& o=obs[b];
      const int q=o.size();
      const double d=depth[b];
      if(q) {
        rows(b);
        Wb.noalias()=Mi[b]*Rb; Wb.noalias()-=FS[b]*za;
        for(int j=0;j<m;++j) for(int i=0;i<q;++i) W(o[i],(Eigen::Index)b*m+j)=d*Wb(i,j);
      }
      if(q==k || !fills) continue;
      zb=za; if(q) zb.noalias()+=t*(F[b].transpose()*Wb);
      tmp.noalias()=A*zb; tmp/=d;
      tmp.noalias()+=E*W.middleCols((Eigen::Index)b*m,m);
      for(int i=0;i<q;++i) tmp.row(o[i]).setZero();
      C.middleCols((Eigen::Index)b*m,m)=tmp;
    }
  };
  MatrixXd ys=y;
  if(expected) {
    std::mt19937 gen(1);
    // (one more sign for each trait, from its first measured value: the draw
    // turns round with the trait, so the coding of a trait does not matter)
    VectorXd way=VectorXd::Ones(k);
    for(int j=0;j<k;++j) for(int b=0;b<n;++b) if(std::isfinite(y(b,j))) {if(y(b,j)<0) way(j)=-1; break;}
    auto sign=[&](int j) {return (gen()&1u) ? way(j) : -way(j);};
    chol.compute(E);
    if(chol.info()!=Eigen::Success) Rcpp::stop("Singular non-tree covariance");
    const MatrixXd root=chol.matrixL();
    MatrixXd z=MatrixXd::Zero(k,N); VectorXd x(k);
    for(int e=0;e<N-1;++e) {
      for(int j=0;j<k;++j) x(j)=std::sqrt(edge[e])*sign(j);
      z.col(child[e]-1)=z.col(parent[e]-1)+x;
    }
    for(int b=0;b<n;++b) {
      for(int j=0;j<k;++j) x(j)=sign(j);
      const VectorXd v=A*z.col(b)/depth[b]+root*x;
      for(int j=0;j<k;++j) x(j)=sign(j);
      const std::vector<int>& o=obs[b]; const int q=o.size();
      if(block && q>1) {
        // errors of one species that go together: the root of their covariance
        MatrixXd Nb(q,q); VectorXd xo(q);
        for(int h=0;h<q;++h) {
          for(int i=0;i<q;++i) Nb(i,h)=(i==h) ? noise(b,o[h]) : nfull(b,o[i]+k*o[h]);
          xo(h)=x(o[h]);
        }
        Eigen::SelfAdjointEigenSolver<MatrixXd> eg(Nb);
        const VectorXd er=eg.eigenvectors()*(eg.eigenvalues().cwiseMax(0.0).cwiseSqrt().asDiagonal()*(eg.eigenvectors().transpose()*xo));
        for(int h=0;h<q;++h) ys(b,o[h])=v(o[h])+er(h);
      } else for(int j : o) ys(b,j)=v(j)+std::sqrt(noise(b,j))*x(j);
    }
    // The effects of covariates are left at zero. They are fitted, so P takes them
    // out of the response but for the share of their weak prior: next to nothing.
    // Random effects here would make the search depend on the coding of a covariate.
  }
  // The means: W_x = V^-1 [y, design], then P r = V^-1 r - W_x (..)^-1 W_x' r.
  const int m1=km+1;
  MatrixXd R=MatrixXd::Zero(k,(Eigen::Index)m1*n), Wx, Cx;
  for(int b=0;b<n;++b) for(int j=0;j<k;++j) {
    if(std::isfinite(y(b,j))) R(j,(Eigen::Index)b*m1)=ys(b,j);
    for(int c=0;c<r_x;++c) R(j,(Eigen::Index)b*m1+1+j*r_x+c)=X(b,c);
  }
  solve(R,m1,Wx,Cx);
  // (rows: cells, species within trait; columns: y and the design)
  auto by_cell=[&](const MatrixXd& W, int m) {
    MatrixXd O((Eigen::Index)n*k,m);
    for(int b=0;b<n;++b) for(int c=0;c<m;++c) for(int j=0;j<k;++j)
      O(b+(Eigen::Index)n*j,c)=W(j,(Eigen::Index)b*m+c);
    return O;
  };
  const MatrixXd Vx=by_cell(Wx,m1), Gx=fills ? MatrixXd(by_cell(Cx,m1).rightCols(km)) : MatrixXd();
  MatrixXd XtV(km,(Eigen::Index)n*k);
  XtV=Vx.rightCols(km).transpose();
  MatrixXd Q=MatrixXd::Zero(km,km); VectorXd Qy=VectorXd::Zero(km);
  for(int j=0;j<k;++j) for(int c=0;c<r_x;++c) {
    // design column (j, c): X(., c) in the measured cells of trait j
    for(int b=0;b<n;++b) if(std::isfinite(y(b,j)))
      {Q.col(j*r_x+c)+=X(b,c)*XtV.col(b+(Eigen::Index)n*j); Qy(j*r_x+c)+=X(b,c)*Vx(b+(Eigen::Index)n*j,0);}
  }
  add_effect_prior(Q,0,k,r_x);
  chol.compute(Q);
  if(chol.info()!=Eigen::Success) Rcpp::stop("Unidentified trait means");
  const VectorXd uv=Vx.col(0)-Vx.rightCols(km)*chol.solve(Qy);
  // [v, u] per species, v = tree-weighted sums of u.
  MatrixXd vu=MatrixXd::Zero(n,2*k), up=MatrixXd::Zero(k,N);
  for(int j=0;j<k;++j) for(int b=0;b<n;++b) {
    vu(b,k+j)=uv(b+(Eigen::Index)n*j); up(j,b)=vu(b,k+j)/depth[b];
  }
  for(int e=N-2;e>=0;--e) up.col(parent[e]-1)+=up.col(child[e]-1);
  up.col(n).setZero();
  for(int e=0;e<N-1;++e) up.col(child[e]-1)=up.col(parent[e]-1)+edge[e]*up.col(child[e]-1);
  for(int j=0;j<k;++j) for(int b=0;b<n;++b) vu(b,j)=up(j,b)/depth[b];
  // Entries of D that are not zero: covariance (0 tree, 1 other), traits, value.
  struct Entry {int part, i, j; double v;};
  std::vector<std::vector<Entry> > nz(m_all);
  for(int c=0;c<m_all;++c) for(int part=0;part<2;++part) {
    int at=part*np;
    for(int j=0;j<k;++j) for(int i=j;i<k;++i,++at) if(D(at,c)!=0) nz[c].push_back(Entry{part,i,j,D(at,c)});
  }
  std::vector<Eigen::Index> gaps;
  if(fills) for(int j=0;j<k;++j) for(int b=0;b<n;++b) if(!std::isfinite(y(b,j))) gaps.push_back(b+(Eigen::Index)n*j);
  MatrixXd H(m_all,m_all), G(gaps.size(),fills?m_all:0);
  MatrixXd W, C, S(k,2*k);
  for(int from=0;from<m_all;from+=width) {
    Rcpp::checkUserInterrupt();
    const int m=std::min(width,m_all-from);
    MatrixXd Rc=MatrixXd::Zero((Eigen::Index)n*k,m);
    for(int c=0;c<m;++c) for(const Entry& z : nz[from+c]) {
      Rc.col(c).segment((Eigen::Index)n*z.i,n)+=z.v*vu.col(z.part*k+z.j);
      if(z.i!=z.j) Rc.col(c).segment((Eigen::Index)n*z.j,n)+=z.v*vu.col(z.part*k+z.i);
    }
    R.resize(k,(Eigen::Index)m*n);
    for(int b=0;b<n;++b) for(int c=0;c<m;++c) for(int j=0;j<k;++j)
      R(j,(Eigen::Index)b*m+c)=Rc(b+(Eigen::Index)n*j,c);
    solve(R,m,W,C);
    const MatrixXd be=chol.solve(XtV*Rc);         // the means that go with each r_j
    MatrixXd Pc=by_cell(W,m); Pc.noalias()-=Vx.rightCols(km)*be;
    for(int c=0;c<m;++c) {
      const Eigen::Map<const MatrixXd> Pj(Pc.data()+(Eigen::Index)n*k*c,n,k);
      S.noalias()=Pj.transpose()*vu;              // sums of (P r_j)[., i] * [v, u][., h]
      for(int i=0;i<m_all;++i) {
        double s=0;
        for(const Entry& z : nz[i]) s+=z.v*(S(z.i,z.part*k+z.j)+(z.i!=z.j ? S(z.j,z.part*k+z.i) : 0.0));
        H(i,from+c)=.5*s;
      }
    }
    if(fills) {
      MatrixXd Cc=by_cell(C,m); Cc.noalias()-=Gx*be;
      for(int c=0;c<m;++c) for(size_t g=0;g<gaps.size();++g) {
        const Eigen::Index at=gaps[g]; const int b=at%n, j=at/n;
        double mean=Cc(at,c);
        for(int x=0;x<r_x;++x) mean+=X(b,x)*be(j*r_x+x,c);
        G(g,from+c)=Rc(at,c)-mean;
      }
    }
  }
  return Rcpp::List::create(Rcpp::_["H"]=.5*(H+H.transpose()),Rcpp::_["G"]=G);
}

// One trait along the tree, with the variance of the trait profiled out:
//
//   y = mean + error,  Var(error) = s2 * (R(lambda) + nugget * I),
//   R(lambda) = lambda * R + (1 - lambda) * I.
//
// The same numbers as from the n x n table R, in time and memory that grow with
// n. The messages are means and variances (not precisions, as in reml2_core()),
// so every term of the sums below is positive and nothing cancels when lambda is
// 1 and the nugget is small.
// Returns n_obs; logdet, the log determinant of the matrix in brackets for the
// measured species; one, the sum of the elements of its inverse; mean, the GLS
// mean; quad, the generalised sum of squares about that mean; and with predict
// for every species that was not measured mu, its conditional mean, and var, its
// conditional variance for s2 = 1, WITHOUT the uncertainty of the mean and
// without the nugget (0 at measured species).
// [[Rcpp::export]]
Rcpp::List tree_one_trait_cpp(Rcpp::NumericVector y, double lambda, double nugget,
                              Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                              Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                              bool predict) {
  const int n=depth.size(), N=child.size()+1;
  if(n<2 || N<=n || y.size()!=n || parent.size()!=N-1 || edge.size()!=N-1)
    Rcpp::stop("Invalid tree likelihood dimensions");
  if(!(lambda>=0 && lambda<=1) || !(1-lambda+nugget>0)) Rcpp::stop("Invalid lambda or nugget");
  // What the tips below a node say about its state: means of y and of the
  // design (ones), both times depth, and a variance (negative: nothing).
  std::vector<double> my(N,0.0), m1(N,0.0), V(N,-1.0);
  // Independent differences between tips and clades, and their variances.
  std::vector<double> dy, d1, S;
  dy.reserve(n); d1.reserve(n); S.reserve(n);
  double logdet=0;
  for(int i=0;i<n;++i) {
    if(!(depth[i]>0)) Rcpp::stop("Invalid tip depth");
    if(!std::isfinite(y[i])) continue;
    my[i]=depth[i]*y[i]; m1[i]=depth[i]; V[i]=depth[i]*depth[i]*(1-lambda+nugget);
    logdet-=2*std::log(depth[i]);
  }
  for(int e=N-2;e>=0;--e) {
    if(e%65536==0) Rcpp::checkUserInterrupt();
    const int a=parent[e]-1, b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || !(edge[e]>=0)) Rcpp::stop("Invalid tree edge");
    if(V[b]<0) continue;
    const double v=V[b]+lambda*edge[e];
    if(V[a]<0) {my[a]=my[b]; m1[a]=m1[b]; V[a]=v; continue;}
    const double s=V[a]+v, w=V[a]/s;
    dy.push_back(my[b]-my[a]); d1.push_back(m1[b]-m1[a]); S.push_back(s);
    my[a]+=w*(my[b]-my[a]); m1[a]+=w*(m1[b]-m1[a]); V[a]*=v/s;
  }
  // The state of the root is 0.
  if(V[n]<0) Rcpp::stop("No measured species");
  dy.push_back(my[n]); d1.push_back(m1[n]); S.push_back(V[n]);
  double one=0, sum=0, quad=0;
  for(size_t i=0;i<S.size();++i) {
    logdet+=std::log(S[i]); one+=d1[i]*d1[i]/S[i]; sum+=d1[i]*dy[i]/S[i];
  }
  const double mean=sum/one;
  for(size_t i=0;i<S.size();++i) {
    const double r=dy[i]-mean*d1[i];
    quad+=r*r/S[i];
  }
  Rcpp::NumericVector mu(predict?n:0), var(predict?n:0);
  if(predict) {
    // Down the tree: mean and variance of every state given all measured tips.
    std::vector<double> M(N,0.0), P(N,0.0);
    for(int e=0;e<N-1;++e) {
      if(e%65536==0) Rcpp::checkUserInterrupt();
      const int a=parent[e]-1, b=child[e]-1;
      const double v=lambda*edge[e];
      if(V[b]<0) {M[b]=M[a]; P[b]=P[a]+v;}
      else {
        const double s=v+V[b], w=V[b]/s;
        M[b]=w*M[a]+(v/s)*(my[b]-mean*m1[b]);
        P[b]=v*w+w*w*P[a];
      }
      if(b>=n) continue;
      if(V[b]<0) {mu[b]=mean+M[b]/depth[b]; var[b]=P[b]/(depth[b]*depth[b])+(1-lambda);}
      else mu[b]=y[b];
    }
  }
  return Rcpp::List::create(Rcpp::_["n_obs"]=(int)S.size(),Rcpp::_["logdet"]=logdet,
    Rcpp::_["one"]=one,Rcpp::_["mean"]=mean,Rcpp::_["quad"]=quad,
    Rcpp::_["mu"]=mu,Rcpp::_["var"]=var);
}
