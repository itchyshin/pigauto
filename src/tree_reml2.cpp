// [[Rcpp::depends(RcppEigen)]]
// One thread: the tree pass is small dense algebra, and callers run many fits side by side.
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <vector>
#include <cmath>
using Eigen::MatrixXd;
using Eigen::VectorXd;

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
