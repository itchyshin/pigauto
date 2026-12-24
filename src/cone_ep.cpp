// Largest of C: moments of a normal vector restricted to "element c is the
// largest", by expectation propagation over the C - 1 half-spaces
// u_c - u_k > 0 (nested EP; Riihimaki, Jylanki & Vehtari 2013, JMLR 14).
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]
using Eigen::MatrixXd;
using Eigen::VectorXd;

// One normal N(m, V) and the cone of class c (0-based). On return tau and nu
// (length C, entry c unused) hold the sites exp(-tau x^2 / 2 + nu x) on
// x = u_c - u_k, Sig and mu the moments of the restricted normal, logZ the
// logarithm of the probability of the cone. Returns false when V is not
// positive definite or the sweeps did not settle.
static bool cone_ep(const VectorXd& m, const MatrixXd& V, int c, VectorXd& tau,
                    VectorXd& nu, MatrixXd& Sig, VectorXd& mu, double& logZ) {
  const int C=m.size();
  Eigen::LLT<MatrixXd> llt(V);
  if(llt.info()!=Eigen::Success) return false;
  VectorXd eta0=llt.solve(m), eta=eta0;
  tau=VectorXd::Zero(C); nu=VectorXd::Zero(C);
  Sig=V; mu=m;
  VectorXd tc=VectorXd::Zero(C), nc=VectorXd::Zero(C), lz=VectorXd::Zero(C);
  bool settled=false;
  for(int sweep=0;sweep<200 && !settled;++sweep) {
    double change=0;
    for(int k=0;k<C;++k) {
      if(k==c) continue;
      VectorXd Sa=Sig.col(c)-Sig.col(k);
      double s2=Sa(c)-Sa(k), mk=mu(c)-mu(k);
      if(!(s2>0)) return false;
      double tcav=1/s2-tau(k), ncav=mk/s2-nu(k);
      if(!(tcav>1e-12)) continue;
      double vc=1/tcav, mc=ncav/tcav, sd=std::sqrt(vc), z=mc/sd;
      double lp=R::pnorm(z,0,1,1,1);
      double r=std::exp(R::dnorm(z,0,1,1)-lp);
      double vt=vc*std::max(1-r*(r+z),1e-10), mt=mc+sd*r;
      double tn=std::max(1/vt-tcav,0.0), nn=mt/vt-ncav;
      if(tn==0) nn=0;
      double dt=tn-tau(k), dn=nn-nu(k);
      change=std::max(change,std::max(std::abs(dt)/(1+std::abs(tn)),std::abs(dn)/(1+std::abs(nn))));
      tau(k)=tn; nu(k)=nn; tc(k)=tcav; nc(k)=ncav; lz(k)=lp;
      Sig-=(dt/(1+dt*s2))*(Sa*Sa.transpose());
      eta(c)+=dn; eta(k)-=dn;
      mu=Sig*eta;
    }
    if(change<1e-9) settled=true;
  }
  // log Z: site normalisers and the normal integral with the sites
  Eigen::LLT<MatrixXd> ls(Sig);
  if(ls.info()!=Eigen::Success) return false;
  double ldV=0, ldS=0;
  for(int i=0;i<C;++i) {
    ldV+=2*std::log(llt.matrixL()(i,i)); ldS+=2*std::log(ls.matrixL()(i,i));
  }
  logZ=.5*(ldS-ldV)+.5*eta.dot(mu)-.5*m.dot(eta0);
  for(int k=0;k<C;++k) {
    if(k==c || !(tc(k)>0)) continue;
    double a=tc(k)+tau(k), b=nc(k)+nu(k);
    logZ+=lz(k)+.5*std::log(a/tc(k))-.5*b*b/a+.5*nc(k)*nc(k)/tc(k);
  }
  return settled && std::isfinite(logZ);
}

static MatrixXd unpack(const Eigen::Map<MatrixXd>& M, int row, int C) {
  MatrixXd A(C,C);
  for(int i=0;i<C;++i) for(int j=0;j<C;++j) A(i,j)=M(row,i+C*j);
  return .5*(A+A.transpose());
}

// Logarithm of the probability that each class is the largest, one row per
// normal vector: M n x C means, V n x C^2 covariances (column by column).
// [[Rcpp::export]]
Rcpp::NumericMatrix cone_logz_cpp(Eigen::Map<Eigen::MatrixXd> M,
                                  Eigen::Map<Eigen::MatrixXd> V) {
  const int n=M.rows(), C=M.cols();
  if(V.rows()!=n || V.cols()!=C*C) Rcpp::stop("Dimension mismatch");
  Rcpp::NumericMatrix out(n,C);
  VectorXd tau, nu, mu; MatrixXd Sig;
  for(int i=0;i<n;++i) {
    MatrixXd Vi=unpack(V,i,C); VectorXd m=M.row(i);
    for(int c=0;c<C;++c) {
      double lz=NA_REAL;
      if(!cone_ep(m,Vi,c,tau,nu,Sig,mu,lz)) lz=NA_REAL;
      out(i,c)=lz;
    }
  }
  return out;
}

// One update of the sites of the species whose class is known. Site s
// belongs to a row of class cls[s] (1-based) of a species whose values
// (the C utilities) have mean M[s, ] and covariance V[s, ] given
// everything. The row is the species value plus independent noise of
// variance vw. T (S x C^2) and Nu (S x C) are the present site of the row,
// exp(-u' T u / 2 + Nu' u). Returns the new site of every row (not
// damped), whether it could be updated, and the logarithm of the
// probability of its class under the cavity.
// [[Rcpp::export]]
Rcpp::List cone_sites_cpp(Eigen::Map<Eigen::MatrixXd> M,
                          Eigen::Map<Eigen::MatrixXd> V,
                          Eigen::Map<Eigen::MatrixXd> T,
                          Eigen::Map<Eigen::MatrixXd> Nu,
                          Rcpp::IntegerVector cls, double vw) {
  const int S=M.rows(), C=M.cols();
  if(V.rows()!=S || V.cols()!=C*C || T.rows()!=S || T.cols()!=C*C ||
     Nu.rows()!=S || Nu.cols()!=C || cls.size()!=S) Rcpp::stop("Dimension mismatch");
  MatrixXd Tn=T, Nn=Nu;
  Rcpp::LogicalVector ok(S);
  Rcpp::NumericVector lz(S);
  const MatrixXd I=MatrixXd::Identity(C,C);
  VectorXd tau, nu, mu; MatrixXd Sig;
  for(int s=0;s<S;++s) {
    ok[s]=false; lz[s]=NA_REAL;
    int c=cls[s]-1;
    if(c<0 || c>=C) continue;
    MatrixXd Vs=unpack(V,s,C), Ts=unpack(T,s,C);
    VectorXd m=M.row(s), ns=Nu.row(s);
    Eigen::LLT<MatrixXd> lv(Vs);
    if(lv.info()!=Eigen::Success) continue;
    // what the species value sees of the row's site
    MatrixXd B=(I+vw*Ts).inverse();
    MatrixXd P=B*Ts; VectorXd h=B*ns;
    MatrixXd Lc=lv.solve(I)-.5*(P+P.transpose());
    Eigen::LLT<MatrixXd> lc(Lc);
    if(lc.info()!=Eigen::Success) continue;
    MatrixXd Vc=lc.solve(I);
    VectorXd mc=Vc*(lv.solve(m)-h);
    Vc.diagonal().array()+=vw;
    double l=0;
    if(!cone_ep(mc,Vc,c,tau,nu,Sig,mu,l)) continue;
    MatrixXd Tk=MatrixXd::Zero(C,C); VectorXd nk=VectorXd::Zero(C);
    for(int k=0;k<C;++k) {
      if(k==c) continue;
      Tk(c,c)+=tau(k); Tk(k,k)+=tau(k); Tk(c,k)-=tau(k); Tk(k,c)-=tau(k);
      nk(c)+=nu(k); nk(k)-=nu(k);
    }
    for(int i=0;i<C;++i) {
      Nn(s,i)=nk(i);
      for(int j=0;j<C;++j) Tn(s,i+C*j)=Tk(i,j);
    }
    ok[s]=true; lz[s]=l;
  }
  return Rcpp::List::create(Rcpp::_["T"]=Tn,Rcpp::_["Nu"]=Nn,Rcpp::_["ok"]=ok,
                            Rcpp::_["logz"]=lz);
}
