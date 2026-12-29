// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include "coverage_build.h"
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <string>
#include <R_ext/Applic.h>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// (in tree_reml2.cpp)
Rcpp::List tree_reml2_score_cpp(Eigen::Map<Eigen::MatrixXd> y, Eigen::Map<Eigen::MatrixXd> A,
                                Eigen::Map<Eigen::MatrixXd> E, Eigen::Map<Eigen::MatrixXd> noise,
                                Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                                Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                Rcpp::NumericVector edge, Rcpp::NumericVector depth, bool value);

// (in tree_fast.cpp)
Rcpp::List tree_score_fast_cpp(Eigen::Map<Eigen::MatrixXd> y, Eigen::Map<Eigen::MatrixXd> A, Eigen::Map<Eigen::MatrixXd> E,
                               Eigen::Map<Eigen::MatrixXd> noise, Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                               Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                               bool value, bool full);

// Moments of N(m, s^2) between lo and hi, as .tn_moments() in R/tree_reml2.R.
static void tn_moments(double m, double s, double lo, double hi, double& logZ, double& mean, double& var) {
  const double a=(lo-m)/s, b=(hi-m)/s;
  const bool flip=(a+b)>0;
  const double a2=flip ? -b : a, b2=flip ? -a : b;
  const double lpb=R::pnorm(b2,0,1,1,1), lpa=R::pnorm(a2,0,1,1,1);
  logZ=lpb+std::log1p(-std::min(std::exp(lpa-lpb),1.0));
  const bool fa=std::isfinite(a2), fb=std::isfinite(b2);
  const double ra=fa ? std::exp(R::dnorm(a2,0,1,1)-logZ) : 0, rb=fb ? std::exp(R::dnorm(b2,0,1,1)-logZ) : 0;
  double d=ra-rb, v=1+(fa ? a2*ra : 0)-(fb ? b2*rb : 0)-d*d;
  if(!fa && b2< -30) {d=b2+1/b2; v=1/(b2*b2);}      // (far tail, one side open: the limit)
  if(!std::isfinite(d) || !std::isfinite(v)) {d=(std::max(a2,-1e8)+std::min(b2,1e8))/2; v=1e-8;
    if(fa && fb && b2>a2 && !std::isfinite(logZ)) logZ=R::dnorm(d,0,1,1)+std::log(b2-a2);}      // (narrow: height times width)
  v=std::min(std::max(v,1e-8),1.0);
  mean=m+(flip ? -1 : 1)*s*d; var=s*s*v;
}

// The same for vectors, with the numbers of the R code. (m: length of the cells; s, lo, hi as long.)
// [[Rcpp::export]]
Rcpp::List tn_moments_cpp(Rcpp::NumericVector m, Rcpp::NumericVector s, Rcpp::NumericVector lo, Rcpp::NumericVector hi) {
  const R_xlen_t n=m.size();
  if(s.size()!=n || lo.size()!=n || hi.size()!=n) Rcpp::stop("Invalid cells");
  Rcpp::NumericVector logZ(n), mean(n), var(n);
  for(R_xlen_t i=0;i<n;++i) tn_moments(m[i],s[i],lo[i],hi[i],logZ[i],mean[i],var[i]);
  return Rcpp::List::create(Rcpp::_["logZ"]=logZ,Rcpp::_["mean"]=mean,Rcpp::_["var"]=var);
}

// Mean m and variance v of each site's row without that site: `mu`, `var` of all cells from a tree pass,
// cell: place of the site's cell (from 1), vw: variance within species.
// [[Rcpp::export]]
Rcpp::List site_cavity_cpp(Rcpp::NumericVector mu, Rcpp::NumericVector var, Rcpp::IntegerVector cell,
                           Rcpp::NumericVector tau, Rcpp::NumericVector nu, Rcpp::NumericVector vw) {
  const R_xlen_t n=cell.size(), cells=mu.size();
  if(var.size()!=cells || tau.size()!=n || nu.size()!=n || vw.size()!=n) Rcpp::stop("Invalid sites");
  Rcpp::NumericVector m(n), v(n);
  for(R_xlen_t i=0;i<n;++i) {
    if(cell[i]<1 || cell[i]>cells) Rcpp::stop("Invalid sites");
    const double vi=var[cell[i]-1], pr=1/(1/tau[i]+vw[i]), tc=1/vi-pr;
    const bool ok=std::isfinite(tc) && tc>1e-8;
    v[i]=ok ? 1/tc : 1; m[i]=ok ? v[i]*(mu[cell[i]-1]/vi-pr*nu[i]/tau[i]) : 0;
  }
  return Rcpp::List::create(Rcpp::_["m"]=m,Rcpp::_["v"]=v);
}

// Sums of the precisions `p` and of `q` over the sites of each cell (from 1), as two calls of rowsum().
// Returned: value (q / p) and noise (1 / p) of each cell in `cells`; `at`: place of each site's cell in it.
// [[Rcpp::export]]
Rcpp::List site_sums_cpp(Rcpp::NumericVector p, Rcpp::NumericVector q, Rcpp::IntegerVector at, int cells) {
  const R_xlen_t n=p.size();
  if(q.size()!=n || at.size()!=n || cells<0) Rcpp::stop("Invalid sites");
  std::vector<long double> P(cells,0), Q(cells,0);
  for(R_xlen_t i=0;i<n;++i) {
    if(at[i]<1 || at[i]>cells) Rcpp::stop("Invalid sites");
    P[at[i]-1]+=p[i]; Q[at[i]-1]+=q[i];
  }
  Rcpp::NumericVector value(cells), noise(cells);
  for(int j=0;j<cells;++j) {const double a=(double)P[j]; value[j]=(double)Q[j]/a; noise[j]=1/a;}
  return Rcpp::List::create(Rcpp::_["value"]=value,Rcpp::_["noise"]=noise);
}

// The loop of ep() in R/tree_reml2.R for fixed cut points: tree pass, each row without its own site, new site,
// `damp` of the way to it, until no pseudo-value moves by more than `near` (relative). The same steps in the same order.
// at, one: as in site_sums_cpp(), `one` the cells; mult, vw: rows behind a site, variance within species;
// mu, var: of a pass at the start, or of length 0. ok: false when a tree pass failed; steps: site updates made.
// [[Rcpp::export]]
Rcpp::List ep_damped_cpp(Rcpp::NumericMatrix y, Eigen::Map<Eigen::MatrixXd> A, Eigen::Map<Eigen::MatrixXd> E, Rcpp::NumericMatrix noise,
                         Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                         Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                         Rcpp::IntegerVector cell, Rcpp::IntegerVector at, Rcpp::IntegerVector one,
                         Rcpp::NumericVector lo, Rcpp::NumericVector hi, Rcpp::NumericVector mult, Rcpp::NumericVector vw,
                         Rcpp::NumericVector tau, Rcpp::NumericVector nu, Rcpp::NumericVector mu, Rcpp::NumericVector var,
                         int sweeps, double damp, double near, bool fast) {
  const int N=cell.size(), C=one.size(), cells=y.size();
  if(at.size()!=N || lo.size()!=N || hi.size()!=N || mult.size()!=N || vw.size()!=N || tau.size()!=N || nu.size()!=N ||
     noise.size()!=cells || mu.size()!=var.size() || (mu.size() && mu.size()!=cells)) Rcpp::stop("Invalid sites");
  for(int i=0;i<N;++i) if(cell[i]<1 || cell[i]>cells || at[i]<1 || at[i]>C) Rcpp::stop("Invalid sites");
  for(int j=0;j<C;++j) if(one[j]<1 || one[j]>cells) Rcpp::stop("Invalid sites");
  Rcpp::NumericMatrix y_new=Rcpp::clone(y), noise_new=Rcpp::clone(noise);
  Rcpp::NumericVector t_new=Rcpp::clone(tau), q_new=Rcpp::clone(nu);
  Eigen::Map<MatrixXd> Y(y_new.begin(),y.nrow(),y.ncol()), S(noise_new.begin(),y.nrow(),y.ncol());
  std::vector<long double> P(C), Q(C);
  bool ok=true;
  int steps=0;
  for(int sweep=0;sweep<sweeps;++sweep) {
    if(sweep || !mu.size()) {
      Rcpp::List r;
      try {
        r=fast ? tree_score_fast_cpp(Y,A,E,S,nfull,X,parent,child,edge,depth,false,false)
               : tree_reml2_score_cpp(Y,A,E,S,nfull,X,parent,child,edge,depth,false);
      } catch(std::exception&) {ok=false; break;}
      mu=r["mu"]; var=r["var"];
    }
    std::fill(P.begin(),P.end(),0.0L); std::fill(Q.begin(),Q.end(),0.0L);
    for(int i=0;i<N;++i) {
      const double t=t_new[i], q=q_new[i], vi=var[cell[i]-1], pr=1/(1/t+vw[i]), tc=1/vi-pr;
      const bool in=std::isfinite(tc) && tc>1e-8;
      const double v=in ? 1/tc : 1, m=in ? v*(mu[cell[i]-1]/vi-pr*q/t) : 0, vr=v+vw[i];
      double z, mean, va;
      tn_moments(m,std::sqrt(vr),lo[i],hi[i],z,mean,va);
      const double by=1/va-1/vr, tn=by<1e-8 ? 1e-8 : by;
      t_new[i]=(1-damp)*t+damp*tn; q_new[i]=(1-damp)*q+damp*(mean/va-m/vr);
      const double p=mult[i]*(1/(1/t_new[i]+vw[i]));
      P[at[i]-1]+=p; Q[at[i]-1]+=p*q_new[i]/t_new[i];
    }
    ++steps;
    double size=0;
    for(int j=0;j<C;++j) {
      const double a=(double)P[j], to=(double)Q[j]/a, old=Y(one[j]-1), move=std::fabs(to-old)/(1+std::fabs(old));
      if(std::isnan(move)) Rcpp::stop("Sites without a value");
      size=std::max(size,move); Y(one[j]-1)=to; S(one[j]-1)=1/a;
    }
    if(size<near) break;
  }
  return Rcpp::List::create(Rcpp::_["ok"]=ok,Rcpp::_["steps"]=steps,Rcpp::_["tau"]=t_new,Rcpp::_["nu"]=q_new,
    Rcpp::_["y"]=y_new,Rcpp::_["noise"]=noise_new);
}

// Least squares as qr.coef(qr(M), b), with the routine R itself calls. (Another way of computing it gives other
// rounding, which the loose stop of the sweeps can turn into other draws at the same seed. So also R's own `%*%` below, called
// from R because linking to the BLAS would ask Mac users for a Fortran compiler.)
static VectorXd least_squares(MatrixXd M, VectorXd b) {
  int n=M.rows(), p=M.cols(), ny=1, rank=0; double tol=1e-7;
  VectorXd coef=VectorXd::Zero(p), res(n), qty(n), qraux(p), work(2*p), out=VectorXd::Zero(p);
  std::vector<int> piv(p); for(int j=0;j<p;++j) piv[j]=j+1;
  F77_CALL(dqrls)(M.data(),&n,&p,b.data(),&ny,&tol,coef.data(),res.data(),qty.data(),&rank,piv.data(),qraux.data(),work.data());
  for(int j=0;j<rank;++j) out(piv[j]-1)=coef(j);
  return out;
}

// Sweeps of expectation propagation for threshold cells with total variance 1 and one row
// per species, until no site moves by more than `near` (in units of what the rest of
// the model says about its cell); see "the objective with threshold traits" in
// R/tree_reml2.R. All sites move at once, by `damp` of their step, speeded up from the last
// `keep` sweeps (Anderson 1965).
// cell      place of each site in y (from 1); lo, hi: its interval
// tau, nu   precision and precision times value of each site, at the start
// Returned: tau, nu, y and noise as the last tree pass (or the last step) left them and the
// number of passes; when settled also nll (minus the log evidence) and the two scores;
// `error`: message of a tree pass that failed.
// [[Rcpp::export]]
Rcpp::List ep_sweeps_cpp(Rcpp::NumericMatrix y, Eigen::Map<Eigen::MatrixXd> A,
                         Eigen::Map<Eigen::MatrixXd> E, Rcpp::NumericMatrix noise,
                         Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                         Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                         Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                         Rcpp::IntegerVector cell, Rcpp::NumericVector lo, Rcpp::NumericVector hi,
                         Rcpp::NumericVector tau, Rcpp::NumericVector nu,
                         int sweeps, double damp, int keep, double near) {
  const int N=cell.size();
  if(lo.size()!=N || hi.size()!=N || tau.size()!=N || nu.size()!=N) Rcpp::stop("Invalid sites");
  for(int i=0;i<N;++i) if(cell[i]<1 || cell[i]>y.size() || noise.size()!=y.size()) Rcpp::stop("Invalid sites");
  Rcpp::NumericMatrix y_new=Rcpp::clone(y), noise_new=Rcpp::clone(noise);
  Eigen::Map<MatrixXd> Y(y_new.begin(),y.nrow(),y.ncol()), S(noise_new.begin(),y.nrow(),y.ncol());
  VectorXd x(2*N), fr(2*N), w(2*N), m(N), v(N), z(N);
  const Rcpp::Function times("%*%",Rcpp::Environment::base_namespace());
  for(int i=0;i<N;++i) {x(i)=tau[i]; x(N+i)=nu[i];}
  std::vector<VectorXd> Z, F;                        // the last sites and their steps
  double best=R_PosInf;
  int passes=0;
  std::string error;
  Rcpp::RObject nll=R_NilValue, gA=R_NilValue, gE=R_NilValue;
  for(int sweep=0;sweep<sweeps;++sweep) {
    for(int i=0;i<N;++i) {Y(cell[i]-1)=x(N+i)/x(i); S(cell[i]-1)=1/x(i);}
    ++passes;
    Rcpp::List r;
    try {r=tree_reml2_score_cpp(Y,A,E,S,nfull,X,parent,child,edge,depth,false);}
    catch(Rcpp::exception& e) {error=e.what(); break;}
    const Rcpp::NumericMatrix mu=r["mu"], var=r["var"];
    double size=0;
    bool finite=true;
    for(int i=0;i<N;++i) {
      const double t=x(i), q=x(N+i), pr=1/(1/t), vi=var[cell[i]-1], tc=1/vi-pr;
      const bool ok=std::isfinite(tc) && tc>1e-8;    // the cell without its own site
      v(i)=ok ? 1/tc : 1;
      m(i)=ok ? v(i)*(mu[cell[i]-1]/vi-pr*q/t) : 0;
      double mean, va;
      tn_moments(m(i),std::sqrt(v(i)),lo[i],hi[i],z(i),mean,va);
      const double tn=1/va-1/v(i);
      w(i)=v(i); w(N+i)=std::sqrt(v(i));
      fr(i)=(tn<1e-8 ? 1e-8 : tn)-t; fr(N+i)=mean/va-m(i)/v(i)-q;
      const double by=std::max(std::fabs(fr(i)*w(i)),std::fabs(fr(N+i)*w(N+i)));
      if(!std::isfinite(fr(i)*w(i)) || !std::isfinite(fr(N+i)*w(N+i))) finite=false;
      size=std::max(size,by);
    }
    if(!finite) break;
    if(size<near) {
      long double gain=0;
      for(int i=0;i<N;++i) gain+=z(i)-R::dnorm(x(N+i)/x(i),m(i),std::sqrt(v(i)+1/x(i)),1);
      nll=Rcpp::wrap(Rcpp::as<double>(r["nll"])-(double)gain); gA=r["grad_A"]; gE=r["grad_E"];
      break;
    }
    if(size>2*best) {Z.clear(); F.clear(); best=size; damp=std::max(damp/2,0.05);} else best=std::min(best,size);
    Z.push_back(x); F.push_back(fr);
    if((int)Z.size()>keep) {Z.erase(Z.begin()); F.erase(F.begin());}
    VectorXd step=damp*fr;
    const int c=(int)Z.size()-1;
    if(c>0) {
      MatrixXd dF(2*N,c), dZ(2*N,c);
      for(int j=0;j<c;++j) {dF.col(j)=F[j+1]-F[j]; dZ.col(j)=Z[j+1]-Z[j];}
      const VectorXd a=least_squares(w.asDiagonal()*dF,fr.cwiseProduct(w));
      const Rcpp::NumericMatrix moves(Rcpp::wrap(MatrixXd(dZ+damp*dF)));   // (held, so that R does not free them)
      const Rcpp::NumericVector by(Rcpp::wrap(a));
      const Rcpp::NumericVector u=times(moves,by);
      for(int i=0;i<2*N;++i) step(i)-=u[i];
    }
    // (precisions stay positive: at least a tenth of the last one)
    for(int i=0;i<N;++i) x(i)=std::max(std::max(x(i)+step(i),x(i)/10),1e-8);
    x.tail(N)+=step.tail(N);
  }
  return Rcpp::List::create(Rcpp::_["nll"]=nll,Rcpp::_["grad_A"]=gA,Rcpp::_["grad_E"]=gE,
    Rcpp::_["tau"]=Rcpp::NumericVector(x.data(),x.data()+N),Rcpp::_["nu"]=Rcpp::NumericVector(x.data()+N,x.data()+2*N),
    Rcpp::_["y"]=y_new,Rcpp::_["noise"]=noise_new,Rcpp::_["passes"]=passes,Rcpp::_["error"]=error);
}
