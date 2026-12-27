// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include <string>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// (in tree_reml2.cpp)
Rcpp::List tree_reml2_score_cpp(Eigen::Map<Eigen::MatrixXd> y, Eigen::Map<Eigen::MatrixXd> A,
                                Eigen::Map<Eigen::MatrixXd> E, Eigen::Map<Eigen::MatrixXd> noise,
                                Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                                Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                Rcpp::NumericVector edge, Rcpp::NumericVector depth, bool value);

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
  if(!std::isfinite(d) || !std::isfinite(v)) {d=(std::max(a2,-1e8)+std::min(b2,1e8))/2; v=1e-8;}
  v=std::min(std::max(v,1e-8),1.0);
  mean=m+(flip ? -1 : 1)*s*d; var=s*s*v;
}

// Least squares of b on the columns of M, as qr.coef(qr(M), b) in R: Householder
// reflections; a column that the ones before it explain (to 1e-7) is left out and gets 0.
static VectorXd least_squares(MatrixXd M, VectorXd b) {
  const int n=M.rows(), p=M.cols();
  std::vector<int> at(p);
  VectorXd left(p), all(p);                          // norm of what is left of a column, and of the whole
  for(int j=0;j<p;++j) {at[j]=j; left(j)=all(j)=M.col(j).norm(); if(all(j)==0) all(j)=1;}
  int rank=p;
  for(int l=0;l<std::min(n,rank);++l) {
    while(l<rank && left(l)<all(l)*1e-7) {           // to the end
      const VectorXd c=M.col(l); const double x=left(l), y=all(l); const int i=at[l];
      for(int j=l;j+1<p;++j) {M.col(j)=M.col(j+1).eval(); left(j)=left(j+1); all(j)=all(j+1); at[j]=at[j+1];}
      M.col(p-1)=c; left(p-1)=x; all(p-1)=y; at[p-1]=i; --rank;
    }
    if(l>=rank || l==n-1) break;
    double r=M.col(l).tail(n-l).norm();
    if(r==0) continue;
    if(M(l,l)<0) r=-r;
    VectorXd h=M.col(l).tail(n-l)/r; h(0)+=1;
    for(int j=l+1;j<p;++j) {
      M.col(j).tail(n-l)-=h.dot(M.col(j).tail(n-l))/h(0)*h;
      if(left(j)==0) continue;
      const double t=std::max(1-std::pow(std::fabs(M(l,j))/left(j),2),0.0);
      left(j)=t<1e-6 ? M.col(j).tail(n-l-1).norm() : left(j)*std::sqrt(t);
    }
    b.tail(n-l)-=h.dot(b.tail(n-l))/h(0)*h;
    M(l,l)=-r;
  }
  VectorXd out=VectorXd::Zero(p);
  rank=std::min(rank,n);
  for(int l=rank-1;l>=0;--l) {
    double x=b(l);
    for(int j=l+1;j<rank;++j) x-=M(l,j)*out(at[j]);
    out(at[l])=x/M(l,l);
  }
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
      step-=(dZ+damp*dF)*a;
    }
    // (precisions stay positive: at least a tenth of the last one)
    for(int i=0;i<N;++i) x(i)=std::max(std::max(x(i)+step(i),x(i)/10),1e-8);
    x.tail(N)+=step.tail(N);
  }
  return Rcpp::List::create(Rcpp::_["nll"]=nll,Rcpp::_["grad_A"]=gA,Rcpp::_["grad_E"]=gE,
    Rcpp::_["tau"]=Rcpp::NumericVector(x.data(),x.data()+N),Rcpp::_["nu"]=Rcpp::NumericVector(x.data()+N,x.data()+2*N),
    Rcpp::_["y"]=y_new,Rcpp::_["noise"]=noise_new,Rcpp::_["passes"]=passes,Rcpp::_["error"]=error);
}
