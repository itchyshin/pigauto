// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Standard normal restricted to x > a, with an exponential tail proposal.
static double lower_normal(double a) {
  if(a<0) {
    double x;
    do x=R::rnorm(0,1); while(x<=a);
    return x;
  }
  double rate=.5*(a+std::hypot(a,2.0));
  for(;;) {
    double x=a+R::rexp(1/rate);
    if(std::log(R::runif(0,1))<-.5*(x-rate)*(x-rate)) return x;
  }
}

// Refresh missing x conditional on the augmented binary column, integrating
// the conditional regression coefficients and residual variance. The diagonal
// scale of the inverse-Wishart prior induces a unit ridge on the slope only.
static void refresh_continuous(MatrixXd& Z, const std::vector<int>& observed,
                         const std::vector<int>& active, const VectorXd& t,
                         const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child,
                         const Rcpp::NumericVector& depth, double nu,
                         MatrixXd& stats, VectorXd& prec) {
  int n=Z.rows(), N=child.size()+1, count=0;
  stats.setZero(); prec.setZero();
  Eigen::Matrix3d G=Eigen::Matrix3d::Zero();
  for(int e=N-2;e>=0;e--){
    int a=parent[e]-1,b=child[e]-1;
    double v=t[b];
    if(b<n){
      if(!observed[b]) continue;
      count++;
      stats.row(b)<<depth[b]*Z(b,0),depth[b],depth[b]*Z(b,1);
      prec[b]=1/v;
      G.noalias()+=prec[b]*stats.row(b).transpose()*stats.row(b);
      stats.row(b)*=prec[b];
    }else{
      if(prec[b]==0) continue;
      double w=1/(1+v*prec[b]);
      G.noalias()-=(v*w)*stats.row(b).transpose()*stats.row(b);
      stats.row(b)*=w; prec[b]*=w;
    }
    stats.row(a)+=stats.row(b); prec[a]+=prec[b];
  }
  G(2,2)+=1;
  Eigen::LLT<Eigen::Matrix2d> chol(G.bottomRightCorner<2,2>());
  if(chol.info()!=Eigen::Success) Rcpp::stop("Invalid collapsed regression precision");
  Eigen::Vector2d g=G.col(0).tail<2>(), coef=chol.solve(g);
  double scale=1+G(0,0)-coef.dot(g);
  if(!(scale>0) || !std::isfinite(scale) || count<2) Rcpp::stop("Invalid collapsed regression scale");
  double sd=std::sqrt(scale/R::rchisq(nu+count-1));
  Eigen::Vector2d normal;
  normal[0]=R::rnorm(0,1);
  normal[1]=R::rnorm(0,1);
  coef+=sd*chol.matrixU().solve(normal);
  VectorXd state=VectorXd::Zero(N);
  for(int e=0;e<N-1;e++){
    int a=parent[e]-1,b=child[e]-1;
    if(b<n && (!active[b] || observed[b])) continue;
    double w=std::max(0.,1-t[b]*prec[b]);
    state[b]=w*state[a]+t[b]*(stats(b,0)-stats.row(b).tail(2).dot(coef))+
             sd*std::sqrt(t[b]*w)*R::rnorm(0,1);
    if(b<n) Z(b,0)=coef[0]+coef[1]*Z(b,1)+state[b]/depth[b];
  }
}

// Complete latent data share a row covariance across traits. Each subtree
// therefore needs one scalar precision and one vector of sufficient statistics.
// Integrate entirely missing tips out of the parameter transition.
// [[Rcpp::export]]
Rcpp::List tree_draws_cpp(Eigen::Map<Eigen::MatrixXd> y, Rcpp::IntegerVector binary,
 Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge,
 Rcpp::NumericVector depth, int warm, int keep, int thin, Rcpp::IntegerVector save,
 double lambda, int refresh_every = 0) {
  int n=y.rows(), k=y.cols(), N=child.size()+1, p=k+1;
  if(n<2 || k<2 || N<=n || parent.size()!=N-1 || edge.size()!=N-1 ||
     depth.size()!=n || binary.size()!=k || warm<0 || keep<1 || thin<1 ||
     !(lambda>0 && lambda<1)) Rcpp::stop("Invalid chain input");
  std::vector<int> active(n), par(N,-1);
  par[n]=n;
  for(int e=0;e<N-1;e++){
    int a=parent[e]-1,b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || par[a]<0 || par[b]>=0 || !(edge[e]>0))
      Rcpp::stop("Invalid tree traversal");
    par[b]=a;
  }
  int na=0;
  MatrixXd Z=MatrixXd::Zero(n,k), stats(N,p), state(N,k);
  for(int i=0;i<n;i++){
    if(!(depth[i]>0)) Rcpp::stop("Invalid tip depth");
    for(int j=0;j<k;j++) if(std::isfinite(y(i,j))) {
      active[i]=1;
      Z(i,j)=binary[j] ? (y(i,j)>0 ? 1 : -1) : y(i,j);
    }
    na+=active[i];
  }
  if(refresh_every<0 || (refresh_every>0 && (k!=2 || binary[0] || !binary[1])))
    Rcpp::stop("Refresh requires a continuous trait followed by a binary trait");
  std::vector<int> observed_continuous;
  if(refresh_every>0){
    observed_continuous.resize(n);
    bool has_missing=false;
    int n_observed=0;
    for(int i=0;i<n;i++){
      observed_continuous[i]=std::isfinite(y(i,0));
      n_observed+=observed_continuous[i];
      has_missing=has_missing || (active[i] && !observed_continuous[i]);
    }
    if(n_observed<2) Rcpp::stop("Refresh requires at least two observed continuous values");
    if(!has_missing) refresh_every=0;
  }
  const double nu=k+2;
  MatrixXd prior=MatrixXd::Identity(k,k), G(p,p), S(k,k), Q(k,k);
  VectorXd beta(k), prec(N), t(N), z(k);
  auto normals=[&](){for(int j=0;j<k;j++) z[j]=R::rnorm(0,1);};
  // Collapsed log posterior on logit(lambda), uniform prior on lambda.
  auto prune=[&](double l){
    stats.setZero(); prec.setZero(); G.setZero();
    double ld=0;
    for(int e=N-2;e>=0;e--){
      int a=parent[e]-1,b=child[e]-1;
      double d=b<n ? depth[b] : 0;
      t[b]=l*edge[e]+(1-l)*d*d;
      double v=t[b];
      if(b<n){
        if(!active[b]) continue;
        stats(b,0)=d;
        stats.row(b).tail(k)=d*Z.row(b);
        ld+=std::log(v)-2*std::log(d);
        prec[b]=1/v;
        G.noalias()+=prec[b]*stats.row(b).transpose()*stats.row(b);
        stats.row(b)*=prec[b];
      }else{
        if(prec[b]==0) continue;
        double w=1/(1+v*prec[b]);
        ld-=std::log(w);
        G.noalias()-=(v*w)*stats.row(b).transpose()*stats.row(b);
        stats.row(b)*=w; prec[b]*=w;
      }
      stats.row(a)+=stats.row(b); prec[a]+=prec[b];
    }
    if(!(G(0,0)>0)) Rcpp::stop("No information for intercept");
    beta=G.col(0).tail(k)/G(0,0);
    S=prior+G.bottomRightCorner(k,k)-G(0,0)*beta*beta.transpose();
    Eigen::LLT<MatrixXd> ch(S);
    if(ch.info()!=Eigen::Success) Rcpp::stop("Invalid posterior scale");
    return -.5*k*(ld+std::log(G(0,0)))-(nu+na-1)*ch.matrixLLT().diagonal().array().log().sum()+std::log(l*(1-l));
  };
  MatrixXd trace(keep,1+k+k*(k+1)/2);
  Rcpp::List draws(save.size());
  int next=0,accepted=0;
  double step=.25;
  for(int iter=0;iter<warm+thin*keep;iter++){
    if(iter%8==0) Rcpp::checkUserInterrupt();
    double old=prune(lambda);
    double prop=1/(1+std::exp(-(std::log(lambda/(1-lambda))+step*R::rnorm(0,1))));
    bool accept=prop>0 && prop<1 && std::log(R::runif(0,1))<prune(prop)-old;
    if(accept) lambda=prop; else prune(lambda);
    if(iter<warm) step=std::min(4.,std::max(.0001,step*std::exp(((accept?1.:0.)-.4)/std::sqrt(iter+1.))));
    else accepted+=accept;
    // Bartlett draw from inverse Wishart, then conditional intercept.
    MatrixXd B=MatrixXd::Zero(k,k);
    for(int j=0;j<k;j++){
      B(j,j)=std::sqrt(R::rchisq(nu+na-1-j));
      for(int h=0;h<j;h++) B(j,h)=R::rnorm(0,1);
    }
    MatrixXd L=S.llt().matrixL();
    MatrixXd A=B.triangularView<Eigen::Lower>().solve(L.transpose()).transpose();
    MatrixXd Sigma=A*A.transpose();
    normals(); beta+=A*z/std::sqrt(G(0,0));
    Q=Sigma.llt().solve(prior);
    // Refresh unidentified binary scales under the IW prior and flat
    // intercept prior, preserving signed liabilities and correlations.
    for(int j=0;j<k;j++) if(binary[j]){
      double r=std::sqrt(Q(j,j)/R::rchisq(nu-1));
      beta[j]*=r; Z.col(j)*=r; stats.col(j+1)*=r;
      A.row(j)*=r; Sigma.row(j)*=r; Sigma.col(j)*=r;
      Q.row(j)/=r; Q.col(j)/=r;
    }
    int row=(iter-warm)/thin;
    bool record=iter>=warm && (iter-warm+1)%thin==0;
    bool output=record && next<save.size() && save[next]==row+1;
    state.row(n).setZero();
    for(int e=0;e<N-1;e++){
      int a=parent[e]-1,b=child[e]-1;
      if(b>=n){
        if(!output && prec[b]==0) continue;
        double w=std::max(0.,1-t[b]*prec[b]);
        normals();
        state.row(b)=w*state.row(a)+t[b]*(stats.row(b).tail(k)-stats(b,0)*beta.transpose())+
                     std::sqrt(t[b]*w)*(A*z).transpose();
      }else if(active[b] || output){
        VectorXd mean=beta+state.row(a).transpose()/depth[b];
        double sd=std::sqrt(t[b])/depth[b];
        if(!active[b]){
          normals(); Z.row(b)=(mean+sd*A*z).transpose();
        }else for(int j=0;j<k;j++){
          bool obs=std::isfinite(y(b,j));
          if(obs && !binary[j]) continue;
          double m=Z(b,j)-Q.row(j).dot(Z.row(b).transpose()-mean)/Q(j,j);
          double s=sd/std::sqrt(Q(j,j));
          double sign=y(b,j)>0 ? 1 : -1;
          Z(b,j)=m+s*(obs ? sign*lower_normal(-sign*m/s) : R::rnorm(0,1));
        }
      }
    }
    if(record){
      int col=0; trace(row,col++)=lambda;
      for(int j=0;j<k;j++) trace(row,col++)=beta[j]/(binary[j]?std::sqrt(Sigma(j,j)):1);
      for(int j=0;j<k;j++) for(int h=0;h<=j;h++)
        trace(row,col++)=j==h ? Sigma(j,j) : Sigma(j,h)/std::sqrt(Sigma(j,j)*Sigma(h,h));
      if(output) draws[next++]=Rcpp::wrap(Z);
    }
    if(refresh_every>0 && iter%refresh_every==0)
      refresh_continuous(Z,observed_continuous,active,t,parent,child,depth,nu,stats,prec);
  }
  if(next!=save.size() || !trace.allFinite()) Rcpp::stop("Invalid posterior draws");
  return Rcpp::List::create(Rcpp::_["trace"]=trace,Rcpp::_["draws"]=draws,
    Rcpp::_["acceptance"]=double(accepted)/(keep*thin));
}
