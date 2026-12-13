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

// Independent inverse Wishart priors on phylogenetic and residual covariance.
// [[Rcpp::export]]
Rcpp::List flexible_cpp(Eigen::Map<Eigen::MatrixXd> y, Rcpp::IntegerVector binary,
 Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge,
 Rcpp::NumericVector depth, int warm, int keep, int thin, Rcpp::IntegerVector save,
 double lambda) {
  int n=y.rows(), k=y.cols(), N=child.size()+1;
  if(n<2 || k<2 || N<=n || parent.size()!=N-1 || edge.size()!=N-1 ||
     depth.size()!=n || binary.size()!=k || warm<0 || keep<1 || thin<1 ||
     !(lambda>0 && lambda<1)) Rcpp::stop("Invalid chain input");
  std::vector<int> active(N), par(N,-1);
  par[n]=n;
  for(int e=0;e<N-1;e++){
    int a=parent[e]-1,b=child[e]-1;
    if(a<n || a>=N || b<0 || b>=N || par[a]<0 || par[b]>=0 || !(edge[e]>0))
      Rcpp::stop("Invalid tree traversal");
    par[b]=a;
  }
  int na=0;
  MatrixXd Z=MatrixXd::Zero(n,k), state(N,k),H(N,k),J(N,k),D(N,k),W(N,k),T(N,k);
  for(int i=0;i<n;i++){
    if(!(depth[i]>0)) Rcpp::stop("Invalid tip depth");
    for(int j=0;j<k;j++) if(std::isfinite(y(i,j))) {
      active[i]=1;
      Z(i,j)=binary[j] ? (y(i,j)>0 ? 1 : -1) : y(i,j);
    }
    na+=active[i];
  }
  int branches=0;
  for(int e=N-2;e>=0;e--) if(active[child[e]-1]) {
    active[parent[e]-1]=1; branches++;
  }
  const double nu=k+2;
  MatrixXd I=MatrixXd::Identity(k,k), P=lambda*I,E=(1-lambda)*I;
  VectorXd z(k),beta(k),u(k),v(k),phi(k);
  auto normals=[&](){for(int j=0;j<k;j++) z[j]=R::rnorm(0,1);};
  auto iw=[&](MatrixXd S,int df)->MatrixXd{
    MatrixXd B=MatrixXd::Zero(k,k);
    for(int j=0;j<k;j++){
      B(j,j)=std::sqrt(R::rchisq(df-j));
      for(int h=0;h<j;h++) B(j,h)=R::rnorm(0,1);
    }
    MatrixXd L=S.llt().matrixL();
    MatrixXd A=B.triangularView<Eigen::Lower>().solve(L.transpose()).transpose();
    return A*A.transpose();
  };
  MatrixXd trace(keep,k+k*(k+1)), S(k,k), F(k,k);
  Rcpp::List draws(save.size());
  int next=0;
  // Extra collapsed move on the two phylogenetic loadings. Integrate
  // ancestral states and intercepts. The logit Jacobian is for atanh(r).
  auto target=[&](const MatrixXd& M)->double{
    Eigen::GeneralizedSelfAdjointEigenSolver<MatrixXd> eig(M,E);
    if(eig.info()!=Eigen::Success) return R_NegInf;
    MatrixXd A=eig.eigenvectors();
    double ans=-.5*(nu+k+1)*std::log(M.determinant())-.25*M.inverse().trace()
       +std::log(1-M(0,1)*M(0,1)/(M(0,0)*M(1,1)));
    VectorXd h(N),d(N),j(N);
    for(int l=0;l<k;l++){
      double uu=0,vv=0,rr=0,ld=0;
      h.setZero(); d.setZero(); j.setZero();
      h.head(n).noalias()=Z*A.col(l);
      for(int e=N-2;e>=0;e--){
        int a=parent[e]-1,b=child[e]-1;
        if(!active[b]) continue;
        if(b<n){
          uu+=1; vv+=h[b]; rr+=h[b]*h[b];
          d[b]=1/depth[b]; j[b]=d[b]*d[b]; h[b]*=d[b];
        }
        double t=edge[e]*eig.eigenvalues()[l], w=1/(1+t*j[b]);
        ld-=std::log(w); uu-=t*w*d[b]*d[b]; vv-=t*w*d[b]*h[b]; rr-=t*w*h[b]*h[b];
        h[a]+=w*h[b]; d[a]+=w*d[b]; j[a]+=w*j[b];
      }
      ans-=.5*(ld+std::log(uu)+rr-vv*vv/uu);
    }
    return ans;
  };
  int accepted=0;
  for(int it=0;it<warm+thin*keep;it++) {
    if(it%8==0) Rcpp::checkUserInterrupt();
    if(k==2){
      MatrixXd prop=P;
      double r=std::sqrt(P(0,0)*P(1,1));
      prop(0,1)=prop(1,0)=r*std::tanh(std::atanh(P(0,1)/r)+R::rnorm(0,.32));
      if(std::log(R::runif(0,1))<target(prop)-target(P)){ P=prop; accepted++; }
    }
    int row=(it-warm)/thin;
    bool record=it>=warm && (it-warm+1)%thin==0;
    bool output=record && next<save.size() && save[next]==row+1;
    // Diagonalize both covariance components by congruence, then prune
    // k independent scalar processes, retaining GLS intercept information.
    Eigen::GeneralizedSelfAdjointEigenSolver<MatrixXd> eig(P,E);
    if(eig.info()!=Eigen::Success) Rcpp::stop("Covariance decomposition failed");
    phi=eig.eigenvalues();
    MatrixXd A=eig.eigenvectors(), At=A.transpose().inverse();
    H.setZero(); J.setZero(); D.setZero();
    H.topRows(n).noalias()=Z*A;
    u.setZero(); v.setZero();
    for(int e=N-2;e>=0;e--){
      int a=parent[e]-1,b=child[e]-1;
      if(!active[b] && !output) continue;
      if(!active[b]) H.row(b).setZero();
      for(int j=0;j<k;j++){
        double t=edge[e]*phi[j];
        if(b<n && active[b]){
          J(b,j)=1/(depth[b]*depth[b]); H(b,j)/=depth[b]; D(b,j)=1/depth[b];
          u[j]+=1; v[j]+=H(b,j)*depth[b];
        }
        double w=W(b,j)=1/(1+t*J(b,j));
        T(b,j)=std::sqrt(t*w);
        u[j]-=t*w*D(b,j)*D(b,j); v[j]-=t*w*D(b,j)*H(b,j);
        J(a,j)+=w*J(b,j); H(a,j)+=w*H(b,j); D(a,j)+=w*D(b,j);
      }
    }
    normals();
    beta=(v.array()/u.array()+z.array()/u.array().sqrt()).matrix();
    state.row(n).setZero();
    S=.5*I; F=.5*I;
    MatrixXd Q=E.llt().solve(I);
    VectorXd mean(k),delta(k),loc=At*beta;
    for(int e=0;e<N-1;e++){
      int a=parent[e]-1,b=child[e]-1;
      if(!active[b] && !output) continue;
      if(!active[b]) H.row(b).setZero();
      normals();
      for(int j=0;j<k;j++){
        double r=active[b] ? H(b,j)-D(b,j)*beta[j] : 0;
        state(b,j)=W(b,j)*(state(a,j)+edge[e]*phi[j]*r)+T(b,j)*z[j];
      }
      if(active[b]){
        delta.noalias()=At*(state.row(b)-state.row(a)).transpose();
        S.noalias()+=delta*delta.transpose()/edge[e];
      }
      if(b>=n) continue;
      mean=loc+At*state.row(b).transpose()/depth[b];
      if(!active[b]){
        normals(); Z.row(b)=(mean+At*z).transpose();
        continue;
      }
      for(int j=0;j<k;j++){
        bool obs=std::isfinite(y(b,j));
        if(obs && !binary[j]) continue;
        double m=Z(b,j)-Q.row(j).dot(Z.row(b).transpose()-mean)/Q(j,j);
        double s=1/std::sqrt(Q(j,j)), sign=y(b,j)>0 ? 1 : -1;
        Z(b,j)=m+s*(obs ? sign*lower_normal(-sign*m/s) : R::rnorm(0,1));
      }
      delta=Z.row(b).transpose()-mean;
      F.noalias()+=delta*delta.transpose();
    }
    P=iw(S,nu+branches); E=iw(F,nu+na);
    Q=P.llt().solve(I)+E.llt().solve(I);
    for(int j=0;j<k;j++) if(binary[j]){
      double r=std::sqrt(.5*Q(j,j)/R::rchisq(2*nu-1));
      loc[j]*=r; Z.col(j)*=r;
      P.row(j)*=r; P.col(j)*=r; E.row(j)*=r; E.col(j)*=r;
    }
    if(record){
      int col=0;
      for(int j=0;j<k;j++) trace(row,col++)=loc[j]/(binary[j]?std::sqrt(P(j,j)+E(j,j)):1);
      for(auto M:{&P,&E}) for(int j=0;j<k;j++) for(int h=0;h<=j;h++)
        trace(row,col++)=j==h ? (*M)(j,j) : (*M)(j,h)/std::sqrt((*M)(j,j)*(*M)(h,h));
      if(output) draws[next++]=Rcpp::wrap(Z);
    }
  }
  if(next!=save.size() || !trace.allFinite()) Rcpp::stop("Invalid posterior draws");
  return Rcpp::List::create(Rcpp::_["trace"]=trace,Rcpp::_["draws"]=draws,
    Rcpp::_["acceptance"]=double(accepted)/(warm+keep*thin));
}
