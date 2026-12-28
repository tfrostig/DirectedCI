#include <Rcpp.h>
#include <array>
using namespace Rcpp;
struct CI {
  double l,u;
  bool open=false;
  CI reflect() const {return {-u,-l,open};}
  bool misses(double m) const {return m<l || m>u || (open && m==0);}
  bool sign(double m) const {return (m>0 && l>=0) || (m<0 && u<=0);}
  double minimum() const {return std::max(l,0.)+std::min(u,0.);}
};
using Trio=std::array<CI,3>;
struct Marginal {
  double z,s,b,d;
  Trio get(double y) const {
    double a=std::abs(y);
    CI standard{y-z,y+z};
    CI mp{a<s ? a-s : std::max(0.,a-b),a+s,a>=z && a<b};
    CI dp=standard;
    if(y<0) {
      mp=mp.reflect();
      if(y>=-d-z && y< -z) dp.u=std::min(0.,y+d);
    } else {
      if(y<s) dp.l=y-s;
      else if(y<z) {dp.l=0;dp.open=true;}
    }
    return {standard,mp,dp};
  }
};
struct Conditional {
  const double *x;
  int n;
  double zero;
  Conditional(NumericMatrix g,double z):x(g.begin()),n(g.ncol()),zero(z){}
  static double eval(const double* p,double h) {
    return p[0]+h*(p[1]+h*(p[2]+h*p[3]));
  }
  Trio get(double y) const {
    double a=std::abs(y);
    if(a>14) stop("Outside numerical grid");
    int lo=0,hi=n-1;
    while(hi-lo>1){
      int k=(hi+lo)/2;
      if(x[33*k]>a) hi=k; else lo=k;
    }
    if(x[33*hi]-x[33*lo]<4e-10 && a>(x[33*hi]+x[33*lo])/2) lo=hi;
    auto p=x+33*lo;
    double h=a-*p;
    CI standard{eval(p+1,h),eval(p+5,h)};
    CI mp{eval(p+9,h),eval(p+13,h)};
    mp.open=mp.l==0 && a>=zero;
    if(y<0) return {standard.reflect(),mp.reflect(),CI{eval(p+25,h),eval(p+29,h)}};
    CI dp{eval(p+17,h),eval(p+21,h)};
    dp.open=dp.l==0;
    return {standard,mp,dp};
  }
};
struct Sum {
  double s=0,q=0;
  void add(double x){s+=x;q+=x*x;}
  void write(NumericMatrix& m,int row,int col,int n) const {
    m(row,col)=n?s/n:NA_REAL;
    m(row,col+1)=n>1?sqrt(std::max(0.,q-s*s/n)/(n*(n-1.))):NA_REAL;
  }
};
struct Metrics {
  Sum v,fcr,len,weak,strict,minimum;
  double vr=0;
  void write(NumericMatrix& m,int row,const Sum& r,int n,int nr,int nm) const {
    double a=v.s/r.s;
    m(row,0)=a;
    m(row,1)=sqrt((v.q-2*a*vr+a*a*r.q)*n/(n-1.))/r.s;
    fcr.write(m,row,2,n);
    len.write(m,row,4,nr);
    weak.write(m,row,6,nm);
    strict.write(m,row,8,nm);
    minimum.write(m,row,10,nr);
    m(row,12)=v.s;
    m(row,13)=r.s;
    m(row,14)=nr;
    m(row,15)=nm;
  }
};
struct Rep {
  double v=0,len=0,w=0,s=0,minimum=0;
  void add(CI ci,double mu){
    v+=ci.misses(mu);
    len+=ci.u-ci.l;
    bool correct=ci.sign(mu);
    w+=correct;
    s+=correct && ci.misses(0);
    minimum+=ci.minimum();
  }
  void update(Metrics& m,int r,int a) const {
    m.v.add(v);
    m.vr+=v*r;
    m.fcr.add(v/r);
    m.len.add(len/r);
    m.minimum.add(minimum/r);
    if(a){m.weak.add(w/a);m.strict.add(s/a);}
  }
};
Marginal level(NumericMatrix z,int i){
  return {z(0,i),z(1,i),z(2,i),z(3,i)};
}
// [[Rcpp::export]]
NumericMatrix selection(int n,int p,int k,double mu,double rho,double ct,
                        NumericMatrix g,double zero,NumericMatrix z) {
  Conditional conditional(g,zero);
  std::vector<Marginal> by;
  for(int j=0;j<p;++j) by.push_back(level(z,j));
  double sd=std::sqrt(1-rho*rho),y[50];
  Metrics sums[6];
  Sum counts;
  int nr=0,nm=0;
  if(p>50 || z.ncol()!=p) stop("Invalid design");
  for(int i=0;i<n;++i){
    int r=0,a=0;
    double err=0;
    for(int j=0;j<p;++j){
      double e=R::rnorm(0,1);
      err=j?rho*err+sd*e:e;
      double t=err+(j<k?mu:0);
      if(std::abs(t)>ct){
        y[r++]=t;
        a+=(j<k && mu!=0);
      }
    }
    if(!r) continue;
    nr++;nm+=a>0;
    counts.add(r);
    Rep sample[6];
    for(int j=0;j<r;++j) {
      auto c=conditional.get(y[j]),b=by[r-1].get(y[j]);
      double m=j<a?mu:0;
      for(int h=0;h<3;++h){sample[h].add(c[h],m);sample[h+3].add(b[h],m);}
    }
    for(int j=0;j<6;++j) sample[j].update(sums[j],r,a);
  }
  NumericMatrix out(6,16);
  for(int j=0;j<6;++j) sums[j].write(out,j,counts,n,nr,nm);
  return out;
}
// [[Rcpp::export]]
NumericMatrix methods(int n,double mu,double ct,NumericMatrix g,double zero,NumericMatrix z) {
  Conditional conditional(g,zero);
  Marginal m=level(z,0);
  double left=R::pnorm(-ct-mu,0,1,true,false);
  double mass=left+R::pnorm(mu-ct,0,1,true,false);
  Metrics sums[6];
  Sum counts;
  for(int i=0;i<n;++i){
    double u=R::runif(0,1);
    double t=u*mass<=left?mu+R::qnorm(u*mass,0,1,true,false):
                          mu-R::qnorm((1-u)*mass,0,1,true,false);
    auto c=conditional.get(t),b=m.get(R::rnorm(mu,1));
    counts.add(1);
    for(int j=0;j<3;++j) {
      Rep sc,sb;
      sc.add(c[j],mu);sb.add(b[j],mu);
      sc.update(sums[j],1,mu!=0);sb.update(sums[j+3],1,mu!=0);
    }
  }
  NumericMatrix out(6,16);
  for(int j=0;j<6;++j) sums[j].write(out,j,counts,n,n,mu==0?0:n);
  return out;
}
