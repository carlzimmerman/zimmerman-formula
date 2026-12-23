/* OPR7B: the place switch, its halos and rotation curves. Lengths x = mu r, S = mu|Xi|/a0, u = |grad Xi|/a0, m = G M mu^2/a0.
   s(u) = theta min[u/(1+u), J'(u1) - J'(u)] below u1, J' = u^2/(1+u); theta A(u1) = S^2/2 with A(a) = a - ln(1+a) - a^2/(2(1+a)^2).
   Outside a halo the field is found by shooting OUTWARD from the edge: too large an edge value makes the flux end first, too small the depth. */
#include <math.h>
#include <stdlib.h>
static double A(double a){ if(a<3e-3) return a*a*a*(2./3-a*(1.25-a*(1.8-a*(7./3)))); double b=a/(1+a); return a-log1p(a)-0.5*b*b; }
static double u1newton(double c){ double a=c<0.05?cbrt(1.5*c):c+1; for(int i=0;i<60;i++){ double f=A(a), d=a/(1+a)-a/((1+a)*(1+a)*(1+a)); double st=(f-c)/(d*a); if(st>0.7) st=0.7; if(st<-1) st=-1; a*=exp(-st); if(fabs(st)<1e-14) break; } return a; }
/* table of ln u1 against ln c, c = S^2/(2 th), step 0.002, checked against Newton in b7_check.py */
#define T0 (-60.)
#define TN 45001
static double TB[TN]; static int TR=0;
static void mk(void){ for(int i=0;i<TN;i++) TB[i]=log(u1newton(exp(T0+0.002*i))); TR=1; }
double u1of(double S,double th){ if(S<1e-150) return 0; double c=S*S/(2*th), y=(log(c)-T0)*500; if(!TR) mk(); if(y<0) return cbrt(1.5*c); if(y>TN-2) return u1newton(c); int i=(int)y; double w=y-i; return exp(TB[i]+w*(TB[i+1]-TB[i])); }
double u1exact(double S,double th){ return u1newton(S*S/(2*th)); }
double lawu(double n){ return 0.5*n+sqrt(0.25*n*n+n); }
/* pull and W (= eta_S/S) from the flux F = u - H_u */
static double pull(double F,double S,double th,double*W){ double a=u1of(S,th), v=a*a/(1+a), u; if(F<=0){*W=1; return 0;} if(F>0.9999999) F=0.9999999;
  u = F<1-th ? F/(1-th-F) : 1e300; if(u<=v){*W=1; return u;} double c=F+th*v, b=1-c; double r=sqrt(b*b+4*th*c); u = b>0 ? 2*c/(r+b) : (r-b)/(2*th); if(u<=a){ *W=(a-u)*(1+a)/a; if(*W>1) *W=1; return u; } *W=0; return F/(1-F); }
/* pull and W from the held value n = H_u */
static double held(double n,double S,double th,double*W){ double a=u1of(S,th), v=a*a/(1+a), u; if(n>=v){*W=0; return lawu(n);} double b=(n-th*v)/(1-th); if(b>0){ u=lawu(b); if(u>=v){ *W=(a-u)*(1+a)/a; return u; } } *W=1; b=n-th; double r=sqrt(b*b+4*n); return b>0? 0.5*(b+r) : 2*n/(r-b); }
double pull_c(double F,double S,double th){double w; return pull(F,S,th,&w);} double held_c(double n,double S,double th){double w; return held(n,S,th,&w);}
double W_c(double u,double S,double th){ double a=u1of(S,th), v=a*a/(1+a); return u<=v?1:(u>=a?0:(a-u)*(1+a)/a); }
double Hu_c(double u,double S,double th){ double a=u1of(S,th), v=a*a/(1+a); return u*u/(1+u)+(u>=a?0:th*fmin(u/(1+u),v-u*u/(1+u))); }
static double H_=0.02;
void setstep(double h){H_=h;}
/* one outward shot; +1: edge value too large, -1: too small. If out != NULL stores x,S,u,P */
static int shot(double R,double q,double th,double S,double*out,int nmax,int*n){ double x=R,P=q,W,S0=S; int k=0; for(int it=0;it<200000;it++){ double u=pull(P/(x*x),S,th,&W); if(out&&k<nmax){ out[4*k]=x; out[4*k+1]=S; out[4*k+2]=u; out[4*k+3]=P; k++; } double h = x<1? x*H_ : H_;
    double a1=-u,b1=-x*x*S*W, y=x+h/2,s=S+h/2*a1,p=P+h/2*b1; if(s<=0){if(n)*n=k; return -1;} if(p<=0){if(n)*n=k; return 1;} u=pull(p/(y*y),s,th,&W); double a2=-u,b2=-y*y*s*W; s=S+h/2*a2;p=P+h/2*b2; if(s<=0){if(n)*n=k; return -1;} if(p<=0){if(n)*n=k; return 1;} u=pull(p/(y*y),s,th,&W); double a3=-u,b3=-y*y*s*W; y=x+h; s=S+h*a3;p=P+h*b3; if(s<=0){if(n)*n=k; return -1;} if(p<=0){if(n)*n=k; return 1;} u=pull(p/(y*y),s,th,&W); double a4=-u,b4=-y*y*s*W;
    S+=h/6*(a1+2*a2+2*a3+a4); P+=h/6*(b1+2*b2+2*b3+b4); x=y; if(S<=0){if(n)*n=k; return -1;} if(P<=0){if(n)*n=k; return 1;} if(S<1e-9*S0){ if(n)*n=k; return 0; } } if(n)*n=k; return 0; }
double SRof(double R,double q,double th){ if(q/(R*R)>0.99999) return NAN; double g=q/(R*(1+R)), lo=log(0.8*g), hi=log(1.6*g); while(shot(R,q,th,exp(lo),0,0,0)>=0){hi=lo; lo-=0.5; if(lo<-600) return NAN;} while(shot(R,q,th,exp(hi),0,0,0)<=0){lo=hi; hi+=0.5; if(hi>60) return NAN;} for(int i=0;i<60&&hi-lo>1e-10;i++){ double c=0.5*(lo+hi); if(shot(R,q,th,exp(c),0,0,0)>0) hi=c; else lo=c; } return exp(0.5*(lo+hi)); }
/* map (R, charge) -> depth at the edge. Every outward solution is one for all radii it crosses, so 420 of them cover the plane. */
#define NQ 420
#define NX 560
#define LX0 (-9.6)
#define DLX 0.02
static double MP[NQ][NX], MS_[NQ][NX]; static double MTH=-1;
void build(double th){ static double o[4*20000]; for(int j=0;j<NQ;j++){ double q=exp(-27.+31.*j/(NQ-1)), R=1.01*sqrt(q)>exp(LX0)?1.01*sqrt(q):exp(LX0); double SR=SRof(R,q,th); int n=0; if(SR>0) shot(R,q,th,SR,o,20000,&n); int k=0; for(int i=0;i<NX;i++){ double x=exp(LX0+DLX*i); MP[j][i]=NAN; if(!(SR>0)||x<R*(1-1e-12)||x>6.5) continue; while(k+2<n&&o[4*(k+1)]<x) k++; if(k+1>=n) continue; double w=(log(x)-log(o[4*k]))/(log(o[4*k+4])-log(o[4*k])); MP[j][i]=log(o[4*k+3])+w*(log(o[4*k+7])-log(o[4*k+3])); MS_[j][i]=log(o[4*k+1])+w*(log(o[4*k+5])-log(o[4*k+1])); } } MTH=th; }
static double col(int i,double lp){ int lo=0,hi=NQ-1; while(hi>0&&isnan(MP[hi][i])) hi--; if(hi<1||lp>MP[hi][i]||lp<MP[0][i]) return NAN; while(hi-lo>1){int c=(lo+hi)/2; if(MP[c][i]>lp) hi=c; else lo=c;} double w=(lp-MP[lo][i])/(MP[hi][i]-MP[lo][i]); return MS_[lo][i]+w*(MS_[hi][i]-MS_[lo][i]); }
double SRt(double R,double q,double th){ if(q/(R*R)>0.99999) return NAN; if(MTH!=th) build(th); double y=(log(R)-LX0)/DLX; int i=(int)y; if(y<0||i>NX-2) return SRof(R,q,th); double w=y-i, a=col(i,log(q)), b=col(i+1,log(q)); if(isnan(a)||isnan(b)) return SRof(R,q,th); return exp(a+w*(b-a)); }
int profile(double R,double q,double th,double SR,double*out,int nmax){ int n; shot(R,q,th,SR,out,nmax,&n); return n; }
/* smallest ln(u/u1) inside R for a point body on the law */
double inner(double m,double R,double SR,double th,double*at){ int N=500; double r=R,S=SR,best=1e300; double f=pow(2e-4,1./N); for(int i=0;i<=N;i++){ double u=lawu(m/(r*r)), v=log(u/u1of(S,th)); if(v<best){best=v;*at=r/R;} double r2=r*f, rm=sqrt(r*r2); S+=lawu(m/(rm*rm))*(r-r2); r=r2; } return best; }
static double hR(double m,double R,double th){ double u=lawu(m/(R*R)), q=m/u, at; double S=SRt(R,q,th); if(!(S>0)) return -1; return inner(m,R,S,th,&at); }
/* largest edge with the law everywhere inside; 0 if none */
double edge(double m,double th){ double hi=log(8.), lo=log(0.03*sqrt(m)); if(lo<log(1e-5)) lo=log(1e-5); int N=60; double p=hi; for(int i=1;i<=N;i++){ double c=hi+(lo-hi)*i/N; if(hR(m,exp(c),th)>=-1e-9){ double a=c,b=p; for(int k=0;k<40;k++){ double d=0.5*(a+b); if(hR(m,exp(d),th)>=-1e-9) a=d; else b=d; } return exp(a); } p=c; } return 0; }
/* rotation curve of a halo ended at the last radius: outward from the first radius. x[N], n[N] = baryon pull/a0. Returns pull in U; 1 ok */
static double run(int N,const double*x,const double*n,double th,double S0,double*U,double*SX,double*PX){ double S=S0,W,W0; double u=held(n[0],S,th,&W0); double C=0; for(int k=0;k<4;k++){ C=x[0]*x[0]*x[0]*S*W0/3; u=held(n[0]+C/(x[0]*x[0]),S,th,&W0); } for(int i=0;i<N-1;i++){ double a=x[i],b=x[i+1],h=b-a,c=0.5*(a+b); u=held(n[i]+C/(a*a),S,th,&W); if(U)U[i]=u; double s=S-h/2*u,k=C+h/2*a*a*S*W; if(s<=0) return -1; double v=held(0.5*(n[i]+n[i+1])+k/(c*c),s,th,&W); S-=h*v; C+=h*c*c*s*W; if(S<=0) return -1; } u=held(n[N-1]+C/(x[N-1]*x[N-1]),S,th,&W); if(U)U[N-1]=u; *SX=S; *PX=x[N-1]*x[N-1]*(u-n[N-1]-C/(x[N-1]*x[N-1])); return 1; }
static double Dv(int N,const double*x,const double*n,double th,double s0,int*val){ double SX,PX; *val=0; if(run(N,x,n,th,s0,0,&SX,&PX)<0) return -1; if(PX<=0) return 1; double g=SRt(x[N-1],PX,th); if(!(g>0)) return -1; *val=1; return log(SX/g); }
/* S0 at the first radius so that the depth at the edge is the one the outside field gives; bisection, then false position */
int curve(int N,const double*x,const double*n,double th,double*U,double*info){ double SX,PX,lo=-1,hi=0,fl=-1,fh=1; int vl=0,vh=0,v,k=0; for(int i=0;i<N-1;i++) hi+=0.5*(lawu(n[i])+lawu(n[i+1]))*(x[i+1]-x[i]); hi*=1.05;
  while((fh=Dv(N,x,n,th,hi,&vh))<=0){ lo=hi; fl=fh; vl=vh; hi*=1.4; if(++k>60) return 0; }
  if(lo<0){ lo=hi; k=0; double f; while((f=Dv(N,x,n,th,lo,&v))>0){ hi=lo; fh=f; vh=v; lo/=1.4; if(++k>80) return 0; } fl=f; vl=v; }
  for(int i=0;i<80&&hi/lo-1>1e-11;i++){ double c=(vl&&vh&&i%3)? lo+(hi-lo)*fl/(fl-fh) : 0.5*(lo+hi); double f=Dv(N,x,n,th,c,&v); if(f>0){hi=c;fh=f;vh=v;} else {lo=c;fl=f;vl=v;} if(v&&fabs(f)<1e-8){hi=c;break;} }
  run(N,x,n,th,hi,U,&SX,&PX); info[0]=hi; info[1]=SX; info[2]=PX; return 1; }

/* the largest edge with the meeting condition at R alone (used and marked where no halo keeps the law everywhere inside) */
double edge0(double m,double th){ double hi=log(8.), lo=log(0.03*sqrt(m)); int N=80; double p=hi; for(int i=1;i<=N;i++){ double c=hi+(lo-hi)*i/N, R=exp(c), u=lawu(m/(R*R)), S=SRt(R,m/u,th); int ok=S>0&&u>=u1of(S,th); if(ok){ double a=c,b=p; for(int k=0;k<40;k++){ double d=0.5*(a+b); R=exp(d); u=lawu(m/(R*R)); S=SRt(R,m/u,th); if(S>0&&u>=u1of(S,th)) a=d; else b=d; } return exp(a); } p=c; } return 0; }
