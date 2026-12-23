/* OPR7B control: light bending by neighbours that carry ordinary (NFW, cut at R200) halos. As b7_pairs.c, but the point is moved to places drawn from the NFW mass profile; the baryons stay at the galaxy. out[lens*10+cell] in Msun/kpc^2. */
#include <math.h>
#include <stdint.h>
#define NT 8192
static uint64_t s0; static double U(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return (s0>>11)*(1.0/9007199254740992.0); }
static double mu(double x){ return x<1e-3?x*x*(0.5-2*x/3+0.75*x*x):log1p(x)-x/(1+x); }
static double T[NT+2],ds; static int have=0;
static void table(void){ if(have) return; ds=sqrt(mu(200.0))/NT; double x=0; for(int i=0;i<=NT+1;i++){ double m=ds*ds*i*(double)i; if(i){ x+=ds*1.4; for(int q=0;q<60;q++){ double f=mu(x)-m,g=x/((1+x)*(1+x)),n=x-f/g; if(n<=0) n=x/2; if(fabs(n-x)<1e-13*x){x=n;break;} x=n; } } T[i]=x; } have=1; }
double nfw_x(double m){ table(); double s=sqrt(m)/ds; int i=(int)s; if(i>NT) i=NT; return T[i]+(s-i)*(T[i+1]-T[i]); }
static void add(double*o,const double*r1,const double*r2,double D,double w){ for(int c=0;c<10;c++){ double A=r1[c],B=r2[c]; if(!(B>A)||D>=B) continue; o[c]+=w*(D<A?2*log(B/A):2*log(B/D)-1)/(B*B-A*A); } }
void nfwterm(long np,const int*li,const int*jn,const double*d,const double*r1,const double*r2,const double*RH,const double*MH,const double*RV,const double*C,const double*MB,const int*nd,uint64_t seed,double*out){ table(); s0=seed*2654435761u+88172645463325252ull; for(int i=0;i<20;i++) U();
  for(long p=0;p<np;p++){ int i=li[p],j=jn[p]; double*o=out+10*(long)i; add(o,r1+10*i,r2+10*i,d[p],MB[j]/M_PI); if(MH[j]<=0||d[p]>=RH[i]+RV[j]) continue; int n=nd[j]; double w=MH[j]/M_PI/n,mc=mu(C[j]);
    for(int q=0;q<n;q++){ double x=nfw_x(U()*mc)/C[j]*RV[j],c=2*U()-1,R=x*sqrt(1-c*c),f=2*M_PI*U(),a=d[p]+R*cos(f),b=R*sin(f); add(o,r1+10*i,r2+10*i,sqrt(a*a+b*b),w); } } }
