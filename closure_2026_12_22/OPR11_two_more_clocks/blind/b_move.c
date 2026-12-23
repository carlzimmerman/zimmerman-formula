/* OPR11 blind: relative motion of simulated pairs, kick drift kick with a step of its own for every pair. Units kpc, km/s, Gyr. */
#include <math.h>
#define G 4.30091727e-6
#define U 1.02271216
static double nn(double x){return log1p(x)-x/(1+x);}
static double menc(double M,double Rv,double d){double y=d/Rv;if(y>6)y=6;return M*nn(9*y)/nn(9);}
static double lf(double x,const double*c,int n,double dx){double u=x/dx;int i=(int)u;if(i>=n-1)return c[n-1];u-=i;return (1-u)*c[i]+u*c[i+1];}
/* p: M1 M2 Rv1 Rv2 b1 b2 h1 h2 Rsum ; mode 0 none, 1 push; held>0 fixes the share */
static double acc(double d,const double*p,double a0,double held,int on,const double*c,int n,double dx,double eps,double L){
 double m1=menc(p[0],p[2],d),m2=menc(p[1],p[3],d);if(m1<p[4])m1=p[4];if(m2<p[5])m2=p[5];double s=m1+m2;
 if(on){double Q1=m1-p[4],Q2=m2-p[5],q1=held,q2=held;if(held<=0){q1=d*sqrt(a0/(G*fmax(Q2,1e6)));if(p[6]<q1)q1=p[6];q2=d*sqrt(a0/(G*fmax(Q1,1e6)));if(p[7]<q2)q2=p[7];}
  double l=p[8]>0?lf(d/p[8],c,n,dx):0; if(p[8]<0)l=1; s-=l*(Q1*q2/(1+q2)+Q2*q1/(1+q1));}
 return -G*s/(d*d+eps*eps)/d+L;}
void move(int N,double*r,double*v,const double*p,double T,double ton,double a0,double held,int on,const double*c,int n,double dx,double eps,double L,double eta,double dtmax){
 for(int k=0;k<N;k++){double*x=r+3*k,*w=v+3*k;const double*q=p+9*k;double t=0;
  double d=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
  while(t<T-1e-12){int o=on&&t>=ton-1e-12;double a=acc(d,q,a0,held,o,c,n,dx,eps,L);double h=eta/sqrt(fabs(a)+1e-12)/U;double sp=sqrt(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);double h2=2*eta*sqrt(d*d+eps*eps)/(sp+1e-9)/U;if(h2<h)h=h2;if(h>dtmax)h=dtmax;if(on&&t<ton&&t+h>ton)h=ton-t+1e-13;if(t+h>T)h=T-t;
   double H=h*U;for(int i=0;i<3;i++)w[i]+=.5*H*a*x[i];for(int i=0;i<3;i++)x[i]+=H*w[i];d=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);t+=h;o=on&&t-h>=ton-1e-12;a=acc(d,q,a0,held,o,c,n,dx,eps,L);for(int i=0;i<3;i++)w[i]+=.5*H*a*x[i];}}
}
