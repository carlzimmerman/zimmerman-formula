// round shells of held charge: gravity of ordinary matter (Hernquist) and of the held charge, the push D x/(1-x), x=min(D/a0,.97), D = G Q(<r)/r^2, turning, friction towards the local mean
// units kpc, km/s, 1e10 Msun, time kpc/(km/s)
#include <math.h>
#include <stdlib.h>
#define G 43007.1
typedef struct {double r,v,l,q;} S;
static double cap=.97,eps2=.02*.02;
static void sorti(S*s,int n){for(int i=1;i<n;i++){S t=s[i];int j=i-1;while(j>=0&&s[j].r>t.r){s[j+1]=s[j];j--;}s[j+1]=t;}}
static long ncap,ntot;
static double acc(double r,double Q,double M,double a,double a0,double cut){double r2=r*r+eps2,D=G*Q/r2,x=D/a0; ntot++; if(x>cap){x=cap;ncap++;} return -G*M/((r+a)*(r+a))-D+cut*(D+0*x)+cut*a0*x*x/(1-x)-(cut-1)*0;}
// with cut=1 the push cancels the held pull exactly and adds D x/(1-x) (x capped); cut<1 weakens the whole push D/(1-x)
// out: per sample g at the nr radii; loss = energy taken by friction (sum q dv^2)
int run(int n,double*r,double*v,double*l,double*q,double M,double a,double a0,double alpha,int K,double h,long steps,long every,int nr,const double*rr,double*out,double*loss,double*capfrac,double cut,int radial_only){
  S*s=malloc(n*sizeof(S)); double*A=malloc(8*(n+1)),*cq=malloc(8*(n+1)),*cp=malloc(8*(n+1)),*g=malloc(8*n),*V=malloc(8*n); ncap=ntot=0; *loss=0; long m=0;
  for(int i=0;i<n;i++){s[i].r=r[i];s[i].v=v[i];s[i].l=l[i];s[i].q=q[i];} sorti(s,n);
  for(long t=0;t<=steps;t++){
    cq[0]=0;for(int i=0;i<n;i++)cq[i+1]=cq[i]+s[i].q;
    if(t%every==0){for(int k=0;k<nr;k++){int lo=0,hi=n;while(lo<hi){int c=(lo+hi)/2;if(s[c].r<rr[k])lo=c+1;else hi=c;} double x=rr[k],mb=M*x*x/((x+a)*(x+a));out[m*nr+k]=G*(mb+cq[lo])/(x*x);} m++;}
    if(t==steps)break;
    // half step of friction, then kick-drift-kick, then half step of friction
    for(int half=0;half<2;half++){
      if(half==1){
        for(int i=0;i<n;i++)s[i].v+=.5*h*acc(s[i].r,cq[i]+.5*s[i].q,M,a,a0,cut);
        for(int i=0;i<n;i++){ // drift in the plane of the shell: exact straight line for r, v, with turning l
          double x=s[i].r+h*s[i].v,y=h*s[i].l/s[i].r,rn=sqrt(x*x+y*y)+1e-12; double vx=s[i].v,vy=s[i].l/s[i].r; s[i].v=(x*vx+y*vy)/rn; s[i].r=rn; }
        sorti(s,n); cq[0]=0;for(int i=0;i<n;i++)cq[i+1]=cq[i]+s[i].q;
        for(int i=0;i<n;i++)s[i].v+=.5*h*acc(s[i].r,cq[i]+.5*s[i].q,M,a,a0,cut);
      }
      if(alpha>0){cp[0]=0;for(int i=0;i<n;i++)cp[i+1]=cp[i]+s[i].q*s[i].v;
        for(int i=0;i<n;i++){int lo=i-K<0?0:i-K,hi=i+K>=n?n-1:i+K; double Q=cq[hi+1]-cq[lo]-.5*(s[lo].q+s[hi].q),a3=s[lo].r,b3=s[hi].r; if(lo==0){Q+=.5*s[lo].q;a3=0;} g[i]=alpha*sqrt(3*G*fabs(Q)/fmax(b3*b3*b3-a3*a3*a3,1e-9*b3*b3*b3+1e-12)); V[i]=(cp[hi+1]-cp[lo])/(cq[hi+1]-cq[lo]);}
        for(int i=0;i<n;i++){double f=exp(-.5*h*g[i]),w=V[i]+(s[i].v-V[i])*f,vt=s[i].l/s[i].r; *loss+=.5*s[i].q*(s[i].v*s[i].v-w*w); s[i].v=w; if(!radial_only){*loss+=.5*s[i].q*vt*vt*(1-f*f); s[i].l*=f;}}}
    }
  }
  for(int i=0;i<n;i++){r[i]=s[i].r;v[i]=s[i].v;l[i]=s[i].l;q[i]=s[i].q;} *capfrac=(double)ncap/ntot; free(s);free(A);free(cq);free(cp);free(g);free(V); return (int)m;}
