/* A galaxy's calm charge at rest on the law; each charge breaks after a random time (rate lam); broken charge has no push and starts from rest but for a sideways motion s x round speed.
   Units: G = a0 = M_ordinary = 1, so length r_M = sqrt(G M/a0), time sqrt(r_M/a0). Stars: a rigid sphere, Prugniel-Simien for Sersic n, half-light radius x.
   usage: dhc1_halo x rout s lam T n N dt seed drag  -> prints  r  M_ord  M_law  M_cold(end, mean of last fifth) at 80 radii */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define D0 0.0741
#define EPS 0.003
#define NR 80
static double nS,xR,aP,bP,norm; static double tabr[4001],tabm[4001];
static double rho(double r){double u=r/xR; return pow(u,-aP)*exp(-bP*pow(u,1/nS));}
static void mk(void){ aP=1-0.6097/nS+0.05463/nS/nS; bP=2*nS-1./3+0.009876/nS; double s=0,lo=log(1e-5*xR),hi=log(300*xR); tabr[0]=exp(lo); double p=rho(tabr[0])*pow(tabr[0],3); s=p/(3-aP); tabm[0]=s; for(int i=1;i<=4000;i++){tabr[i]=exp(lo+(hi-lo)*i/4000.); double q=rho(tabr[i])*pow(tabr[i],3); s+=(p+q)/2*(hi-lo)/4000.; p=q; tabm[i]=s;} for(int i=0;i<=4000;i++)tabm[i]/=s; }
static double Mb(double r){ double t=(log(r)-log(tabr[0]))/(log(tabr[4000])-log(tabr[0]))*4000; if(t<=0)return tabm[0]*pow(r/tabr[0],3-aP); if(t>=4000)return 1; int i=(int)t; t-=i; return tabm[i]*(1-t)+tabm[i+1]*t; }
static double Dof(double E){ double a=E/(1+E); return (a>D0?a:D0)+EPS*E; }
static double Eof(double D){ if(D<=D0)return 0; double E1=D0/(1-D0); if(D<=D0+EPS*E1) return (D-D0)/EPS; double b=1+EPS-D; return (-b+sqrt(b*b+4*EPS*D))/(2*EPS); }
static double Dlaw(double gN){ double lo=0,hi=gN+2+EPS*gN*2; for(int i=0;i<200;i++){double E=(lo+hi)/2; if(E-Dof(E)-gN>0)hi=E; else lo=E;} double E=(lo+hi)/2; return E-gN; }
static double Mc(double r){ return Dlaw(Mb(r)/(r*r))*r*r; }
typedef struct{double x,y,u,v,tb,r; int f;} P;
static double rnd(void){return (random()+0.5)/2147483648.;}
int main(int c,char**a){ xR=atof(a[1]); double rout=atof(a[2]),s=atof(a[3]),lam=atof(a[4]),T=atof(a[5]); nS=atof(a[6]); int N=atoi(a[7]); double dt=atof(a[8]); srandom(atoi(a[9])); double nu=atof(a[10]); mk();
  /* edge of the push */ double R=1; while(Dlaw(Mb(R)/(R*R))>D0*1.0001+EPS*0.081 && R<60) R*=1.002; if(rout>R)rout=R; double Mt=Mc(rout),m=Mt/N; P*p=malloc(N*sizeof(P)); double lo,hi;
  for(int i=0;i<N;i++){ double q=(i+.5)*m; lo=1e-5;hi=rout; for(int k=0;k<60;k++){double r=sqrt(lo*hi); if(Mc(r)>q)hi=r; else lo=r;} p[i].x=sqrt(lo*hi);p[i].y=0;p[i].u=p[i].v=0;p[i].f=0;p[i].tb=lam>0?-log(rnd())/lam:1e9;p[i].r=p[i].x;}
  double rr[NR],ac[NR]={0}; int nac=0; for(int k=0;k<NR;k++)rr[k]=0.01*pow(rout*2/0.01,k/(NR-1.)); double e2=0.005*0.005; long ns=(long)(T/dt+.5); int first=1; double nbk=0;
  for(long st=0;st<=ns;st++){ double t=st*dt;
    if(st) for(int i=0;i<N;i++){p[i].x+=p[i].u*dt;p[i].y+=p[i].v*dt;p[i].r=sqrt(p[i].x*p[i].x+p[i].y*p[i].y);}
    for(int i=1;i<N;i++){P q=p[i];int j=i-1;while(j>=0&&p[j].r>q.r){p[j+1]=p[j];j--;}p[j+1]=q;}
    double mc=0; for(int i=0;i<N;i++){ double r=p[i].r+1e-9, M=Mb(r)+(i+.5)*m, g=-M*r/pow(r*r+e2,1.5); double h=0,rl=0;
      if(!p[i].f){ mc+=m/2; h=Eof(mc/(r*r)); int j0=i>20?i-20:0,j1=i<N-21?i+20:N-1,k=0; for(int j=j0;j<=j1;j++)k+=!p[j].f; double r0=p[j0].r,r1=p[j1].r; rl=k*m/(4.18879*(r1*r1*r1-r0*r0*r0)+1e-12); mc+=m/2; }
      double ax=(g+h)*p[i].x/r, ay=(g+h)*p[i].y/r, w=(st==0||st==ns)?.5:1; double d=exp(-nu*rl*dt*w); p[i].u=(p[i].u+ax*dt*w)*(p[i].f?1:d); p[i].v=(p[i].v+ay*dt*w)*(p[i].f?1:d);
      if(!p[i].f&&t>=p[i].tb){p[i].f=1;nbk++; double vc=sqrt(M/r)*s; p[i].u+=-p[i].y/r*vc; p[i].v+=p[i].x/r*vc;} }
    if(first&&t>=.8*T||(!first&&(long)(st%200)==0)){first=0; nac++; int i=0; for(int k=0;k<NR;k++){while(i<N&&p[i].r<rr[k])i++; ac[k]+=i*m;}} }
  printf("# R %.3f rout %.3f Mcold %.3f broken %.3f\n",R,rout,Mt,nbk/N); for(int k=0;k<NR;k++)printf("%.5f %.5f %.5f %.5f\n",rr[k],Mb(rr[k]),rr[k]<rout?Mc(rr[k]):Mt,ac[k]/nac); 
  double r=xR; double z=0; for(int k=0;k<NR-1;k++)if(rr[k]<=r&&rr[k+1]>r){double w=log(r/rr[k])/log(rr[k+1]/rr[k]); z=(ac[k]+(ac[k+1]-ac[k])*w)/nac;} printf("# at Re: ordinary %.4f law %.4f after %.4f  dlogM %.4f\n",Mb(r),Mc(r),z,log10((Mb(r)+z)/(Mb(r)+Mc(r)))); return 0;}
