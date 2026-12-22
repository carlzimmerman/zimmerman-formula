/* NWT2 particle kernels: axisymmetric multipoles l <= 4 on a log-radial grid. See nwt2_flow.py. */
#include <math.h>
#define NL 5
static void legp(double mu, double *P, double *D){ double m2=mu*mu;
  P[0]=1;P[1]=mu;P[2]=1.5*m2-.5;P[3]=(2.5*m2-1.5)*mu;P[4]=(35*m2*m2-30*m2+3)/8; D[0]=0;D[1]=1;D[2]=3*mu;D[3]=7.5*m2-1.5;D[4]=(140*m2-60)*mu/8; }
/* mass multipoles, cloud in cell in ln r; returns the charge's pull on the galaxy along z (divided by G) */
double moments(int n,const double*R,const double*z,const double*m,double lr0,double dlr,int NR,double rcut,double soft,double*A,double*B){
  double az=0,P[NL],D[NL]; for(int i=0;i<NL*NR;i++)A[i]=B[i]=0;
  for(int i=0;i<n;i++){ double r=sqrt(R[i]*R[i]+z[i]*z[i]); if(r<1e-9)continue; double mu=z[i]/r,x=(log(r)-lr0)/dlr; int j=(int)floor(x);
    if(j>=NR-1)continue; double w=x-j; if(j<0){j=0;w=0;} legp(mu,P,D); double rl=1; int lm=r<rcut?NL:1;
    for(int l=0;l<lm;l++){ double a=m[i]*rl*P[l],b=m[i]/(rl*r)*P[l]; A[l*NR+j]+=a*(1-w);A[l*NR+j+1]+=a*w;B[l*NR+j]+=b*(1-w);B[l*NR+j+1]+=b*w; rl*=r; }
    if(r<rcut) az+=m[i]*mu/((r+soft)*(r+soft)); }
  return az; }
void push(int n,double*R,double*z,double*vR,double*vz,const double*Fr,const double*Ft,double lr0,double dlr,int NR,double dt,double az,const double*ge,double rref){
  double P[NL],D[NL]; for(int i=0;i<n;i++){ double r=sqrt(R[i]*R[i]+z[i]*z[i])+1e-12,mu=z[i]/r,s=R[i]/r,x=(log(r)-lr0)/dlr,sc=1; int j=(int)floor(x); double w=x-j;
    if(j<0){j=0;w=0;sc=exp(x*dlr);} if(j>NR-2){j=NR-2;w=1;} legp(mu,P,D); double fr=0,ft=0;
    for(int l=0;l<NL;l++){ fr+=((1-w)*Fr[l*NR+j]+w*Fr[l*NR+j+1])*P[l]; ft-=s*((1-w)*Ft[l*NR+j]+w*Ft[l*NR+j+1])*D[l]; }
    fr*=sc;ft*=sc; double e=ge[i]*(r<rref?r/rref:1); vR[i]+=dt*(fr*s+ft*mu); vz[i]+=dt*(fr*mu-ft*s-az+e); R[i]+=dt*vR[i]; z[i]+=dt*vz[i]; if(R[i]<0){R[i]=-R[i];vR[i]=-vR[i];} } }
