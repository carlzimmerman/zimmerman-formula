/* DFE1: log likelihood of one group. E0, E1: chance of the width seen at speed u, for the two nearest strengths of the gas's own motion (share h of the second);
   P0, P1: chance to be found; K[u'][u]: spread between galaxies; R[m][i]: chance of the axis ratio seen at tilt i, on a grid of flattenings. */
#include <math.h>
#include <stdlib.h>
double dfe(int N,int U,int I,const float*E0,const float*E1,const float*P0,const float*P1,double h,const float*K,int B,const double*u0,const double*lsi,double ug,double du,
           const double*w,const double*R,int M,const double*em,double f,double ep,const double*out,int det){
  double L=0; float*a=malloc(4*U),*c=malloc(4*U),*p=malloc(4*U),*d=malloc(4*U);
  for(int j=0;j<N;j++){ const float*e0=E0+(long)j*U,*e1=E1+(long)j*U; float g=h; for(int x=0;x<U;x++) a[x]=(1-g)*e0[x]+g*e1[x];
    if(det){ const float*q0=P0+(long)j*U,*q1=P1+(long)j*U; for(int x=0;x<U;x++) p[x]=(1-g)*q0[x]+g*q1[x]; }
    for(int x=0;x<U;x++){ int l=x-B<0?0:x-B, r=x+B>U-1?U-1:x+B; float s=0,t=0; const float*k=K+(long)x*U; for(int y=l;y<=r;y++) s+=a[y]*k[y]; c[x]=s; if(det){ for(int y=l;y<=r;y++) t+=p[y]*k[y]; d[x]=t; } }
    int m=(int)em[j]; if(m>M-2)m=M-2; double fm=em[j]-m; const double*r0=R+(long)m*I,*r1=r0+I; double A=0,S=0,T=0,Q=0,V=0;
    for(int i=0;i<I;i++){ double x=(u0[j]+lsi[i]-ug)/du; if(x<0)x=0; if(x>U-1.001)x=U-1.001; int k=(int)x; double t=x-k, l=c[k]*(1-t)+c[k+1]*t, pe=((1-fm)*r0[i]+fm*r1[i])*w[i]; A+=pe*l; S+=pe; T+=l; if(det){ double v=d[k]*(1-t)+d[k+1]*t; Q+=v*w[i]; V+=v; } }
    double n=f*A+(1-f)*S*T/I; if(det){ double D=f*Q+(1-f)*V/I; n/=D>1e-3?D:1e-3; } n=(1-ep)*n+ep*S*out[j]; L+=log(n>1e-300?n:1e-300); }
  free(a);free(c);free(p);free(d); return L; }
