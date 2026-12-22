/* h at the origin = average over directions, integral over ln r, of F - 3 n (n.F), F = W(|g|/a0) g. */
#include <math.h>
#define NT 2048
void pull(int ns,const double*x,const double*y,const double*z,const double*gm,const double*eps2,const double*iL,
  const double*ktab,double umax,int screen,double a0,int nsh,const double*r,const double*wr,int nd,const double*dirs,
  const double*wd,const double*rot,double*h,double*prof){
  h[0]=h[1]=h[2]=0; double iu=(NT-1)/umax;
  for(int s=0;s<nsh;s++){ const double*Q=rot+9*s; double a[3]={0,0,0};
    for(int d=0;d<nd;d++){ const double*u=dirs+3*d;
      double n0=Q[0]*u[0]+Q[1]*u[1]+Q[2]*u[2],n1=Q[3]*u[0]+Q[4]*u[1]+Q[5]*u[2],n2=Q[6]*u[0]+Q[7]*u[1]+Q[8]*u[2];
      double px=r[s]*n0,py=r[s]*n1,pz=r[s]*n2,g0=0,g1=0,g2=0;
      for(int j=0;j<ns;j++){ double dx=x[j]-px,dy=y[j]-py,dz=z[j]-pz; double q=dx*dx+dy*dy+dz*dz+eps2[j]; double rr=sqrt(q); double f=gm[j]/(q*rr);
        if(screen){ double t=rr*iL[j]*iu; if(t>=NT-1.001) continue; int i=(int)t; t-=i; f*=ktab[i]*(1-t)+ktab[i+1]*t; }
        g0+=f*dx; g1+=f*dy; g2+=f*dz; }
      double g=sqrt(g0*g0+g1*g1+g2*g2); if(g<=0) continue; double w=(sqrt(.25+a0/g)-.5)*wd[d];
      double nf=3*(n0*g0+n1*g1+n2*g2); a[0]+=w*(g0-nf*n0); a[1]+=w*(g1-nf*n1); a[2]+=w*(g2-nf*n2); }
    for(int c=0;c<3;c++){ h[c]+=wr[s]*a[c]; if(prof) prof[3*s+c]=wr[s]*a[c]; } } }
