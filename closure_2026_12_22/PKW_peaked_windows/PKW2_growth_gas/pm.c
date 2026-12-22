// particle-mesh kernels: cloud-in-cell deposit and gather, the extra slope on a grid. Positions in cells, [0,n)
#include <math.h>
#include <stdint.h>
#define L3(i,j,k) (((int64_t)(i)*n+(j))*n+(k))
static inline int wr(int i,int n){return i>=n?i-n:(i<0?i+n:i);}
void deposit(const float*x,int64_t np,int n,float w,float*g){
  for(int64_t p=0;p<np;p++){float a=x[3*p],b=x[3*p+1],c=x[3*p+2];int i=(int)a,j=(int)b,k=(int)c;float u=a-i,v=b-j,t=c-k;i=wr(i,n);j=wr(j,n);k=wr(k,n);int I=wr(i+1,n),J=wr(j+1,n),K=wr(k+1,n);
    g[L3(i,j,k)]+=w*(1-u)*(1-v)*(1-t);g[L3(i,j,K)]+=w*(1-u)*(1-v)*t;g[L3(i,J,k)]+=w*(1-u)*v*(1-t);g[L3(i,J,K)]+=w*(1-u)*v*t;
    g[L3(I,j,k)]+=w*u*(1-v)*(1-t);g[L3(I,j,K)]+=w*u*(1-v)*t;g[L3(I,J,k)]+=w*u*v*(1-t);g[L3(I,J,K)]+=w*u*v*t;}}
void kick(const float*x,int64_t np,int n,const float*g,int d,float f,float*p_){
  for(int64_t p=0;p<np;p++){float a=x[3*p],b=x[3*p+1],c=x[3*p+2];int i=(int)a,j=(int)b,k=(int)c;float u=a-i,v=b-j,t=c-k;i=wr(i,n);j=wr(j,n);k=wr(k,n);int I=wr(i+1,n),J=wr(j+1,n),K=wr(k+1,n);
    p_[3*p+d]+=f*((1-u)*((1-v)*((1-t)*g[L3(i,j,k)]+t*g[L3(i,j,K)])+v*((1-t)*g[L3(i,J,k)]+t*g[L3(i,J,K)]))+u*((1-v)*((1-t)*g[L3(I,j,k)]+t*g[L3(I,j,K)])+v*((1-t)*g[L3(I,J,k)]+t*g[L3(I,J,K)])));}}
void drift(float*x,const float*p,int64_t n3,int n,float f){for(int64_t i=0;i<n3;i++){float y=x[i]+f*p[i];y-=n*floorf(y/n);if(y>=n)y-=n;x[i]=y;}}
// ---- the peaked law in one window. Table: S(L), S'(L) with e = exp(-L/2) S(L), L = ln u, uniform from l0, step dl, nt entries; below the table S is constant.
static inline void look(double L,double l0,double dl,int nt,const double*S,const double*S1,double*e,double*e1){
  double f=(L-l0)/dl,s,t;if(f<=0){s=S[0];t=0;}else{if(f>nt-1.001)f=nt-1.001;int i=(int)f;f-=i;s=(1-f)*S[i]+f*S[i+1];t=(1-f)*S1[i]+f*S1[i+1];}
  double E=exp(-L/2);*e=E*s;*e1=E*(t-s/2);}
// b: smoothed density (mean 1), p: its lump part -(s/3)Lap b. Out: b <- dW/db at fixed p, p <- dW/dp; W = b^2 e(u) c^m, u = cu b. mode 1: W = b^2. Returns the energy sum; on: cells with c > 0
double peak(float*b,float*p,int64_t n,double cu,int m,int mode,double sc,double l0,double dl,int nt,const double*S,const double*S1){double U=0;
  for(int64_t i=0;i<n;i++){double r=b[i],q=p[i];if(mode==1){U+=r*r;b[i]=2*r;p[i]=0;continue;}if(q<=0||r<=1e-12||q>1.3*r){b[i]=p[i]=0;continue;}   // c <= 1 for any positive matter; above 1.3 it is rounding noise in empty cells
    double c=q/r,e,e1;look(log(cu*r),l0,dl,nt,S,S1,&e,&e1);e*=sc;e1*=sc;double w1=c*c;if(m==4)w1*=c;double w=w1*c;U+=r*r*e*w;b[i]=r*((2-m)*e+e1)*w;p[i]=m*r*e*w1;}return U;}
// the stronger pull wins: V = Int_0^b max(x(b')-2K,0) db', x = b'(2e+e')c^m at fixed c. inv: ln u*(ln y), y = u(2e+e'), uniform from y0 step dy. K <- dV/dK
double peakJ(float*b,float*p,float*K,int64_t n,double cu,int m,double sc,double l0,double dl,int nt,const double*S,const double*S1,double y0,double dy,int ny,const double*inv,double ymax){double U=0;
  for(int64_t i=0;i<n;i++){double r=b[i],q=p[i],k=K[i];if(k<0)k=0;b[i]=p[i]=K[i]=0;if(q<=0||r<=1e-12||q>1.3*r)continue;double c=q/r,e,e1;look(log(cu*r),l0,dl,nt,S,S1,&e,&e1);e*=sc;e1*=sc;
    double w1=c*c;if(m==4)w1*=c;double w=w1*c,x=r*(2*e+e1)*w;if(x<=2*k)continue;double bs=0,es=0;
    if(k>0){double ly=log(2*k*cu/(w*sc)),f=(ly-y0)/dy,Ls;if(ly>=ymax)continue;if(f<0)Ls=inv[0]+2*(ly-y0);else{if(f>ny-1.001)f=ny-1.001;int j=(int)f;f-=j;Ls=(1-f)*inv[j]+f*inv[j+1];}bs=exp(Ls)/cu;double d;look(Ls,l0,dl,nt,S,S1,&es,&d);es*=sc;if(bs>=r)continue;}
    double I=r*r*e-bs*bs*es,Vc=m*w1*I,Vb=x-2*k;U+=I*w-2*k*(r-bs);b[i]=Vb-c/r*Vc;p[i]=Vc/r;K[i]=-2*(r-bs);}return U;}
void clipd(const float*g,int64_t n,float c,float*o){for(int64_t i=0;i<n;i++)o[i]=g[i]>c?c:g[i];}
