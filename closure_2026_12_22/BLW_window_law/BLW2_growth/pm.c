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
// g: contrast 1+delta in balls (in) -> Delta (H-1) step(Delta>D) (out); cu: u = cu*Delta; mode 1: H-1 = 1. returns number of cells on
int64_t slope(float*g,int64_t m,double D,double cu,int mode,double sc){int64_t on=0;
  for(int64_t i=0;i<m;i++){double d=g[i];if(d<=D||d<=0){g[i]=0;continue;}on++;if(mode==1){g[i]=d;continue;}double u=cu*d;if(u<1e-12)u=1e-12;if(u>1e6){g[i]=0;continue;}double q=sqrt(u+16),s=sqrt(u);g[i]=d*sc*(-.5+q/(2*s)-4/(s*q)-16/(s*q*q*q));}return on;}
