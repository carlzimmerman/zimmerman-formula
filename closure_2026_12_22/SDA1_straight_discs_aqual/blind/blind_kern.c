/* Blind repeat, part B kernels. phi on N^3 nodes of a tensor grid, h = N-1 edge lengths (same on each axis).
   Cell energy V*W(gbar), gbar^2 = mean over the 12 edges (3 directions, 4 edges each) of (difference/h)^2, summed over directions. a0=1. */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define P(a,i,j) ((a)+((size_t)(i)*N+(j))*N)
static inline double Wf(double g){ return g<0.02? g*g*g*(1./3-g*(1./4-g*(1./5-g*(1./6-g/7)))) : 0.5*g*g-g+log1p(g); }
/* s_c = 1/4 sum_e a_e b_e for every cell */
static void cellsum(int N,const double*rh,const double*a,const double*b,double*out){
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++){
    const double*a00=P(a,i,j),*a01=P(a,i,j+1),*a10=P(a,i+1,j),*a11=P(a,i+1,j+1),*b00=P(b,i,j),*b01=P(b,i,j+1),*b10=P(b,i+1,j),*b11=P(b,i+1,j+1);
    double cx=.25*rh[i]*rh[i],cy=.25*rh[j]*rh[j]; double*o=P(out,i,j);
    double t[N],z[N];
    for(int k=0;k<N;k++)t[k]=cx*((a10[k]-a00[k])*(b10[k]-b00[k])+(a11[k]-a01[k])*(b11[k]-b01[k]))+cy*((a01[k]-a00[k])*(b01[k]-b00[k])+(a11[k]-a10[k])*(b11[k]-b10[k]));
    for(int k=0;k<N-1;k++)z[k]=.25*rh[k]*rh[k]*((a00[k+1]-a00[k])*(b00[k+1]-b00[k])+(a01[k+1]-a01[k])*(b01[k+1]-b01[k])+(a10[k+1]-a10[k])*(b10[k+1]-b10[k])+(a11[k+1]-a11[k])*(b11[k+1]-b11[k]));
    for(int k=0;k<N-1;k++)o[k]=t[k]+t[k+1]+z[k];
  }}
/* apply: out += sum over edges of coefficient: (avg over 4 cells of V m) * diff(d) + (avg over 4 cells of t) * diff(phi) ; m,t cell arrays (V included); t may be NULL */
static void spread(int N,const double*rh,const double*Vm,const double*d,const double*t,const double*phi,double*out){
  double c[N],e[N],f[N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    /* x edges */
    if(i<N-1){ for(int k=0;k<N;k++){c[k]=0;e[k]=0;}
      for(int jj=j-1;jj<=j;jj++) if(jj>=0&&jj<N-1){ const double*m=P(Vm,i,jj); for(int k=0;k<N-1;k++){c[k]+=m[k];} for(int k=0;k<N-1;k++){c[k+1]+=m[k];}
        if(t){const double*q=P(t,i,jj); for(int k=0;k<N-1;k++)e[k]+=q[k]; for(int k=0;k<N-1;k++)e[k+1]+=q[k];}}
      double w=.25*rh[i]*rh[i]; const double*d0=P(d,i,j),*d1=P(d,i+1,j),*p0=P(phi,i,j),*p1=P(phi,i+1,j); double*o0=P(out,i,j),*o1=P(out,i+1,j);
      for(int k=0;k<N;k++){ double F=w*(c[k]*(d1[k]-d0[k])+e[k]*(p1[k]-p0[k])); f[k]=F; }
      for(int k=0;k<N;k++)o1[k]+=f[k]; for(int k=0;k<N;k++)o0[k]-=f[k]; }
    if(j<N-1){ for(int k=0;k<N;k++){c[k]=0;e[k]=0;}
      for(int ii=i-1;ii<=i;ii++) if(ii>=0&&ii<N-1){ const double*m=P(Vm,ii,j); for(int k=0;k<N-1;k++)c[k]+=m[k]; for(int k=0;k<N-1;k++)c[k+1]+=m[k];
        if(t){const double*q=P(t,ii,j); for(int k=0;k<N-1;k++)e[k]+=q[k]; for(int k=0;k<N-1;k++)e[k+1]+=q[k];}}
      double w=.25*rh[j]*rh[j]; const double*d0=P(d,i,j),*d1=P(d,i,j+1),*p0=P(phi,i,j),*p1=P(phi,i,j+1); double*o0=P(out,i,j),*o1=P(out,i,j+1);
      for(int k=0;k<N;k++)f[k]=w*(c[k]*(d1[k]-d0[k])+e[k]*(p1[k]-p0[k]));
      for(int k=0;k<N;k++)o1[k]+=f[k]; for(int k=0;k<N;k++)o0[k]-=f[k]; }
    { for(int k=0;k<N;k++){c[k]=0;e[k]=0;}
      for(int ii=i-1;ii<=i;ii++) if(ii>=0&&ii<N-1) for(int jj=j-1;jj<=j;jj++) if(jj>=0&&jj<N-1){ const double*m=P(Vm,ii,jj); for(int k=0;k<N-1;k++)c[k]+=m[k];
        if(t){const double*q=P(t,ii,jj); for(int k=0;k<N-1;k++)e[k]+=q[k];}}
      const double*d0=P(d,i,j),*p0=P(phi,i,j); double*o0=P(out,i,j);
      for(int k=0;k<N-1;k++)f[k]=.25*rh[k]*rh[k]*(c[k]*(d0[k+1]-d0[k])+e[k]*(p0[k+1]-p0[k]));
      for(int k=0;k<N-1;k++)o0[k+1]+=f[k]; for(int k=0;k<N-1;k++)o0[k]-=f[k]; }
  }}
/* mode 0 AQUAL simple mu: returns energy; fills Vm = V mu, Vf = V mu'/g ; mode 1: Vm = V nu(g) (QUMOND) ; mode 2: Vm = V */
double coeffs(int N,const double*h,const double*rh,const double*phi,double*Vm,double*Vf,int mode){
  double E=0; size_t n=(size_t)N*N*N; 
  if(mode<2) cellsum(N,rh,phi,phi,Vf);
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++){ double*m=P(Vm,i,j),*f=P(Vf,i,j); double vij=h[i]*h[j],e=0;
    if(mode==0)for(int k=0;k<N-1;k++){ double g=sqrt(f[k])+1e-12,V=vij*h[k]; e+=V*Wf(g); m[k]=V*g/(1+g); f[k]=V/((1+g)*(1+g)*g); }
    else if(mode==1)for(int k=0;k<N-1;k++){ double g=sqrt(f[k])+1e-30,V=vij*h[k]; m[k]=V*(.5+sqrt(.25+1/g)); }
    else for(int k=0;k<N-1;k++) m[k]=vij*h[k];
    E+=e; }
  return E; }
double energy(int N,const double*h,const double*rh,const double*phi,double*tmp){
  double E=0; cellsum(N,rh,phi,phi,tmp);
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++){ const double*f=P(tmp,i,j); double vij=h[i]*h[j],e=0; for(int k=0;k<N-1;k++)e+=vij*h[k]*Wf(sqrt(f[k])); E+=e; }
  return E; }
void grad(int N,const double*rh,const double*Vm,const double*phi,double*out){ memset(out,0,sizeof(double)*(size_t)N*N*N); spread(N,rh,Vm,phi,NULL,phi,out); }
void hess(int N,const double*rh,const double*Vm,const double*Vf,const double*phi,const double*d,double*tmp,double*out){
  cellsum(N,rh,phi,d,tmp);
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++){ double*t=P(tmp,i,j); const double*f=P(Vf,i,j); for(int k=0;k<N-1;k++)t[k]*=f[k]; }
  memset(out,0,sizeof(double)*(size_t)N*N*N); spread(N,rh,Vm,d,tmp,phi,out); }
/* node average of cell mu (weight V/8 over dual volume) */
void nodeavg(int N,const double*Vm,const double*w,double*D){
  memset(D,0,sizeof(double)*(size_t)N*N*N);
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++){ const double*m=P(Vm,i,j); for(int a=0;a<2;a++)for(int b=0;b<2;b++){ double*o=P(D,i+a,j+b); for(int k=0;k<N-1;k++)o[k]+=.125*m[k]; for(int k=0;k<N-1;k++)o[k+1]+=.125*m[k]; } }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){ double*o=P(D,i,j); for(int k=0;k<N;k++)o[k]/=w[i]*w[j]*w[k]; } }
/* force on the matter inside r1 through the stress weighted by a window q(r): 1 inside r1, 0 outside r2, smooth (cos^2 in ln r).
   F_k = (1/4pi) int d_i q [mu d_i phi d_k phi - delta_ik W]. Products averaged over the 8 corners of each cell. */
void stress(int N,const double*x,const double*h,const double*rh,const double*phi,double r1,double r2,double*F){
  F[0]=F[1]=F[2]=0; double L=log(r2/r1);
  for(int i=0;i<N-1;i++)for(int j=0;j<N-1;j++)for(int k=0;k<N-1;k++){
    double cx=.5*(x[i]+x[i+1]),cy=.5*(x[j]+x[j+1]),cz=.5*(x[k]+x[k+1]); double rr=sqrt(cx*cx+cy*cy+cz*cz); if(rr>r2*1.5||rr<r1*.5)continue;
    double p[2][2][2]; for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)p[a][b][c]=P(phi,i+a,j+b)[k+c];
    double T[3][3]={{0}},s=0;
    for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++){ double g[3]={(p[1][b][c]-p[0][b][c])*rh[i],(p[a][1][c]-p[a][0][c])*rh[j],(p[a][b][1]-p[a][b][0])*rh[k]};
      s+=(g[0]*g[0]+g[1]*g[1]+g[2]*g[2])/8; for(int u=0;u<3;u++)for(int v=0;v<3;v++)T[u][v]+=g[u]*g[v]/8; }
    double G=sqrt(s)+1e-14,mu=G/(1+G),W=Wf(G);
    /* cell mean of grad q by 4^3 points */
    double dq[3]={0,0,0}; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){ double X=x[i]+h[i]*(a+.5)/4,Y=x[j]+h[j]*(b+.5)/4,Z=x[k]+h[k]*(c+.5)/4,r=sqrt(X*X+Y*Y+Z*Z);
      if(r<=r1||r>=r2)continue; double t=log(r/r1)/L,dd=-.5*M_PI*sin(M_PI*t)/(L*r*r)/64; dq[0]+=dd*X;dq[1]+=dd*Y;dq[2]+=dd*Z; }
    double V=h[i]*h[j]*h[k]; for(int v=0;v<3;v++){ double z=-W*dq[v]; for(int u=0;u<3;u++)z+=mu*T[u][v]*dq[u]; F[v]+=V*z/(4*M_PI); } } }
/* QUMOND pull at the origin by direct integration. v=(nu-1) g_N, g_N exact sum. shell r: returns <v_i - 3 n_i n.v> and <n_i n.v> */
void qshell(int nd,const double*n,const double*wd,double r,int ns,const double*X,const double*q,double own,double qbg,double Rbg,double*A,double*B){
  A[0]=A[1]=A[2]=B[0]=B[1]=B[2]=0; const double*xs=X,*ys=X+ns,*zs=X+2*(size_t)ns;
  double gb= r<Rbg? 4*M_PI/3*qbg*r : 4*M_PI/3*qbg*Rbg*Rbg*Rbg/(r*r); gb-=own/(r*r);
  for(int d=0;d<nd;d++){ double nx=n[3*d],ny=n[3*d+1],nz=n[3*d+2],px=r*nx,py=r*ny,pz=r*nz,ax=0,ay=0,az=0;
    for(int s=0;s<ns;s++){ double dx=xs[s]-px,dy=ys[s]-py,dz=zs[s]-pz,r2=dx*dx+dy*dy+dz*dz+1e-16,f=q[s]/(r2*sqrt(r2)); ax+=f*dx;ay+=f*dy;az+=f*dz; }
    ax+=gb*nx;ay+=gb*ny;az+=gb*nz; double y=sqrt(ax*ax+ay*ay+az*az)+1e-300,nu=sqrt(.25+1/y)-.5; ax*=nu;ay*=nu;az*=nu; double nv=nx*ax+ny*ay+nz*az;
    A[0]+=wd[d]*(ax-3*nx*nv);A[1]+=wd[d]*(ay-3*ny*nv);A[2]+=wd[d]*(az-3*nz*nv);B[0]+=wd[d]*nx*nv;B[1]+=wd[d]*ny*nv;B[2]+=wd[d]*nz*nv; } }
