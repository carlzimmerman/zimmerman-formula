// helpers: nodes (N+2)^3 incl. walls, cells (N+1)^3. float fields.
#include <math.h>
#include <string.h>
#define ND(i,j,k) (((i)*M+(j))*M+(k))
#define CE(i,j,k) (((i)*C+(j))*C+(k))
// cell gradient of node field phi (M nodes a side): out 3 arrays, C=M-1
void grad(int M,float ih,const float*p,float*gx,float*gy,float*gz){int C=M-1;float f=.25f*ih;
 for(int i=0;i<C;i++)for(int j=0;j<C;j++){const float*a=p+ND(i,j,0),*b=p+ND(i,j+1,0),*c=p+ND(i+1,j,0),*d=p+ND(i+1,j+1,0);
  float*X=gx+CE(i,j,0),*Y=gy+CE(i,j,0),*Z=gz+CE(i,j,0);
  for(int k=0;k<C;k++){float a0=a[k],a1=a[k+1],b0=b[k],b1=b[k+1],c0=c[k],c1=c[k+1],d0=d[k],d1=d[k+1];
   X[k]=f*(c0+c1+d0+d1-a0-a1-b0-b1);Y[k]=f*(b0+b1+d0+d1-a0-a1-c0-c1);Z[k]=f*(a1+b1+c1+d1-a0-b0-c0-d0);}}}
// adjoint: out at inner nodes N=M-2: sum over cells v.grad(psi)
void gradT(int M,float ih,const float*vx,const float*vy,const float*vz,float*o){int C=M-1,N=M-2;float f=.25f*ih;
 for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){float*O=o+((i-1)*N+(j-1))*N-1;
 #define S(v,a,b) const float*v##a##b=v+CE(i-1+a,j-1+b,0)-1
  S(vx,0,0);S(vx,0,1);S(vx,1,0);S(vx,1,1);S(vy,0,0);S(vy,0,1);S(vy,1,0);S(vy,1,1);S(vz,0,0);S(vz,0,1);S(vz,1,0);S(vz,1,1);
  for(int k=1;k<=N;k++){
   O[k]=f*((vx00[k]+vx00[k+1]+vx01[k]+vx01[k+1])-(vx10[k]+vx10[k+1]+vx11[k]+vx11[k+1])
          +(vy00[k]+vy00[k+1]+vy10[k]+vy10[k+1])-(vy01[k]+vy01[k+1]+vy11[k]+vy11[k+1])
          +(vz00[k]+vz01[k]+vz10[k]+vz11[k])-(vz00[k+1]+vz01[k+1]+vz10[k+1]+vz11[k+1]));}}}
// root of D(e)+r e=p
static inline float root(float p,float r,float D0,float eps){
 float R=r+eps,e0=D0/(1-D0);float e1=(p-D0)/R;e1=e1<0?0:e1;
 float B=1+R-p;float e2=(-B+sqrtf(B*B+4*R*p))/(2*R);return e1<e0?e1:(e2>e0?e2:e0);}
// split step: given h (3), lam (3), q(3): lam+=r(h-q_old) ; q=root(lam+r h) along. returns sum|h-q|^2, sum|q|^2
void split(int n,float r,float D0,float eps,const float*hx,const float*hy,const float*hz,float*lx,float*ly,float*lz,float*qx,float*qy,float*qz,double*res){
 double a=0;for(int i=0;i<n;i++){
  float px=lx[i]+r*(2*hx[i]-qx[i]),py=ly[i]+r*(2*hy[i]-qy[i]),pz=lz[i]+r*(2*hz[i]-qz[i]);
  lx[i]=px-r*hx[i];ly[i]=py-r*hy[i];lz[i]=pz-r*hz[i];
  float p=sqrtf(px*px+py*py+pz*pz)+1e-20f,f=root(p,r,D0,eps)/p;
  qx[i]=f*px;qy[i]=f*py;qz[i]=f*pz;
  float dx=hx[i]-qx[i],dy=hy[i]-qy[i],dz=hz[i]-qz[i];a+=dx*dx+dy*dy+dz*dz;}
 *res=a;}
// cells to nodes average incl. walls (one-sided)
void c2n(int M,const float*c,float*o){int C=M-1;memset(o,0,sizeof(float)*M*M*M);
 for(int i=0;i<M;i++)for(int j=0;j<M;j++)for(int k=0;k<M;k++){int i0=i?i-1:0,i1=i<C?i:C-1,j0=j?j-1:0,j1=j<C?j:C-1,k0=k?k-1:0,k1=k<C?k:C-1;
  o[ND(i,j,k)]=.125f*(c[CE(i0,j0,k0)]+c[CE(i0,j0,k1)]+c[CE(i0,j1,k0)]+c[CE(i0,j1,k1)]+c[CE(i1,j0,k0)]+c[CE(i1,j0,k1)]+c[CE(i1,j1,k0)]+c[CE(i1,j1,k1)]);}}
// deposit weight w at nodes; in[] flags inside
void dep(int M,double ih,const double*o,int n,const double*x,const double*w,float*rho,unsigned char*in){
 for(int p=0;p<n;p++){double u=(x[3*p]-o[0])*ih,v=(x[3*p+1]-o[1])*ih,z=(x[3*p+2]-o[2])*ih;
  if(!(u>=2&&v>=2&&z>=2&&u<M-3&&v<M-3&&z<M-3)){in[p]=0;continue;}in[p]=1;int i=u,j=v,k=z;u-=i;v-=j;z-=k;
  for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)rho[ND(i+a,j+b,k+c)]+=w[p]*(a?u:1-u)*(b?v:1-v)*(c?z:1-z);}}
void gath(int M,double ih,const double*o,int n,const double*x,const float*fx,const float*fy,const float*fz,double*a,unsigned char*in){
 for(int p=0;p<n;p++){double u=(x[3*p]-o[0])*ih,v=(x[3*p+1]-o[1])*ih,z=(x[3*p+2]-o[2])*ih;a[3*p]=a[3*p+1]=a[3*p+2]=0;
  if(!(u>=2&&v>=2&&z>=2&&u<M-3&&v<M-3&&z<M-3)){in[p]=0;continue;}in[p]=1;int i=u,j=v,k=z;u-=i;v-=j;z-=k;
  for(int A=0;A<2;A++)for(int B=0;B<2;B++)for(int c=0;c<2;c++){double W=(A?u:1-u)*(B?v:1-v)*(c?z:1-z);int q=ND(i+A,j+B,k+c);a[3*p]+=W*fx[q];a[3*p+1]+=W*fy[q];a[3*p+2]+=W*fz[q];}}}
// host pull table g(r)/r on even log grid; adds f*g to a ; f inside edge fin, beyond fout
void host(int n,const double*x,double*a,int nt,double l0,double dl,const double*t,double edge,double fin,double fout){
 for(int p=0;p<n;p++){double r2=x[3*p]*x[3*p]+x[3*p+1]*x[3*p+1]+x[3*p+2]*x[3*p+2],u=(.5*log(r2)-l0)/dl;if(u<0)u=0;int i=u;if(i>nt-2)i=nt-2;u-=i;
  double g=((1-u)*t[i]+u*t[i+1])*(r2<edge*edge?fin:fout);for(int k=0;k<3;k++)a[3*p+k]-=g*x[3*p+k];}}
void plum(int n,const double*x,double*a,const double*c,double GM,double b2){
 for(int p=0;p<n;p++){double d[3],s=b2;for(int k=0;k<3;k++){d[k]=x[3*p+k]-c[k];s+=d[k]*d[k];}s=GM/(s*sqrt(s));for(int k=0;k<3;k++)a[3*p+k]-=s*d[k];}}
