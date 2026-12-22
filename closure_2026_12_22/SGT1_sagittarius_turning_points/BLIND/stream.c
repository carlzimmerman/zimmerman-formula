// Blind SGT1 stream program. Frame: the Galaxy's centre (accelerated by the Cloud, which is subtracted).
// Units kpc, km/s, time kpc/(km/s). Galaxy: v2 table (circular speed squared) on a uniform r grid.
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <arm_neon.h>
typedef struct {const double*v2; int nt; double dr, GML, aL;} gal;
static inline double v2of(const gal*g,double r){double u=r/g->dr;int i=(int)u;if(i>g->nt-2)i=g->nt-2;double f=u-i;return g->v2[i]+f*(g->v2[i+1]-g->v2[i]);}
// pull of the Galaxy + Cloud (at c) on a point x, minus the Galaxy's own pull toward the Cloud (rx)
static inline void apoint(const gal*g,const double*x,const double*c,const double*rx,double*a){
  double r2=x[0]*x[0]+x[1]*x[1]+x[2]*x[2],r=sqrt(r2),q=-v2of(g,r)/(r2+1e-12); a[0]=q*x[0];a[1]=q*x[1];a[2]=q*x[2];
  if(g->GML>0){double d0=x[0]-c[0],d1=x[1]-c[1],d2=x[2]-c[2],s=sqrt(d0*d0+d1*d1+d2*d2)+1e-9,k=-g->GML/(s*(s+g->aL)*(s+g->aL)); a[0]+=k*d0-rx[0];a[1]+=k*d1-rx[1];a[2]+=k*d2-rx[2];}
}
static inline void reflex(const gal*g,const double*c,double*rx){ if(g->GML>0){double s=sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]),k=g->GML/(s*(s+g->aL)*(s+g->aL)); for(int i=0;i<3;i++) rx[i]=k*c[i];} else rx[0]=rx[1]=rx[2]=0; }
static void acloud(const gal*g,const double*c,double*a){double r2=c[0]*c[0]+c[1]*c[1]+c[2]*c[2],r=sqrt(r2),q=-v2of(g,r)/r2,rx[3];reflex(g,c,rx);for(int i=0;i<3;i++)a[i]=q*c[i]-rx[i];}
// follow dwarf (ws: x,v) and Cloud (wl) for nstep steps of dt (dt<0: back); cs, cl, vs filled at every step (index 0 = now)
void orbit(const double*v2,int nt,double dr,double GML,double aL,const double*ws,const double*wl,int nstep,double dt,double*cs,double*vs,double*cl,double*vl){
  gal g={v2,nt,dr,GML,aL}; double xs[3],us[3],xl[3],ul[3],as[3],al[3],rx[3]; for(int i=0;i<3;i++){xs[i]=ws[i];us[i]=ws[3+i];xl[i]=wl[i];ul[i]=wl[3+i];}
  reflex(&g,xl,rx); apoint(&g,xs,xl,rx,as); acloud(&g,xl,al);
  for(int n=0;n<=nstep;n++){ for(int i=0;i<3;i++){cs[3*n+i]=xs[i];vs[3*n+i]=us[i];cl[3*n+i]=xl[i];vl[3*n+i]=ul[i];} if(n==nstep)break;
    for(int i=0;i<3;i++){us[i]+=0.5*dt*as[i];ul[i]+=0.5*dt*al[i];xs[i]+=dt*us[i];xl[i]+=dt*ul[i];}
    reflex(&g,xl,rx);apoint(&g,xs,xl,rx,as);acloud(&g,xl,al); for(int i=0;i<3;i++){us[i]+=0.5*dt*as[i];ul[i]+=0.5*dt*al[i];} }
}
#define NB 256
// own gravity, rounded over spheres about centre c. m = mass per star times G; eps softening
static void self_shell(int N,const double*x,const double*c,double Gm,double eps2,double*a){
  static __thread int cap=0; static __thread int*ib=0; static __thread float*fr=0; if(N>cap){free(ib);free(fr);ib=malloc(4*N);fr=malloc(4*N);cap=N;}
  int h[NB+1]; memset(h,0,sizeof h); const int base=((127-14)<<3); // s^2 from 2^-14, 8 bins per factor two of s^2
  for(int i=0;i<N;i++){double d0=x[3*i]-c[0],d1=x[3*i+1]-c[1],d2=x[3*i+2]-c[2];float s2=(float)(d0*d0+d1*d1+d2*d2);uint32_t u;memcpy(&u,&s2,4);int k=(int)(u>>20)-base;float f=(u&0xFFFFF)*(1.0f/1048576.0f);if(k<0){k=0;f=s2*16384.0f;f=f<1?f:1;}if(k>NB-1){k=NB-1;f=1;}ib[i]=k;fr[i]=f;h[k+1]++;}
  for(int k=1;k<=NB;k++)h[k]+=h[k-1];
  for(int i=0;i<N;i++){int k=ib[i];double m=h[k]+fr[i]*(h[k+1]-h[k]);double d0=x[3*i]-c[0],d1=x[3*i+1]-c[1],d2=x[3*i+2]-c[2],s2=d0*d0+d1*d1+d2*d2+eps2,q=-Gm*m/(s2*sqrt(s2));a[3*i]+=q*d0;a[3*i+1]+=q*d1;a[3*i+2]+=q*d2;}
}
// every star on every other star; positions taken relative to c to keep single precision honest
static void self_direct(int N,const double*x,const double*c,double Gm,double eps2,double*a,float*w){
  int M=(N+3)&~3; float*X=w,*Y=w+M,*Z=w+2*M; for(int i=0;i<M;i++){int j=i<N?i:0; X[i]=(float)(x[3*j]-c[0]);Y[i]=(float)(x[3*j+1]-c[1]);Z[i]=(float)(x[3*j+2]-c[2]);}
  if(M>N) for(int i=N;i<M;i++){X[i]=1e6f;Y[i]=1e6f;Z[i]=1e6f;} // padding: far away, no pull
  float32x4_t e2=vdupq_n_f32((float)eps2);
  for(int i=0;i<N;i++){ float32x4_t xi=vdupq_n_f32(X[i]),yi=vdupq_n_f32(Y[i]),zi=vdupq_n_f32(Z[i]),ax=vdupq_n_f32(0),ay=ax,az=ax,bx=ax,by=ax,bz=ax; int j=0;
    #define P(J,AX,AY,AZ) {float32x4_t dx=vsubq_f32(vld1q_f32(X+J),xi),dy=vsubq_f32(vld1q_f32(Y+J),yi),dz=vsubq_f32(vld1q_f32(Z+J),zi);float32x4_t r2=vfmaq_f32(vfmaq_f32(vfmaq_f32(e2,dx,dx),dy,dy),dz,dz);float32x4_t q=vrsqrteq_f32(r2);q=vmulq_f32(q,vrsqrtsq_f32(vmulq_f32(r2,q),q));q=vmulq_f32(q,vrsqrtsq_f32(vmulq_f32(r2,q),q));float32x4_t q3=vmulq_f32(vmulq_f32(q,q),q);AX=vfmaq_f32(AX,dx,q3);AY=vfmaq_f32(AY,dy,q3);AZ=vfmaq_f32(AZ,dz,q3);}
    for(;j+8<=M;j+=8){P(j,ax,ay,az)P(j+4,bx,by,bz)} for(;j<M;j+=4)P(j,ax,ay,az)
    a[3*i]+=Gm*(vaddvq_f32(ax)+vaddvq_f32(bx));a[3*i+1]+=Gm*(vaddvq_f32(ay)+vaddvq_f32(by));a[3*i+2]+=Gm*(vaddvq_f32(az)+vaddvq_f32(bz)); }
}
// stars forward along the stored path (path index runs forward here). mode 0 shells about the path, 1 direct sum, 2 no own gravity.
// wind counts passages through the plane angle +-180 deg (axes ex, ey). snaps: list of step numbers, positions/velocities/winding written out.
int run(const double*v2,int nt,double dr,double GML,double aL,int N,double*x,double*v,int*wind,double M,double eps,int mode,int nstep,double dt,const double*cs,const double*cl,const double*ex,const double*ey,int nsnap,const int*snap,double*sx,double*sv,int*sw){
  gal g={v2,nt,dr,GML,aL}; double Gm=M*4.301969083190199e-06/N; double*a=malloc(sizeof(double)*3*N); float*w=malloc(sizeof(float)*3*(N+4)); double*py=malloc(sizeof(double)*N); int is=0;
  for(int i=0;i<N;i++) py[i]=x[3*i]*ey[0]+x[3*i+1]*ey[1]+x[3*i+2]*ey[2];
  for(int n=0;n<=nstep;n++){ const double*c=cs+3*n,*l=cl+3*n; double rx[3]; reflex(&g,l,rx);
    for(int i=0;i<N;i++) apoint(&g,x+3*i,l,rx,a+3*i);
    if(mode==0) self_shell(N,x,c,Gm,eps*eps,a); else if(mode==1) self_direct(N,x,c,Gm,eps*eps,a,w);
    double h=(n==0||n==nstep)?0.5*dt:dt; 
    if(is<nsnap&&snap[is]==n){ double hh=n==0?0:0.5*dt; for(int i=0;i<3*N;i++){sx[(size_t)3*N*is+i]=x[i];sv[(size_t)3*N*is+i]=v[i]+hh*a[i];} memcpy(sw+(size_t)N*is,wind,sizeof(int)*N); is++; }
    for(int i=0;i<3*N;i++) v[i]+=h*a[i];
    if(n==nstep) break;
    for(int i=0;i<N;i++){ x[3*i]+=dt*v[3*i];x[3*i+1]+=dt*v[3*i+1];x[3*i+2]+=dt*v[3*i+2]; double y=x[3*i]*ey[0]+x[3*i+1]*ey[1]+x[3*i+2]*ey[2];
      if((y<0)!=(py[i]<0)){double xx=x[3*i]*ex[0]+x[3*i+1]*ex[1]+x[3*i+2]*ex[2]; if(xx<0) wind[i]+= (y<0)?1:-1;} py[i]=y; }
  }
  free(a);free(w);free(py); return 0;
}
