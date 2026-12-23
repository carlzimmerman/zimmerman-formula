// SYN23 blind repeat: gravity of many tracers by a tree with group walks (monopoles about centres of mass, single precision lists), Plummer softening.
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <arm_neon.h>
typedef struct {double c[3],m,half,cc[3],off;int a,b,ch[8],nc;} Nd;
typedef struct {uint64_t k;int i;} KI;
static uint64_t spread(uint64_t x){x&=0x1fffff;x=(x|x<<32)&0x1f00000000ffffULL;x=(x|x<<16)&0x1f0000ff0000ffULL;x=(x|x<<8)&0x100f00f00f00f00fULL;x=(x|x<<4)&0x10c30c30c30c30c3ULL;x=(x|x<<2)&0x1249249249249249ULL;return x;}
static void rsort(KI*a,int n){KI*b=malloc(sizeof(KI)*n);for(int p=0;p<6;p++){int c[2049]={0};int sh=p*11-3;if(sh<0)sh=0; // 63 bits: low 3 bits dropped on purpose
    if(p==0)sh=0; else sh=p*11; for(int i=0;i<n;i++)c[((a[i].k>>sh)&2047)+1]++;for(int i=0;i<2048;i++)c[i+1]+=c[i];for(int i=0;i<n;i++)b[c[(a[i].k>>sh)&2047]++]=a[i];KI*t=a;a=b;b=t;} free(b);}   // six passes: result back in the first array
static void keys(int n,const double*x,double L,const double*o,KI*k){double f=2097152./(2*L);for(int i=0;i<n;i++){uint64_t q[3];for(int c=0;c<3;c++){double u=(x[3*i+c]-o[c]+L)*f;if(u<0)u=0;if(u>2097151)u=2097151;q[c]=(uint64_t)u;}k[i].k=spread(q[0])<<2|spread(q[1])<<1|spread(q[2]);k[i].i=i;}rsort(k,n);}
static Nd*N;static int nn,cap;static const KI*K;static const double*X;static const double*Mm;static int LEAF;
static int build(int a,int b,int lev,double half,const double*cc){
  if(nn>=cap){cap*=2;N=realloc(N,sizeof(Nd)*cap);} int me=nn++; Nd t; t.a=a;t.b=b;t.half=half;t.nc=0;memcpy(t.cc,cc,24);t.m=0;for(int c=0;c<3;c++)t.c[c]=0;
  if(b-a<=LEAF||lev==0){for(int i=a;i<b;i++){t.m+=Mm[i];for(int c=0;c<3;c++)t.c[c]+=Mm[i]*X[3*i+c];}}
  else{int s=a,sh=3*(lev-1);for(int q=0;q<8;q++){int lo=s,hi=b;while(lo<hi){int md=(lo+hi)/2;if(((K[md].k>>sh)&7)<=(uint64_t)q)lo=md+1;else hi=md;} if(lo>s){double c2[3]={cc[0]+((q&4)?.5:-.5)*half,cc[1]+((q&2)?.5:-.5)*half,cc[2]+((q&1)?.5:-.5)*half};int ch=build(s,lo,lev-1,half/2,c2);t.ch[t.nc++]=ch;t.m+=N[ch].m;for(int c=0;c<3;c++)t.c[c]+=N[ch].m*N[ch].c[c];} s=lo;}}
  for(int c=0;c<3;c++)t.c[c]/=t.m; double d=0;for(int c=0;c<3;c++)d+=(t.c[c]-cc[c])*(t.c[c]-cc[c]);t.off=sqrt(d);N[me]=t;return me;}
static float *jl[4];static int jcap=0;
static void need(int n){if(n+16>jcap){jcap=2*(n+16);for(int k=0;k<4;k++)jl[k]=realloc(jl[k],sizeof(float)*jcap);}}
static long walkgroup(const double*tx,const int*idx,int a,int b,double G,double eps2,double th,double*acc){ // targets tx sorted, idx original places
  double lo[3]={1e300,1e300,1e300},hi[3]={-1e300,-1e300,-1e300},c0[3];for(int i=a;i<b;i++)for(int c=0;c<3;c++){double u=tx[3*i+c];if(u<lo[c])lo[c]=u;if(u>hi[c])hi[c]=u;} for(int c=0;c<3;c++)c0[c]=.5*(lo[c]+hi[c]);
  int st[512],sp=0,n=0;st[sp++]=0; while(sp){Nd*t=N+st[--sp];double d2=0;for(int c=0;c<3;c++){double u=t->c[c]<lo[c]?lo[c]-t->c[c]:t->c[c]>hi[c]?t->c[c]-hi[c]:0;d2+=u*u;} double op=2*t->half/th+t->off;
    if(d2>op*op){need(n+1);for(int c=0;c<3;c++)jl[c][n]=t->c[c]-c0[c];jl[3][n]=t->m;n++;}
    else if(t->nc==0){need(n+t->b-t->a);for(int i=t->a;i<t->b;i++){for(int c=0;c<3;c++)jl[c][n]=X[3*i+c]-c0[c];jl[3][n]=Mm[i];n++;}}
    else for(int q=0;q<t->nc;q++)st[sp++]=t->ch[q];}
  need(n+8);while(n%8){for(int k=0;k<4;k++)jl[k][n]=0;n++;}
  float32x4_t e=vdupq_n_f32(eps2);
  for(int i=a;i<b;i++){float32x4_t x=vdupq_n_f32(tx[3*i]-c0[0]),y=vdupq_n_f32(tx[3*i+1]-c0[1]),z=vdupq_n_f32(tx[3*i+2]-c0[2]),A[6];for(int k=0;k<6;k++)A[k]=vdupq_n_f32(0);
    for(int j=0;j<n;j+=8)for(int h=0;h<2;h++){int J=j+4*h;float32x4_t dx=vsubq_f32(vld1q_f32(jl[0]+J),x),dy=vsubq_f32(vld1q_f32(jl[1]+J),y),dz=vsubq_f32(vld1q_f32(jl[2]+J),z);float32x4_t r2=vfmaq_f32(vfmaq_f32(vfmaq_f32(e,dx,dx),dy,dy),dz,dz);
      float32x4_t q=vrsqrteq_f32(r2);q=vmulq_f32(q,vrsqrtsq_f32(vmulq_f32(r2,q),q));q=vmulq_f32(q,vrsqrtsq_f32(vmulq_f32(r2,q),q));q=vmulq_f32(vmulq_f32(q,q),vmulq_f32(q,vld1q_f32(jl[3]+J)));
      A[3*h]=vfmaq_f32(A[3*h],q,dx);A[3*h+1]=vfmaq_f32(A[3*h+1],q,dy);A[3*h+2]=vfmaq_f32(A[3*h+2],q,dz);}
    for(int c=0;c<3;c++)acc[3*idx[i]+c]=G*(double)vaddvq_f32(vaddq_f32(A[c],A[3+c]));}
  return (long)n*(b-a);}
static long targets(int n,const double*tx,const KI*k,int*idx,int ng,double L,double G,double e2,double th,double*acc){long w=0;for(int i=0;i<n;i++)idx[i]=k[i].i;int a=0;while(a<n){ // group = run of keys inside one cell with at most ng members
    int lev=21,b;for(;;){int sh=3*lev;if(sh>=63){b=n;}else{uint64_t p=k[a].k>>sh;int lo=a,hi=n;while(lo<hi){int m=(lo+hi)/2;if((k[m].k>>sh)<=p)lo=m+1;else hi=m;}b=lo;} if(b-a<=ng||lev==0)break;lev--;} if(b-a>ng)b=a+ng; w+=walkgroup(tx,idx,a,b,G,e2,th,acc);a=b;}return w;}
// sources x,m (n) act on themselves (acc) and on massless stars s (ns, sacc). returns number of pulls summed
long gravity(int n,const double*x,const double*m,int ns,const double*s,double G,double eps,double th,double*acc,double*sacc){
  double o[3]={0,0,0},L=1;for(int i=0;i<n;i++)for(int c=0;c<3;c++){double u=fabs(x[3*i+c]);if(u>L)L=u;} if(L>4000)L=4000;L*=1.0001;
  KI*k=malloc(sizeof(KI)*n);keys(n,x,L,o,k);double*sx=malloc(24*(size_t)n),*sm=malloc(8*(size_t)n);for(int i=0;i<n;i++){memcpy(sx+3*i,x+3*k[i].i,24);sm[i]=m[k[i].i];}
  LEAF=12;nn=0;if(!N){cap=n/2+1000;N=malloc(sizeof(Nd)*cap);}K=k;X=sx;Mm=sm;build(0,n,21,L,o);int*idx=malloc(4*(size_t)(n>ns?n:ns));
  long w=targets(n,sx,k,idx,48,L,G,eps*eps,th,acc);
  if(ns){KI*q=malloc(sizeof(KI)*ns);keys(ns,s,L,o,q);double*ss=malloc(24*(size_t)ns);for(int i=0;i<ns;i++)memcpy(ss+3*i,s+3*q[i].i,24);w+=targets(ns,ss,q,idx,48,L,G,eps*eps,th,sacc);free(q);free(ss);}
  free(k);free(sx);free(sm);free(idx);return w;}
// round ball by a table of ln(g/r) even in ln r^2: adds its pull to a; returns sum of m*pull in R
void ball(const double*tab,double l0,double dl,int nt,const double*c,int n,const double*x,const double*m,double*a,double*R){
  R[0]=R[1]=R[2]=0;for(int i=0;i<n;i++){double y[3],r2=1e-12;for(int k=0;k<3;k++){y[k]=x[3*i+k]-c[k];r2+=y[k]*y[k];}double t=(log(r2)-l0)/dl;int j=(int)t;if(t<0){j=0;t=0;}if(j>nt-2){j=nt-2;t=j+1;}t-=j;double g=exp(tab[j]*(1-t)+tab[j+1]*t);for(int k=0;k<3;k++){double q=-g*y[k];a[3*i+k]+=q;if(m)R[k]+=m[i]*q;}}}
void direct(int n,const double*x,const double*m,int nt,const double*t,double G,double e2,double*a){for(int i=0;i<nt;i++){double A[3]={0,0,0};for(int j=0;j<n;j++){double d[3],r=e2;for(int c=0;c<3;c++){d[c]=x[3*j+c]-t[3*i+c];r+=d[c]*d[c];}r=m[j]/(r*sqrt(r));for(int c=0;c<3;c++)A[c]+=r*d[c];}for(int c=0;c<3;c++)a[3*i+c]=G*A[c];}}
