#import <Metal/Metal.h>
#define brk broken_
/* OWH3 (FROZEN_CRITERIA.md): two galaxies with calm halos at rest fall together on an orbit, three dimensions, OWH2's rules 1 to 4 and 6. Units kpc, Gyr, Msun.
   Bits: t 0 ordinary, 1 calm, 2 broken. Pulls from and on ordinary and broken matter are summed pair by pair; the tree serves the touches; pulls and pushes among calm bits come from one energy (below).
   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "meet.h"
#define NM 60000
static const double G=4.49852e-6,KMS=1.022712,CM=2.0891e-10;
static double A0=9.3603e-11,D0=.08/1.08,SL=.003,EP2=.01,ES=.4,HC=4.,DAMP=0,TH=.8;static int LF=16;static double CAL=1.12;static XC X={.g=88172645463325252ULL};
static int N=0,t[NM],k[NM];static double x[NM][3],v[NM][3],m[NM],u[NM],as_[NM][3],ae[NM][3];
static double c[3][3],V[3][3],MB=1e11,REST=1./6,LINE;static int two=0,NOJOIN=0,NOTOUCH=0;static long soft=0,brk=0,joins=0,rests=0,cross=0;static double warmth=0;
#define U01() xrnd(&X)
static double gau(void){return sqrt(-2*log(1-U01()))*cos(2*M_PI*U01());}
/* ---- tree */
typedef struct{double c[3],m,s2;int skip,a,n;}ND;typedef struct{ND*d;int nd,n;int*ix;float*p[4];double e2;}TR;static TR T[3],Q;
static int cmpdim;static void sel(int*ix,int n,int q,int d){int lo=0,hi=n-1;while(lo<hi){double p=x[ix[(lo+hi)/2]][d];int i=lo,j=hi;while(i<=j){while(x[ix[i]][d]<p)i++;while(x[ix[j]][d]>p)j--;if(i<=j){int s=ix[i];ix[i]=ix[j];ix[j]=s;i++;j--;}}if(q<=j)hi=j;else if(q>=i)lo=i;else return;}}
static int bld(TR*r,int a,int n,int leaf){int me=r->nd++;ND*d=r->d+me;double lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30},C[3]={0},M=0;for(int i=a;i<a+n;i++){int p=r->ix[i];M+=m[p];for(int q=0;q<3;q++){double z=x[p][q];C[q]+=m[p]*z;if(z<lo[q])lo[q]=z;if(z>hi[q])hi[q]=z;}}
  int b=0;double s2=0;for(int q=0;q<3;q++){d->c[q]=C[q]/M;double h=hi[q]-lo[q];s2+=h*h;if(h>hi[b]-lo[b])b=q;}d->m=M;d->s2=s2/3/(TH*TH);d->a=a;
  if(n<=leaf){d->n=n;for(int i=a;i<a+n;i++){int p=r->ix[i];r->p[0][i]=x[p][0];r->p[1][i]=x[p][1];r->p[2][i]=x[p][2];r->p[3][i]=m[p];}}
  else{d->n=0;sel(r->ix+a,n,n/2,b);bld(r,a,n/2,leaf);bld(r,a+n/2,n-n/2,leaf);}r->d[me].skip=r->nd;return me;}
static void mk(TR*r,int cls,int leaf){if(!r->d){r->d=malloc(sizeof(ND)*2*NM);r->ix=malloc(sizeof(int)*NM);for(int q=0;q<4;q++)r->p[q]=malloc(sizeof(float)*NM);}r->n=r->nd=0;for(int i=0;i<N;i++){int q=t[i]==1?k[i]:0;if(cls==3?t[i]==1:q==cls)r->ix[r->n++]=i;}r->e2=ES*ES;if(r->n)bld(r,0,r->n,leaf);}
static void pull(const TR*r,const double*z,double*o,double*ph){if(!r->n)return;double a=0,b=0,g=0,f=0;const float X0=z[0],Y0_=z[1],Z0=z[2],e2=r->e2;const float*px=r->p[0],*py=r->p[1],*pz=r->p[2],*pm=r->p[3];for(int i=0;i<r->nd;){const ND*d=r->d+i;double dx=d->c[0]-z[0],dy=d->c[1]-z[1],dz=d->c[2]-z[2],r2=dx*dx+dy*dy+dz*dz;
    if(d->s2<r2){double w=1/(r2+r->e2),h=d->m*sqrt(w);f+=h;h*=w;a+=h*dx;b+=h*dy;g+=h*dz;i=d->skip;}
    else if(d->n){float A=0,B=0,C=0,F=0;const int j1=d->a+d->n;for(int j=d->a;j<j1;j++){float ex=px[j]-X0,ey=py[j]-Y0_,ez=pz[j]-Z0,q2=ex*ex+ey*ey+ez*ez,w=1.f/(q2+e2),h=pm[j]*sqrtf(w);h=q2>0?h:0;F+=h;h*=w;A+=h*ex;B+=h*ey;C+=h*ez;}a+=A;b+=B;g+=C;f+=F;i=d->skip;}
    else i++;}
  o[0]+=G*a;o[1]+=G*b;o[2]+=G*g;if(ph)*ph-=G*f;}
/* pulls from and on ordinary and broken matter, pair by pair, the same on both sides, so momentum is kept. Gives the potential energy of these pairs if asked */
static float *dP[4],*dA[3];static double direct(int pot){static int ix[NM];if(!dP[0]){for(int q=0;q<4;q++)dP[q]=malloc(sizeof(float)*(NM+16));for(int q=0;q<3;q++)dA[q]=malloc(sizeof(float)*(NM+16));}
  int n0=0,n=0;for(int i=0;i<N;i++)if(t[i]!=1)ix[n++]=i;n0=n;for(int i=0;i<N;i++)if(t[i]==1)ix[n++]=i;for(int j=0;j<n;j++){for(int d=0;d<3;d++){dP[d][j]=x[ix[j]][d];dA[d][j]=0;}dP[3][j]=m[ix[j]];}
  const float*restrict px=dP[0],*restrict py=dP[1],*restrict pz=dP[2],*restrict pm=dP[3];float*restrict ax=dA[0],*restrict ay=dA[1],*restrict az=dA[2];const float e2=ES*ES;double W=0;
  for(int i=0;i<n0;i++){const float X0=px[i],Y0_=py[i],Z0=pz[i],M0=pm[i];double sx=0,sy=0,sz=0,so=0;for(int j0=i+1;j0<n;j0+=1024){int j1=j0+1024<n?j0+1024:n;float A=0,B=0,C=0,F=0;
#pragma clang loop vectorize(enable) interleave_count(4)
      for(int j=j0;j<j1;j++){float ex=px[j]-X0,ey=py[j]-Y0_,ez=pz[j]-Z0,w=1.f/(ex*ex+ey*ey+ez*ez+e2),h=sqrtf(w),g=h*w,gj=g*pm[j],gi=g*M0;F+=h*pm[j];A+=gj*ex;B+=gj*ey;C+=gj*ez;ax[j]-=gi*ex;ay[j]-=gi*ey;az[j]-=gi*ez;}
      sx+=A;sy+=B;sz+=C;so+=F;}ax[i]+=sx;ay[i]+=sy;az[i]+=sz;W-=so*M0;}
  if(!pot)for(int j=0;j<n;j++)for(int d=0;d<3;d++)ae[ix[j]][d]=G*dA[d][j];return G*W;}
static void slowf(void){direct(0);}
/* ---- round part of each halo */
static int ord[3][NM],no[3];
static void lists(void){no[1]=no[2]=0;for(int i=0;i<N;i++)if(t[i]==1)ord[k[i]][no[k[i]]++]=i;}
static double mid(const int*ix,int n,double*C,double*W,double h2,int it){double w=0;for(int g=0;g<it;g++){double s[3]={0},z[3]={0};w=0;for(int j=0;j<n;j++){int i=ix[j];double r2=h2;for(int d=0;d<3;d++){double e=x[i][d]-C[d];r2+=e*e;}double q=m[i]/r2;w+=q;for(int d=0;d<3;d++){s[d]+=q*x[i][d];z[d]+=q*v[i][d];}}for(int d=0;d<3;d++){C[d]=s[d]/w;if(W)W[d]=z[d]/w;}}return w;}
static int anc[3];static double CORE=.1;
static void middles(void){for(int a=1;a<=(two?2:1);a++)for(int d=0;d<3;d++){c[a][d]=x[anc[a]][d];V[a][d]=v[anc[a]][d];}}
/* ---- OWH9 (FROZEN_CRITERIA.md, section 2): the calm charge's own pull and push, with no middles and no harmonics.
   Space is a cube cut into eight again and again where it holds more than NREF calm bits, neighbours never more than one cut apart. Every smallest cube (side h) has 2 x 2 x 2 points of measure (ep=4: an empty one every other of the eight, turned about from cube to cube).
   At a point the pull d_q of halo q's calm charge is the sum over its bits of G m s (s^2+2.5 e^2)/(s^2+e^2)^(5/2), e = BL h (BV h in empty cubes), and never so small that one bit alone pulls with more than 0.8/EM^2 a0.
   A cube once cut stays cut until it holds KEEP of what it was cut for. Energy, one sum over all points of volume w:
   w { a0^2/(4 pi G) [U(|d_1|/a0) + U(|d_2|/a0)] - |d_1+d_2|^2/(8 pi G) }. Every bit feels its exact slope; the mean force, which comes only from the cubes standing still in space, is taken off.
   The sums run on the graphics chip in single precision; energies are added up in double */
/* OWH10: a0^2/(4 pi G) (-BG S(D/D0)) more energy at a point; its slope in D, and the like for the chip below */
static double BG=0,LH=.27;static int LAY=0;
static double Ubag(double D){double t=2*D/D0-1;return t<=0?0:t>=1?-BG:-BG*t*t*(3-2*t);}
#define UON(y) ((y)>(BG>0?.5*D0:D0))
static int NCT=1,EPT=8,NREF=8,RC=4,CUTS=0;static double ETA=.3,HMIN=2e-5,RS=1,LB=.2,HP=4,EPS=0,BL=.5,BV=.25,HM=.25,EM=2.5,KEEP=.5,efl=0,HALF=2048,jump=0,jumpa=0;
static double eP=0,eF[3],stiff=0;static int cb[NM],ncb=0,pos[NM],np_=0,nleaf=0;static float px_[NM][3];
#define MAXN 1200000
#define CH 16
typedef struct{uint32_t n1,n,np,ch;float a0,D0,SL,G,c,w,bg;}PM;static PM pm_;
static id<MTLDevice> DV;static id<MTLCommandQueue> QU;static id<MTLComputePipelineState> KF,KB,KP;static id<MTLBuffer> bB,bN,bW,bD1,bD2,bG1,bG2,bA,bO,bR,bS;
static float *fB,*fN,*fW,*fD[3],*fA,*fO,*fR,*fS;
static NSString*SRC=@"#include <metal_stdlib>\nusing namespace metal;\n"
"struct PM{uint n1,n,np,ch;float a0,D0,SL,G,c,w,bg;};\n"
"static inline float EE(float D,float D0,float e){if(D<=D0)return 0;float E=(D-D0)/e;if(E<=D0*(1+E))return E;float B=1+e-D,S=sqrt(B*B+4*e*D);return B>0?2*D/(B+S):(S-B)/(2*e);}\n"
"static inline float UU(float D,float D0,float e){float E=EE(D,D0,e);if(E<=0)return 0;float E0=D0/(1-D0),w=.5f*e*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}\n"
"static inline float EB(float D,float D0,float b){float t=2*D/D0-1;return (b<=0||t<=0||t>=1)?0:-b*12*t*(1-t)/D0;}\n"
"static inline float UB(float D,float D0,float b){float t=2*D/D0-1;return (b<=0||t<=0)?0:t>=1?-b:-b*t*t*(3-2*t);}\n"
"static inline float KK(float r,float e){float w=rsqrt(r+e),v=w*w;return (r+2.5f*e)*v*v*w;}\n"
"kernel void field(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const float*W[[buffer(2)]],constant PM&p[[buffer(3)]],device float4*D1[[buffer(4)]],device float4*D2[[buffer(5)]],device float4*G1[[buffer(6)]],device float4*G2[[buffer(7)]],device const float*R[[buffer(8)]],device float*S[[buffer(9)]],uint i[[thread_position_in_grid]]){\n"
" float3 x=N[i].xyz;float e=N[i].w;float3 a=0,b=0;for(uint j=0;j<p.n1;j++){float3 s=B[j].xyz-x;a+=B[j].w*KK(dot(s,s),e)*s;}for(uint j=p.n1;j<p.n;j++){float3 s=B[j].xyz-x;b+=B[j].w*KK(dot(s,s),e)*s;}\n"
" a*=p.G;b*=p.G;float A=length(a)+1e-12f,C=length(b)+1e-12f,Ea=EE(A/p.a0,p.D0,p.SL),Eb=EE(C/p.a0,p.D0,p.SL),c=W[i]*p.c,Fa=Ea+EB(A/p.a0,p.D0,p.bg),Fb=Eb+EB(C/p.a0,p.D0,p.bg);float3 s=a+b;float fa=c*p.a0*Fa/A,fb=c*p.a0*Fb/C;\n"
" D1[i]=float4(a,0);D2[i]=float4(b,0);G1[i]=float4(fa*a-c*s,fa);G2[i]=float4(fb*b-c*s,fb);\n"
" float h=1e-3f;S[i]=R[i]*max((EE(A/p.a0+h,p.D0,p.SL)-Ea)/h,(EE(C/p.a0+h,p.D0,p.SL)-Eb)/h);}\n"
"kernel void back(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float4*D1[[buffer(4)]],device const float4*D2[[buffer(5)]],device const float4*G1[[buffer(6)]],device const float4*G2[[buffer(7)]],device float4*A[[buffer(8)]],device float2*O[[buffer(9)]],uint i[[thread_position_in_grid]]){\n"
" uint b=i%p.n,k=i/p.n,lo=(ulong)p.np*k/p.ch,hi=(ulong)p.np*(k+1)/p.ch;float3 x=B[b].xyz,a=0;float2 o=0;device const float4*g=b<p.n1?G1:G2;\n"
" for(uint j=lo;j<hi;j++){float3 s=x-N[j].xyz;float r=dot(s,s),e=N[j].w,w=rsqrt(r+e),v=w*w,w3=(r+2.5f*e)*v*v*w;float3 q=g[j].xyz;a-=w3*q-(3*r+10.5f*e)*v*v*v*w*dot(q,s)*s;o+=w3*float2(G1[j].w*dot(D1[j].xyz,s),G2[j].w*dot(D2[j].xyz,s));}\n"
" A[b*p.ch+k]=float4(p.G*a,0);O[b*p.ch+k]=p.G*o;}\n"
/* what a bit's going over costs beyond the slope: its own push where it arrives and where it leaves */
"kernel void price(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const float*W[[buffer(2)]],constant PM&p[[buffer(3)]],device const float4*D1[[buffer(4)]],device const float4*D2[[buffer(5)]],device float*O[[buffer(6)]],uint i[[thread_position_in_grid]]){\n"
" uint b=i%p.n,k=i/p.n,lo=(ulong)p.np*k/p.ch,hi=(ulong)p.np*(k+1)/p.ch;float3 x=B[b].xyz;float o=0,m=B[b].w*p.G/p.a0;bool f=b<p.n1;\n"
" for(uint j=lo;j<hi;j++){float3 s=x-N[j].xyz;s*=m*KK(dot(s,s),N[j].w);float3 u=(f?D1[j].xyz:D2[j].xyz)/p.a0,v=(f?D2[j].xyz:D1[j].xyz)/p.a0;float U=length(u)+1e-12f,V=length(v)+1e-12f;\n"
"  float r=UU(length(u-s),p.D0,p.SL)-UU(U,p.D0,p.SL)+EE(U,p.D0,p.SL)*dot(u,s)/U+UU(length(v+s),p.D0,p.SL)-UU(V,p.D0,p.SL)-EE(V,p.D0,p.SL)*dot(v,s)/V;if(p.bg>0)r+=UB(length(u-s),p.D0,p.bg)-UB(U,p.D0,p.bg)+EB(U,p.D0,p.bg)*dot(u,s)/U+UB(length(v+s),p.D0,p.bg)-UB(V,p.D0,p.bg)-EB(V,p.D0,p.bg)*dot(v,s)/V;o+=W[j]*r;}\n"
" O[b*p.ch+k]=o;}\n";
static double Ueng(double D){double E=xE(D,D0,SL);if(E<=0)return 0;double E0=D0/(1-D0),w=.5*SL*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}
static void setup(void){NSError*e=nil;DV=MTLCreateSystemDefaultDevice();if(!DV){printf("no graphics chip\n");exit(5);}QU=[DV newCommandQueue];MTLCompileOptions*o=[MTLCompileOptions new];id<MTLLibrary> l=[DV newLibraryWithSource:SRC options:o error:&e];if(!l){printf("%s\n",[[e description] UTF8String]);exit(5);}
  KF=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"field"] error:&e];KB=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"back"] error:&e];KP=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"price"] error:&e];
#define BUF(b,f,n) b=[DV newBufferWithLength:(n)*4 options:MTLResourceStorageModeShared];f=(float*)b.contents
  BUF(bB,fB,4*NM);BUF(bN,fN,4*MAXN);BUF(bW,fW,MAXN);BUF(bD1,fD[1],4*MAXN);BUF(bD2,fD[2],4*MAXN);bG1=[DV newBufferWithLength:16*MAXN options:0];bG2=[DV newBufferWithLength:16*MAXN options:0];BUF(bA,fA,4*NM*CH);BUF(bO,fO,2*NM*CH);BUF(bR,fR,MAXN);BUF(bS,fS,MAXN);}
/* ---- the cubes */
#define HS (1<<21)
static uint64_t *hk[3];static int32_t *hv;static uint64_t *rl_[24];static int nr[24],cr[24];static int hused=0;
static inline uint64_t ky(int L,int64_t a,int64_t b,int64_t c){return ((uint64_t)(L+1)<<57)|((uint64_t)a<<38)|((uint64_t)b<<19)|(uint64_t)c;}
static inline int slot(uint64_t*T,uint64_t z){uint64_t h=z*0x9E3779B97F4A7C15ULL;int i=(int)(h>>43);while(T[i]&&T[i]!=z)i=(i+1)&(HS-1);return i;}
static int addr_(int L,int64_t a,int64_t b,int64_t c){uint64_t z=ky(L,a,b,c);int i=slot(hk[0],z);if(hk[0][i])return 0;hk[0][i]=z;if(nr[L]==cr[L]){cr[L]=cr[L]?2*cr[L]:1024;rl_[L]=realloc(rl_[L],8*cr[L]);}rl_[L][nr[L]++]=z;return 1;}
/* smaller cubes where the step of a halo's own pull lies: at most LH of its edge, between 0.85 and 1.6 of it, about the middle of its bits */
static double lyR[3],lyC[3][3];static void layer(void){for(int q=1;q<3;q++){double M=0;for(int i=0;i<N;i++)if(t[i]==1&&k[i]==q)M+=m[i];lyR[q]=sqrt(G*M/(D0*A0));for(int d=0;d<3;d++)lyC[q][d]=c[q][d];if(M<=0)continue;
  for(int g=0;g<8;g++){double w=0,s[3]={0};const double r2=(g<3?9:1)*lyR[q]*lyR[q];for(int i=0;i<N;i++)if(t[i]==1&&k[i]==q){double e=0;for(int d=0;d<3;d++)e+=(x[i][d]-lyC[q][d])*(x[i][d]-lyC[q][d]);if(e<r2){w+=m[i];for(int d=0;d<3;d++)s[d]+=m[i]*x[i][d];}}if(w>0)for(int d=0;d<3;d++)lyC[q][d]=s[d]/w;}}}
static int inlay(int L,int64_t a,int64_t b,int64_t e){if(BG<=0||L>=11)return 0;const double h=2*HALF/(1<<L),X[3]={-HALF+(a+.5)*h,-HALF+(b+.5)*h,-HALF+(e+.5)*h};
  for(int q=1;q<3;q++)if(lyR[q]>0&&h>LH*lyR[q]&&lyR[q]>8){double r=0;for(int d=0;d<3;d++)r+=(X[d]-lyC[q][d])*(X[d]-lyC[q][d]);r=sqrt(r);if(r-.87*h<1.6*lyR[q]&&r+.87*h>.85*lyR[q])return 1;}return 0;}
static int Lmax_=0;
static void divide(int L,int64_t a,int64_t b,int64_t c,int*ix,int n){double h=2*HALF/(1<<L);if(L>=3){if(h<=HM*1.0001||h*BL<=efl||L>=18)return;int was=0;if(CUTS){uint64_t z=ky(L,a,b,c);was=hk[2][slot(hk[2],z)]==z;}if(n<=(was?KEEP*NREF:NREF)&&!inlay(L,a,b,c))return;}addr_(L,a,b,c);if(L>Lmax_)Lmax_=L;
  double m0=-HALF+(a+.5)*h,m1=-HALF+(b+.5)*h,m2=-HALF+(c+.5)*h;int*t_=malloc(sizeof(int)*(n+1)),s[9]={0};unsigned char*o=malloc(n+1);
  for(int j=0;j<n;j++){float*p=px_[ix[j]];o[j]=(p[0]>=m0)|(p[1]>=m1)<<1|(p[2]>=m2)<<2;s[o[j]+1]++;}for(int g=0;g<8;g++)s[g+1]+=s[g];int q[8];memcpy(q,s,sizeof(q));for(int j=0;j<n;j++)t_[q[o[j]]++]=ix[j];memcpy(ix,t_,sizeof(int)*n);free(t_);free(o);
  for(int g=0;g<8;g++)divide(L+1,2*a+(g&1),2*b+(g>>1&1),2*c+(g>>2),ix+s[g],s[g+1]-s[g]);}
static inline int inside(const double*z){return fabs(z[0])<HALF*.999&&fabs(z[1])<HALF*.999&&fabs(z[2])<HALF*.999;}
static void cut(void){static int ix[NM];if(!hk[0]){hk[0]=calloc(HS,8);hk[1]=calloc(HS,8);hk[2]=calloc(HS,8);hv=malloc(HS*4);}
  {uint64_t*z=hk[2];hk[2]=hk[0];hk[0]=z;}memset(hk[0],0,8*HS);memset(hk[1],0,8*HS);memset(nr,0,sizeof(nr));Lmax_=0;
  double mx=0;int n=0;for(int i=0;i<N;i++)if(t[i]==1&&inside(x[i])){if(m[i]>mx)mx=m[i];for(int d=0;d<3;d++)px_[i][d]=x[i][d];ix[n++]=i;}
  efl=EM*sqrt(G*mx/A0);if(BG>0)layer();divide(0,0,0,0,ix,n);
  for(int L=Lmax_;L>0;L--)for(int g=0;g<nr[L];g++){uint64_t z=rl_[L][g];int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff,M=(int64_t)1<<L;for(int u=-1;u<2;u++)for(int v_=-1;v_<2;v_++)for(int w=-1;w<2;w++){int64_t A=a+u,B=b+v_,C=c+w;if(A<0||B<0||C<0||A>=M||B>=M||C>=M)continue;addr_(L-1,A>>1,B>>1,C>>1);}}
  nleaf=0;static uint64_t*lf=0;static int*cnt=0;if(!lf){lf=malloc(8*(MAXN/8+8));cnt=malloc(4*(MAXN/8+8));}
  for(int L=0;L<=Lmax_;L++)for(int g=0;g<nr[L];g++){uint64_t z=rl_[L][g];int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff;for(int o=0;o<8;o++){uint64_t y=ky(L+1,2*a+(o&1),2*b+(o>>1&1),2*c+(o>>2));if(hk[0][slot(hk[0],y)])continue;if(nleaf>=MAXN/8){printf("too many cubes\n");exit(6);}int s=slot(hk[1],y);hk[1][s]=y;hv[s]=nleaf;cnt[nleaf]=0;lf[nleaf++]=y;}}
  double mb_=0;for(int j=0;j<n;j++){int i=ix[j];mb_+=m[i];for(int L=1;L<=Lmax_+1;L++){double h=2*HALF/(1<<L);uint64_t y=ky(L,(int64_t)((x[i][0]+HALF)/h),(int64_t)((x[i][1]+HALF)/h),(int64_t)((x[i][2]+HALF)/h));int s=slot(hk[1],y);if(hk[1][s]){cnt[hv[s]]++;break;}}}if(n)mb_/=n;
  np_=0;const double g_=.5/sqrt(3.);for(int l=0;l<nleaf;l++){uint64_t z=lf[l];int L=(int)(z>>57)-1;double h=2*HALF/(1<<L),C[3]={-HALF+((z>>38&0x7ffff)+.5)*h,-HALF+((z>>19&0x7ffff)+.5)*h,-HALF+((z&0x7ffff)+.5)*h},e=fmax((cnt[l]?BL:BV)*h,efl);
    int par=(int)((z>>38^z>>19^z)&1),pts=cnt[l]?8:EPT;
    for(int o=0;o<8;o++){if(pts==4&&(((o^o>>1^o>>2)&1)!=par))continue;if(pts==1&&o)break;float*p=fN+4*np_;{const double g=pts==1?0:g_;p[0]=C[0]+(o&1?g:-g)*h;p[1]=C[1]+(o&2?g:-g)*h;p[2]=C[2]+(o&4?g:-g)*h;}p[3]=e*e;fW[np_]=h*h*h/pts;fR[np_]=cnt[l]>=4?4*M_PI*G*cnt[l]*mb_/(h*h*h):0;np_++;}}CUTS++;}
/* ---- the sums */
static int NOPUSH=0,potok=0,prcok=0;
static void order(void){ncb=0;for(int q=1;q<3;q++){for(int j=0;j<no[q];j++){int i=ord[q][j];if(!inside(x[i])){pos[i]=-1;continue;}pos[i]=ncb;cb[ncb++]=i;}if(q==1)pm_.n1=ncb;}for(int j=0;j<ncb;j++){int i=cb[j];for(int d=0;d<3;d++)fB[4*j+d]=x[i][d];fB[4*j+3]=m[i];}
  pm_.n=ncb;pm_.np=np_;pm_.ch=CH;pm_.a0=A0;pm_.D0=NOPUSH?1e6:D0;pm_.SL=SL;pm_.bg=NOPUSH?0:BG;pm_.G=G;pm_.c=1/(4*M_PI*G);}
#define ENC(k,n,wd) [z setComputePipelineState:k];[z dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(wd,1,1)]
static void run(int f,int b,int p){@autoreleasepool{id<MTLCommandBuffer> c=[QU commandBuffer];
    if(f){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,bW,nil,bD1,bD2,bG1,bG2,bR,bS};for(int i=0;i<10;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else [z setBuffer:v[i] offset:0 atIndex:i];ENC(KF,pm_.np,32);[z endEncoding];}
    if(b){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,nil,nil,bD1,bD2,bG1,bG2,bA,bO};for(int i=0;i<10;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else if(i!=2)[z setBuffer:v[i] offset:0 atIndex:i];ENC(KB,(NSUInteger)pm_.n*CH,32);[z endEncoding];}
    if(p){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,bW,nil,bD1,bD2,bO};for(int i=0;i<7;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else [z setBuffer:v[i] offset:0 atIndex:i];ENC(KP,(NSUInteger)pm_.n*CH,32);[z endEncoding];}
    [c commit];[c waitUntilCompleted];if(c.error){printf("graphics chip: %s\n",[[c.error description] UTF8String]);exit(5);}}}
static double PO[3][NM],PR_[NM];
static void sums(void){double a=0,b=0,c=0;const double iG=1/(4*M_PI*G);const int e=no[1]>0,f=no[2]>0;for(int n=0;n<np_;n++){const float*p=fD[1]+4*n,*q=fD[2]+4*n;double w=fW[n]*iG,s=0;for(int d=0;d<3;d++)s+=((double)p[d]+q[d])*((double)p[d]+q[d]);a-=.5*w*s;
    if(e){double y=sqrt((double)p[0]*p[0]+(double)p[1]*p[1]+(double)p[2]*p[2])/A0;if(UON(y))b+=w*A0*A0*(Ueng(y)+Ubag(y));}if(f){double y=sqrt((double)q[0]*q[0]+(double)q[1]*q[1]+(double)q[2]*q[2])/A0;if(UON(y))c+=w*A0*A0*(Ueng(y)+Ubag(y));}}eP=a;eF[1]=b;eF[2]=c;}
static void own(void){if(!np_)cut();order();run(1,0,0);sums();potok=prcok=0;}
static void own_(int o){own();}
/* the push's potential of each halo at every bit; what going over costs, the bit's own push included, per unit of its mass */
static void prices(int full){if(!potok){run(0,1,0);for(int j=0;j<ncb;j++){double a=0,b=0;for(int g=0;g<CH;g++){a+=fO[2*(j*CH+g)];b+=fO[2*(j*CH+g)+1];}PO[1][j]=a;PO[2][j]=b;}potok=1;}
  if(full&&!prcok){run(0,0,1);const double f=A0*A0/(4*M_PI*G);for(int j=0;j<ncb;j++){double a=0;for(int g=0;g<CH;g++)a+=fO[j*CH+g];int i=cb[j],o=k[i];PR_[j]=PO[3-o][j]-PO[o][j]+f*a/m[i];}prcok=1;}}
static double dep(int q,int i){if(pos[i]<0)return 0;prices(0);return PO[q][pos[i]];}
static double prc(int i){if(pos[i]<0)return 1e30;prices(1);return PR_[pos[i]];}
/* bit i goes over to halo q: the change of the push's energy, summed anew over all points with the pulls as they now are */
static inline float kk(float r,float e){float v=1/(r+e);return (r+2.5f*e)*v*v*sqrtf(v);}
static double shift(int i,int q){const float s0=x[i][0],s1=x[i][1],s2=x[i][2],gm=G*m[i],ia=1/A0;const float*a=fD[k[i]],*b=fD[q];static float *v[4];if(!v[0])for(int g=0;g<4;g++)v[g]=malloc(4*MAXN);
  for(int n=0;n<np_;n++){const float*p=fN+4*n;float X=s0-p[0],Y=s1-p[1],Z=s2-p[2],w=gm*kk(X*X+Y*Y+Z*Z,p[3]);X*=w;Y*=w;Z*=w;const float*A=a+4*n,*B=b+4*n;float A1=A[0]-X,A2=A[1]-Y,A3=A[2]-Z,B1=B[0]+X,B2=B[1]+Y,B3=B[2]+Z;
    v[0][n]=ia*sqrtf(A[0]*A[0]+A[1]*A[1]+A[2]*A[2]);v[1][n]=ia*sqrtf(A1*A1+A2*A2+A3*A3);v[2][n]=ia*sqrtf(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);v[3][n]=ia*sqrtf(B1*B1+B2*B2+B3*B3);}
  double y=0;for(int n=0;n<np_;n++){double z=0;if(UON(v[0][n])||UON(v[1][n]))z+=(Ueng(v[1][n])+Ubag(v[1][n]))-(Ueng(v[0][n])+Ubag(v[0][n]));if(UON(v[2][n])||UON(v[3][n]))z+=(Ueng(v[3][n])+Ubag(v[3][n]))-(Ueng(v[2][n])+Ubag(v[2][n]));y+=fW[n]*z;}return y*A0*A0/(4*M_PI*G);}
static void carry(int i,int q){const float s0=x[i][0],s1=x[i][1],s2=x[i][2],gm=G*m[i];float*a=fD[k[i]],*b=fD[q];
  for(int n=0;n<np_;n++){const float*p=fN+4*n;float X=s0-p[0],Y=s1-p[1],Z=s2-p[2],w=gm*kk(X*X+Y*Y+Z*Z,p[3]);a[4*n]-=X*w;a[4*n+1]-=Y*w;a[4*n+2]-=Z*w;b[4*n]+=X*w;b[4*n+1]+=Y*w;b[4*n+2]+=Z*w;}}
static int RAW=0;
static void fastf(void){if(!np_)cut();order();run(1,1,0);double S[3]={0},M=0;stiff=0;for(int i=0;i<N;i++)as_[i][0]=as_[i][1]=as_[i][2]=0;
  for(int j=0;j<ncb;j++){int i=cb[j];double a=0,b=0;for(int g=0;g<CH;g++){const float*p=fA+4*(j*CH+g);for(int d=0;d<3;d++)as_[i][d]+=p[d];a+=fO[2*(j*CH+g)];b+=fO[2*(j*CH+g)+1];}PO[1][j]=a;PO[2][j]=b;M+=m[i];for(int d=0;d<3;d++)S[d]+=m[i]*as_[i][d];}
  if(!RAW)for(int j=0;j<ncb;j++)for(int d=0;d<3;d++)as_[cb[j]][d]-=S[d]/M;potok=1;prcok=0;float z=0;for(int n=0;n<np_;n++)if(fS[n]>z)z=fS[n];stiff=z;
  for(int q=1;q<3;q++)for(int j=0;j<no[q];j++){int i=ord[q][j];if(pos[i]>=0)continue;double r2=0;for(int d=0;d<3;d++)r2+=x[i][d]*x[i][d];for(int d=0;d<3;d++)as_[i][d]=-G*M*x[i][d]/(r2*sqrt(r2));}}
/* new cubes; what that does to the energy is added up */
static void recut(void){own();double E=eP+eF[1]+eF[2];cut();own();E=eP+eF[1]+eF[2]-E;jump+=E;jumpa+=fabs(E);}
static double itp(const double*r,const double*y,int n,double z){if(z<=r[0])return y[0];if(z>=r[n-1])return y[n-1];int a=0,b=n-1;while(b-a>1){int s=(a+b)/2;if(r[s]<=z)a=s;else b=s;}return y[a]+(y[b]-y[a])*(z-r[a])/(r[b]-r[a]+1e-30);}
/* ---- touches between near neighbours */
static int moves(int i){double w=0;for(int d=0;d<3;d++){double e=v[i][d]-V[k[i]][d];w+=e*e;}return w>=LINE*LINE;}
/* going over and breaking change the push's energy; what the first-order price leaves open is taken from (or given to) the warmth of those who changed, so the books close */
/* OWH8: a halo of calm mass N has the energy -csz(N), the same for every bit wherever it lies. SIZE: a bit goes over if that sets energy free; what is free becomes warmth; warmth never pays */
static int SIZE=0,JOINT=0;static double ALPHA=0,VF=1,MN_[3],fells=0;static long back=0,held=0;
static double csz(double n){return n>0?2./3*ALPHA*sqrt(G*A0)*n*sqrt(n):0;}
static void masses(void){MN_[1]=MN_[2]=0;for(int i=0;i<N;i++)if(t[i]==1)MN_[k[i]]+=m[i];}
static double dcs(int a,int b,double q){return (csz(MN_[b]+q)+csz(MN_[a]-q)-csz(MN_[b])-csz(MN_[a]))/q;}
static double lone_(int a,double q){return (csz(MN_[a])-csz(MN_[a]-q))/q;}
/* what is set free if bit i goes over to halo q, its own push included; y: what the push's energy costs. Undone if nothing is */
static long undone=0,joins;static double RF=0;
static int FORCE=0,LG[2*NM],nlg=0;
static double goes(int i,int q,double*y){if(pos[i]<0)return 0;const int l=k[i];double z=m[i]*dcs(l,q,m[i]);*y=shift(i,q);z-=*y;
  if(z>0||FORCE){carry(i,q);k[i]=q;MN_[l]-=m[i];MN_[q]+=m[i];joins++;RF+=*y;PR_[pos[i]]=-*y/m[i];return z;}PR_[pos[i]]=*y/m[i];undone++;return 0;}
static long pairs=0;static int chg[4*NM],nch=0;static double paid=0,owed=0,lent=0;static int COLL=1;
/* OWH5: only the motion of the two bits against each other pays. gain: motion lost in this round, on its way to becoming warmth */
static int MOTION=0;static long poor=0,fell=0;static double gain[NM],owmax=0;
/* ---- LBL2: whose is a bit? Everything is read at the head of a round of touches, from the calm charge of each halo alone, at the place of the bit:
   P the climb out of the halo's own calm charge (Newton), u the frame that its push carries (its bits' speeds, weighted with mass x depth of push over distance), D its own pull over a0, vr^2 = r a0 E(D), r from the halo's middle;
   Y the depth of its push without the wall, H (dep) the height of a bit of that halo there, wall included */
static int RULE=0,YOK=0;static double YO[3][NM];static float SA[3][8][NM];static int SI[3][NM],SN[3];static long letgo=0,bothrest=0,opens=0,notheld=0,heals=0,even7=0;
typedef struct{double P,D,vr,u[3];}OF_;
static void heads(void){if(YOK)return;float b=pm_.bg;pm_.bg=0;run(1,1,0);for(int j=0;j<ncb;j++){double a=0,c_=0;for(int g=0;g<CH;g++){a+=fO[2*(j*CH+g)];c_+=fO[2*(j*CH+g)+1];}YO[1][cb[j]]=a;YO[2][cb[j]]=c_;}pm_.bg=b;run(1,0,0);
  for(int q=1;q<3;q++){int n=0;for(int j=0;j<no[q];j++){int i=ord[q][j];if(pos[i]<0)continue;for(int d=0;d<3;d++){SA[q][d][n]=x[i][d];SA[q][4+d][n]=v[i][d];}SA[q][3][n]=m[i];SA[q][7][n]=m[i]*YO[q][i];SI[q][n]=i;n++;}SN[q]=n;}YOK=1;}
static void ownf(const double*z,int q,OF_*o){const float X0=z[0],Y0_=z[1],Z0=z[2],e2=ES*ES;const float*restrict a=SA[q][0],*restrict b=SA[q][1],*restrict c_=SA[q][2],*restrict M=SA[q][3],*restrict p=SA[q][4],*restrict r=SA[q][5],*restrict s=SA[q][6],*restrict y=SA[q][7];float f=0,e=0,J0=0,J1=0,J2=0,g0=0,g1=0,g2=0;const int n=SN[q];
#pragma clang loop vectorize(enable) interleave_count(4)
  for(int j=0;j<n;j++){float ex=a[j]-X0,ey=b[j]-Y0_,ez=c_[j]-Z0,q2=ex*ex+ey*ey+ez*ez,w=q2>0?1.f/sqrtf(q2+e2):0,h=M[j]*w,l=y[j]*w,t_=h*w*w;f+=h;e+=l;J0+=l*p[j];J1+=l*r[j];J2+=l*s[j];g0+=t_*ex;g1+=t_*ey;g2+=t_*ez;}
  o->P=G*f;if(!(e>0)){o->u[0]=V[q][0];o->u[1]=V[q][1];o->u[2]=V[q][2];}else{o->u[0]=J0/e;o->u[1]=J1/e;o->u[2]=J2/e;}o->D=G*sqrt((double)g0*g0+(double)g1*g1+(double)g2*g2)/A0;double R2=0;for(int d=0;d<3;d++)R2+=(z[d]-c[q][d])*(z[d]-c[q][d]);o->vr=sqrt(sqrt(R2)*A0*xE(o->D,D0,SL));}
static inline double sq3(const double*a,const double*b){double s=0;for(int d=0;d<3;d++)s+=(a[d]-b[d])*(a[d]-b[d]);return s;}
static void touch(double h){if(NOTOUCH)return;nlg=0;YOK=0;if(RULE&&no[1]&&no[2])heads();static double uw[NM];if(SIZE){masses();memcpy(uw,u,sizeof(double)*N);}mk(&Q,3,12);if(Q.n<2)return;nch=0;paid=0;static double u0_[NM];if(MOTION){memset(gain,0,sizeof(double)*N);memcpy(u0_,u,sizeof(double)*N);}RF=0;const double F0=0;double mm=0;int ch=0;
  for(int e=0;e<Q.nd;e++){ND*d=Q.d+e;int n=d->n;if(n<4)continue;int*ix=Q.ix+d->a;double lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30};for(int j=0;j<n;j++)for(int q=0;q<3;q++){double z=x[ix[j]][q];if(z<lo[q])lo[q]=z;if(z>hi[q])hi[q]=z;}
    double f=(n-2.)/n,iv=f*f*f/((hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])),w=.5*n*(n-1)*(1+CAL/n)*X.k*m[ix[0]]*h*iv;long J=(long)w;if(U01()<w-J)J++;if(J>40*n)J=40*n;
    while(J-->0){int a=(int)(U01()*n),b=(int)(U01()*(n-1));if(b>=a)b++;int i=ix[a],j=ix[b];if(t[i]!=1||t[j]!=1)continue;double w2=0,dv[3];for(int q=0;q<3;q++){dv[q]=v[i][q]-v[j][q];w2+=dv[q]*dv[q];}pairs++;
      double need=0;if(SIZE&&w2>=X.wb*X.wb){need=lone_(k[i],m[i])+lone_(k[j],m[j]);if(.25*w2<need-dep(k[i],i)-dep(k[j],j)){held++;need=-1;}}if(w2>=X.wb*X.wb&&need>=0){double a=dep(k[i],i),o=dep(k[j],j);if(SIZE){double le=need-a-o;if(le<0)le=0;double f=1-sqrt(1-4*le/w2);for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}MN_[k[i]]-=m[i];MN_[k[j]]-=m[j];if(need<a+o){u[i]+=.5*(a+o-need);u[j]+=.5*(a+o-need);}}else{u[i]+=a;u[j]+=o;}paid-=m[i]*a+m[j]*o;chg[nch++]=i;chg[nch++]=j;{sums();double b_=eF[1]+eF[2];t[i]=t[j]=2;brk++;ch=1;lists();own();RF+=eF[1]+eF[2]-b_;}continue;}
      int ot=k[i]!=k[j];
      if(RULE&&ot){const int A=k[i],B=k[j];int mi=0,mj=0,li=0,lj=0,dd=0;OF_ ia,ib,ja,jb;heads();
        if(RULE==2){double ya=.5*(YO[A][i]+YO[A][j]),yb=.5*(YO[B][i]+YO[B][j]);if(!(.5*w2<(ya<yb?ya:yb))){rests++;continue;}mi=mj=1;}
        else{ownf(x[i],A,&ia);ownf(x[i],B,&ib);ownf(x[j],B,&jb);ownf(x[j],A,&ja);
          int hi=.5*sq3(v[i],ia.u)+dep(A,i)<ia.P,hi2=.5*sq3(v[i],ib.u)<ib.P,hj=.5*sq3(v[j],jb.u)+dep(B,j)<jb.P,hj2=.5*sq3(v[j],ja.u)<ja.P;
          int oi=36*sq3(ia.u,ib.u)<=pow(fmin(ia.vr,ib.vr),2),oj=36*sq3(ja.u,jb.u)<=pow(fmin(ja.vr,jb.vr),2);if(RULE==3)oi=oj=0;
          int ri=36*sq3(v[i],ia.u)<=ia.vr*ia.vr,rj=36*sq3(v[j],jb.u)<=jb.vr*jb.vr;if((ri||rj)&&!(oi&&oj)){bothrest++;continue;}
          if(oi&&oj)opens++;if(!hi||!hj)notheld++;mi=hi2&&(!hi||oi);mj=hj2&&(!hj||oj);if(RULE==3)mi=mj=0;if(RULE==4){mi=mj=1;}
          li=!hi&&!mi&&ia.D<.5*D0;lj=!hj&&!mj&&jb.D<.5*D0;dd=1;}
        for(int q=0;q<3;q++){v[i][q]-=.5*X.q*dv[q];v[j][q]+=.5*X.q*dv[q];}double E=.25*X.q*(2-X.q)*w2;soft++;warmth+=m[i]*E;cross++;u[i]+=.5*E;u[j]+=.5*E;
        if(NOJOIN||RULE==3)mi=mj=0;if(mi||mj){double Yi=prc(i),Yj=prc(j);int f7=0;
          if(dd&&RULE==1){if(mi&&fabs(PO[B][pos[i]]-PO[A][pos[i]])<KMS*KMS){if(ib.P>ia.P)f7|=1;else mi=0;}if(mj&&fabs(PO[A][pos[j]]-PO[B][pos[j]])<KMS*KMS){if(ja.P>jb.P)f7|=2;else mj=0;}}
          double gi=mi?-Yi:-1e300,gj=mj?-Yj:-1e300;int S=gi>gj?i:j,P=S==i?j:i,force=S==i?f7&1:f7&2;if((S==i?mi:mj)&&((S==i?gi:gj)>0||force)){double y,z;FORCE=force!=0;int was=k[S];z=goes(S,k[P],&y);FORCE=0;if(k[S]!=was){if(force)even7++;u[S]+=.5*z/m[S];u[P]+=.5*z/m[P];paid+=y;chg[nch++]=S;ch=1;if(S==i)li=0;else lj=0;}}}
        if(RULE==1){if(li)LG[nlg++]=i;if(lj)LG[nlg++]=j;}continue;}
      if(ot&&!(moves(i)&&moves(j))){rests++;continue;}
      if(MOTION){double Y=-1,Em=.25*w2,L=Em*X.q*(2-X.q);int S=i,P=j,go=0;if(ot){cross++;double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);S=Yi>Yj?i:j;P=S==i?j:i;Y=S==i?Yi:Yj;go=!NOJOIN&&Y>=0&&Em>=Y;if(!go)poor++;}
        if(go&&Y>L)L=Y;double f=Em>0?1-sqrt(1-L/Em):0;for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}soft++;double E=L-(go?Y:0);if(E<0)E=0;gain[i]+=.5*E;gain[j]+=.5*E;if(go){paid+=m[S]*Y;chg[nch++]=S;k[S]=k[P];joins++;ch=1;}continue;}
      for(int q=0;q<3;q++){v[i][q]-=.5*X.q*dv[q];v[j][q]+=.5*X.q*dv[q];}double E=.25*X.q*(2-X.q)*w2;soft++;warmth+=m[i]*E;
      if(!ot){u[i]+=.5*E;u[j]+=.5*E;continue;}cross++;
      double Yi=prc(i),Yj=prc(j);if(SIZE){u[i]+=.5*E;u[j]+=.5*E;double gi=dcs(k[i],k[j],m[i])-Yi,gj=dcs(k[j],k[i],m[j])-Yj,g=gi>gj?gi:gj,b=gi>gj?gj:gi;int S=gi>gj?i:j,P=S==i?j:i;if(b<0&&.25*w2>=-b)back++;if(!NOJOIN&&g>0){double y,z=goes(S,k[P],&y);if(z>0){u[S]+=.5*z/m[S];u[P]+=.5*z/m[P];paid+=y;chg[nch++]=S;ch=1;}}continue;}int S=Yi>Yj?i:j,P=S==i?j:i;double Y=S==i?Yi:Yj;u[S]+=E;
      if(!NOJOIN&&Y>=0&&u[S]+u[P]>=Y){if(u[S]>=Y)u[S]-=Y;else{u[P]-=Y-u[S];u[S]=0;}warmth-=m[S]*Y;paid+=m[S]*Y;chg[nch++]=S;k[S]=k[P];joins++;ch=1;}}
    if(!NOJOIN&&!MOTION&&!RULE){int z[3]={0};for(int j=0;j<n;j++)if(t[ix[j]]==1)z[k[ix[j]]]++;int g=z[1]>=z[2]?1:2,l=3-g;if(z[l]&&z[g]>z[l])for(int j=0;j<n;j++){int i=ix[j];if(t[i]!=1||k[i]!=l||moves(i))continue;double Y=prc(i);if(SIZE){double w=0;for(int d=0;d<3;d++){double e=v[i][d]-V[g][d];w+=e*e;}double z_=dcs(l,g,m[i])-Y;if(w<LINE*LINE&&z_>0){double y,z=goes(i,g,&y);if(z>0){u[i]+=z/m[i];paid+=y;chg[nch++]=i;ch=1;}}continue;}if(Y>=0&&u[i]>=Y){u[i]-=Y;warmth-=m[i]*Y;paid+=m[i]*Y;chg[nch++]=i;k[i]=g;joins++;ch=1;}}}}
  /* LBL2: let go, all of a round at once. rule 1: those noted above. rule 2: every calm bit outside the outermost sphere about its halo's middle where the halo's own pull is half the threshold */
  if(RULE==2&&!NOJOIN)for(int q=1;q<3;q++){static double rr[NM];static int id[NM];int n=0;for(int j=0;j<no[q];j++){int i=ord[q][j];if(k[i]==q&&t[i]==1){id[n++]=i;rr[i]=sqrt(sq3(x[i],c[q]));}}if(!n)continue;qsort_b(id,n,sizeof(int),^(const void*a,const void*b){double z=rr[*(int*)a]-rr[*(int*)b];return z<0?-1:z>0;});double M=0,RO=0;for(int j=0;j<n;j++){M+=m[id[j]];if(G*M/(rr[id[j]]*rr[id[j]]+1e-12)/A0>=.5*D0)RO=rr[id[j]];}for(int j=n-1;j>=0&&rr[id[j]]>RO;j--)LG[nlg++]=id[j];}
  if(nlg){int any=0;double b_=0;for(int g=0;g<nlg;g++){int i=LG[g];if(t[i]!=1)continue;if(!any){lists();own();sums();b_=eF[1]+eF[2];any=1;}}
    for(int g=0;g<nlg;g++){int i=LG[g];if(t[i]!=1)continue;double a=dep(k[i],i);if(a<0){if(u[i]>=-a){u[i]+=a;paid-=m[i]*a;}}else{u[i]+=a;paid-=m[i]*a;}t[i]=2;letgo++;chg[nch++]=i;}
    if(any){lists();own();RF+=eF[1]+eF[2]-b_;ch=1;}}
  if(MOTION){double o=owed,W=0;if(ch){lists();own();o+=eF[1]+eF[2]-F0-paid;}for(int i=0;i<N;i++)W+=m[i]*gain[i];double f=0;if(o>0&&W>0){f=o<W?o/W:1;o-=f*W;}if(o<0&&nch){for(int g=0;g<nch;g++)u[chg[g]]-=o/nch/m[chg[g]];o=0;}for(int i=0;i<N;i++)u[i]+=(1-f)*gain[i];owed=o;if(fabs(o)>owmax)owmax=fabs(o);for(int i=0;i<N;i++)if(u[i]<u0_[i])fell++;return;}
  if(ch){lists();double F1=RF;
    double o=F1-F0-paid+owed;for(int g=0;g<nch&&fabs(o)>0;g++){int i=chg[g];double y=o/(nch-g)/m[i];if(y>u[i])y=u[i];u[i]-=y;o-=m[i]*y;}lent+=o;if(COLL&&o>0){double w=0;for(int i=0;i<N;i++)if(t[i]==1)w+=m[i]*u[i];double f=o<w?o/w:1;for(int i=0;i<N;i++)if(t[i]==1)u[i]*=1-f;o-=f*w;}owed=o;}if(SIZE)for(int i=0;i<N;i++)if(u[i]<uw[i])fells+=m[i]*(uw[i]-u[i]);}
/* addendum A: heat runs freely, the warmth of each halo is spread evenly over its own calm charge */
static int FREE=0;static void even(void){for(int q=1;q<3;q++)if(no[q]){double w=0,M=0;for(int j=0;j<no[q];j++){int i=ord[q][j];w+=m[i]*u[i];M+=m[i];}for(int j=0;j<no[q];j++)u[ord[q][j]]=w/M;}}
/* ---- books */
static void books(double*o){double K=0,P=0,W=0;P=direct(1);for(int i=0;i<N;i++){K+=.5*m[i]*(v[i][0]*v[i][0]+v[i][1]*v[i][1]+v[i][2]*v[i][2]);W+=m[i]*u[i];}
  own();if(SIZE){masses();W-=csz(MN_[1])+csz(MN_[2]);}o[0]=K;o[1]=P+eP;o[2]=eF[1]+eF[2];o[3]=W;}
/* ---- a galaxy at rest on the law */
static double hern(double M,double a,double r){double z=r/(r+a);return M*z*z;}
static double calmD(double gN){double lo=D0,hi=50;for(int g=0;g<80;g++){double D=.5*(lo+hi);if(xE(D,D0,SL)-D-gN/A0>0)hi=D;else lo=D;}return .5*(lo+hi);}
static double edge(double M,double a){double y=.08*.08/1.08,R=1;for(int g=0;g<300;g++)R=sqrt(G*hern(M,a,R)/(A0*y));return R;}
/* D13: the warmth by radius that halos have which grew in HOP4's program, 5e9 Msun; radii go with the root of the mass */
static int PROF=0;static double A0RAW=0;static const double PRr[10]={.35,1.1,2,3.25,5,7.5,11,16,22.5,30},PRu[2][10]={{.17,.24,.43,.71,.76,.82,.89,.89,.74,.70},{.18,.24,.40,.73,.80,.81,.92,.93,.74,.79}};
/* OWH7, D4: the same for halves of 5e9, 5e10 and 1.5e11 Msun, by the share of each halo's own R; canonical, then alt */
static const double PSr[10]={.0105,.0325,.059,.096,.148,.222,.3255,.4735,.6655,.8845},PSm[3]={5e9,5e10,1.5e11},PSu[2][3][10]={
  {{.17,.24,.43,.71,.76,.82,.89,.89,.74,.70},{.19,.40,.59,.66,.72,.81,.79,.59,.50,.56},{.20,.51,.60,.65,.72,.69,.68,.47,.39,.43}},
  {{.17,.23,.38,.65,.80,.81,.90,.95,.79,.74},{.18,.32,.59,.70,.72,.79,.84,.67,.54,.60},{.19,.46,.63,.68,.69,.74,.77,.51,.44,.50}}};
static double grownu(double M,double s){int f=A0RAW>1.03e-10,b=M>PSm[1];double z=M<=PSm[0]?0:M>=PSm[2]?1:log(M/PSm[b])/log(PSm[b+1]/PSm[b]);return (1-z)*itp(PSr,PSu[f][b],10,s)+z*itp(PSr,PSu[f][b+1],10,s);}
static double galaxy(double M,double a,int nc,int ns,double u0,int mark){double R=edge(M,a),Ms=hern(M,a,R),Mc=0;static double tr[4001],tc[4001],sg[4001];int nt=4000;
  for(int j=0;j<=nt;j++){double r=R*pow(1e-4,1-j/(double)nt),g=G*hern(M,a,r)/(r*r+EP2);tr[j]=r;tc[j]=calmD(g)*A0*(r*r+EP2)/G;}Mc=tc[nt];double s=0;sg[nt]=0;
  for(int j=nt-1;j>=0;j--){double r=.5*(tr[j]+tr[j+1]),g=G*(hern(M,a,r)+.5*(tc[j]+tc[j+1]))/(r*r),ro=1/(r*pow(r+a,3));s+=ro*g*(tr[j+1]-tr[j]);sg[j]=sqrt(s*tr[j]*pow(tr[j]+a,3));}
  int n0=N;for(int i=0;i<nc;i++){int h=i/2;double f=(h+.5)/(nc/2)*Mc,r,z,ph,q;if(i%2==0){int lo=0,hi=nt;while(hi-lo>1){int b=(lo+hi)/2;if(tc[b]<f)lo=b;else hi=b;}r=f<=tc[0]?tr[0]*sqrt(f/tc[0]):tr[lo]+(f-tc[lo])/(tc[hi]-tc[lo])*(tr[hi]-tr[lo]);z=2*U01()-1;ph=2*M_PI*U01();q=sqrt(1-z*z);x[N][0]=r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;}else for(int d=0;d<3;d++)x[N][d]=-x[N-1][d];
    v[N][0]=v[N][1]=v[N][2]=0;m[N]=Mc/nc;u[N]=u0;t[N]=1;k[N]=mark;N++;}
  double fR=sqrt(Ms/M);for(int i=0;i<ns;i++){if(i%2==0){double z=fR*sqrt((i/2+U01())/(ns/2)),r=a*z/(1-z),ph=2*M_PI*U01(),w=2*U01()-1,q=sqrt(1-w*w);double S=itp(tr,sg,nt+1,r);x[N][0]=r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*w;for(int d=0;d<3;d++)v[N][d]=S*fmax(-2.2,fmin(2.2,gau()));}else for(int d=0;d<3;d++){x[N][d]=-x[N-1][d];v[N][d]=-v[N-1][d];}
    m[N]=Ms/ns;u[N]=0;t[N]=0;k[N]=mark;N++;}
  c[mark][0]=c[mark][1]=c[mark][2]=0;for(int i=n0;i<N;i++)if(t[i]==0)m[i]*=1-CORE;anc[mark]=N;for(int d=0;d<3;d++)x[N][d]=v[N][d]=0;m[N]=CORE*Ms;u[N]=0;t[N]=0;k[N]=mark;N++;if(PROF)for(int i=n0;i<N;i++)if(t[i]==1){double q=sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]);u[i]=sqrt(G*M*A0)*(PROF==2?grownu(M,q/R):itp(PRr,PRu[A0RAW>1.03e-10],10,q*sqrt(5e9/M)));}return Mc+Ms;}
static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
int main(int ac,char**av){double seed=1,rp=0,tend=6.5,h=5e-4,kc=500,wb=900,q=.15,one=0,nc=4000,ns=4000,uf=.5,tr=0,test=0,ah=0,resp=2,tq=0,FS=0,knot=0,lump=0,lr=40;
  for(int i=1;i<ac;i++){char*s=av[i],*e=strchr(s,'=');if(!e){printf("unknown %s\n",s);return 3;}double z=atof(e+1);*e=0;
#define P_(n,w) else if(!strcmp(s,n))w=z;
    if(0);P_("mb",MB)P_("a0",A0)P_("rp",rp)P_("seed",seed)P_("tend",tend)P_("h",h)P_("k",kc)P_("wb",wb)P_("q",q)P_("one",one)P_("nc",nc)P_("ns",ns)P_("uf",uf)P_("tr",tr)P_("test",test)P_("nojoin",NOJOIN)P_("notouch",NOTOUCH)P_("rest",REST)P_("ah",ah)P_("resp",resp)P_("es",ES)P_("hc",HC)P_("th",TH)P_("lf",LF)P_("cal",CAL)P_("coll",COLL)P_("core",CORE)P_("eta",ETA)P_("free",FREE)P_("motion",MOTION)P_("hmin",HMIN)P_("rs",RS)P_("lb",LB)P_("calm0",tq)P_("f",FS)P_("knot",knot)P_("lump",lump)P_("lr",lr)P_("size",SIZE)P_("rule",RULE)P_("eps",EPS)P_("bag",BG)P_("lh",LH)P_("hm",HM)P_("bl",BL)P_("bv",BV)P_("nref",NREF)P_("rc",RC)P_("em",EM)P_("ep",EPT)P_("keep",KEEP)P_("alpha",ALPHA)P_("vf",VF)P_("joint",JOINT)P_("prof",PROF)else{printf("unknown %s\n",s);return 3;}}
  A0RAW=A0;A0*=3.15576e16*3.15576e16/3.08568e19;setup();X.k=kc*CM*200*KMS;X.wb=wb*KMS;X.q=q;X.G=G;X.a0=A0;X.e2=EP2;X.bg=0;X.D0=D0;X.sl=SL;LINE=REST*pow(G*MB*A0,.25);X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int i=0;i<20;i++)U01();
  if(test==2){NCT=one?1:2;double off=one?0:rp*20;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);if(!one){int n1=N;galaxy(MB*.6,8/(1+sqrt(2.)),(int)nc,200,0,2);for(int i=n1;i<N;i++){x[i][0]+=off;x[i][1]-=.3*off;}c[2][0]=off;c[2][1]=-.3*off;for(int i=0;i<N;i++)if(t[i]==1&&U01()<.3)k[i]=3-k[i];}
    lists();for(int i=0;i<N;i++)if(t[i]==1){x[i][0]*=1.1;x[i][1]+=.002*x[i][0]*x[i][0];x[i][2]*=.8;}middles();fastf();double worst=0,wy=0,Sx[3]={0};for(int i=0;i<N;i++)for(int d=0;d<3;d++)Sx[d]+=m[i]*as_[i][d];
    for(int g=0;g<12;g++){int i=cb[(int)(U01()*ncb)];double a[3],b[3],nn=0,dd=0;fastf();memcpy(a,as_[i],24);double y1=dep(1,i),y2=dep(2,i),e=1e-3*sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]);
      for(int d=0;d<3;d++){double z=x[i][d];x[i][d]=z+e;own();double p=eP+eF[1]+eF[2];x[i][d]=z-e;own();double o=eP+eF[1]+eF[2];x[i][d]=z;b[d]=-(p-o)/(2*e*m[i]);dd+=(a[d]-b[d])*(a[d]-b[d]);nn+=b[d]*b[d];}double q=sqrt(dd/nn);if(q>worst)worst=q;
      double M=m[i],w1,w2;m[i]=M*1.001;own();w1=eF[k[i]];m[i]=M*.999;own();w2=eF[k[i]];m[i]=M;double yy=(w1-w2)/(.002*M),yo=k[i]==1?y1:y2,qy=fabs(yy/yo-1);if(qy>wy)wy=qy;printf("  r %.1f force/slope off by %.1e, push's potential by %.1e\n",e*1e3,q,qy);}
    fastf();books((double[4]){0});printf("SLOPE worst %.2e, potential %.1e, whole force %.1e of one bit's\n",worst,wy,(fabs(Sx[0])+fabs(Sx[1])+fabs(Sx[2]))/m[cb[50]]/fabs(as_[cb[50]][0]));return 0;}
  /* known answer 1: the slope of the energy */
  if(test==3){NCT=2;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);int n1=N;galaxy(MB*.6,8/(1+sqrt(2.)),(int)nc,200,0,2);double off=rp*20;for(int i=n1;i<N;i++){x[i][0]+=off;x[i][1]-=.3*off;}for(int i=0;i<N;i++)if(t[i]==1&&U01()<.3)k[i]=3-k[i];
#define KD(r,e) (((r)+2.5*(e))/(((r)+(e))*((r)+(e))*sqrt((r)+(e))))
    for(int i=0;i<N;i++)if(t[i]==1){x[i][0]*=1.1;x[i][1]+=.002*x[i][0]*x[i][0];x[i][2]*=.8;}lists();cut();RAW=1;fastf();double (*Z)[6]=calloc(np_,48);
    for(int n=0;n<np_;n++)for(int j=0;j<ncb;j++){int i=cb[j];double s[3],r=0;for(int d=0;d<3;d++){s[d]=x[i][d]-fN[4*n+d];r+=s[d]*s[d];}r=G*m[i]*KD(r,fN[4*n+3]);for(int d=0;d<3;d++)Z[n][3*(k[i]-1)+d]+=r*s[d];}
    double worst=0,wy=0;for(int g=0;g<16;g++){int j=(int)(U01()*ncb),i=cb[j],o=3*(k[i]-1);double b[3],nn=0,dd=0,R=sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]),e=1e-3*R;
      for(int d=0;d<3;d++){double W[2]={0,0};for(int n=0;n<np_;n++){double p0[3],r0=0;for(int h_=0;h_<3;h_++){p0[h_]=x[i][h_]-fN[4*n+h_];r0+=p0[h_]*p0[h_];}r0=G*m[i]*KD(r0,fN[4*n+3]);
            for(int u=0;u<2;u++){double p1[3],r1=0,q_[6];for(int h_=0;h_<3;h_++){p1[h_]=p0[h_]+(h_==d?(u?e:-e):0);r1+=p1[h_]*p1[h_];}r1=G*m[i]*KD(r1,fN[4*n+3]);memcpy(q_,Z[n],48);for(int h_=0;h_<3;h_++)q_[o+h_]+=r1*p1[h_]-r0*p0[h_];
              double s=0,a=0,c_=0;for(int h_=0;h_<3;h_++){s+=(q_[h_]+q_[3+h_])*(q_[h_]+q_[3+h_]);a+=q_[h_]*q_[h_];c_+=q_[3+h_]*q_[3+h_];}W[u]+=fW[n]/(4*M_PI*G)*(A0*A0*((Ueng(sqrt(a)/A0)+Ubag(sqrt(a)/A0))+(Ueng(sqrt(c_)/A0)+Ubag(sqrt(c_)/A0)))-.5*s);}}
        b[d]=-(W[1]-W[0])/(2*e*m[i]);dd+=(as_[i][d]-b[d])*(as_[i][d]-b[d]);nn+=b[d]*b[d];}
      double q=sqrt(dd/nn);if(q>worst)worst=q;prices(1);double y=shift(i,3-k[i])/m[i],p=PR_[j],w=fabs(y/p-1);if(w>wy)wy=w;printf("  r %.1f force against slope off by %.1e; price of going over, summed anew %.4e, from the chip %.4e\n",R,q,y,p);}
    printf("SLOPE worst %.2e, price %.1e, points %d\n",worst,wy,np_);return 0;}
  /* known answer 2: a round lump far from a galaxy, pull and push against the round sums. lump: its share of the galaxy's calm charge, lr: its edge */
  if(test==4){NCT=1;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);int n1=N;double mb=m[0],C[2][3]={{0,0,0},{250,0,0}};int nl=(int)(lump*nc);if(one)n1=0,N=0;C[1][0]=one?0:250;for(int i=0;i<nl;i++){double r=lr*sqrt((i+.5)/nl),z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=C[1][0]+r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb;u[N]=0;t[N]=1;k[N]=1;N++;}
    lists();cut();RAW=1;static double al[NM][3],pl[NM][3];fastf();memcpy(al,as_,sizeof(al));NOPUSH=1;fastf();memcpy(pl,as_,sizeof(pl));printf("points %d, cubes %d\n",np_,nleaf);double worst=0;
    for(int o=0;o<2;o++){int a=o?n1:0,b=o?N:n1,n=0;static int id[NM];static double rr[NM];for(int i=a;i<b;i++)if(t[i]==1){id[n]=i;rr[i]=0;for(int d=0;d<3;d++)rr[i]+=(x[i][d]-C[o][d])*(x[i][d]-C[o][d]);rr[i]=sqrt(rr[i]);n++;}for(int i=1;i<n;i++){int z=id[i],j=i-1;while(j>=0&&rr[id[j]]>rr[z]){id[j+1]=id[j];j--;}id[j+1]=z;}
      for(int g=0;g<n;){int e=g<100?100:(int)(g*1.35);if(e>n||n-e<.1*n)e=n;double P=0,Q=0,p=0,q=0,R=0,sc=0;for(int j=g;j<e;j++){int i=id[j];double r=rr[i],D=G*(j+.5)*mb/(r*r),w=0,s=0;for(int d=0;d<3;d++){double n_=(x[i][d]-C[o][d])/r;w+=pl[i][d]*n_;s+=(al[i][d]-pl[i][d])*n_;}P+=w;Q+=s;p-=D;q+=A0*xE(D/A0,D0,SL);R+=r;double t2=0;for(int d=0;d<3;d++)t2+=al[i][d]*al[i][d];sc+=t2;}int c=e-g;
        printf("  %s r %.1f kpc, bits within %d: pull %.4f a0 (round %.4f, off %+.3f), push %.4f (round %.4f, off %+.3f); push less pull %+.4f (round %+.4f), scatter of one bit %.4f\n",o?"lump":"galaxy",R/c,g+c/2,P/c/A0,p/c/A0,P/p-1,Q/c/A0,q/c/A0,q>0?Q/q-1:0,(P+Q)/c/A0,(p+q)/c/A0,sqrt(sc/c)/A0);if(o&&g>=100){if(fabs(P/p-1)>worst)worst=fabs(P/p-1);if(q>0&&fabs(Q/q-1)>worst)worst=fabs(Q/q-1);}g=e;}}
    printf("LUMP worst beyond 100 bits %.3f\n",worst);return 0;}
  /* known answer 3: the new energy of a lone round halo, and what one more bit costs, by where it is put */
  if(test==5){NCT=1;double R_=edge(MB,8/(1+sqrt(2.)));{double z=MB;double a_=(z<3e9?2.:z<3e10?4.:z<2e11?8.:11.)/(1+sqrt(2.));R_=edge(z,a_);galaxy(z,a_,(int)nc,200,0,1);}double sh[3];for(int d=0;d<3;d++)sh[d]=R_*(U01()-.5);for(int i=0;i<N;i++)for(int d=0;d<3;d++)x[i][d]+=sh[d];for(int d=0;d<3;d++)c[1][d]=sh[d];
    int n1=N;const double mb=m[0];double rr[12];for(int g=0;g<12;g++){rr[g]=g<10?R_*(.05+.1*g):g==10?1.6*R_:2.5*R_;double z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=sh[0]+rr[g]*q*cos(ph);x[N][1]=sh[1]+rr[g]*q*sin(ph);x[N][2]=sh[2]+rr[g]*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb*1e-6;u[N]=0;t[N]=1;k[N]=1;N++;}
    lists();cut();double M=0,Mr=0;for(int i=0;i<n1;i++)if(t[i]==1)M+=m[i];own();prices(0);static double y1[12];double e1=eF[1];for(int g=0;g<12;g++)y1[g]=PO[1][pos[n1+g]];double b_=BG;BG=0;own();prices(0);double e0=eF[1],s=sqrt(G*A0*M);BG=b_;
    printf("VOLUME edge %.1f, points %d: energy over 2 (G a0)^(1/2) N^(3/2) %.4f; one more bit over 3 (G a0 N)^(1/2):",R_,np_,-(e1-e0)/(2*s*M));for(int g=0;g<12;g++)printf(" %.3f",-(y1[g]-PO[1][pos[n1+g]])/(3*s));printf("\n");return 0;}
  if(test==1){N=(int)nc;double L=100,M=1e11,S=50*KMS,P0[3]={0},P1[3]={0};LINE=0;for(int i=0;i<N;i++){t[i]=1;k[i]=1;m[i]=M/N;u[i]=0;for(int d=0;d<3;d++)v[i][d]=S*gau();}NOJOIN=1;double want=0;for(int g=0;g<600;g++){for(int i=0;i<N;i++)for(int d=0;d<3;d++)x[i][d]=L*(U01()-.5);lists();if(!g){for(int i=0;i<N;i++)for(int d=0;d<3;d++)P0[d]+=v[i][d];anc[1]=0;}double dt=2e-2;want+=.5*N*X.k*M/(L*L*L)*dt;touch(dt);}
    for(int i=0;i<N;i++)for(int d=0;d<3;d++)P1[d]+=v[i][d];printf("GAS touches over textbook %.4f (%ld) momentum kept to %.1e of one bit's speed\n",pairs/want,pairs,(fabs(P1[0]-P0[0])+fabs(P1[1]-P0[1])+fabs(P1[2]-P0[2]))/S);return 0;}
  double AH=(ah>0?ah:MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.)),RL=edge(MB,AH);
  if(one){galaxy(MB,AH,nc,ns,uf*sqrt(G*MB*A0),1);}
  else if(FS>0){two=1;NCT=2;double M_[3]={0,MB*(1-FS),MB*FS},h_[3],T_[3],E_[3];int n1=0,c2=2*(int)(nc*FS+.5),s2=2*(int)(ns*FS+.5),c1=2*(int)nc-c2,s1=2*(int)ns-s2;double bit=0;
    for(int g=1;g<3;g++){double z=M_[g];h_[g]=(ah>0?ah:z<3e9?2.:z<3e10?4.:z<2e11?8.:11.)/(1+sqrt(2.));int n0=N;T_[g]=galaxy(z,h_[g],g==1?c1:c2,g==1?s1:s2,uf*sqrt(G*z*A0),g);E_[g]=edge(z,h_[g]);
      if(g==1){bit=m[n0];n1=N;}else{double was=0,now=0;for(int i=n0;i<N;i++)if(t[i]==1){was+=m[i];m[i]=bit;now+=bit;}printf("lesser halo: %d bits, laid out %.4e, with equal bits %.4e\n",c2,was,now);T_[2]+=now-was;}}
    double d0=E_[1]+E_[2],R0=rp*RL,S=T_[1]+T_[2],vv=sqrt(2*G*S/d0),vt=sqrt(2*G*S*R0)/d0,vr=sqrt(vv*vv-vt*vt),w1=T_[2]/S,w2=T_[1]/S;
    for(int i=0;i<N;i++){double s=i<n1?-w1:w2;x[i][0]+=s*d0;v[i][0]-=VF*s*vr;v[i][1]+=VF*s*vt;}c[1][0]=-w1*d0;c[2][0]=w2*d0;}
  else{two=1;NCT=2;double Mh=MB/2,ha=(ah>0?ah:Mh<3e9?2.:Mh<3e10?4.:Mh<2e11?8.:11.)/(1+sqrt(2.)),u0=uf*sqrt(G*Mh*A0),Mt=galaxy(Mh,ha,nc,ns,u0,1);int n1=N;galaxy(Mh,ha,nc,ns,u0,2);double d0=2*edge(Mh,ha),R0=rp*RL,vv=sqrt(2*G*2*Mt/d0),vt=sqrt(2*G*2*Mt*R0)/d0,vr=sqrt(vv*vv-vt*vt);
    for(int i=0;i<N;i++){double s=i<n1?-.5:.5;x[i][0]+=s*d0;v[i][0]-=VF*s*vr;v[i][1]+=VF*s*vt;}c[1][0]=-.5*d0;c[2][0]=.5*d0;}
  if(knot>0){int nl=(int)(knot*nc);double mb=0;for(int i=0;i<N;i++)if(t[i]==1){mb=m[i];break;}for(int i=0;i<nl;i++){double r=3*sqrt((i+.5)/nl),z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=250+r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb;u[N]=0;t[N]=1;k[N]=1;N++;}}
  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;
  lists();middles();slowf();fastf();if(test==7){heads();for(int q=1;q<3;q++)for(int g=0;g<12;g++){int i=ord[q][(int)((g+.5)/12*no[q])];OF_ o;ownf(x[i],q,&o);double W[3]={0},M=0;for(int j=0;j<no[q];j++){int e=ord[q][j];M+=m[e];for(int d=0;d<3;d++)W[d]+=m[e]*v[e][d];}for(int d=0;d<3;d++)W[d]/=M;printf("FIELD %d %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",q,sqrt(sq3(x[i],c[q])),o.P/(KMS*KMS),YO[q][i]/(KMS*KMS),dep(q,i)/(KMS*KMS),o.D,o.vr/KMS,sqrt(sq3(o.u,W))/KMS);}return 0;}static int st[NM];int nst=0;double sc[3]={0},o[4],E0=0,emax=0;
  double rm[11],sp[11]={0};for(int g=0;g<10;g++)rm[g]=2*pow(RL/4,g/9.);rm[10]=RL;int cnt=0;double tt=-tq,nb=0,P0[3]={0};long step=0;books(o);E0=o[0]+o[1]+o[2]+o[3];double bind;{double b_=BG,q_[4];BG=0;books(q_);bind=fabs(q_[1]+q_[2]);BG=b_;own();}double wo[11]={0},mnr=0,far=0,farm=0;for(int i=0;i<N;i++)for(int d=0;d<3;d++)P0[d]+=m[i]*v[i][d];
  int sub=(int)resp;long nstep=0;double owedt=0;double H=h*sub;
  while(tt<tend){if(step&&step%RC==0){recut();fastf();}for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];
    /* the inner step follows the stiffest place of the push: where a halo's own pull comes near a0 the push is a wall */
    double left=H;while(left>1e-9*H){double hs=ETA/sqrt(stiff+1e-9);if(hs>h)hs=h;if(hs<HMIN)hs=HMIN;int n=(int)ceil(left/hs-1e-9);hs=left/n;left=n>1?left-hs:0;nstep++;
      for(int i=0;i<N;i++){for(int d=0;d<3;d++){v[i][d]+=.5*hs*as_[i][d];x[i][d]+=hs*v[i][d];}}
      middles();owedt+=hs;fastf();for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*hs*as_[i][d];if(owedt>=1.99*h||!left){int j0=joins+brk;touch(owedt);owedt=0;if(FREE)even();if(joins+brk!=j0)fastf();}}
    middles();slowf();for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];tt+=H;step++;
    int late=tt>tend-1&&step%8==0,show=tr>0&&tt>=nb;if(late||show){nst=0;for(int i=0;i<N;i++)if(t[i]==0)st[nst++]=i;int big=no[1]>=no[2]?1:2;if(!cnt&&!(tt>nb&&nb>0&&0))for(int d=0;d<3;d++)sc[d]=c[1][d];mid(st,nst,sc,0,1,4);double ms[11]={0},ma[11]={0},mi[2]={0},mn[11]={0};int sm=3-big;
      for(int i=0;i<N;i++){double r2=0;for(int d=0;d<3;d++){double e=x[i][d]-sc[d];r2+=e*e;}for(int g=0;g<11;g++)if(r2<rm[g]*rm[g]){ma[g]+=m[i];if(t[i]==0)ms[g]+=m[i];else if(k[i]==sm)mn[g]+=m[i];}if(t[i]==1&&r2<RL*RL)mi[k[i]==sm]+=m[i];}
      double mis[11];for(int g=0;g<11;g++){double R2=rm[g]*rm[g];mis[g]=log10(G*ma[g]/R2/(A0*lawy(G*ms[g]/R2/A0)));}if(late){cnt++;for(int g=0;g<11;g++)sp[g]+=mis[g];mnr+=mi[1]/MB;for(int g=0;g<11;g++)wo[g]+=log10((ma[g]-mn[g])/ma[g]);if(!one){double w=0;for(int d=0;d<3;d++)w+=(c[1][d]-c[2][d])*(c[1][d]-c[2][d]);w=sqrt(w);far+=w;if(w>farm)farm=w;}}
      if(show){{static FILE*df=0;static float fb[NM][8];if(!df)df=fopen(getenv("SNAP"),"wb");if(!df){printf("no snap\n");return 9;}double hd[14]={tt,(double)N,c[1][0],c[1][1],c[1][2],c[2][0],c[2][1],c[2][2],sc[0],sc[1],sc[2],RL,(double)anc[1],(double)anc[2]};fwrite(hd,8,14,df);for(int i=0;i<N;i++){for(int d=0;d<3;d++){fb[i][d]=x[i][d];fb[i][3+d]=v[i][d]/KMS;}fb[i][6]=m[i];fb[i][7]=t[i]*10+k[i];}fwrite(fb,32,N,df);fflush(df);}books(o);double E=o[0]+o[1]+o[2]+o[3],p=0,Mt=0,dd=0;for(int i=0;i<N;i++)Mt+=m[i];for(int d=0;d<3;d++){double z=0;for(int i=0;i<N;i++)z+=m[i]*v[i][d];p+=fabs(z-P0[d])/Mt;double e=c[1][d]-c[2][d];dd+=e*e;}if(fabs(E-E0)>emax)emax=fabs(E-E0);
        printf("t %.2f apart %.1f marks %d %d energy strays %.4f of binding, momentum %.3f km/s; motion %.3e pull %.3e field %.3e warmth %.3e; cross %ld joins %ld broke %ld steps %ld | miss",tt,sqrt(dd),no[1],no[2],(E-E0)/bind,p/KMS,o[0],o[1],o[2],o[3],cross,joins,brk,nstep);for(int g=0;g<11;g++)printf(" %+.3f",mis[g]);printf("\n");fflush(stdout);nb+=tr;}}}
  int ok=1,iw=0;double w=0;for(int g=0;g<11;g++){sp[g]/=cnt;if(g<10&&!(fabs(sp[g])<=.1))ok=0;if(g<10&&fabs(sp[g])>fabs(w)){w=sp[g];iw=g;}}
  books(o);printf("LABELS rule %d: let go %ld, at rest in their own %ld, open %ld, not held %ld, no field %ld\n",RULE,letgo,bothrest,opens,notheld,even7);printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f edge=%.4f steps=%ld minor=%.4f far=%.2f farmost=%.2f lent=%.4f owed=%.4f owmax=%.4f poor=%ld fell=%ld joins=%ld cross=%ld soft=%ld brk=%ld undone=%ld back=%ld held=%ld fells=%.5f stray=%.4f lm=",RL,ok,w,rm[iw],sp[10],nstep,mnr/cnt,far/cnt,farm,lent/bind,owed/bind,owmax/bind,poor,fell,joins,cross,soft,brk,undone,back,held,fells/bind,(o[0]+o[1]+o[2]+o[3]-E0)/bind);for(int g=0;g<11;g++)printf("%s%.4f",g?",":"",sp[g]);printf(" others=");for(int g=0;g<11;g++)printf("%s%.4f",g?",":"",-wo[g]/cnt);printf("\nCUBES cut %d times, %d points at the end, energy moved by the cuts %+.5f of binding in all, %.5f summed without sign\n",CUTS,np_,jump/bind,jumpa/bind);return 0;}
