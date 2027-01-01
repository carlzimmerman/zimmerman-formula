// SWD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
/* SWD1: a small satellite of stars and calm cold charge goes round the Milky Way, held still. This is a COPY of LBL3's program (lbl3.mm with the tree
   of lbl3_fast.mm) of 1 January 2027. The law is LBL3's LAW.md with RULES.md of LTF1; push, wall, pulls, labels and meetings are untouched.
   Changed is only what the host needs, each place marked "SWD1":
   (1) the table of the cluster is the host's, in a format of its own (any distance between its lines; the host's push as a column);
   (2) lengths f times, masses f^2 times, times and speeds sqrt(f) times as large: the odds k and the speeds 375 and 750 are multiplied by sqrt(f);
   (3) orbit from its outer and inner radius in the host's own pull;
   (4) sab=3, the host's push and wall on the satellite's calm bits too; ord=1, all cold bits feel gravity only, no meetings;
   (5) readings inside 4/3 Rh, 3 Rh, the halo's edge, Rh and twice the edge, star speeds along a line, the middle of all the mass. */
#import <Metal/Metal.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <functional>
#include <unistd.h>
#include <sys/resource.h>
#include <sys/time.h>
using std::vector;
static const double G=4.30197e-6,A0=3490.54,D0=0.0740741,EPS=0.003,BB=0.0752,Y0=0.005686,GYR=1.022712,FPI=4*M_PI;
static double KMEET=2.0889e-5,VA=375,VB=750,FS=1,EDGE=0,SFT=.3;static int ORD=0;   // SWD1: odds and speeds of the meetings, times sqrt(f) at the start; EDGE: the halo's edge; SFT: softening of all pairs but calm ones of one kind
enum{STAR=0,CG=1,CC=2,CX=3};
#define NM 120000
#ifndef MAXP
#define MAXP 2000000
#endif
#define MAXN (MAXP/5)
static int N=0,NS=0,NC=0,st[NM];static double x[NM][3],v[NM][3],m[NM],acc[NM][3],ss[NM];   // ss: smoothing length of a calm bit
static double Re=3,o_[3],oV[3];static int CL=0;
// settings
static double LH=.16,LA=.3,EM=2.5,ALF=1.5,HM=1.0,HR=1,DT=1.0,RND=4.0;static int NREF=8,RB=1,WG=2,PE=1,REACH=0,WAY=0,NOMEET=0,SAB=0;static double SOFT=1.2,KAP=.45;
// ---- random numbers
static uint64_t rs_=1;static inline uint64_t rn(){rs_+=0x9E3779B97F4A7C15ULL;uint64_t z=rs_;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline double U(){return (rn()>>11)*(1.0/9007199254740992.0);}
static double gau(){double a=U(),b=U();return sqrt(-2*log(1-a))*cos(2*M_PI*b);}
// ---- the law
static inline double rootE(double D){double B=1+EPS-D,S=sqrt(B*B+4*EPS*D);return B>0?2*D/(B+S):(S-B)/(2*EPS);}
static inline double EE(double D){if(D<=D0)return 0;double E=(D-D0)/EPS;return E<=D0*(1+E)?E:rootE(D);}
static inline double UU(double D){double E=EE(D);if(E<=0)return 0;double E1=D0/(1-D0),w=.5*EPS*E*E;if(E<=E1)w+=D0*E;else w+=D0*E1+(E-E1)-log((1+E)/(1+E1));return E*D-w;}
static inline double tt_(double D){double t=2*D/D0-1;return t<0?0:t>1?1:t;}
static inline double SS(double D){double t=tt_(D);return BB*t*t*(3-2*t);}
static inline double SP(double D){double t=tt_(D);return 12*BB*t*(1-t)/D0;}
// ---- the cluster's table: Dl Dc y1 y2 w2 p2 sig fl fc g rho phi, every kpc
static double TDI=1,HB[3]={1600,1400,256};static bool LOOSE=false;   // SWD1: lines of the table per kpc; how far the host's charge reaches (only to choose cubes if some bits have settled in it)
static int nT=0,nc_=0;static double*TB=0;static inline double tab(double R,int c){R*=TDI;if(R>=nT-1.001)R=nT-1.001;int k=(int)R;double f=R-k;return TB[k*nc_+c]*(1-f)+TB[(k+1)*nc_+c]*f;}
enum{tDl,tDc,tY1,tY2,tW2,tP2,tSG,tFL,tFC,tG,tRHO,tPHI,tPU};   // SWD1: rho is the COLD density; tPU: push less wall of the host's own charge, outward
// ---- graphics chip
struct PM{uint32_t n1,n2,nc,n,np,ch;float cx,cy,cz,cl,D0,eps,b,e03,mc,ms,soft,way;uint32_t nn;float th,tdi;uint32_t nb;float tb,sb,kf;uint32_t ncu,pot,nnl,nnb;};static PM pm;
// the cubes as a tree, for the sums of points at the bits: centre, half diagonal, where the next one begins if this one is taken whole, points of a leaf; what its points carry: sum of V and of V d (symmetric part)
struct GN{float c[3],rad;uint32_t skip,lo,n,leaf;};struct GM{float P[4],S[8];};static double TH=3.5;static int TREE=0,CMP=0,FT=0;   // SWD1: FT=1: also the field at the points over a tree of the bits (not used in the runs: the threshold asks for the plain sum)
// SWD1: the calm bits of the satellite as a tree, for the field at the points: middle, largest distance of a bit from it, second moment, number, largest ball, where the next one begins, bits of a leaf
struct TN{float c[3],rad,Q[6],m,hm;uint32_t skip,lo,n,leaf;};static double TB_=2.2,SB=1;static int ntn=0;
// SWD1: the cubes one by one, for the far part of both sums (fast=1): middle, farthest point from it, its points
struct CUB{float c[3],del;uint32_t lo,n,a,b;};static double KF=5;static int FAST=0,ncu=0,POT=1;   // tried and not used in the runs: no faster as long as the chip is shared, and the push 0.4 per cent off
#define MAXC 24000
#define CHL 8
#define CHG 4
static const char*SRC=R"M(
#include <metal_stdlib>
using namespace metal;
struct PM{uint n1,n2,nc,n,np,ch;float cx,cy,cz,cl,D0,eps,b,e03,mc,ms,soft,way;uint nn;float th,tdi;uint nb;float tb,sb,kf;uint ncu,pot,nnl,nnb;};
struct CU{packed_float3 c;float del;uint lo,n,a,b;};
struct TN{packed_float3 c;float rad;packed_float3 Qd,Qo;float m,hm;uint skip,lo,n,leaf;};
struct GN{packed_float3 c;float rad;uint skip,lo,n,leaf;};struct GM{float4 P;float4 S,R;};
static inline float EE(float D,constant PM&p){if(D<=p.D0)return 0;float e=p.eps,E=(D-p.D0)/e;if(E<=p.D0*(1+E))return E;float B=1+e-D,S=sqrt(B*B+4*e*D);return B>0?2*D/(B+S):(S-B)/(2*e);}
static inline float SP(float D,constant PM&p){float t=2*D/p.D0-1;return (t<=0||t>=1)?0:12*p.b*t*(1-t)/p.D0;}
static inline float3 Ev(float3 T,constant PM&p){float D=length(T);return D>p.D0?(EE(D,p)/D)*T:float3(0);}
static inline float3 Sv(float3 T,constant PM&p){float D=length(T);return D>.5f*p.D0?(SP(D,p)/D)*T:float3(0);}
/* a ball of finite size sqrt(q), outside of it exactly a point; no second moment */
constant float c3=-12.03125f;
static inline float KK(float u,float q){float g=max(u,q),w=rsqrt(g),z=u/q-1;return w*w*w*(u<q?1+z*(-1.5f+z*(1.875f+z*c3)):1.f);}
static inline float PH(float u,float q){float g=max(u,q),w=rsqrt(g),z=u/q-1;return w*(u<q?1-.5f*z*(1+z*(-.75f+z*(.625f+z*.25f*c3))):1.f);}
/* the same for four places at once; iq = 1/q */
struct F4{float4 x,y,z;};
static inline float4 K4(float4 u,float4 iq,float4 w3){float4 z=u*iq-1,r=rsqrt(u);return select(r*r*r,w3*(1+z*(-1.5f+z*(1.875f+z*c3))),z<0);}
static inline F4 get4(device const float4*B,uint i,thread float4&w){F4 X;for(uint l=0;l<4;l++){float4 y=B[i+l];X.x[l]=y.x;X.y[l]=y.y;X.z[l]=y.z;w[l]=y.w;}return X;}
static inline void one4(thread F4&a,thread const F4&X,float4 y){float4 sx=X.x-y.x,sy=X.y-y.y,sz=X.z-y.z,u=sx*sx+sy*sy+sz*sz;float iq=1/y.w;float4 k=K4(u,float4(iq),float4(iq*sqrt(iq)));a.x+=k*sx;a.y+=k*sy;a.z+=k*sz;}
template<typename T> static inline void two4(thread F4&a,thread const F4&X,float4 iq,float4 w3,float4 w5,float3 n,T gx,T gy,T gz){float4 sx=X.x-n.x,sy=X.y-n.y,sz=X.z-n.z,u=sx*sx+sy*sy+sz*sz,z=u*iq-1,r=rsqrt(u),v=r*r,r3=v*r;bool4 in=z<0;
 float4 k=select(r3,w3*(1+z*(-1.5f+z*(1.875f+z*c3))),in),q=select(3*r3*v,w5*(3+z*(-7.5f-6*c3*z)),in)*(gx*sx+gy*sy+gz*sz);a.x+=k*gx-q*sx;a.y+=k*gy-q*sy;a.z+=k*gz-q*sz;}
kernel void field(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float2*T[[buffer(4)]],device float4*V1[[buffer(5)]],device float4*V2[[buffer(6)]],device float4*E1[[buffer(7)]],device float4*E2[[buffer(8)]],device float4*D1[[buffer(9)]],device float4*D2[[buffer(10)]],uint g[[thread_position_in_grid]]){
 float4 W;F4 X=get4(N,4*g,W),s={0,0,0},t={0,0,0};
 for(uint j=0;j<p.n1;j++)one4(s,X,B[j]);
 for(uint j=p.n1;j<p.n2;j++)one4(t,X,B[j]);
 for(uint l=0;l<4;l++){uint i=4*g+l;float3 x=float3(X.x[l],X.y[l],X.z[l]),a=p.mc*float3(s.x[l],s.y[l],s.z[l]),b=p.mc*float3(t.x[l],t.y[l],t.z[l]),z=0,c=0;float w=W[l];
 if(p.cl>0){float3 R=x-float3(p.cx,p.cy,p.cz);float r=length(R)+1e-5f,f=min(r*p.tdi,8189.f);uint k=uint(f);f-=k;float2 d=mix(T[k],T[k+1],f)/r;z=d.x*R;c=d.y*R;}
 float3 e1=Ev(z+a,p)-Ev(z,p),s1=Sv(a,p),e2=0,s2=0;
 if(p.n2>p.n1){e2=Ev(z+c+b,p)-Ev(z+c,p);s2=Sv(c+b,p)-Sv(c,p);}
 V1[i]=float4(w*(e1-s1),0);V2[i]=float4(w*(e2-s2),0);E1[i]=float4(w*e1,0);E2[i]=float4(w*e2,0);D1[i]=float4(a,0);D2[i]=float4(b,0);}}
/* SWD1: the same as "field", but the satellite's calm bits are summed over their tree: a lump is taken as a point with a second moment from tb times its radius on, and never inside a bit's own ball */
kernel void fieldt(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const TN*G[[buffer(2)]],constant PM&p[[buffer(3)]],device const float2*T[[buffer(4)]],device float4*V1[[buffer(5)]],device float4*V2[[buffer(6)]],device float4*E1[[buffer(7)]],device float4*E2[[buffer(8)]],device float4*D1[[buffer(9)]],device float4*D2[[buffer(10)]],device const float4*L[[buffer(11)]],uint g[[thread_position_in_grid]]){
 float4 W;F4 X=get4(N,4*g,W),s={0,0,0},t={0,0,0};
 float3 xc=float3(dot(X.x,float4(.25f)),dot(X.y,float4(.25f)),dot(X.z,float4(.25f)));float gr=0;for(uint l=0;l<4;l++)gr=max(gr,distance(xc,float3(X.x[l],X.y[l],X.z[l])));
 uint k=0;while(k<p.nb){TN q=G[k];const float3 e=xc-float3(q.c);const float far=gr+max(q.rad*p.tb,q.rad+q.hm);
  if(dot(e,e)>far*far){float4 sx=X.x-q.c.x,sy=X.y-q.c.y,sz=X.z-q.c.z,r=rsqrt(sx*sx+sy*sy+sz*sz),r2=r*r,r3=r*r2,r5=r3*r2;float4 qx=q.Qd.x*sx+q.Qo.x*sy+q.Qo.y*sz,qy=q.Qo.x*sx+q.Qd.y*sy+q.Qo.z*sz,qz=q.Qo.y*sx+q.Qo.z*sy+q.Qd.z*sz,w=q.m*r3+2.5f*(qx*sx+qy*sy+qz*sz)*r5*r2;s.x+=w*sx-r5*qx;s.y+=w*sy-r5*qy;s.z+=w*sz-r5*qz;k=q.skip;}
  else if(q.leaf){for(uint j=q.lo;j<q.lo+q.n;j++){float4 y=L[j];if(y.w>0)one4(s,X,y);}k=q.skip;}
  else k++;}
 for(uint j=p.n1;j<p.n2;j++)one4(t,X,B[j]);
 for(uint l=0;l<4;l++){uint i=4*g+l;float3 x=float3(X.x[l],X.y[l],X.z[l]),a=p.mc*float3(s.x[l],s.y[l],s.z[l]),b=p.mc*float3(t.x[l],t.y[l],t.z[l]),z=0,c=0;float w=W[l];
 if(p.cl>0){float3 R=x-float3(p.cx,p.cy,p.cz);float r=length(R)+1e-5f,f=min(r*p.tdi,8189.f);uint k=uint(f);f-=k;float2 d=mix(T[k],T[k+1],f)/r;z=d.x*R;c=d.y*R;}
 float3 e1=Ev(z+a,p)-Ev(z,p),s1=Sv(a,p),e2=0,s2=0;
 if(p.n2>p.n1){e2=Ev(z+c+b,p)-Ev(z+c,p);s2=Sv(c+b,p)-Sv(c,p);}
 V1[i]=float4(w*(e1-s1),0);V2[i]=float4(w*(e2-s2),0);E1[i]=float4(w*e1,0);E2[i]=float4(w*e2,0);D1[i]=float4(a,0);D2[i]=float4(b,0);}}
/* SWD1: the same two sums as "field" and "back", faster, for the satellite's own calm charge alone. Far means: farther from the middle of a cube than kf times its farthest point, and the
   bit's ball does not reach the cube. Far bits give a cube the field at its middle with its first and second slopes; near ones are listed and summed point by point as in "field".
   On the way back a far cube acts by the sums of V, V d and V d d of its points: the exact partner of the former, so that the force is the slope of the F that is used */
#define CHL 8
#define CHK 16
#define CHG 4
kernel void local(device const float4*B[[buffer(0)]],device const CU*C[[buffer(1)]],device float4*L[[buffer(2)]],constant PM&p[[buffer(3)]],device ushort*Q[[buffer(4)]],device uint*K[[buffer(5)]],uint t_[[thread_position_in_grid]]){
 const uint i=t_/CHL,k_=t_%CHL,lo=p.n1*k_/CHL,hi=p.n1*(k_+1)/CHL;const float4 cc=*(device const float4*)(C+i);const float3 c=cc.xyz;const float dl=cc.w,kf=p.kf*dl;float3 g=0,gd=0,go=0;float4 h1=0;float3 h2=0;uint nn=0;device ushort*q_=Q+(ulong)t_*p.nnl;
 for(uint j0=lo;j0<hi;j0+=1024){const uint j1=min(j0+1024,hi);float3 a=0,b=0,e=0;float4 t=0;float3 v=0;
  for(uint j=j0;j<j1;j++){const float4 y=B[j];const float3 s=c-y.xyz;const float u=dot(s,s),f=max(kf,dl+sqrt(y.w));
   if(u<=f*f){q_[nn++]=ushort(j);continue;}
   const float r=rsqrt(u),r2=r*r,r3=r*r2,r4=-3*r2*r2;const float3 n=s*r,m=n*n;a+=r2*n;b+=r3*(1-3*m);e+=(-3*r3)*float3(n.x*n.y,n.x*n.z,n.y*n.z);
   t+=r4*float4(n.x*(3-5*m.x),n.x*(1-5*m.y),n.y*(1-5*m.x),n.y*(3-5*m.y));v+=r4*float3(n.z*(1-5*m.x),n.z*(1-5*m.y),-5*n.x*n.y*n.z);}
  g+=a;gd+=b;go+=e;h1+=t;h2+=v;}
 L[4*t_]=float4(g,h1.x);L[4*t_+1]=float4(gd,h1.y);L[4*t_+2]=float4(go,h1.z);L[4*t_+3]=float4(h1.w,h2);K[t_]=nn;}
kernel void fieldc(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const CU*C[[buffer(2)]],constant PM&p[[buffer(3)]],device const float4*L[[buffer(4)]],device float4*V1[[buffer(5)]],device float4*E1[[buffer(6)]],device float4*D1[[buffer(7)]],device const ushort*Q[[buffer(8)]],device const uint*K[[buffer(9)]],device const uint*H[[buffer(10)]],uint g[[thread_position_in_grid]]){
 float4 W;F4 X=get4(N,4*g,W),s={0,0,0};const uint i=H[g];
 {const CU q=C[i];float4 l0=0,l1=0,l2=0,l3=0;for(uint k=0;k<CHL;k++){const uint t=4*(i*CHL+k);l0+=L[t];l1+=L[t+1];l2+=L[t+2];l3+=L[t+3];}const float4 x=X.x-q.c.x,y=X.y-q.c.y,z=X.z-q.c.z,xx=.5f*x*x,yy=.5f*y*y,zz=.5f*z*z,xy=x*y,xz=x*z,yz=y*z;
  const float xxx=l0.w,xyy=l1.w,xxy=l2.w,yyy=l3.x,xxz=l3.y,yyz=l3.z,xyz=l3.w,xzz=-xxx-xyy,yzz=-xxy-yyy,zzz=-xxz-yyz;
  s.x=l0.x+l1.x*x+l2.x*y+l2.y*z+xxx*xx+xyy*yy+xzz*zz+xxy*xy+xxz*xz+xyz*yz;
  s.y=l0.y+l2.x*x+l1.y*y+l2.z*z+xxy*xx+yyy*yy+yzz*zz+xyy*xy+xyz*xz+yyz*yz;
  s.z=l0.z+l2.y*x+l2.z*y+l1.z*z+xxz*xx+yyz*yy+zzz*zz+xyz*xy+xzz*xz+yzz*yz;
  for(uint c=0;c<CHL;c++){const uint t=i*CHL+c,nn=K[t];device const ushort*q_=Q+(ulong)t*p.nnl;for(uint k=0;k<nn;k++)one4(s,X,B[q_[k]]);}}
 for(uint l=0;l<4;l++){const uint j=4*g+l;const float3 a=p.mc*float3(s.x[l],s.y[l],s.z[l]),e=Ev(a,p);const float w=W[l];V1[j]=float4(w*(e-Sv(a,p)),0);E1[j]=float4(w*e,0);D1[j]=float4(a,0);}}
kernel void momc(device const float4*N[[buffer(0)]],device const CU*C[[buffer(1)]],device const float4*V[[buffer(2)]],constant PM&p[[buffer(3)]],device float4*M[[buffer(4)]],uint i[[thread_position_in_grid]]){
 const CU q=C[i];const float3 c=float3(q.c);float3 P=0,S=0,O=0;float xxx=0,xyy=0,xzz=0,xxy=0,yyy=0,yzz=0,xxz=0,yyz=0,zzz=0,xyz=0;
 for(uint j=q.lo;j<q.lo+q.n;j++){const float3 d=N[j].xyz-c,v=V[j].xyz,w=v*d,t=d*d;P+=v;S+=w;O+=.5f*float3(v.x*d.y+v.y*d.x,v.x*d.z+v.z*d.x,v.y*d.z+v.z*d.y);
  xxx+=v.x*t.x;yyy+=v.y*t.y;zzz+=v.z*t.z;xxy+=2*w.x*d.y+v.y*t.x;xyy+=2*w.y*d.x+v.x*t.y;xxz+=2*w.x*d.z+v.z*t.x;xzz+=2*w.z*d.x+v.x*t.z;yyz+=2*w.y*d.z+v.z*t.y;yzz+=2*w.z*d.y+v.y*t.z;xyz+=v.x*d.y*d.z+v.y*d.x*d.z+v.z*d.x*d.y;}
 const float o=1.f/3;xxy*=o;xyy*=o;xxz*=o;xzz*=o;yyz*=o;yzz*=o;xyz*=o;const float3 t=.2f*float3(xxx+xyy+xzz,xxy+yyy+yzz,xxz+yyz+zzz);
 M[4*i]=float4(P,xxx-3*t.x);M[4*i+1]=float4(S,xyy-t.x);M[4*i+2]=float4(O,xxy-t.y);M[4*i+3]=float4(yyy-3*t.y,xxz-t.z,yyz-t.z,xyz);}
static inline float3 near4(device const float4*N,device const float4*V,uint lo,uint hi,float3 x,float q,float iq,float w3,float w5){float4 ax=0,ay=0,az=0;
 for(uint j=lo;j<hi;j+=4){const float4 a=N[j],b=N[j+1],c=N[j+2],d=N[j+3],e=V[j],f=V[j+1],g=V[j+2],h=V[j+3];const float4 sx=x.x-float4(a.x,b.x,c.x,d.x),sy=x.y-float4(a.y,b.y,c.y,d.y),sz=x.z-float4(a.z,b.z,c.z,d.z),gx=float4(e.x,f.x,g.x,h.x),gy=float4(e.y,f.y,g.y,h.y),gz=float4(e.z,f.z,g.z,h.z);
  const float4 u=sx*sx+sy*sy+sz*sz,z=u*iq-1,r=rsqrt(max(u,1e-20f)),v=r*r,r3=v*r;const bool4 in=z<0;const float4 k=select(r3,w3*(1+z*(-1.5f+z*(1.875f+z*c3))),in),t=select(3*r3*v,w5*(3+z*(-7.5f-6*c3*z)),in)*(gx*sx+gy*sy+gz*sz);ax+=k*gx-t*sx;ay+=k*gy-t*sy;az+=k*gz-t*sz;}
 return float3(dot(ax,float4(1)),dot(ay,float4(1)),dot(az,float4(1)));}
kernel void backc(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const CU*C[[buffer(2)]],constant PM&p[[buffer(3)]],device const float4*M[[buffer(4)]],device const float4*V[[buffer(5)]],device float4*A[[buffer(6)]],device ushort*Q[[buffer(7)]],uint t_[[thread_position_in_grid]]){
 const uint i=t_/CHK,k_=t_%CHK,c0=p.ncu*k_/CHK,c1=p.ncu*(k_+1)/CHK;const float3 x=B[i].xyz;const float q=B[i].w,h=sqrt(q),iq=1/max(q,1e-9f),w3=iq*sqrt(iq),w5=w3*iq;float3 a=0;uint nn=0;device ushort*q_=Q+(ulong)t_*p.nnb;
 for(uint j=c0;j<c1;j++){const float4 cc=*(device const float4*)(C+j);const float3 s=x-cc.xyz;const float u=dot(s,s),f=max(p.kf*cc.w,cc.w+h);
   if(u<=f*f){q_[nn++]=ushort(j);continue;}
   const float4 m0=M[4*j],m1=M[4*j+1],m2=M[4*j+2],m3=M[4*j+3];const float r=rsqrt(u),r2=r*r,r3=r*r2;const float3 n=s*r,t=n*n;const float nxy=2*n.x*n.y,nxz=2*n.x*n.z,nyz=2*n.y*n.z;
   const float3 Z=float3(m1.x*n.x+m2.x*n.y+m2.y*n.z,m2.x*n.x+m1.y*n.y+m2.z*n.z,m2.y*n.x+m2.z*n.y+m1.z*n.z);
   const float xzz=-m0.w-m1.w,yzz=-m2.w-m3.x,zzz=-m3.y-m3.z;
   const float3 Y=float3(m0.w*t.x+m1.w*t.y+xzz*t.z+m2.w*nxy+m3.y*nxz+m3.w*nyz,m2.w*t.x+m3.x*t.y+yzz*t.z+m1.w*nxy+m3.w*nxz+m3.z*nyz,m3.y*t.x+m3.z*t.y+zzz*t.z+m3.w*nxy+xzz*nxz+yzz*nyz);
   a+=r3*((m0.xyz+r*(6*Z+22.5f*r*Y))+n*(-3*dot(n,m0.xyz)+r*(3*(m1.x+m1.y+m1.z)-15*dot(n,Z)-52.5f*r*dot(n,Y))));}
 for(uint k=0;k<nn;k++){const uint j=q_[k],lo=C[j].lo;a+=near4(N,V,lo,lo+C[j].n,x,q,iq,w3,w5);}
 A[t_]=float4(a,0);}
kernel void back(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float4*V1[[buffer(5)]],device const float4*V2[[buffer(6)]],device float4*A[[buffer(7)]],uint i[[thread_position_in_grid]]){
 uint nt=(p.n2+3)/4,t=i%nt,k=i/nt,b=4*t,lo=(ulong)p.np*k/p.ch,hi=(ulong)p.np*(k+1)/p.ch;float4 q;F4 X=get4(B,b,q),a={0,0,0};float4 iq=1/max(q,1e-9f),w3=iq*sqrt(iq),w5=w3*iq;const bool one=b+3<p.n1,two=b>=p.n1;
 if(one||two){device const float4*V=one?V1:V2;for(uint j0=lo;j0<hi;j0+=1024){uint j1=min(j0+1024,hi);F4 c={0,0,0};for(uint j=j0;j<j1;j++){float3 g=V[j].xyz;two4<float>(c,X,iq,w3,w5,N[j].xyz,g.x,g.y,g.z);}a.x+=c.x;a.y+=c.y;a.z+=c.z;}}
 else{float4 m=select(float4(0),float4(1),uint4(b,b+1,b+2,b+3)<p.n1),o=1-m;for(uint j0=lo;j0<hi;j0+=1024){uint j1=min(j0+1024,hi);F4 c={0,0,0};for(uint j=j0;j<j1;j++){float3 g=V1[j].xyz,h=V2[j].xyz;two4<float4>(c,X,iq,w3,w5,N[j].xyz,m*g.x+o*h.x,m*g.y+o*h.y,m*g.z+o*h.z);}a.x+=c.x;a.y+=c.y;a.z+=c.z;}}
 for(uint l=0;l<4;l++)A[(b+l)*p.ch+k]=float4(a.x[l],a.y[l],a.z[l],0);}
static inline float KP(float u,float q){float g=max(u,q),w=rsqrt(g),z=u/q-1,v=w*w;return v*v*w*(u<q?3+z*(-7.5f-6*c3*z):3.f);}
kernel void leafm(device const float4*N[[buffer(1)]],device const float4*V[[buffer(5)]],device const GN*G[[buffer(7)]],device GM*M[[buffer(8)]],uint i[[thread_position_in_grid]]){GN g=G[i];GM m;m.P=0;m.S=0;m.R=0;if(g.leaf)for(uint j=g.lo;j<g.lo+g.n;j++){float3 d=N[j].xyz-float3(g.c),v=V[j].xyz;m.P.xyz+=v;m.S.xyz+=v*d;m.R.xyz+=.5f*float3(v.x*d.y+v.y*d.x,v.x*d.z+v.z*d.x,v.y*d.z+v.z*d.y);}M[i]=m;}
static inline float3 ten(GM m,float3 s){return float3(m.S.x*s.x+m.R.x*s.y+m.R.y*s.z,m.R.x*s.x+m.S.y*s.y+m.R.z*s.z,m.R.y*s.x+m.R.z*s.y+m.S.z*s.z);}
kernel void backt(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float4*V1[[buffer(5)]],device const float4*V2[[buffer(6)]],device const GN*G[[buffer(7)]],device const GM*M1[[buffer(8)]],device const GM*M2[[buffer(9)]],device float4*A[[buffer(10)]],uint i[[thread_position_in_grid]]){
 float3 x=B[i].xyz,a=0;const float q=B[i].w,h=sqrt(q);const bool one=i<p.n1;device const float4*V=one?V1:V2;device const GM*M=one?M1:M2;uint k=0;
 while(k<p.nn){GN g=G[k];float3 s=x-float3(g.c);float r2=dot(s,s),rc=max(g.rad*p.th,g.rad+h);
  if(r2>rc*rc){GM m=M[k];float w=rsqrt(r2),w2=w*w,w3=w*w2,w5=w3*w2;float3 Z=ten(m,s);a+=w3*m.P.xyz+w5*(s*(-3*dot(m.P.xyz,s)+3*(m.S.x+m.S.y+m.S.z)-15*w2*dot(s,Z))+6*Z);k=g.skip;}
  else if(g.leaf){float3 c=0;for(uint j=g.lo;j<g.lo+g.n;j++){float3 e=x-N[j].xyz,v=V[j].xyz;float u=dot(e,e);c+=KK(u,q)*v-KP(u,q)*dot(v,e)*e;}a+=c;k=g.skip;}
  else k++;}
 A[i]=float4(a,0);}
kernel void lookt(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float4*V1[[buffer(4)]],device const float4*V2[[buffer(5)]],device const float4*E1[[buffer(6)]],device const GN*G[[buffer(7)]],device const float4*E2[[buffer(8)]],device float4*O[[buffer(9)]],device const GM*M1[[buffer(10)]],device const GM*M2[[buffer(11)]],device const GM*M3[[buffer(12)]],device const GM*M4[[buffer(13)]],uint i[[thread_position_in_grid]]){
 float3 x=B[i].xyz;float4 y=0;const float q=B[i].w,h=sqrt(q);const bool two=p.n2>p.n1;uint k=0;
 while(k<p.nn){GN g=G[k];float3 s=x-float3(g.c);float r2=dot(s,s),rc=max(g.rad*p.th,g.rad+h);
  if(r2>rc*rc){float w=rsqrt(r2),w2=w*w,w3=w*w2,w5=w3*w2;
#define ONE(M) (-w3*dot(M.P.xyz,s)-3*w5*dot(s,ten(M,s))+w3*(M.S.x+M.S.y+M.S.z))
   GM a=M1[k],b=M3[k];float e=ONE(b);y.x+=e;y.y+=e-ONE(a);if(two){a=M2[k];b=M4[k];e=ONE(b);y.z+=e;y.w+=e-ONE(a);}k=g.skip;}
  else if(g.leaf){float4 c=0;for(uint j=g.lo;j<g.lo+g.n;j++){float3 e=x-N[j].xyz,f=E1[j].xyz;float t=KK(dot(e,e),q);c.x-=t*dot(f,e);c.y-=t*dot(f-V1[j].xyz,e);if(two){f=E2[j].xyz;c.z-=t*dot(f,e);c.w-=t*dot(f-V2[j].xyz,e);}}y+=c;k=g.skip;}
  else k++;}
 O[4*i]=y;}
template<bool PT> static inline void grav_(device const float4*B,constant PM&p,device float4*A,uint t_){
 const uint i=t_/CHG,ck=t_%CHG;
#define LO(a,b) ((a)+((b)-(a))*ck/CHG)
#define HI(a,b) ((a)+((b)-(a))*(ck+1)/CHG)
 float3 x=B[i].xyz,a=0;float f=0;uint lo=0,hi=0;
 if(i<p.n1)hi=p.n1;else if(i<p.n2){lo=p.n1;hi=p.n2;}
 if(hi>lo){float qi=B[i].w;const uint l1=LO(lo,hi),h1=HI(lo,hi);for(uint j0=l1;j0<h1;j0+=1024){uint j1=min(j0+1024,h1);float3 c=0;float g=0;for(uint j=j0;j<j1;j++){float4 y=B[j];float3 s=x-y.xyz;float u=dot(s,s),q=p.soft>0?p.soft*(qi+y.w):.18f;c-=KK(u,q)*s;if(PT)g+=j==i?0.f:PH(u,q);}a+=c;f+=g;}a*=p.mc;f*=p.mc;}
 const float e=p.e03;uint r[6]={0,lo,hi,p.nc,p.nc,p.n};
 /* SWD1: between a star and a calm bit the bit is the same soft ball as for the push (sb=1); here the cold charge outweighs the stars 26 to 12,000 times, and points of 0.3 kpc would stir them */
 const bool star=i>=p.nc,ball=p.sb>0;
 if(ball&&star){float3 h=0;float o=0;const uint l1=LO(0,p.n2),h1=HI(0,p.n2);for(uint j0=l1;j0<h1;j0+=1024){uint j1=min(j0+1024,h1);float3 c=0;float g=0;for(uint j=j0;j<j1;j++){float4 y=B[j];float3 s=x-y.xyz;float u=dot(s,s);c-=KK(u,y.w)*s;if(PT)g+=PH(u,y.w);}h+=c;o+=g;}a+=p.mc*h;f+=p.mc*o;r[0]=p.n2;r[1]=p.nc;r[2]=r[3]=0;}
 if(ball&&i<p.n2){const float q=B[i].w;float3 h=0;float o=0;const uint l1=LO(p.nc,p.n),h1=HI(p.nc,p.n);for(uint j0=l1;j0<h1;j0+=1024){uint j1=min(j0+1024,h1);float3 c=0;float g=0;for(uint j=j0;j<j1;j++){float3 s=x-B[j].xyz;float u=dot(s,s);c-=KK(u,q)*s;if(PT)g+=PH(u,q);}h+=c;o+=g;}a+=p.ms*h;f+=p.ms*o;r[4]=r[5]=0;}
 for(uint k=0;k<3;k++){float3 h=0;float o=0;const uint l1=LO(r[2*k],r[2*k+1]),h1=HI(r[2*k],r[2*k+1]);for(uint j0=l1;j0<h1;j0+=1024){uint j1=min(j0+1024,h1);float3 c=0;float g=0;for(uint j=j0;j<j1;j++){float3 s=x-B[j].xyz;float w=rsqrt(dot(s,s)+e);g+=w;c-=w*w*w*s;}h+=c;o+=g;}float M=k<2?p.mc:p.ms;a+=M*h;f+=M*o;}
 if(ck==0&&!(hi>lo&&i>=lo&&i<hi))f-=(i<p.nc?p.mc:p.ms)*rsqrt(e);
 A[t_]=float4(a,f);}
kernel void grav(device const float4*B[[buffer(0)]],constant PM&p[[buffer(3)]],device float4*A[[buffer(7)]],uint i[[thread_position_in_grid]]){if(p.pot)grav_<true>(B,p,A,i);else grav_<false>(B,p,A,i);}
/* SWD1: a whole round of steps on the chip (gr=1): the same leapfrog as in main(), in a frame that falls with the host's pull at the middle of the stars. drift: half a kick and a step;
   gath, red1, red2: push of every calm bit and its mean, which is taken off as in forces(); kick: pull, push and host at the new places, half a kick */
struct RP{float h,hh,ox,oy,oz,ax,ay,az,tdi,A0,fp;uint n1,nc,n,cl,sab,nt,pu;};
kernel void drift(device float4*B[[buffer(0)]],device float4*V[[buffer(1)]],device const float4*A[[buffer(2)]],constant RP&r[[buffer(3)]],uint i[[thread_position_in_grid]]){const float3 v=V[i].xyz+r.hh*A[i].xyz;V[i]=float4(v,0);B[i]=float4(B[i].xyz+r.h*v,B[i].w);}
kernel void gath(device const float4*P[[buffer(0)]],device float4*Q[[buffer(1)]],uint i[[thread_position_in_grid]]){float3 a=0;for(uint k=0;k<16;k++)a+=P[i*16+k].xyz;Q[i]=float4(a,0);}
kernel void red1(device const float4*Q[[buffer(0)]],device float4*S[[buffer(1)]],constant RP&r[[buffer(3)]],uint g[[thread_position_in_grid]]){float3 a=0;for(uint i=r.n1*g/128;i<r.n1*(g+1)/128;i++)a+=Q[i].xyz;S[g]=float4(a,0);}
kernel void red2(device float4*S[[buffer(1)]],constant RP&r[[buffer(3)]],uint g[[thread_position_in_grid]]){float3 a=0;for(uint i=0;i<128;i++)a+=S[i].xyz;S[128]=float4(a/r.n1,0);}
kernel void kick(device const float4*B[[buffer(0)]],device float4*V[[buffer(1)]],device float4*A[[buffer(2)]],constant RP&r[[buffer(3)]],device const float4*G[[buffer(4)]],device const float4*Q[[buffer(5)]],device const float4*S[[buffer(6)]],device const float2*T[[buffer(7)]],uint i[[thread_position_in_grid]]){
 float3 a=0;for(uint k=0;k<4;k++)a+=G[i*4+k].xyz;a*=r.A0;if(r.pu&&i<r.n1)a+=r.fp*(Q[i].xyz-S[128].xyz);
 if(r.cl){const float3 y=B[i].xyz+float3(r.ox,r.oy,r.oz);const float R=length(y),z=min(R*r.tdi,r.nt-1.001f);const uint k=(uint)z;const float2 t=mix(T[k],T[k+1],z-k);a+=((r.sab&&i<r.n1?t.y:0.f)-t.x)/(R+1e-9f)*y-float3(r.ax,r.ay,r.az);}
 A[i]=float4(a,0);V[i]=float4(V[i].xyz+r.hh*a,0);}
kernel void look(device const float4*B[[buffer(0)]],device const float4*N[[buffer(2)]],constant PM&p[[buffer(3)]],device const float4*V1[[buffer(5)]],device const float4*V2[[buffer(6)]],device const float4*E1[[buffer(7)]],device const float4*E2[[buffer(8)]],device float4*O[[buffer(9)]],uint t[[thread_position_in_grid]]){
 float4 q;F4 X=get4(B,4*t,q);float4 iq=1/max(q,1e-9f),w3=iq*sqrt(iq),a=0,b=0,c=0,d=0;
 for(uint j0=0;j0<p.np;j0+=1024){uint j1=min(j0+1024,p.np);float4 a_=0,b_=0,c_=0,d_=0;
  for(uint j=j0;j<j1;j++){float3 n=N[j].xyz,e=E1[j].xyz,f=e-V1[j].xyz;float4 sx=X.x-n.x,sy=X.y-n.y,sz=X.z-n.z,k=K4(sx*sx+sy*sy+sz*sz,iq,w3);a_-=k*(e.x*sx+e.y*sy+e.z*sz);b_-=k*(f.x*sx+f.y*sy+f.z*sz);
   if(p.n2>p.n1){e=E2[j].xyz;f=e-V2[j].xyz;c_-=k*(e.x*sx+e.y*sy+e.z*sz);d_-=k*(f.x*sx+f.y*sy+f.z*sz);}}
  a+=a_;b+=b_;c+=c_;d+=d_;}
 for(uint l=0;l<4;l++)if(4*t+l<p.nc)O[4*(4*t+l)]=float4(a[l],b[l],c[l],d[l]);}
kernel void look2(device const float4*B[[buffer(0)]],constant PM&p[[buffer(3)]],device float4*O[[buffer(9)]],uint i[[thread_position_in_grid]]){
 float3 x=B[i].xyz;float qi=B[i].w;
 float3 d1=0,d2=0,t=0;float p1=0,p2=0,g1=0,g0=0;
 for(uint j=0;j<p.n1;j++){float4 b=B[j];float3 s=x-b.xyz;float u=dot(s,s);p1+=j==i?0.f:PH(u,qi+b.w);d1+=KK(u,b.w)*s;if(p.way>0)g1+=j==i?0.f:rsqrt(u+9.f);}
 for(uint j=p.n1;j<p.n2;j++){float4 b=B[j];float3 s=x-b.xyz;float u=dot(s,s);p2+=j==i?0.f:PH(u,qi+b.w);d2+=KK(u,b.w)*s;}
 for(uint j=p.nc;j<p.n;j++){float3 s=x-B[j].xyz;float w=rsqrt(dot(s,s)+p.e03);g0+=w;t+=w*w*w*s;}
 O[4*i+1]=p.mc*float4(d1,p1);O[4*i+2]=p.mc*float4(d2,p2);O[4*i+3]=float4(p.ms*t,-p.ms*g0-p.mc*g1);}
kernel void frame(device const float4*B[[buffer(0)]],constant PM&p[[buffer(3)]],device const float4*V[[buffer(5)]],device const float4*O[[buffer(9)]],device float4*F[[buffer(10)]],uint i[[thread_position_in_grid]]){
 float3 x=B[i].xyz,j_=0;float qi=B[i].w,e=0;for(uint j=0;j<p.n1;j++){if(j==i)continue;float3 s=x-B[j].xyz;float f=max(O[4*j].x,0.f)*PH(dot(s,s),qi+B[j].w);e+=f;j_+=f*V[j].xyz;}
 F[i]=float4(j_/max(e,1e-30f),e);}
)M";
static id<MTLDevice> DV;static id<MTLCommandQueue> QU;static id<MTLComputePipelineState> kF,kB,kG,kL,kL2,kR,kM,kBt,kLt,kFt;static id<MTLBuffer> bGN,bM[4],bTN,bL;static TN*tn;static float*fL;static id<MTLComputePipelineState> kDr,kGa,kR1,kR2,kKi;static id<MTLBuffer> bAc,bQs,bSs,bTh,bNs[40],bCs[40],bGs[40];static float*fAc,*fNs[40],*fTh;static int GR=1;static id<MTLComputePipelineState> kLo,kFc,kMo,kBc;static id<MTLBuffer> bCU,bLX,bQ,bQB,bK,bGC,bMM;static CUB*cu;static uint32_t*fGC,*fK;static GN*gn;static GM*gm[4];static int*par_;static int nn_=0;
static id<MTLBuffer> bB,bN,bT,bV1,bV2,bE1,bE2,bD1,bD2,bA,bG,bO,bF,bVl;
static float *fB,*fN,*fT,*fV1,*fV2,*fE1,*fE2,*fD1,*fD2,*fA,*fG,*fO,*fF,*fVl;
#ifndef CHK
#define CHK 16
#endif
static int TGW=32;
static void gpu(){NSError*e=nil;DV=MTLCreateSystemDefaultDevice();if(!DV){printf("no graphics chip\n");exit(5);}QU=[DV newCommandQueue];MTLCompileOptions*o=[MTLCompileOptions new];
  id<MTLLibrary> l=[DV newLibraryWithSource:[NSString stringWithUTF8String:SRC] options:o error:&e];if(!l){printf("%s\n",[[e description] UTF8String]);exit(5);}
#define PIPE(k,n) k=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@n] error:&e];if(!k){printf("%s\n",[[e description] UTF8String]);exit(5);}
  PIPE(kF,"field")PIPE(kB,"back")PIPE(kG,"grav")PIPE(kL,"look")PIPE(kL2,"look2")PIPE(kR,"frame")PIPE(kM,"leafm")PIPE(kBt,"backt")PIPE(kLt,"lookt")PIPE(kFt,"fieldt")PIPE(kLo,"local")PIPE(kFc,"fieldc")PIPE(kMo,"momc")PIPE(kBc,"backc")PIPE(kDr,"drift")PIPE(kGa,"gath")PIPE(kR1,"red1")PIPE(kR2,"red2")PIPE(kKi,"kick")
float*fK_=0;
#define BUF(b,f,n) b=[DV newBufferWithLength:(NSUInteger)(n)*4 options:MTLResourceStorageModeShared];f=(float*)b.contents;
  BUF(bB,fB,4*NM)BUF(bN,fN,4*MAXP)BUF(bT,fT,2*8192)BUF(bV1,fV1,4*MAXP)BUF(bV2,fV2,4*MAXP)BUF(bE1,fE1,4*MAXP)BUF(bE2,fE2,4*MAXP)BUF(bD1,fD1,4*MAXP)BUF(bD2,fD2,4*MAXP)BUF(bA,fA,4*NM*CHK)BUF(bG,fG,4*NM*CHG)BUF(bO,fO,16*NM)BUF(bF,fF,4*NM)BUF(bVl,fVl,4*NM)
  bGN=[DV newBufferWithLength:sizeof(GN)*(NSUInteger)MAXN options:MTLResourceStorageModeShared];gn=(GN*)bGN.contents;for(int k=0;k<4;k++){bM[k]=[DV newBufferWithLength:sizeof(GM)*(NSUInteger)MAXN options:MTLResourceStorageModeShared];gm[k]=(GM*)bM[k].contents;}par_=(int*)malloc(sizeof(int)*MAXN);bTN=[DV newBufferWithLength:sizeof(TN)*(NSUInteger)NM options:MTLResourceStorageModeShared];tn=(TN*)bTN.contents;BUF(bL,fL,4*NM)BUF(bAc,fAc,4*NM)BUF(bQs,fK_,4*NM)BUF(bSs,fK_,4*256)BUF(bTh,fTh,2*8192)
  {NSUInteger o=MTLResourceStorageModeShared,q=MTLResourceStorageModePrivate;bCU=[DV newBufferWithLength:sizeof(CUB)*(NSUInteger)MAXC options:o];cu=(CUB*)bCU.contents;bLX=[DV newBufferWithLength:64*(NSUInteger)MAXC*CHL options:q];bMM=[DV newBufferWithLength:64*(NSUInteger)MAXC options:q];bK=[DV newBufferWithLength:4*(NSUInteger)MAXC*CHL options:o];fK=(uint32_t*)bK.contents;bGC=[DV newBufferWithLength:(NSUInteger)MAXP+16 options:o];fGC=(uint32_t*)bGC.contents;}}
struct RP{float h,hh,ox,oy,oz,ax,ay,az,tdi,A0,fp;uint32_t n1,nc,n,cl,sab,nt,pu;};
#define MAXQ 400000
static void enr(id<MTLCommandBuffer> c,id<MTLComputePipelineState> k,NSUInteger n,const RP&r,vector<id<MTLBuffer>> b){if(!n)return;id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];[z setComputePipelineState:k];for(int i=0;i<(int)b.size();i++)if(i==3)[z setBytes:&r length:sizeof(RP) atIndex:3];else if(b[i])[z setBuffer:b[i] offset:0 atIndex:i];[z dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(TGW,1,1)];[z endEncoding];}
static void enc(id<MTLCommandBuffer> c,id<MTLComputePipelineState> k,NSUInteger n,vector<id<MTLBuffer>> b){if(!n)return;id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];[z setComputePipelineState:k];for(int i=0;i<(int)b.size();i++)if(i==3)[z setBytes:&pm length:sizeof(PM) atIndex:3];else if(b[i])[z setBuffer:b[i] offset:0 atIndex:i];[z dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(TGW,1,1)];[z endEncoding];}
static double gput=0,gpuw=0;static double now(){struct timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
static void go(id<MTLCommandBuffer> c){double a=now();[c commit];[c waitUntilCompleted];if(c.error){printf("graphics chip: %s\n",[[c.error description] UTF8String]);exit(5);}gpuw+=now()-a;gput+=c.GPUEndTime-c.GPUStartTime;}
// ---- nearest neighbours: a tree of boxes
struct KD{struct ND{float lo[3],hi[3];int a,n,l,r;};vector<ND> d;vector<int> ix;vector<float> p;
  int mk(int a,int n){int me=(int)d.size();d.push_back(ND());ND q;for(int c=0;c<3;c++){q.lo[c]=1e30f;q.hi[c]=-1e30f;}for(int i=a;i<a+n;i++)for(int c=0;c<3;c++){float z=x[ix[i]][c]-o_[c];q.lo[c]=fminf(q.lo[c],z);q.hi[c]=fmaxf(q.hi[c],z);}q.a=a;q.n=n;q.l=q.r=-1;
    if(n>10){int c=0;for(int g=1;g<3;g++)if(q.hi[g]-q.lo[g]>q.hi[c]-q.lo[c])c=g;int h=n/2;std::nth_element(ix.begin()+a,ix.begin()+a+h,ix.begin()+a+n,[c](int i,int j){return x[i][c]<x[j][c];});q.l=mk(a,h);q.r=mk(a+h,n-h);}d[me]=q;return me;}
  void build(const vector<int>&id){d.clear();ix=id;if(ix.empty())return;mk(0,(int)ix.size());p.resize(3*ix.size());for(size_t i=0;i<ix.size();i++)for(int c=0;c<3;c++)p[3*i+c]=x[ix[i]][c]-o_[c];}
  float z[3];int k,m_,self;float*D;int*I;
  void go_(int g){const ND&q=d[g];if(q.l<0){for(int i=q.a;i<q.a+q.n;i++){if(ix[i]==self)continue;float r=0;for(int c=0;c<3;c++){float e=p[3*i+c]-z[c];r+=e*e;}if(m_<k||r<D[m_-1]){int j=m_<k?m_++:k-1;while(j>0&&D[j-1]>r){D[j]=D[j-1];I[j]=I[j-1];j--;}D[j]=r;I[j]=ix[i];}}return;}
    float e[2];int c[2]={q.l,q.r};for(int s=0;s<2;s++){const ND&w=d[c[s]];e[s]=0;for(int a=0;a<3;a++){float h=z[a]<w.lo[a]?w.lo[a]-z[a]:z[a]>w.hi[a]?z[a]-w.hi[a]:0;e[s]+=h*h;}}int f=e[1]<e[0];for(int s=0;s<2;s++){int b=s?1-f:f;if(m_<k||e[b]<D[m_-1])go_(c[b]);}}
  int nn(const double*y,int k_,int self_,int*I_,float*D_){for(int c=0;c<3;c++)z[c]=y[c]-o_[c];k=k_;self=self_;I=I_;D=D_;m_=0;if(!d.empty())go_(0);return m_;}};
// ---- cubes
#define HS (1<<20)
static uint64_t*hk;static int32_t*he,*hv,*hp,*hc,hep=0;static vector<uint64_t> cutl[24];static const double HALF=4096;static double sh_[3];static int nleaf=0,np_=0;
static inline uint64_t ky(int L,int64_t a,int64_t b,int64_t c){return ((uint64_t)(L+1)<<57)|((uint64_t)a<<38)|((uint64_t)b<<19)|(uint64_t)c;}
static inline int slot(uint64_t z){int i=(int)((z*0x9E3779B97F4A7C15ULL)>>44);while(he[i]==hep&&hk[i]!=z)i=(i+1)&(HS-1);return i;}
static inline bool isc(uint64_t z){int i=slot(z);return he[i]==hep;}
static bool addc(int L,int64_t a,int64_t b,int64_t c){uint64_t z=ky(L,a,b,c);int i=slot(z);if(he[i]==hep)return false;he[i]=hep;hk[i]=z;hv[i]=0;cutl[L].push_back(z);return true;}
struct BN{float c1[3],m1,h,hs;int skip,leaf,lo,n;};static vector<BN> bn;static std::unordered_map<uint64_t,int> nodeof;static vector<int> bx;static double mbit=1,r1b=1,hmin_=1;
// bits are held relative to the grid's corner
static vector<float> gx;
static int divide(int L,int64_t a,int64_t b,int64_t c,int lo,int n){double h=2*HALF/(1<<L);int me=(int)bn.size();bn.push_back(BN());BN q;memset(&q,0,sizeof q);q.h=h;q.leaf=1;q.lo=lo;q.n=n;
  double s1[3]={0},M1=0;const double mw=mbit*G/A0;for(int i=lo;i<lo+n;i++){int j=bx[i];if(st[j]==CG){M1+=mw;for(int d=0;d<3;d++)s1[d]+=mw*gx[3*j+d];}}
  {double e=0;for(int i=lo;i<lo+n;i++)e+=1/ss[bx[i]];q.hs=n?n/e:0;}if(n){uint64_t z=ky(L,a,b,c);nodeof[z]=me;}q.m1=M1;for(int d=0;d<3;d++)q.c1[d]=M1>0?s1[d]/M1:0;
  if(L<3||(n>NREF&&h*.5>=hmin_*.999)){addc(L,a,b,c);double mid[3]={(a+.5)*h,(b+.5)*h,(c+.5)*h};
    int s[9]={0};static vector<int> t;static vector<unsigned char> o;if((int)t.size()<n){t.resize(n+1000);o.resize(n+1000);}for(int i=0;i<n;i++){const float*p=&gx[3*bx[lo+i]];o[i]=(p[0]>=mid[0])|(p[1]>=mid[1])<<1|(p[2]>=mid[2])<<2;s[o[i]+1]++;}for(int g=0;g<8;g++)s[g+1]+=s[g];int w[8];memcpy(w,s,sizeof w);for(int i=0;i<n;i++)t[w[o[i]]++]=bx[lo+i];std::copy(t.begin(),t.begin()+n,bx.begin()+lo);
    int cp[9];memcpy(cp,s,sizeof cp);for(int g=0;g<8;g++)if(cp[g+1]>cp[g]||L<2){q.leaf=0;divide(L+1,2*a+(g&1),2*b+(g>>1&1),2*c+(g>>2),lo+cp[g],cp[g+1]-cp[g]);}}
  q.skip=(int)bn.size();bn[me]=q;return me;}
// pull of the calm charge and its slope at a place, from the tree (coarse; only to choose the cubes)
struct BT{float c[3],m,h2,pad;int skip,leaf;};static vector<BT> bt;
static void bh(const double*z,double e0,double*D,double*F){const float X=z[0],Y=z[1],Z=z[2],e=e0;float a=0,b=0,c=0,t0=0,t1=0,t2=0,t3=0,t4=0,t5=0;const BT*T=bt.data();const int n=(int)bt.size();for(int i=0;i<n;){const BT&q=T[i];float x_=X-q.c[0],y_=Y-q.c[1],z_=Z-q.c[2],r2=x_*x_+y_*y_+z_*z_;
    if(q.leaf||q.h2<1.7f*r2){float u=r2+e+.0625f*q.h2,w=1.f/sqrtf(u),w3=q.m*w*w*w,w5=3*w3*w*w;a+=w3*x_;b+=w3*y_;c+=w3*z_;t0+=w3-w5*x_*x_;t1+=w3-w5*y_*y_;t2+=w3-w5*z_*z_;t3-=w5*x_*y_;t4-=w5*x_*z_;t5-=w5*y_*z_;i=q.skip;}else i++;}
  D[0]=a;D[1]=b;D[2]=c;*F=sqrt(t0*t0+t1*t1+t2*t2+2*(t3*t3+t4*t4+t5*t5));}
static long ncell[6];
// does this empty or thinly filled cube have to be cut because push or wall changes inside it?
static bool dead_;static bool want(const double*z,double h,int nC){dead_=false;if(h*.5<hmin_*.999)return false;double D[3],F;bh(z,.25*h*h,D,&F);double d=sqrt(D[0]*D[0]+D[1]*D[1]+D[2]*D[2]),q=.87*h*.82*F,rs=2.45*d/(F+1e-30);
  double lim=1e9;const double fl=2.7*r1b/HR;dead_=d+1.4*q<.5*D0;if(d+q>.45*D0&&d-q<1.08*D0)lim=std::max(LH*rs,fl);
  double R=0;if(CL){double y[3];for(int c=0;c<3;c++){y[c]=z[c]-HALF+sh_[c]+o_[c];R+=y[c]*y[c];}R=sqrt(R);double f=tab(R,tDl)/(R+1e-9),t=0;for(int c=0;c<3;c++){double e=D[c]+f*y[c];t+=e*e;}t=sqrt(t);if(t+1.4*q>D0||(nC&&R<HB[0]+h))dead_=false;if(d>2e-3&&t+q>D0)lim=std::min(lim,std::max(LA*rs,fl));
    if(nC&&R<HB[1]+.87*h)lim=std::min(lim,HB[2]/HR);}
  else if(d+q>D0)lim=std::min(lim,std::max(LA*rs,fl));
  return h>lim*1.0001;}
static bool wallin(const double*z,double h){double D[3],F;bh(z,.25*h*h,D,&F);double d=sqrt(D[0]*D[0]+D[1]*D[1]+D[2]*D[2]),q=.87*h*.82*F;return d+q>.5*D0&&d-q<1.0*D0;}
static int flat(int L,int64_t a,int64_t b,int64_t c,int up){const int i=slot(ky(L,a,b,c));if(he[i]!=hep)return 0;const double h=2*HALF/(1<<L);const int me=nn_;const bool cut=hv[i]==0;if(!cut&&!hc[i])return 0;if(nn_>=MAXN){printf("too many cubes\n");exit(6);}nn_++;GN&g=gn[me];g.c[0]=(a+.5)*h-HALF+sh_[0];g.c[1]=(b+.5)*h-HALF+sh_[1];g.c[2]=(c+.5)*h-HALF+sh_[2];g.rad=.8660254*h;par_[me]=up;
  if(!cut){g.leaf=1;g.lo=hp[i];g.n=hc[i];g.skip=nn_;return hc[i];}g.leaf=0;g.lo=g.n=0;int n=0;for(int o=0;o<8;o++)n+=flat(L+1,2*a+(o&1),2*b+(o>>1&1),2*c+(o>>2),me);if(!n){nn_=me;return 0;}gn[me].skip=nn_;return n;}
// from the leaves up
static void up_(GM*M){for(int i=nn_-1;i>0;i--){const GM&m=M[i];GM&q=M[par_[i]];const float*c=gn[i].c,*e=gn[par_[i]].c;float d[3]={c[0]-e[0],c[1]-e[1],c[2]-e[2]};const float*P=m.P;for(int k=0;k<3;k++){q.P[k]+=P[k];q.S[k]+=m.S[k]+P[k]*d[k];q.S[4+k]+=m.S[4+k];}q.S[4]+=.5f*(P[0]*d[1]+P[1]*d[0]);q.S[5]+=.5f*(P[0]*d[2]+P[2]*d[0]);q.S[6]+=.5f*(P[1]*d[2]+P[2]*d[1]);}}
static void cubes(){if(!hk){hk=(uint64_t*)calloc(HS,8);he=(int32_t*)calloc(HS,4);hv=(int32_t*)calloc(HS,4);hp=(int32_t*)calloc(HS,4);hc=(int32_t*)calloc(HS,4);}hep++;for(int L=0;L<24;L++)cutl[L].clear();bn.clear();nodeof.clear();nodeof.reserve(20000);bx.clear();gx.resize(3*(size_t)N);for(int d=0;d<3;d++)sh_[d]=(U()-.5)*128;int nC=0;
  for(int i=NS;i<N;i++)if(st[i]==CG||st[i]==CC){bool in=true;for(int d=0;d<3;d++){gx[3*i+d]=x[i][d]-o_[d]-sh_[d]+HALF;if(!(gx[3*i+d]>1&&gx[3*i+d]<2*HALF-1))in=false;}if(in){bx.push_back(i);nC+=st[i]==CC;}}
  divide(0,0,0,0,0,(int)bx.size());bt.resize(bn.size());{int k=0;vector<int> to(bn.size()+1);for(size_t i=0;i<bn.size();i++){to[i]=k;if(bn[i].m1>0)k++;}to[bn.size()]=k;for(size_t i=0;i<bn.size();i++)if(bn[i].m1>0){BT&q=bt[to[i]];for(int d=0;d<3;d++)q.c[d]=bn[i].c1[d];q.m=bn[i].m1;q.h2=bn[i].h*bn[i].h;q.skip=to[bn[i].skip];q.leaf=bn[i].leaf||to[bn[i].skip]==to[i]+1;}bt.resize(k);}
  // leaves: children of cut cubes that are not cut; cut further where the wall or the edge of the push stands
  static std::unordered_set<uint64_t> dead;dead.clear();vector<uint64_t> q,nx;auto leaves=[&](const vector<uint64_t>*l,int nl,vector<uint64_t>&out){for(int L=0;L<nl;L++)for(uint64_t z:l[L]){int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff;int l_=(int)(z>>57)-1;for(int o=0;o<8;o++){uint64_t y=ky(l_+1,2*a+(o&1),2*b+(o>>1&1),2*c+(o>>2));if(!isc(y))out.push_back(y);}}};
  leaves(cutl,24,q);if(!bx.empty())while(!q.empty()){nx.clear();for(uint64_t z:q){int L=(int)(z>>57)-1;int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff;double h=2*HALF/(1<<L),w[3]={(a+.5)*h,(b+.5)*h,(c+.5)*h};if(!want(w,h,nC)){if(dead_)dead.insert(z);}else{addc(L,a,b,c);for(int o=0;o<8;o++)nx.push_back(ky(L+1,2*a+(o&1),2*b+(o>>1&1),2*c+(o>>2)));}}q.swap(nx);}
  for(int L=22;L>0;L--)for(size_t g=0;g<cutl[L].size();g++){uint64_t z=cutl[L][g];int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff,M=(int64_t)1<<L;for(int u=-1;u<2;u++)for(int w=-1;w<2;w++)for(int t=-1;t<2;t++){int64_t A=a+u,B=b+w,C=c+t;if(A<0||B<0||C<0||A>=M||B>=M||C>=M)continue;addc(L-1,A>>1,B>>1,C>>1);}}
  q.clear();leaves(cutl,24,q);nleaf=(int)q.size();
  // which leaves hold calm bits
  for(uint64_t z:q){int i=slot(z);he[i]=hep;hk[i]=z;hv[i]=-1;}int Lm=0;for(uint64_t z:q)Lm=std::max(Lm,(int)(z>>57)-1);
  for(int i:bx){const float*p=&gx[3*i];for(int L=Lm;L>=0;L--){double h=2*HALF/(1<<L);uint64_t z=ky(L,(int64_t)(p[0]/h),(int64_t)(p[1]/h),(int64_t)(p[2]/h));int s=slot(z);if(he[s]==hep){hv[s]=1;break;}}}
  // points of measure: Gauss's rule with 2, 3 or 4 in a row, so that they lie closer than KAP of the size of the bits near by; 3 in a row where the wall stands in empty space
  static const double gx2[2]={-.5/sqrt(3.),.5/sqrt(3.)},gw2[2]={.5,.5},gx3[3]={-.5*sqrt(.6),0,.5*sqrt(.6)},gw3[3]={5./18,8./18,5./18},ga=.5*sqrt(3./7-2./7*sqrt(1.2)),gb=.5*sqrt(3./7+2./7*sqrt(1.2)),wa=(18+sqrt(30.))/72,wb=(18-sqrt(30.))/72,gx4[4]={-gb,-ga,ga,gb},gw4[4]={wb,wa,wa,wb};const double*GX[3]={gx2,gx3,gx4},*GW[3]={gw2,gw3,gw4};
  np_=0;ncu=0;memset(ncell,0,sizeof ncell);for(uint64_t z:q){int L=(int)(z>>57)-1;int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,e=z&0x7ffff;double h=2*HALF/(1<<L),w[3]={(a+.5)*h,(b+.5)*h,(e+.5)*h},c[3];for(int d=0;d<3;d++)c[d]=w[d]-HALF+sh_[d];const int sl_=slot(z),np0=np_;bool oc=hv[sl_]==1;hp[sl_]=np0;hc[sl_]=0;if(!oc&&dead.count(z)){ncell[5]++;continue;}ncell[oc]++;
    double hs=0;int n=2;auto f=nodeof.find(z);if(f!=nodeof.end())hs=bn[f->second].hs;else if(L>0){f=nodeof.find(ky(L-1,a>>1,b>>1,e>>1));if(f!=nodeof.end())hs=bn[f->second].hs;}if(hs>0)n=(int)ceil(h/(KAP*hs)-1e-6);if(n<WG&&wallin(w,h))n=WG;n=n<2?2:n>4?4:n;ncell[n]++;
    if(np_+n*n*n>MAXP-4){printf("too many points\n");exit(6);}const double*X=GX[n-2],*W=GW[n-2];for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){float*p=fN+4*np_;p[0]=c[0]+X[i]*h;p[1]=c[1]+X[j]*h;p[2]=c[2]+X[k]*h;p[3]=h*h*h*W[i]*W[j]*W[k];np_++;}while(np_&3){for(int d=0;d<3;d++)fN[4*np_+d]=fN[4*(np_-1)+d];fN[4*np_+3]=0;np_++;}hc[sl_]=np_-np0;if(ncu<MAXC){CUB&Q=cu[ncu];for(int d=0;d<3;d++)Q.c[d]=c[d];Q.del=(float)(X[n-1]*h*sqrt(3.)*1.00001);Q.lo=np0;Q.n=np_-np0;for(int k=np0/4;k<np_/4;k++)fGC[k]=ncu;}ncu++;}
  for(int n=np_;n<np_+3;n++){for(int d=0;d<3;d++)fN[4*n+d]=np_?fN[4*(np_-1)+d]:1;fN[4*n+3]=0;}nn_=0;if(TREE)flat(0,0,0,0,-1);}
// ---- order of the bits on the chip: G, C, X, stars
static int ord[NM],pos_[NM];static void fill(){int n=0;static vector<char> in;in.assign(N,0);if(FAST)for(int i:bx)if(st[i]==CG){ord[n++]=i;in[i]=1;}for(int k=1;k<4;k++){for(int i=NS;i<N;i++)if(st[i]==k&&!in[i])ord[n++]=i;if(k==1)pm.n1=n;if(k==2)pm.n2=n;}pm.nc=n;for(int i=0;i<NS;i++)ord[n++]=i;pm.n=n;
  for(int j=0;j<n;j++){int i=ord[j];pos_[i]=j;for(int d=0;d<3;d++)fB[4*j+d]=x[i][d]-o_[d];fB[4*j+3]=i<NS?0:(float)(ss[i]*ss[i]);}
  pm.np=np_;pm.ch=CHK;pm.cx=-o_[0];pm.cy=-o_[1];pm.cz=-o_[2];pm.cl=CL&&(LOOSE||pm.n2>pm.n1);pm.tdi=TDI;pm.D0=D0;pm.eps=EPS;pm.b=BB;pm.e03=(float)(SFT*SFT);pm.mc=mbit*G/A0;pm.ms=m[0]*G/A0;pm.soft=SOFT;pm.way=1;pm.nn=nn_;pm.th=TH;pm.nb=ntn;pm.tb=TB_;pm.sb=SB;pm.kf=KF;pm.ncu=ncu;pm.pot=POT;pm.nnl=(pm.n1+CHL-1)/CHL+1;pm.nnb=(ncu+CHK-1)/CHK+1;}
static void bitstree(){ntn=0;static vector<int> to;to.resize(bn.size()+1);for(size_t i=0;i<bn.size();i++){to[i]=ntn;if(bn[i].m1>0)ntn++;}to[bn.size()]=ntn;if(ntn>=NM){printf("too many lumps\n");exit(6);}
  for(size_t k=0;k<bx.size();k++){const int i=bx[k];for(int d=0;d<3;d++)fL[4*k+d]=x[i][d]-o_[d];fL[4*k+3]=st[i]==CG?(float)(ss[i]*ss[i]):-1.f;}
  for(size_t i=0;i<bn.size();i++)if(bn[i].m1>0){const BN&b=bn[i];TN&t=tn[to[i]];double c[3]={0},M=0,R=0,H=0,Q[6]={0};for(int k=b.lo;k<b.lo+b.n;k++){const float*p=fL+4*k;if(p[3]<0)continue;M++;for(int d=0;d<3;d++)c[d]+=p[d];H=std::max(H,(double)p[3]);}for(int d=0;d<3;d++){c[d]/=M>0?M:1;t.c[d]=c[d];}
    for(int k=b.lo;k<b.lo+b.n;k++){const float*p=fL+4*k;if(p[3]<0)continue;double e[3],r=0;for(int d=0;d<3;d++){e[d]=p[d]-c[d];r+=e[d]*e[d];}R=std::max(R,r);Q[0]+=3*e[0]*e[0]-r;Q[1]+=3*e[1]*e[1]-r;Q[2]+=3*e[2]*e[2]-r;Q[3]+=3*e[0]*e[1];Q[4]+=3*e[0]*e[2];Q[5]+=3*e[1]*e[2];}
    for(int k=0;k<6;k++)t.Q[k]=Q[k];t.m=M;t.rad=sqrt(R);t.hm=sqrt(H);t.skip=to[b.skip];t.leaf=b.leaf||to[b.skip]==to[i]+1;t.lo=b.lo;t.n=b.n;}}
static double apush[NM][3],agr[NM][3],pot_[NM];static int NOPUSH=0,RAW=0;static long nforce=0;
static void outer(int i,double*a,double*ph){double R=0;for(int d=0;d<3;d++)R+=x[i][d]*x[i][d];R=sqrt(R);double g=-tab(R,tG);*ph=tab(R,tPHI);if(st[i]==CC||(SAB==3&&st[i]==CG)){g+=tab(R,tPU);*ph+=tab(R,tY2)-tab(R,tW2);}for(int d=0;d<3;d++)a[d]=g*x[i][d]/(R+1e-9);}
static double netP[3],netW[3];
static void rooms(){if(!bQ){bQ=[DV newBufferWithLength:2*(NSUInteger)MAXC*(NC+3*CHL) options:MTLResourceStorageModePrivate];bQB=[DV newBufferWithLength:2*(NSUInteger)(NC+4)*(MAXC+3*CHK) options:MTLResourceStorageModePrivate];if(!bQ||!bQB){printf("no memory on the chip\n");exit(5);}}}
static void forces(bool push,bool newc){if(push&&(newc||!np_))cubes();if(push&&FT)bitstree();fill();const bool pp=push&&pm.n2&&!NOPUSH;@autoreleasepool{id<MTLCommandBuffer> c=[QU commandBuffer];const bool fs=FAST&&!TREE&&!FT&&pm.n2==pm.n1&&!pm.cl&&ncu<=MAXC;if(pp&&fs){rooms();enc(c,kLo,(NSUInteger)ncu*CHL,{bB,bCU,bLX,nil,bQ,bK});enc(c,kFc,np_/4,{bB,bN,bCU,nil,bLX,bV1,bE1,bD1,bQ,bK,bGC});enc(c,kMo,ncu,{bN,bCU,bV1,nil,bMM});enc(c,kBc,(NSUInteger)pm.n1*CHK,{bB,bN,bCU,nil,bMM,bV1,bA,bQB});}else if(pp){if(FT)enc(c,kFt,(np_+3)/4,{bB,bN,bTN,nil,bT,bV1,bV2,bE1,bE2,bD1,bD2,bL});else enc(c,kF,(np_+3)/4,{bB,bN,nil,nil,bT,bV1,bV2,bE1,bE2,bD1,bD2});if(!TREE){if(np_>400000){go(c);c=[QU commandBuffer];}enc(c,kB,(NSUInteger)(pm.n2+3)/4*CHK,{bB,bN,nil,nil,nil,bV1,bV2,bA});}else{const bool t=pm.n2>pm.n1;enc(c,kM,nn_,{nil,bN,nil,nil,nil,bV1,nil,bGN,bM[0]});if(t)enc(c,kM,nn_,{nil,bN,nil,nil,nil,bV2,nil,bGN,bM[1]});go(c);up_(gm[0]);if(t)up_(gm[1]);c=[QU commandBuffer];enc(c,kBt,pm.n2,{bB,bN,nil,nil,nil,bV1,bV2,bGN,bM[0],bM[1],bA});}}enc(c,kG,(NSUInteger)pm.n*CHG,{bB,nil,nil,nil,nil,nil,nil,bG});go(c);}
  const double f=A0/FPI;if(push)memset(apush,0,sizeof(double)*3*N);for(int j=0;j<(int)pm.n;j++){int i=ord[j];if(pp&&j<(int)pm.n2){double a[3]={0,0,0};if(TREE)for(int d=0;d<3;d++)a[d]=fA[4*j+d];else for(int k=0;k<CHK;k++)for(int d=0;d<3;d++)a[d]+=fA[4*(j*CHK+k)+d];for(int d=0;d<3;d++)apush[i][d]=f*a[d];}double e[3]={0},ph=0;if(CL)outer(i,e,&ph);double w[4]={0,0,0,0};for(int k=0;k<CHG;k++)for(int d=0;d<4;d++)w[d]+=fG[4*(j*CHG+k)+d];for(int d=0;d<3;d++){agr[i][d]=A0*w[d];acc[i][d]=agr[i][d]+e[d];}pot_[i]=-A0*w[3];}
  // what the push may do to the whole halo is only what the loose charge's slope asks: - sum w E(T)T/T . dD0. The rest is an error of the sum over points and is taken off
  if(pp&&pm.n1&&!RAW){double w[3]={0},s[3]={0};if(CL&&LOOSE)for(int n=0;n<np_;n++){const float*e=fE1+4*n,*p=fN+4*n;if(e[0]==0&&e[1]==0&&e[2]==0)continue;double y[3],R=0,q=0;for(int d=0;d<3;d++){y[d]=p[d]+o_[d];R+=y[d]*y[d];}R=sqrt(R)+1e-9;double l=tab(R,tDl),g=(tab(R+1,tDl)-tab(R>1?R-1:0,tDl))*.5;for(int d=0;d<3;d++){y[d]/=R;q+=y[d]*e[d];}for(int d=0;d<3;d++)w[d]+=l/R*(e[d]-q*y[d])+g*q*y[d];}
    const double c=-A0*A0/(FPI*G)/mbit/pm.n1;for(int d=0;d<3;d++)w[d]*=c;for(int j=0;j<(int)pm.n1;j++)for(int d=0;d<3;d++)s[d]+=apush[ord[j]][d]/pm.n1;for(int d=0;d<3;d++){netP[d]=s[d];netW[d]=w[d];}for(int j=0;j<(int)pm.n1;j++)for(int d=0;d<3;d++)apush[ord[j]][d]+=w[d]-s[d];}nforce++;}
// energy of push and wall on the present points
static double Fdisc(double*FE=0,double*FS=0){double a=0,s=0;const double f=A0*A0/(FPI*G);for(int n=0;n<np_;n++){double d1=0,t=0,z[3]={0},c[3]={0};const float*p=fN+4*n,*D=fD1+4*n,*Q=fD2+4*n;if(CL){double R=0,y[3];for(int d=0;d<3;d++){y[d]=p[d]+o_[d];R+=y[d]*y[d];}R=sqrt(R)+1e-5;double l=tab(R,tDl)/R,k=tab(R,tDc)/R;for(int d=0;d<3;d++){z[d]=l*y[d];c[d]=k*y[d];}}
    for(int d=0;d<3;d++){d1+=(double)D[d]*D[d];t+=(z[d]+D[d])*(z[d]+D[d]);}a+=fN[4*n+3]*UU(sqrt(t));s+=fN[4*n+3]*SS(sqrt(d1));
    if(pm.n2>pm.n1){double T=0,Tc=0,B=0,Bc=0,dt=0,db=0;for(int d=0;d<3;d++){double u=z[d]+c[d],w=u+Q[d];T+=w*w;Tc+=u*u;dt+=u*Q[d];B+=(c[d]+Q[d])*(c[d]+Q[d]);Bc+=c[d]*c[d];db+=c[d]*Q[d];}T=sqrt(T);Tc=sqrt(Tc);B=sqrt(B);Bc=sqrt(Bc);a+=fN[4*n+3]*(UU(T)-UU(Tc)-EE(Tc)*dt/(Tc+1e-30));s+=fN[4*n+3]*(SS(B)-SS(Bc)-SP(Bc)*db/(Bc+1e-30));}}
  if(FE)*FE=f*a;if(FS)*FS=f*s;return f*(a-s);}
// ---- smoothing length of every cold bit, from its 8 nearest of the same kind
static double rho16[NM];static vector<int> nb16;static KD KA,KG_;
static void smooth(){vector<int> id,lack[3];for(int i=NS;i<N;i++)id.push_back(i);KA.build(id);nb16.resize(16*(size_t)N);int I[20];float D[20];const double c8=cbrt(FPI/3/8.5);for(int i:id){int q=KA.nn(x[i],16,i,I,D);double r=std::max(sqrt((double)D[q-1]),.3);rho16[i]=(q-1)*m[i]/(FPI/3*r*r*r);int n=0,k=st[i];double r8=0;for(int j=0;j<16;j++){nb16[16*(size_t)i+j]=j<q?I[j]:-1;if(j<q&&n<8&&(k==CX||st[I[j]]==k)){n++;r8=sqrt(D[j]);}}if(n==8)ss[i]=ALF*r8*c8;else lack[k==CX?0:k].push_back(i);}
  for(int k=1;k<3;k++)if(!lack[k].empty()){id.clear();for(int i=NS;i<N;i++)if(st[i]==k)id.push_back(i);KG_.build(id);for(int i:lack[k]){int q=KG_.nn(x[i],8,i,I,D);ss[i]=q?ALF*sqrt(D[q-1])*cbrt(FPI/3/(q+.5)):400;}}
  double e=EM*sqrt(G*mbit/A0);for(int i=NS;i<N;i++){if(ss[i]<e)ss[i]=e;if(ss[i]>400)ss[i]=400;}}
// ---- the middle of the stars
static double mid_[3],mV[3];static void middle(){for(int g=0;g<50;g++){double s[3]={0},w[3]={0},M=0;for(int i=0;i<NS;i++){double r=0;for(int d=0;d<3;d++)r+=(x[i][d]-mid_[d])*(x[i][d]-mid_[d]);if(r<100){M+=m[i];for(int d=0;d<3;d++){s[d]+=m[i]*x[i][d];w[d]+=m[i]*v[i][d];}}}if(M<=0)return;double e=0;for(int d=0;d<3;d++){e+=fabs(s[d]/M-mid_[d]);mid_[d]=s[d]/M;mV[d]=w[d]/M;}if(e<1e-9)break;}}
// ---- rule 8, way down: is the foot of the way down in the potential of body 1 (stars and calm bits of the galaxy) in the stars?
static long nfeet=0,nfar=0,nsteps=0;static vector<float> wb;static int wn0=0,wn1=0;   // body 1 for the steps: stars, then calm bits; x y z
static void body1(){wn0=NS;wn1=NS;for(int i=NS;i<N;i++)wn1+=st[i]==CG;wb.resize(4*(size_t)((wn1+7)/4*4)+16);size_t n=wb.size()/4;float*X=wb.data(),*Y=X+n,*Z=Y+n;int j=0;for(int i=0;i<N;i++)if(i<NS||st[i]==CG){X[j]=x[i][0]-o_[0];Y[j]=x[i][1]-o_[1];Z[j]=x[i][2]-o_[2];j++;}}
// potential and pull at z (relative to o_); skip: a calm bit whose own share is left out, given by its place
static double down1(const double*z,const double*own,double*g){size_t n=wb.size()/4;const float*X=wb.data(),*Y=X+n,*Z=Y+n;const float a=z[0],b=z[1],c=z[2];double P=0,S[3]={0};for(int k=0;k<2;k++){const int lo=k?wn0:0,hi=k?wn1:wn0;const float e=k?9.f:.09f;float p=0,sx=0,sy=0,sz=0;
#pragma clang loop vectorize(enable) interleave_count(4)
    for(int j=lo;j<hi;j++){float u=X[j]-a,v_=Y[j]-b,w=Z[j]-c,q=1.f/sqrtf(u*u+v_*v_+w*w+e),q3=q*q*q;p+=q;sx+=q3*u;sy+=q3*v_;sz+=q3*w;}
    const double M=G*(k?mbit:m[0]);P-=M*p;S[0]+=M*sx;S[1]+=M*sy;S[2]+=M*sz;}
  if(own){double r=9,d[3];for(int q=0;q<3;q++){d[q]=own[q]-z[q];r+=d[q]*d[q];}double q=1/sqrt(r),M=G*mbit;P+=M*q;for(int k=0;k<3;k++)S[k]-=M*q*q*q*d[k];}for(int d=0;d<3;d++)g[d]=S[d];nsteps++;return P;}
// steps along the pull from the place of bit i until no step leads lower; true if it ends in the stars
static bool descend(int i){double z[3],own[3],g[3],c[3],P,R2=16./9*Re*Re;for(int d=0;d<3;d++){own[d]=z[d]=x[i][d]-o_[d];c[d]=mid_[d]-o_[d];}const double*ow=st[i]==CG?own:0;P=down1(z,ow,g);double l=2.5;for(int k=0;k<4000;k++){double r=0;for(int d=0;d<3;d++)r+=(z[d]-c[d])*(z[d]-c[d]);if(r<R2)return true;double q=sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);if(!(q>0)||l<.1)return false;double y[3],h[3];for(int d=0;d<3;d++)y[d]=z[d]+l*g[d]/q;double Q=down1(y,ow,h);if(Q<P){P=Q;for(int d=0;d<3;d++){z[d]=y[d];g[d]=h[d];}l=fmin(l*1.3,5.);}else l*=.5;}return false;}
static void ways();
// ---- fields for the labels, at every cold bit
static double P1[NM],P2[NM],Y1[NM],Y2[NM],W1[NM],W2[NM],DD1[NM],DD2[NM],u1[NM][3],sl[NM],V1_[NM],V2_[NM],RR[NM],phib[NM];static bool wayd[NM];
static bool LBR=false;static double Vf_[3];   // SWD1: the fields at the bits are there already, from the round on the chip; speeds there are against Vf_
static void labels(bool fresh=false){const bool rd_=LBR;LBR=false;if(!rd_){fill();for(int j=0;j<(int)pm.nc;j++)for(int d=0;d<3;d++)fVl[4*j+d]=v[ord[j]][d]-mV[d];}
  if(!rd_)@autoreleasepool{id<MTLCommandBuffer> c=[QU commandBuffer];if(!pm.n2){for(int n=0;n<4*np_;n++)fV1[n]=fV2[n]=fE1[n]=fE2[n]=0;}else if(!fresh)enc(c,kF,(np_+3)/4,{bB,bN,nil,nil,bT,bV1,bV2,bE1,bE2,bD1,bD2});if(!TREE||!pm.n2)enc(c,kL,(pm.nc+3)/4,{bB,nil,bN,nil,nil,bV1,bV2,bE1,bE2,bO});else{const bool t=pm.n2>pm.n1;id<MTLBuffer> w[4]={bV1,bV2,bE1,bE2};for(int k=0;k<4;k++)if(t||k%2==0)enc(c,kM,nn_,{nil,bN,nil,nil,nil,w[k],nil,bGN,bM[k]});go(c);for(int k=0;k<4;k++)if(t||k%2==0)up_(gm[k]);c=[QU commandBuffer];enc(c,kLt,pm.nc,{bB,bN,nil,nil,bV1,bV2,bE1,bGN,bE2,bO,bM[0],bM[1],bM[2],bM[3]});}enc(c,kL2,pm.nc,{bB,nil,nil,nil,nil,nil,nil,nil,nil,bO});enc(c,kR,pm.nc,{bB,nil,nil,nil,nil,bVl,nil,nil,nil,bO,bF});go(c);}
  const double f=A0/FPI;for(int j=0;j<(int)pm.nc;j++){int i=ord[j];const float*o=fO+16*j,*q=fF+4*j;double R=0,r=0;for(int d=0;d<3;d++){R+=x[i][d]*x[i][d];r+=(x[i][d]-mid_[d])*(x[i][d]-mid_[d]);}R=sqrt(R);r=sqrt(r);RR[i]=CL?R:1e9;
    Y1[i]=f*o[0];W1[i]=f*o[1];Y2[i]=f*o[2];W2[i]=f*o[3];DD1[i]=sqrt(o[4]*o[4]+o[5]*o[5]+o[6]*o[6]);P1[i]=A0*o[7];P2[i]=A0*o[11];double d2=0;for(int d=0;d<3;d++){double c=CL?tab(R,tDc)*x[i][d]/(R+1e-9):0;d2+=(c+o[8+d])*(c+o[8+d]);}DD2[i]=sqrt(d2);
    if(CL){Y1[i]+=tab(R,tY1);Y2[i]+=tab(R,tY2);W2[i]+=tab(R,tW2);P2[i]+=tab(R,tP2);}sl[i]=sqrt(o[12]*o[12]+o[13]*o[13]+o[14]*o[14]);phib[i]=A0*o[15];wayd[i]=true;for(int d=0;d<3;d++)u1[i][d]=q[3]>0?q[d]+(rd_?Vf_[d]:mV[d]):1e6;if(!(q[3]>0))P1[i]=0;
    V1_[i]=sqrt(r*A0*rootE(DD1[i]));V2_[i]=CL?sqrt(R*A0*rootE(DD2[i])):0;}
  if(WAY)ways();}
static void ways(){static int nx[NM];static signed char ok[NM];body1();const double R2=16./9*Re*Re;for(int i=NS;i<N;i++){ok[i]=-1;int b=i;double p=phib[i];for(int j=0;j<16;j++){int k=nb16[16*(size_t)i+j];if(k>=0&&phib[k]<p){p=phib[k];b=k;}}nx[i]=b;}
  for(int i=NS;i<N;i++){if(ok[i]>=0)continue;int f=i,c=0;while(ok[f]<0&&nx[f]!=f){f=nx[f];if(++c>N)break;}if(ok[f]<0){double r=0;for(int d=0;d<3;d++)r+=(x[f][d]-mid_[d])*(x[f][d]-mid_[d]);nfeet++;if(r<R2)ok[f]=1;else{nfar++;ok[f]=descend(f);}}int e=i;while(e!=f){int t=nx[e];ok[e]=ok[f];e=t;}}
  for(int i=NS;i<N;i++)wayd[i]=ok[i]==1;}
// ---- rules
static inline double H_(int k,int i){return k==1?Y1[i]-W1[i]:Y2[i]-W2[i];}static inline double Y_(int k,int i){return k==1?Y1[i]:Y2[i];}
static inline double rel(int k,int i){double s=0;for(int d=0;d<3;d++){double e=v[i][d]-(k==1?u1[i][d]:0);s+=e*e;}return sqrt(s);}
static bool held(int k,int i){if(k==2&&!CL)return false;if(k==1&&((REACH&&sl[i]<Y0)||(WAY&&!wayd[i])))return false;double s=rel(k,i);return .5*s*s+(st[i]==k?H_(k,i):0)<(k==1?P1[i]:P2[i]);}
static int home(int i){if(st[i]==CX){bool a=held(1,i),b=held(2,i);if(a&&b)return rel(1,i)<=rel(2,i)?1:2;return a?1:b?2:0;}int k=st[i],o=3-k;return held(k,i)?k:held(o,i)?o:0;}
static bool openp(int i){if(!CL)return false;double s=0;for(int d=0;d<3;d++)s+=u1[i][d]*u1[i][d];return sqrt(s)<=std::min(V1_[i],V2_[i])/6;}
static bool may(int i,int k){return home(i)==k||(openp(i)&&held(k,i));}
static bool rest(int i){int k=st[i];return rel(k,i)<=(k==1?V1_[i]:V2_[i])/6;}
static bool letgo(int i){int k=st[i];if(SAB==2)return false;if(k==1&&((REACH&&sl[i]<Y0)||(WAY&&!wayd[i])))return true;return !held(k,i)&&(k==1?DD1[i]:DD2[i])<.5*D0;}
static double lgcost(int i){return SAB==1?0:std::max(-H_(st[i],i),0.);}
enum{cXX,cHEAL,cHEALNO,cTOUCH,cNOREST,cNOSLOW,cOVER,cBREAK,cBRNO,cLET,cLETNO,kHEAL1,kHEAL2,kTOUCH,kOVER,kBREAK,kLET,kLETNO,nOWN,nCLU,nCNT};static long cnt[nCNT];static const char*cnm[nCNT]={"XX","heal","healno","touch","norest","noslow","over","break","breakno","letgo","letgono","c_heal1","c_heal2","c_touch","c_over","c_break","c_letgo","c_letgono","own","cluster"};
static double warm=0,motn=0,hght=0;  // books: lost warmth, change of motion, change of height, each times one bit's mass
// what is left of w^2; a: states are changed here. Two bits of the galaxy
static void meet(int i,int j){double dv[3],w2=0;for(int d=0;d<3;d++){dv[d]=v[i][d]-v[j][d];w2+=dv[d]*dv[d];}double w=sqrt(w2),q=w2,dH=0;bool ci=false,cj=false;int a=st[i],b=st[j];cnt[nOWN]++;
  const bool li=a!=CX&&letgo(i),lj=b!=CX&&letgo(j);
  if(a==CX&&b==CX){cnt[cXX]++;return;}
  if(a==CX||b==CX){int s=a==CX?i:j,k=a==CX?b:a;if(w<VA&&home(s)==k){double H=H_(k,s),r=.7225*w2-4*std::max(H,0.);if(r>=0){q=r;st[s]=k;dH+=H;(s==i?ci:cj)=true;cnt[cHEAL]++;}else cnt[cHEALNO]++;}}
  else if(w<VB){const bool df=a!=b;if(df&&(rest(i)||rest(j))&&!openp(i))cnt[cNOREST]++;else if(w2<.1*(Y_(a,i)+Y_(b,j)))cnt[cNOSLOW]++;
    else{q=.7225*w2;cnt[cTOUCH]++;if(df){double fi=H_(b,i)-H_(a,i),fj=H_(a,j)-H_(b,j);if(fi<=fj){if(fi<0&&may(i,b)){st[i]=b;ci=true;dH+=fi;cnt[cOVER]++;}}else if(fj<0&&may(j,a)){st[j]=a;cj=true;dH+=fj;cnt[cOVER]++;}}}}
  else if(SAB!=2){bool ri=rest(i),rj=rest(j);if(!(ri&&rj)){double Hi=H_(a,i),Hj=H_(b,j),c=(ri?0:std::max(-Hi,0.))+(rj?0:std::max(-Hj,0.));if(.25*w2>=c){q=w2-4*c;if(!ri){st[i]=CX;ci=true;dH-=Hi;cnt[cBREAK]++;}if(!rj){st[j]=CX;cj=true;dH-=Hj;cnt[cBREAK]++;}}else cnt[cBRNO]++;}}
  if(!ci&&li){double c=lgcost(i),r=q-4*c;if(r>=0){q=r;dH-=H_(a,i);st[i]=CX;cnt[cLET]++;}else cnt[cLETNO]++;}
  if(!cj&&lj){double c=lgcost(j),r=q-4*c;if(r>=0){q=r;dH-=H_(b,j);st[j]=CX;cnt[cLET]++;}else cnt[cLETNO]++;}
  motn+=.25*(q-w2);hght+=dH;warm-=.25*(q-w2)+dH;
  if(q!=w2){double f=w>0?.5*(sqrt(q)/w-1):0;for(int d=0;d<3;d++){v[i][d]+=f*dv[d];v[j][d]-=f*dv[d];}}}
// a bit and the cluster's charge. cs: share of this galaxy's cold bits that is calm; ms: share of its G bits that move. kd,vp: partner if given (checks)
static double PV[3];static int PK=-1,PMV=-1;static void meetc(int i,double cs,double ms,int kd=-1){double R=RR[i];cnt[nCLU]++;
  if(kd<0){double u=U(),fl=tab(R,tFL),fc=tab(R,tFC);kd=u<fl?0:u<fl+fc?1:u<fl+fc+.18*cs?2:3;double s=tab(R,tSG)*(kd==0?1.25:1);for(int d=0;d<3;d++)PV[d]=s*gau();}   // 0 loose, 1 C, 2 in another galaxy, 3 broken
  double dv[3],w2=0,vp=0;for(int d=0;d<3;d++){dv[d]=v[i][d]-PV[d];w2+=dv[d]*dv[d];vp+=PV[d]*PV[d];}vp=sqrt(vp);double w=sqrt(w2),q=w2,dH=0;int a=st[i];bool ch=false;const bool l=a!=CX&&letgo(i);
  bool pmv=kd==0?true:kd==1?vp>sqrt(tab(R,tG)*R)/6:kd==2?U()<ms:true;PK=kd;PMV=pmv;
  if(a==CX){if(kd<2&&w<VA){int h=home(i),k=kd==1?(h==2?2:0):h;if(k){double H=H_(k,i),r=.7225*w2-4*std::max(H,0.);if(r>=0){q=r;st[i]=k;ch=true;dH+=H;cnt[k==1?kHEAL1:kHEAL2]++;}}}}
  else if(kd==3){if(w<VA){q=.7225*w2;cnt[kTOUCH]++;}}
  else if(w<VB){bool mi=!rest(i);if(kd==0||(kd==1&&a==CC)||(mi&&pmv)){double Yp=kd==2?Y_(a,i):Y2[i];if(w2>=.1*(Y_(a,i)+Yp)){q=.7225*w2;cnt[kTOUCH]++;if(a==CG&&kd==1&&H_(2,i)<H_(1,i)&&may(i,2)){st[i]=CC;ch=true;dH+=H_(2,i)-H_(1,i);cnt[kOVER]++;}}}}
  else if(SAB!=2&&!rest(i)){double H=H_(a,i),c=std::max(-H,0.);if(kd==2&&pmv)c*=2;if(!(kd==1&&pmv)&&.25*w2>=c){q=w2-4*c;st[i]=CX;ch=true;dH-=H;cnt[kBREAK]++;}}
  if(!ch&&l){double c=lgcost(i),r=q-4*c;if(r>=0){q=r;dH-=H_(a,i);st[i]=CX;cnt[kLET]++;}else cnt[kLETNO]++;}
  motn+=.25*(q-w2);hght+=dH;warm-=.25*(q-w2)+dH;
  if(q!=w2){double f=w>0?.5*(sqrt(q)/w-1):0;for(int d=0;d<3;d++)v[i][d]+=f*dv[d];}}
static int poisson(double a){if(a>30)a=30;double L=exp(-a),p=1;int k=0;do{k++;p*=U();}while(p>L);return k-1;}
static void shares(double*cs,double*ms){int c=0,g=0,mv=0;for(int i=NS;i<N;i++){if(st[i]!=CX)c++;if(st[i]==CG){g++;mv+=!rest(i);}}*cs=(double)c/NC;*ms=g?(double)mv/g:0;}
static int st0[NM];static void meetings(double h){labels(true);memcpy(st0,st,sizeof(int)*N);static vector<int> pr;pr.clear();for(int i=NS;i<N;i++){int k=poisson(.5*KMEET*rho16[i]*h);if(k>10)k=10;while(k-->0)pr.push_back(i);}for(size_t i=pr.size();i>1;i--)std::swap(pr[i-1],pr[(size_t)(U()*i)]);
  double cs,ms;shares(&cs,&ms);for(int i:pr){int j=nb16[16*(size_t)i+(int)(U()*16)];if(j>=0)meet(i,j);}
  if(CL)for(int i=NS;i<N;i++){double p=1-exp(-KMEET*tab(RR[i],tRHO)*h);if(U()<p)meetc(i,cs,ms);}
  if(SAB==1)for(int i=NS;i<N;i++)if(st[i]==CG&&sl[i]<.5*Y0){st[i]=CX;cnt[cLET]++;}
  for(int i=NS;i<N;i++)if(st[i]!=st0[i])for(int d=0;d<3;d++)apush[i][d]=0;} // the push on a bit of a new kind sets in with the next sum
// ---- start
static void load(const char*f){FILE*h=fopen(f,"rb");if(!h){printf("no file %s\n",f);exit(3);}int32_t n[2];double Re_[3];if(fread(n,4,2,h)!=2||fread(Re_,8,3,h)!=3)exit(3);NS=n[0];NC=n[1];N=NS+NC;Re=Re_[0];EDGE=Re_[1];FS=Re_[2];if(N>NM-1)exit(3);vector<double> b(7*(size_t)N);if(fread(b.data(),8,b.size(),h)!=b.size())exit(3);fclose(h);for(int i=0;i<N;i++){for(int d=0;d<3;d++){x[i][d]=b[7*i+d];v[i][d]=b[7*i+3+d];}m[i]=b[7*i+6];st[i]=i<NS?STAR:ORD?CX:CG;}mbit=m[NS];r1b=sqrt(G*mbit/(A0*D0));}
static void ctab(const char*f){FILE*h=fopen(f,"rb");if(!h){printf("no table of the host\n");exit(3);}int32_t n[2];double q[5];if(fread(n,4,2,h)!=2||fread(q,8,5,h)!=5)exit(3);nT=n[0];nc_=n[1];TDI=1/q[0];for(int k=0;k<3;k++)HB[k]=q[1+k];if(q[4]!=FS&&q[4]>0){printf("host and satellite enlarged by different f\n");exit(3);}TB=(double*)malloc(8*(size_t)nT*nc_);if(nc_!=13||nT>8192||fread(TB,8,(size_t)nT*nc_,h)!=(size_t)nT*nc_)exit(3);fclose(h);for(int i=0;i<nT;i++){fT[2*i]=TB[i*nc_+tDl];fT[2*i+1]=TB[i*nc_+tDc];if(TB[i*nc_+tDl]!=0)LOOSE=true;if(TB[i*nc_+tY1]!=0){printf("the loose charge pushes by itself: not provided for\n");exit(3);}}for(int i=nT;i<8192;i++){fT[2*i]=fT[2*nT-2];fT[2*i+1]=fT[2*nT-1];}}
static void dump(const char*f){FILE*h=fopen(f,"wb");double hd[8]={(double)NS,(double)NC,mid_[0],mid_[1],mid_[2],mV[0],mV[1],mV[2]};fwrite(hd,8,8,h);for(int i=NS;i<N;i++){double q[32]={x[i][0],x[i][1],x[i][2],v[i][0],v[i][1],v[i][2],(double)st[i],apush[i][0],apush[i][1],apush[i][2],agr[i][0],agr[i][1],agr[i][2],P1[i],DD1[i],Y1[i],W1[i],P2[i],DD2[i],Y2[i],W2[i],u1[i][0],u1[i][1],u1[i][2],sl[i],V1_[i],V2_[i],ss[i],rho16[i],(double)rest(i),(double)held(1,i),(double)home(i)+10*(wayd[i]?1:0)};fwrite(q,8,32,h);}fclose(h);}
struct OUT{double warm,sig,sig3,sigc,cm,nlet,noway,t,all[5],star[5],g[5],c[5],xx[5],sh[3],rest,held,dens,far,s0,rmid,ek,ep,ef,mom[3],R,cs16;};static vector<OUT> outs;
// SWD1: spread of the star speeds along a line: stars seen inside Rh from the middle of the stars, no farther from it than the halo's edge, mean of three lines of sight at right angles; sig3: stars inside the ball Rh, one way; sigc: cold bits inside 4/3 Rh, one way
static void star_speeds(double&s1,double&s3,double&sc){double a=0,b=0,c=0;for(int k=0;k<3;k++){double n=0,u=0,uu=0,n3=0,w=0,ww=0;for(int i=0;i<NS;i++){double r=0,p=0;for(int d=0;d<3;d++){double e=x[i][d]-mid_[d];r+=e*e;if(d!=k)p+=e*e;}const double q=v[i][k]-mV[k];if(p<Re*Re&&r<EDGE*EDGE){n++;u+=q;uu+=q*q;}if(r<Re*Re){n3++;w+=q;ww+=q*q;}}if(n)a+=uu/n-u*u/n/n;if(n3)b+=ww/n3-w*w/n3/n3;
    double m0=0,y=0,yy=0;for(int i=NS;i<N;i++){double r=0;for(int d=0;d<3;d++){double e=x[i][d]-mid_[d];r+=e*e;}if(r<16./9*Re*Re){const double q=v[i][k]-mV[k];m0++;y+=q;yy+=q*q;}}if(m0)c+=yy/m0-y*y/m0/m0;}s1=sqrt(a/3/FS);s3=sqrt(b/3/FS);sc=sqrt(c/3/FS);}
// SWD1: the middle of all the mass, by the rule of the stars' middle (mean place within 10 kpc of the last one, from the stars' middle on): how far from the stars'
static double allmid(){double z[3]={mid_[0],mid_[1],mid_[2]};for(int g=0;g<200;g++){double s[3]={0},M=0,e=0;for(int i=0;i<N;i++){double r=0;for(int d=0;d<3;d++)r+=(x[i][d]-z[d])*(x[i][d]-z[d]);if(r<100){M+=m[i];for(int d=0;d<3;d++)s[d]+=m[i]*x[i][d];}}if(M<=0)break;for(int d=0;d<3;d++){e+=fabs(s[d]/M-z[d]);z[d]=s[d]/M;}if(e<1e-6)break;}double r=0;for(int d=0;d<3;d++)r+=(z[d]-mid_[d])*(z[d]-mid_[d]);return sqrt(r);}
static void snapshot(const char*f){FILE*h=fopen(f,"wb");double hd[8]={(double)NS,(double)NC,mid_[0],mid_[1],mid_[2],FS,Re,EDGE};fwrite(hd,8,8,h);vector<float> b(7*(size_t)N);for(int i=0;i<N;i++){for(int d=0;d<3;d++){b[7*i+d]=x[i][d]-mid_[d];b[7*i+3+d]=v[i][d]-mV[d];}b[7*i+6]=st[i];}fwrite(b.data(),4,b.size(),h);fclose(h);}
static void reading(double t){middle();labels();OUT o;memset(&o,0,sizeof o);o.t=t;const int cal=ORD?CX:CG;if(!WAY&&!ORD&&pm.n1){ways();}double rr[5]={4./3*Re,3*Re,EDGE,Re,2*EDGE};int ng=0,nr=0,nh=0,n0=0,cm=0,c0=0;for(int i=0;i<N;i++){double r=0;for(int d=0;d<3;d++)r+=(x[i][d]-mid_[d])*(x[i][d]-mid_[d]);for(int k=0;k<5;k++)if(r<rr[k]*rr[k]){o.all[k]+=m[i];(st[i]==STAR?o.star:st[i]==CG?o.g:st[i]==CC?o.c:o.xx)[k]+=m[i];}if(st[i]==CG){ng++;nr+=rest(i);nh+=held(1,i);if(sl[i]<Y0)n0++;if(!wayd[i])o.noway+=1;}}if(ng)o.noway/=ng;if(!WAY)for(int i=NS;i<N;i++)wayd[i]=true;
  star_speeds(o.sig,o.sig3,o.sigc);o.cm=allmid();o.nlet=(double)(cnt[cLET]+cnt[kLET]);o.warm=warm*mbit;
  (void)cm;(void)c0;for(int i=NS;i<N;i++)o.sh[st[i]-1]+=1./NC;o.rest=ng?(double)nr/ng:0;o.held=ng?(double)nh/ng:0;o.s0=ng?(double)n0/ng:0;
  // densest place of the calm charge: the G bit whose 32 nearest G bits lie closest, mean place of these
  {vector<int> id;for(int i=NS;i<N;i++)if(st[i]==cal)id.push_back(i);if(id.size()>40){KD K;K.build(id);int I[40];float D[40];double b=1e30,z[3]={0};for(int i:id){int q=K.nn(x[i],32,i,I,D);if(D[q-1]<b){b=D[q-1];for(int d=0;d<3;d++){z[d]=x[i][d];for(int j=0;j<q;j++)z[d]+=x[I[j]][d];z[d]/=q+1;}}}double r=0;for(int d=0;d<3;d++)r+=(z[d]-mid_[d])*(z[d]-mid_[d]);o.dens=sqrt(r);}}
  double R=0;for(int d=0;d<3;d++)R+=mid_[d]*mid_[d];o.R=sqrt(R);double dum[3],ph;for(int i=0;i<N;i++){double k=0;for(int d=0;d<3;d++){k+=v[i][d]*v[i][d];o.mom[d]+=m[i]*v[i][d];}o.ek+=.5*m[i]*k;o.ep+=.5*m[i]*pot_[i];if(CL){outer(i,dum,&ph);o.ep+=m[i]*ph;}}if(pm.n2)o.ef=Fdisc();outs.push_back(o);}
// the tree against the plain sums, on the same bits and points: push, depth and wall at every calm bit
static void compare(){static double a[NM][3],y[NM][4];static vector<float> dd;double fe=0,fm=0,ee=0,es=0;const int k0=TREE,k1=FT,k2=FAST;double t[2];for(int k=0;k<2;k++){TREE=k?k0:0;FT=k?k1:0;FAST=k?k2:0;gput=0;forces(true,false);t[k]=gput;if(!k)dd.assign(fD1,fD1+4*np_);else for(int n=0;n<np_;n++){double q=0,r=0;for(int d=0;d<3;d++){q+=pow(fD1[4*n+d]-dd[4*n+d],2);r+=pow(dd[4*n+d],2);}fe+=q/(r+1e-20);fm=std::max(fm,q/(r+1e-20));double e=EE(sqrt(r));if(e>0){double z=0,g=0;for(int d=0;d<3;d++){z+=pow(fD1[4*n+d],2);}g=EE(sqrt(z))-e;ee+=g*g;es+=e*e;}}labels(true);if(!k){memcpy(a,apush,sizeof(double)*3*N);for(int i=NS;i<N;i++){y[i][0]=Y1[i];y[i][1]=W1[i];y[i][2]=Y2[i];y[i][3]=W2[i];}}}TREE=k0;FAST=k2;vector<double> e;double sa=0,se=0,w[4]={0},n[4]={0};for(int i=NS;i<N;i++){if(st[i]==CX)continue;double q=0,r=0;for(int d=0;d<3;d++){q+=(a[i][d]-apush[i][d])*(a[i][d]-apush[i][d]);r+=a[i][d]*a[i][d];}e.push_back(sqrt(q/(r+1)));sa+=r;se+=q;const double z[4]={Y1[i],W1[i],Y2[i],W2[i]};for(int k=0;k<4;k++){w[k]+=(z[k]-y[i][k])*(z[k]-y[i][k]);n[k]+=y[i][k]*y[i][k];}}std::sort(e.begin(),e.end());
  printf("FIELD at the points, tree against plain: off by %.1e of itself (root mean square), at most %.1e; E where it is not nil %.1e\n",sqrt(fe/np_),sqrt(fm),sqrt(ee/es));printf("TREE against plain sums: push off by %.2e of its mean size (median bit %.1e, 99 in 100 under %.1e); depth %.1e, wall %.1e, of the cluster's kind %.1e %.1e; chip %.0f and %.0f ms, %d points, %d cubes in the tree\n",sqrt(se/sa),e[e.size()/2],e[(size_t)(.99*e.size())],sqrt(w[0]/n[0]),sqrt(w[1]/n[1]),sqrt(w[2]/(n[2]+1e-9)),sqrt(w[3]/(n[3]+1e-9)),t[0]*1e3,t[1]*1e3,np_,nn_);fflush(stdout);}
// SWD1: K steps at once on the chip. The cubes of all K steps are laid at the start, each set with its own random shift, round the bits as they stand then (they move by a small part of their
// size in a round); the frame is a point that falls in the host from the middle of the stars. In it the bits' numbers stay small, so 32 bits are enough; afterwards all is turned back.
static void ground(double h,int K,bool pot,bool lab){
  double of[41][3],af[41][3],vf[3];for(int d=0;d<3;d++){of[0][d]=o_[d]=mid_[d];vf[d]=mV[d];}auto pull=[&](const double*z,double*a){double R=0;for(int d=0;d<3;d++)R+=z[d]*z[d];R=sqrt(R);for(int d=0;d<3;d++)a[d]=CL?-tab(R,tG)*z[d]/(R+1e-9):0;};pull(of[0],af[0]);double v0[3];memcpy(v0,vf,sizeof v0);
  for(int k=0;k<K;k++){for(int d=0;d<3;d++){vf[d]+=.5*h*af[k][d];of[k+1][d]=of[k][d]+h*vf[d];}pull(of[k+1],af[k+1]);for(int d=0;d<3;d++)vf[d]+=.5*h*af[k+1][d];}
  const bool push=!ORD&&!NOPUSH;bool fast_=FAST;int nq[41],nc_k[41];for(int k=0;k<K;k++){if(!bNs[k]){bNs[k]=[DV newBufferWithLength:16*(NSUInteger)MAXQ options:MTLResourceStorageModeShared];fNs[k]=(float*)bNs[k].contents;bCs[k]=[DV newBufferWithLength:sizeof(CUB)*(NSUInteger)MAXC options:MTLResourceStorageModeShared];bGs[k]=[DV newBufferWithLength:(NSUInteger)MAXQ+16 options:MTLResourceStorageModeShared];}if(push){bN=bNs[k];fN=fNs[k];bCU=bCs[k];cu=(CUB*)bCU.contents;bGC=bGs[k];fGC=(uint32_t*)bGC.contents;cubes();nc_k[k]=ncu;if(ncu>MAXC)fast_=false;if(np_>MAXQ-8){printf("too many points for a round\n");exit(6);}}nq[k]=np_;}
  fill();for(int j=0;j<(int)pm.n;j++){const int i=ord[j];for(int d=0;d<3;d++){fVl[4*j+d]=v[i][d]-v0[d];fAc[4*j+d]=acc[i][d]+apush[i][d]-af[0][d];}}
  RP r;memset(&r,0,sizeof r);r.h=h;r.hh=.5*h;r.tdi=TDI;r.A0=A0;r.fp=A0/FPI;r.n1=pm.n1;r.nc=pm.nc;r.n=pm.n;r.cl=CL;r.sab=SAB==3;r.nt=nT;r.pu=push;if(CL&&fTh[2*(nT/2)]==0)for(int i=0;i<nT;i++){fTh[2*i]=TB[i*nc_+tG];fTh[2*i+1]=TB[i*nc_+tPU];}
  @autoreleasepool{id<MTLCommandBuffer> c=[QU commandBuffer];for(int k=0;k<K;k++){enr(c,kDr,pm.n,r,{bB,bVl,bAc,nil});
      if(push&&fast_){pm.np=nq[k];pm.ncu=nc_k[k];pm.nnb=(pm.ncu+CHK-1)/CHK+1;rooms();enc(c,kLo,(NSUInteger)pm.ncu*CHL,{bB,bCs[k],bLX,nil,bQ,bK});enc(c,kFc,nq[k]/4,{bB,bNs[k],bCs[k],nil,bLX,bV1,bE1,bD1,bQ,bK,bGs[k]});enc(c,kMo,pm.ncu,{bNs[k],bCs[k],bV1,nil,bMM});enc(c,kBc,(NSUInteger)pm.n1*CHK,{bB,bNs[k],bCs[k],nil,bMM,bV1,bA,bQB});}
      else if(push){pm.np=nq[k];enc(c,kF,(nq[k]+3)/4,{bB,bNs[k],nil,nil,bT,bV1,bV2,bE1,bE2,bD1,bD2});enc(c,kB,(NSUInteger)(pm.n2+3)/4*CHK,{bB,bNs[k],nil,nil,nil,bV1,bV2,bA});}
      pm.pot=pot&&k==K-1;enc(c,kG,(NSUInteger)pm.n*CHG,{bB,nil,nil,nil,nil,nil,nil,bG});if(push){enr(c,kGa,pm.n1,r,{bA,bQs,nil,nil});enr(c,kR1,128,r,{bQs,bSs,nil,nil});enr(c,kR2,1,r,{nil,bSs,nil,nil});}
      r.ox=of[k+1][0];r.oy=of[k+1][1];r.oz=of[k+1][2];r.ax=af[k+1][0];r.ay=af[k+1][1];r.az=af[k+1][2];enr(c,kKi,pm.n,r,{bB,bVl,bAc,nil,bG,bQs,bSs,bTh});}
    if(lab){enc(c,kL,(pm.nc+3)/4,{bB,nil,bN,nil,nil,bV1,bV2,bE1,bE2,bO});enc(c,kL2,pm.nc,{bB,nil,nil,nil,nil,nil,nil,nil,nil,bO});enc(c,kR,pm.nc,{bB,nil,nil,nil,nil,bVl,nil,nil,nil,bO,bF});}go(c);}
  for(int j=0;j<(int)pm.n;j++){const int i=ord[j];for(int d=0;d<3;d++){x[i][d]=of[K][d]+fB[4*j+d];v[i][d]=vf[d]+fVl[4*j+d];acc[i][d]=af[K][d]+fAc[4*j+d];apush[i][d]=0;}if(pot){double w=0;for(int k=0;k<CHG;k++)w+=fG[4*(j*CHG+k)+3];pot_[i]=-A0*w;}}
  for(int d=0;d<3;d++){o_[d]=mid_[d]=of[K][d];Vf_[d]=vf[d];}nforce+=K;LBR=lab;}
static double rmin=1e30;static void pr5(FILE*f,const char*n,const double*a){fprintf(f,"\"%s\": [%.6e, %.6e, %.6e, %.6e, %.6e], ",n,a[0],a[1],a[2],a[3],a[4]);}
int main(int ac,char**av){std::string ic,cl="",out="",orb="alone",dm="",tst="";double tend=5,seed=1,ro=0,ri=0;int snap=0,RPO=25,SPR=4;double shx=0,shy=0,shz=0;
  for(int i=1;i<ac;i++){std::string s=av[i];size_t e=s.find('=');if(e==std::string::npos){printf("unknown %s\n",av[i]);return 3;}std::string k=s.substr(0,e),w=s.substr(e+1);double z=atof(w.c_str());
#define A_(n,V) else if(k==n)V=z;
#define S_(n,V) else if(k==n)V=w;
    if(0);S_("ic",ic)S_("cl",cl)S_("out",out)S_("orb",orb)S_("dump",dm)S_("test",tst)A_("tend",tend)A_("seed",seed)A_("lh",LH)A_("la",LA)A_("em",EM)A_("hm",HM)A_("alf",ALF)A_("nref",NREF)A_("tgw",TGW)A_("tree",TREE)A_("cmp",CMP)A_("th",TH)A_("tb",TB_)A_("sb",SB)A_("fast",FAST)A_("gr",GR)A_("kf",KF)A_("ftree",FT)A_("rb",RB)A_("wg",WG)A_("kap",KAP)A_("pe",PE)A_("soft",SOFT)A_("reach",REACH)A_("way",WAY)A_("nomeet",NOMEET)A_("sab",SAB)A_("ord",ORD)A_("sft",SFT)A_("ro",ro)A_("ri",ri)A_("rpo",RPO)A_("spr",SPR)A_("nopush",NOPUSH)A_("hr",HR)A_("shx",shx)A_("shy",shy)A_("shz",shz)A_("snap",snap)else{printf("unknown %s\n",av[i]);return 3;}}
  gpu();load(ic.c_str());ctab(cl.c_str());if(ORD)NOMEET=1;KMEET*=sqrt(FS);VA*=sqrt(FS);VB*=sqrt(FS);DT=100*sqrt(FS)/(RPO*SPR);RND=DT*SPR;rs_=(uint64_t)(seed*1000003)+77;for(int i=0;i<10;i++)rn();LH/=HR;LA/=HR;NREF=std::max(1,(int)(NREF/(HR*HR*HR)+.5));KAP/=HR;hmin_=HM/HR*EM*sqrt(G*mbit/A0);
  // SWD1: the orbit starts at the outer radius, sideways, with the speed that leads to the inner one in the host's own pull (its potential from the table)
  CL=ro>0;if(CL){ro*=FS;ri*=FS;double w=ro==ri?sqrt(tab(ro,tG)*ro):sqrt(2*(tab(ro,tPHI)-tab(ri,tPHI))/((ro/ri)*(ro/ri)-1));for(int i=0;i<N;i++){x[i][0]+=ro;v[i][1]+=w;}mid_[0]=ro;printf("orbit %s: starts at %.2f kpc with %.2f km/s (enlarged by f = %.4f: %.1f kpc, %.1f km/s)\n",orb.c_str(),ro/FS,w/sqrt(FS),FS,ro,w);}else{for(int i=0;i<N;i++)v[i][1]+=0;}
  if(shx||shy||shz)for(int i=NS;i<N;i++){x[i][0]+=shx;x[i][1]+=shy;x[i][2]+=shz;}
  middle();for(int d=0;d<3;d++)o_[d]=mid_[d];smooth();double t0=now();forces(true,true);
  printf("bits: %d stars, %d cold of %.4e Msun; cubes %d (with calm bits %ld), points %d; smallest cube %.3f kpc; one bit's own reach %.2f kpc\n",NS,NC,mbit,nleaf,ncell[1],np_,hmin_,r1b);
#include "swd1_tests.h"
  if(!dm.empty()){labels();if(WAY)printf("way down: %ld feet, %ld of them looked at by steps\n",nfeet,nfar);dump(dm.c_str());if(tst=="dump")return 0;}
  const double h=DT*1e-3*GYR;const int rm=SPR,no=RPO*SPR,nst=(int)llround(tend*10)*no;printf("steps: pull every %.3f, push every %.3f, meetings every %.3f million years, %d in all (enlarged time; f = %.4f)\n",DT,DT*PE,DT*SPR,nst,FS);reading(0);if(CMP)compare();long rb=0;double U0=outs[0].ef;
  {struct rusage u;getrusage(RUSAGE_SELF,&u);printf("first forces %.2f s, memory %.0f MB\n",now()-t0,u.ru_maxrss/1048576.);fflush(stdout);}t0=now();gput=gpuw=0;
  if(rm%PE||no%rm||RB%PE){printf("steps do not fit\n");return 3;}
  for(int s=1;s<=nst;s++){bool cc=false;if(GR)for(int i=NS;i<N;i++)cc|=st[i]==CC;auto near_=[&](){double R=0;for(int d=0;d<3;d++)R+=mid_[d]*mid_[d];if(sqrt(R)<rmin)rmin=sqrt(R);};
    if(GR&&!cc&&!TREE&&!FT&&PE==1&&RB==1&&(s-1)%rm==0&&SPR<=40){s+=rm-1;ground(h,rm,s%no==0,!NOMEET&&!ORD);middle();near_();if(!ORD)smooth();if(!NOMEET)meetings(rm*h);}
    else{const bool in=(s-1)%PE==0,ps=s%PE==0,round=s%rm==0;for(int i=0;i<N;i++)for(int d=0;d<3;d++){v[i][d]+=.5*h*acc[i][d]+(in?.5*PE*h*apush[i][d]:0);x[i][d]+=h*v[i][d];}middle();for(int d=0;d<3;d++)o_[d]=mid_[d];near_();
    if(round&&!ORD)smooth();POT=s%no==0;forces(ps&&!ORD,s%RB==0);for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*h*acc[i][d]+(ps?.5*PE*h*apush[i][d]:0);
    if(round&&!NOMEET)meetings(rm*h);}
    if(s%no==0){if(ORD)smooth();reading((s/no)*.1);if(CMP)compare();const OUT&o=outs.back();const OUT&z=outs[0];if(s%(5*no)==0||s<=2*no){printf("t %.1f R %.1f in %+.4f 3Rh %+.4f edge %+.4f Rh %+.4f 2edge %+.4f | star speed %.3f (ball %.3f) cold %.3f km/s | G %.4f C %.4f X %.4f let go %.0f rest %.2f held %.3f noway %.4f dens %.2f all %.2f Rh | E+warm %.5e E %.5e K %.3e | points %d cells %d | %.0f s (chip %.0f, waited %.0f)\n",o.t,o.R/FS,log10(o.all[0]/z.all[0]),log10(o.all[1]/z.all[1]),log10(o.all[2]/z.all[2]),log10(o.all[3]/z.all[3]),log10(o.all[4]/z.all[4]),o.sig,o.sig3,o.sigc,o.sh[0],o.sh[1],o.sh[2],o.nlet,o.rest,o.held,o.noway,o.dens/Re,o.cm/Re,o.ek+o.ep+o.ef+o.warm,o.ek+o.ep+o.ef,o.ek,np_,nleaf,now()-t0,gput,gpuw);fflush(stdout);}
      if(snap&&s%(snap*no)==0){char f[600];snprintf(f,600,"%s.snap%03d",out.c_str(),s/no);snapshot(f);}}
    if(!(fabs(x[0][0])<1e7)){printf("broken numbers at step %d\n",s);return 7;}}
  printf("nearest to the host's middle %.3f kpc\n",rmin/FS);for(int k=0;k<nCNT;k++)printf("%s %ld  ",cnm[k],cnt[k]);printf("\nbooks per bit's mass: motion %.4e height %.4e warmth %.4e\n",motn,hght,warm);
  if(!out.empty()){std::string tmp=out+".part";FILE*f=fopen(tmp.c_str(),"w");fprintf(f,"{\"set\": \"P\", \"orb\": \"%s\", \"Re\": %g, \"N\": %d, \"draw\": %g, \"f\": %.8g, \"edge\": %.6g, \"ro\": %.6g, \"ri\": %.6g, \"ord\": %d, \"spr\": %d, \"rpo\": %d, \"pe\": %d, \"tree\": %d, \"nomeet\": %d, \"reach\": %d, \"way\": %d, \"sab\": %d, \"sec\": %.0f, \"U0\": %.6e, \"rmin\": %.4f, \"hr\": %g, \"nref\": %d, \"kap\": %g, \"alf\": %g, \"lh\": %g, \"dt\": %g, \"rb\": %d, \"gr\": %d, \"counts\": {",orb.c_str(),Re,NC,seed,FS,EDGE,ro/FS,ri/FS,ORD,SPR,RPO,PE,TREE,NOMEET,REACH,WAY,SAB,now()-t0,U0,rmin/FS,HR,NREF,KAP,ALF,LH,DT,RB,GR);for(int k=0;k<nCNT;k++)fprintf(f,"%s\"%s\": %ld",k?", ":"",cnm[k],cnt[k]);fprintf(f,"}, \"books\": [%.6e, %.6e, %.6e], \"out\": [\n",motn,hght,warm);
    for(size_t k=0;k<outs.size();k++){const OUT&o=outs[k];fprintf(f,"{\"t\": %.3f, ",o.t);pr5(f,"all",o.all);pr5(f,"stars",o.star);pr5(f,"G",o.g);pr5(f,"C",o.c);pr5(f,"X",o.xx);fprintf(f,"\"share\": [%.5f, %.5f, %.5f], \"rest\": %.4f, \"held\": %.4f, \"s_below\": %.5f, \"noway\": %.5f, \"dens\": %.4f, \"allmid\": %.4f, \"sig\": %.5f, \"sig3\": %.5f, \"sigcold\": %.5f, \"letgo\": %.0f, \"warm\": %.6e, \"R\": %.3f, \"E\": [%.8e, %.8e, %.8e], \"mom\": [%.5e, %.5e, %.5e]}%s\n",o.sh[0],o.sh[1],o.sh[2],o.rest,o.held,o.s0,o.noway,o.dens/Re,o.cm/Re,o.sig,o.sig3,o.sigc,o.nlet,o.warm,o.R/FS,o.ek,o.ep,o.ef,o.mom[0],o.mom[1],o.mom[2],k+1<outs.size()?",":"");}fprintf(f,"]}\n");fclose(f);rename(tmp.c_str(),out.c_str());}
  return 0;}
