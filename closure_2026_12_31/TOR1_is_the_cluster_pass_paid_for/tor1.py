#!/usr/bin/env python3
"""TOR1: lbl1.py of LBL1_the_label_from_fields (itself LTF1's second.py with fields at the place added), copied, with one rule added. What is new is marked TOR1.
python3 -B tor1.py SET GAL ORB N DRAW OUT.json RULE [nomeet]
TOR1's rules: paid: RULES.md, but every payment and every comparison of heights reads the height AT THE PLACE (shapes to l = 6), and a bit that RULES.md would let go for nothing goes only in a
touch whose pair can pay max(-H there, 0) from w^2/4 (w'^2 = w^2 - 4 cost); nil, dear: the same with the price of letting go times 0, times 1000. orig here also writes down what was let go for nothing.
--- LBL1's own words:
python3 -B lbl1.py SET GAL ORB N DRAW OUT.json RULE [nomeet]
RULE: orig (RULES.md as it stands), or the local one: sph (fields read on spheres, as RULES.md reads its heights), place (fields at the bit's own place, shapes to l = 2);
each also with a trailing _t (let go only in a touch).
ORB also two50, two15: alone, every cold bit marked as one of two kinds, with the warmth of a merger; one50, one15: the same warmth, one kind.
What is new against second.py is marked LBL1. Everything else is the record's text."""
import os
for _k in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, ctypes, hashlib, subprocess
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, "..", "..", "_external_data", "tor1", "so")
G, A0, GYR = 4.30197e-6, 3490.54, 1.022712
D0, EPS, B, SOFT, KM = 0.0740741, 0.003, 0.0752, 0.3, 2.0889e-5
E1 = D0/(1-D0)
SRC = r"""
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#define NA ((LM+1)*(LM+1))
#define NN (NTH*2*NTH)
#define G 4.30197e-6
#define A0 3490.54
#define D0 0.0740741
#define EPS 0.003
#define BW 0.0752
#define E1 (D0/(1-D0))
#define PI 3.14159265358979323846
#define S2 0.09
typedef double d;
static d L0,DL,RS[NS],RP[NS],RSl[NS][LM+1],RSi[NS][LM+1],RPl[NS][LM+2],RPi[NS][LM+3];
static d NV[NN][3],NW[NN],NQ[NN][NA],NT3[3][NN][NA],NRM[NA];static int LA[NA];
static int NT,cl;static d T0,TD,*CT;   /* cluster tables, rows below */
enum{Tm,Tl,Ts,Thc,Tyl,Tyd,Tsig,Trho,Tfl,Tfs,Tvr,Tphi};
static d q[4][NS][NA],tab[4][NS][NA];
d Eout[4]; /* gravity, push less linear part, wall, linear part of push */
d fE(d x){if(x<=D0)return 0;d a=(x-D0)/EPS;if(a<=E1)return a;d b=1+EPS-x;return 2*x/(b+sqrt(b*b+4*EPS*x));}
static d g0(d e,d x){return e*x-(e-log1p(e)+.5*EPS*e*e);}
d fU(d x){if(x<=D0)return 0;d a=(x-D0)/EPS;if(a<=E1)return .5*a*a*EPS;return .5*E1*E1*EPS+g0(fE(x),x)-g0(E1,D0+EPS*E1);}
d fbS1(d x){d t=2*x/D0-1;if(t<=0||t>=1)return 0;return 12*BW*t*(1-t)/D0;}
d fbS(d x){d t=2*x/D0-1;if(t<=0)return 0;if(t>1)t=1;return BW*t*t*(3-2*t);}
static inline d ct(int k,d R){d u=(log(R)-T0)/TD;if(u<0)u=0;if(u>NT-1.001)u=NT-1.001;int i=(int)u;u-=i;d*p=CT+(long)k*NT;return p[i]+u*(p[i+1]-p[i]);}
static inline void harm(const d*s,d*restrict Q,d*restrict X,d*restrict Y,d*restrict Z){
  d C[LM+2][LM+3],S[LM+2][LM+3];memset(C,0,sizeof C);memset(S,0,sizeof S);C[0][0]=1;
  d x=s[0],y=s[1],z=s[2],r2=x*x+y*y+z*z;
  for(int l=1;l<=LM;l++){
    C[l][l]=-(x*C[l-1][l-1]-y*S[l-1][l-1])/(2*l);S[l][l]=-(x*S[l-1][l-1]+y*C[l-1][l-1])/(2*l);
    for(int m=0;m<l;m++){d f=1./(l*l-m*m),a=(2*l-1)*z*f,b=l>1?r2*f:0;
      C[l][m]=a*C[l-1][m]-(l>1?b*C[l-2][m]:0);S[l][m]=a*S[l-1][m]-(l>1?b*S[l-2][m]:0);}}
  Q[0]=1;X[0]=Y[0]=Z[0]=0;
  for(int l=1;l<=LM;l++){int a=l*l;d*c=C[l-1],*t=S[l-1];
    Q[a]=C[l][0]*NRM[a];X[a]=c[1]*NRM[a];Y[a]=t[1]*NRM[a];Z[a]=c[0]*NRM[a];
    for(int m=1;m<=l;m++){int e=a+2*m-1;d n=NRM[e],h=.5*n;
      Q[e]=C[l][m]*n;Q[e+1]=S[l][m]*n;
      X[e]=h*(c[m+1]-c[m-1]);X[e+1]=h*(t[m+1]-t[m-1]);
      Y[e]=h*(t[m+1]+t[m-1]);Y[e+1]=-h*(c[m+1]+c[m-1]);
      Z[e]=c[m]*n;Z[e+1]=t[m]*n;}}}
void setup(d dl,const d*mu,const d*wt,int nt,d t0,d td,d*tb,int c){
  DL=dl;L0=log(.3)-1.5*dl;NT=nt;T0=t0;TD=td;CT=tb;cl=c;
  for(int s=0;s<NS;s++){RS[s]=exp(L0+s*DL);RP[s]=exp(L0+(s+.5)*DL);
    for(int l=0;l<=LM;l++){RSl[s][l]=pow(RS[s],l);RSi[s][l]=pow(RS[s],-l-1);}
    for(int l=0;l<=LM+1;l++)RPl[s][l]=pow(RP[s],l-1);
    for(int l=0;l<=LM+2;l++)RPi[s][l]=pow(RP[s],-l);}
  d F[2*LM+2];F[0]=1;for(int i=1;i<2*LM+2;i++)F[i]=F[i-1]*i;
  for(int l=0;l<=LM;l++){NRM[l*l]=F[l];LA[l*l]=l;for(int m=1;m<=l;m++){NRM[l*l+2*m-1]=NRM[l*l+2*m]=sqrt(2*F[l+m]*F[l-m]);LA[l*l+2*m-1]=LA[l*l+2*m]=l;}}
  for(int i=0,k=0;i<NTH;i++)for(int j=0;j<2*NTH;j++,k++){d ph=PI*(j+.5)/NTH,st=sqrt(1-mu[i]*mu[i]);
    NV[k][0]=st*cos(ph);NV[k][1]=st*sin(ph);NV[k][2]=mu[i];NW[k]=wt[i]*PI/NTH;
    harm(NV[k],NQ[k],NT3[0][k],NT3[1][k],NT3[2][k]);
    for(int a=0;a<NA;a++)for(int c=0;c<3;c++)NT3[c][k][a]-=LA[a]*NQ[k][a]*NV[k][c];}}
static inline int wts(d rt,d*w,d*dw){d u=(log(rt)-L0)/DL;if(u>NS-2)u=NS-2;int s=(int)(u+.5);if(s<1)s=1;d e=u-s;
  w[0]=.5*(.5-e)*(.5-e);w[1]=.75-e*e;w[2]=.5*(.5+e)*(.5+e);dw[0]=-(.5-e)/DL;dw[1]=-2*e/DL;dw[2]=(.5+e)/DL;return s-1;}
/* slope of the push energy of halo k (1 G, 2 C), exact partner of the grid sum */
static void push(int k,const d*cen,d y[NS][NA]){
  static d A[NS][NA],Bb[NS][NA],al[NS][NA],be[NS][NA];d c[NA];memset(c,0,sizeof c);
  for(int s=0;s<NS;s++){for(int a=0;a<NA;a++)c[a]+=RSl[s][LA[a]]*q[k][s][a];memcpy(A[s],c,sizeof c);}
  memset(c,0,sizeof c);
  for(int s=NS-1;s>0;s--){for(int a=0;a<NA;a++)c[a]+=RSi[s][LA[a]]*q[k][s][a];memcpy(Bb[s-1],c,sizeof c);}
  d K=A0*A0/(4*PI*G),e1=0,e2=0;
  for(int p=0;p<NS-1;p++){d f[NA],f1[NA],r=RP[p],vol=r*r*r*DL;
    for(int a=0;a<NA;a++){int l=LA[a];d u=RPi[p][l+2]*A[p][a],v=RPl[p][l]*Bb[p][a];   /* r^-l-2 A, r^(l-1) B */
      f1[a]=-G/A0*(-(l+1)*u+l*v);f[a]=-G/A0*(u+v);}
    d pr[NA],pt[NA];memset(pr,0,sizeof pr);memset(pt,0,sizeof pt);d s1=0,s2=0;
    for(int n=0;n<NN;n++){d dr=0,x=0,yy=0,z=0;const d*Q=NQ[n],*X=NT3[0][n],*Y=NT3[1][n],*Z=NT3[2][n],*nv=NV[n];
      for(int a=0;a<NA;a++){dr+=Q[a]*f1[a];x+=X[a]*f[a];yy+=Y[a]*f[a];z+=Z[a]*f[a];}
      d D[3]={x+dr*nv[0],yy+dr*nv[1],z+dr*nv[2]},T[3],W[3],P[3],P0=0,U0=0,S0=0,Rh[3]={0,0,0},DD=0,Dw=0;
      if(cl){d R=0;for(int i=0;i<3;i++){Rh[i]=cen[i]+r*nv[i];R+=Rh[i]*Rh[i];}R=sqrt(R)+1e-9;for(int i=0;i<3;i++)Rh[i]/=R;
        DD=ct(Tl,R);if(k==2){Dw=ct(Ts,R);DD+=Dw;}P0=fE(DD)-fbS1(Dw);U0=fU(DD);S0=fbS(Dw);}
      d t=0,w=0;for(int i=0;i<3;i++){T[i]=D[i]+DD*Rh[i];W[i]=D[i]+Dw*Rh[i];t+=T[i]*T[i];w+=W[i]*W[i];}
      t=sqrt(t)+1e-30;w=sqrt(w)+1e-30;d a=fE(t)/t,b=fbS1(w)/w,lin=0;
      for(int i=0;i<3;i++){P[i]=a*T[i]-b*W[i]-P0*Rh[i];lin+=P0*Rh[i]*D[i];}
      s1+=NW[n]*(fU(t)-U0-lin);s2-=NW[n]*(fbS(w)-S0);
      d g=NW[n]*(P[0]*nv[0]+P[1]*nv[1]+P[2]*nv[2]),px=NW[n]*P[0],py=NW[n]*P[1],pz=NW[n]*P[2];
      if(g!=0||px!=0||py!=0||pz!=0)for(int a=0;a<NA;a++){pr[a]+=g*Q[a];pt[a]+=px*X[a]+py*Y[a]+pz*Z[a];}}
    e1+=vol*s1;e2+=vol*s2;
    for(int a=0;a<NA;a++){int l=LA[a];al[p][a]=vol*RPi[p][l+2]*(-(l+1)*pr[a]+pt[a]);be[p][a]=vol*RPl[p][l]*(l*pr[a]+pt[a]);}}
  Eout[1]+=K*e1;Eout[2]+=K*e2;
  memset(c,0,sizeof c);for(int s=NS-1;s>=0;s--){if(s<NS-1)for(int a=0;a<NA;a++)c[a]+=al[s][a];for(int a=0;a<NA;a++)y[s][a]=A0/(4*PI)*RSl[s][LA[a]]*c[a];}
  memset(c,0,sizeof c);for(int s=1;s<NS;s++)for(int a=0;a<NA;a++){c[a]+=be[s-1][a];y[s][a]+=A0/(4*PI)*RSi[s][LA[a]]*c[a];}}
/* all but the shape force; st: 0 star, 1 G, 2 C, 3 X */
void accel(int n,const d*x,const int8_t*st,const d*m,const d*cen,d*acc,int parts){
  static int*is=0;static d*ws=0,*qs=0;static int nm=0;if(n>nm){nm=n;is=realloc(is,n*sizeof(int));ws=realloc(ws,n*7*sizeof(d));qs=realloc(qs,(long)n*4*NA*sizeof(d));}
  memset(q,0,sizeof q);int cnt[4]={0,0,0,0};
  for(int i=0;i<n;i++){d s[3],r=S2;for(int c=0;c<3;c++){s[c]=x[3*i+c]-cen[c];r+=s[c]*s[c];}r=sqrt(r);for(int c=0;c<3;c++)s[c]/=r;
    d*w=ws+7*i,*Q=qs+(long)4*NA*i;w[6]=r;int k=st[i]==3?0:st[i],b=is[i]=wts(r,w,w+3);cnt[k]++;harm(s,Q,Q+NA,Q+2*NA,Q+3*NA);
    for(int j=0;j<3;j++){d f=m[i]*w[j];d*t=q[k][b+j];for(int a=0;a<NA;a++)t[a]+=f*Q[a];}}
  Eout[0]=Eout[1]=Eout[2]=Eout[3]=0;static d ph[NS][NA],y[NS][NA];d c[NA];
  for(int s=0;s<NS;s++)for(int a=0;a<NA;a++)q[3][s][a]=q[0][s][a]+q[1][s][a]+q[2][s][a];
  memset(c,0,sizeof c);for(int s=0;s<NS;s++)for(int a=0;a<NA;a++){c[a]+=RSl[s][LA[a]]*q[3][s][a];ph[s][a]=-G*RSi[s][LA[a]]*c[a];}
  memset(c,0,sizeof c);for(int s=NS-1;s>=0;s--)for(int a=0;a<NA;a++){ph[s][a]-=G*RSl[s][LA[a]]*c[a];c[a]+=RSi[s][LA[a]]*q[3][s][a];}
  for(int s=0;s<NS;s++)for(int a=0;a<NA;a++)Eout[0]+=.5*q[3][s][a]*ph[s][a];
  if(!(parts&1))memset(ph,0,sizeof ph);
  memcpy(tab[0],ph,sizeof ph);
  for(int k=1;k<3;k++){if(cnt[k]&&(parts&2)){push(k,cen,y);for(int s=0;s<NS;s++)for(int a=0;a<NA;a++)tab[k][s][a]=ph[s][a]-y[s][a];}else memcpy(tab[k],ph,sizeof ph);}
  for(int i=0;i<n;i++){int k=st[i]==3?0:st[i],b=is[i];d*w=ws+7*i,*Q=qs+(long)4*NA*i,*X=Q+NA,*Y=X+NA,*Z=Y+NA,ir=1/w[6];
    d*t0=tab[k][b],*t1=tab[k][b+1],*t2=tab[k][b+2],h=0,gx=0,gy=0,gz=0;
    for(int a=0;a<NA;a++){d f=w[0]*t0[a]+w[1]*t1[a]+w[2]*t2[a],f1=w[3]*t0[a]+w[4]*t1[a]+w[5]*t2[a];
      h+=(f1-LA[a]*f)*Q[a];gx+=f*X[a];gy+=f*Y[a];gz+=f*Z[a];}
    const d*p=x+3*i;h*=ir;acc[3*i]=-ir*(gx+h*(p[0]-cen[0]));acc[3*i+1]=-ir*(gy+h*(p[1]-cen[1]));acc[3*i+2]=-ir*(gz+h*(p[2]-cen[2]));
    if(cl){d R=sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2])+1e-9,a=(parts&1)?-G*ct(Tm,R)/(R*R):0;
      if((parts&2)&&R<3200){if(k==1){a+=A0*fE(ct(Tl,R));Eout[3]+=m[i]*ct(Tyd,R);}if(k==2){d s=ct(Ts,R);a+=A0*(fE(ct(Tl,R)+s)-fbS1(s));Eout[3]+=m[i]*ct(Tyl,R);}}
      for(int c=0;c<3;c++)acc[3*i+c]+=a*p[c]/R;}}}
void middle(int ns,const d*x,const d*v,d*c,d*vc){
  for(int it=0;it<100;it++){d s[6]={0,0,0,0,0,0};int n=0;
    for(int i=0;i<ns;i++){d a=x[3*i]-c[0],b=x[3*i+1]-c[1],e=x[3*i+2]-c[2];if(a*a+b*b+e*e<100){n++;for(int k=0;k<3;k++){s[k]+=x[3*i+k];s[3+k]+=v[3*i+k];}}}
    if(!n)return;d mv=0;for(int k=0;k<3;k++){d u=s[k]/n;mv+=fabs(u-c[k]);c[k]=u;vc[k]=s[3+k]/n;}if(mv<1e-9)return;}}
/* spheres: masses on shells, heights, held, at rest */
static d Mg[NS],Ma[NS],Mc[NS],HS[NS],YS[NS],Y2[NS];
static d Mat(const d*M,d r){d u=(log(r)-L0)/DL-.5;if(u<0)return M[0]*exp(3*u*DL);if(u>NS-2.001)return M[NS-2];int i=(int)u;u-=i;return M[i]+u*(M[i+1]-M[i]);}
int spheres(int n,const d*x,const d*v,const int8_t*st,const d*m,const d*cen,const d*vc,d*hg,d*yg,d*hc,d*yc,d*vg,d*vr,d*d1,int8_t*held){
  d qg[NS],qa[NS],qc[NS];memset(qg,0,sizeof qg);memset(qa,0,sizeof qa);memset(qc,0,sizeof qc);
  int*is=malloc(n*sizeof(int));d*w=malloc(6*n*sizeof(d)),*ek=malloc(n*sizeof(d)),*rr=malloc(n*sizeof(d));
  for(int i=0;i<n;i++){d r=S2,e=0;for(int c=0;c<3;c++){d a=x[3*i+c]-cen[c],b=v[3*i+c]-vc[c];r+=a*a;e+=b*b;}rr[i]=sqrt(r);ek[i]=.5*e;is[i]=wts(rr[i],w+6*i,w+6*i+3);
    for(int j=0;j<3;j++){d f=m[i]*w[6*i+j];qa[is[i]+j]+=f;if(st[i]==1)qg[is[i]+j]+=f;if(st[i]==2)qc[is[i]+j]+=f;}}
  d a=0,b=0,c=0;for(int s=0;s<NS;s++){Mg[s]=a+=qg[s];Ma[s]=b+=qa[s];Mc[s]=c+=qc[s];}
  HS[NS-1]=YS[NS-1]=Y2[NS-1]=0;
  for(int s=NS-2;s>=0;s--){d f=G/(RP[s]*RP[s]*A0),D=f*Mg[s],e=A0*fE(D)*RP[s]*DL;YS[s]=YS[s+1]+e;HS[s]=HS[s+1]+e-A0*fbS1(D)*RP[s]*DL;Y2[s]=Y2[s+1]+A0*fE(f*Mc[s])*RP[s]*DL;}
  for(int i=0;i<n;i++){d*W=w+6*i,y2=0;int k=is[i];hg[i]=yg[i]=0;for(int j=0;j<3;j++){hg[i]+=W[j]*HS[k+j];yg[i]+=W[j]*YS[k+j];y2+=W[j]*Y2[k+j];}
    vg[i]=sqrt(G*Mat(Ma,rr[i])/rr[i]);d1[i]=G*Mat(Mg,rr[i])/(rr[i]*rr[i]*A0);hc[i]=yc[i]=y2;vr[i]=0;
    if(cl){const d*p=x+3*i;d R=sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2])+1e-9;hc[i]+=ct(Thc,R);yc[i]+=ct(Tyl,R);vr[i]=ct(Tvr,R);}held[i]=1;}
  int it=0,ch=1;
  while(ch&&it<500){ch=0;it++;d p[NS],s1=0;c=0;for(int s=0;s<NS;s++){c+=qa[s];p[s]=-G*c/RS[s];}
    for(int s=NS-1;s>=0;s--){p[s]-=G*s1;s1+=qa[s]/RS[s];}
    d*W=w;for(int i=0;i<n;i++,W+=6)if(held[i]){int k=is[i];d f=W[0]*p[k]+W[1]*p[k+1]+W[2]*p[k+2];
      if(ek[i]+f+(st[i]==1?hg[i]:0)>=0){held[i]=0;ch=1;for(int j=0;j<3;j++)W[j]=-W[j];}}
    for(W=w;W<w+6*(long)n;W+=6)if(W[1]<0){int i=(W-w)/6;for(int j=0;j<3;j++){qa[is[i]+j]+=m[i]*W[j];W[j]=0;}}}
  free(is);free(w);free(ek);free(rr);return it;}
/* meetings; arrays of the cold bits only */
static uint64_t sd=1;void seed(uint64_t s){sd=s*0x9E3779B97F4A7C15ULL+77;}
static d rnd(void){uint64_t z=(sd+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return ((z^(z>>31))>>11)*0x1p-53;}
static d gau(void){return sqrt(-2*log(1-rnd()))*cos(2*PI*rnd());}
typedef struct{d*v,*hg,*yg,*hc,*yc,*vg,*vr,*ug,*uc,*R;int8_t*st,*held,*fresh,*home,*open,*lg;int setP,loc;d calm,gmov;int paid;d fac;}ctx;   /* LBL1: ug, uc mean flows of the two kinds at the bit (orig: the middle, nil); home; open: 1, 2 or 3 if the two kinds are at rest against each other there and kind 1, 2 or both hold the bit; loc */
#define mx(a,b) ((a)>(b)?(a):(b))
static int restin(ctx*c,int i,int h){d*v=c->v+3*i,e=0,*u=(h==1?c->ug:c->uc)+3*i,V=h==1?c->vg[i]:c->vr[i];for(int k=0;k<3;k++)e+=(v[k]-u[k])*(v[k]-u[k]);return 36*e<=V*V;}   /* LBL1 */
static int rest(ctx*c,int i){return restin(c,i,c->st[i]==1?1:2);}
static int may(ctx*c,int i,int k){if(c->loc)return c->home[i]==k||(c->st[i]!=3&&(c->open[i]&k));return k==1?c->held[i]:!c->held[i];}
static d Hh(ctx*c,int i,int k){return k==1?c->hg[i]:c->hc[i];}
static d Yy(ctx*c,int i){return c->st[i]==1?c->yg[i]:c->yc[i];}
/* returns factor for w, or -1 for nothing */
static d own(ctx*c,int i,int j,d w){int8_t*s=c->st;
  if(s[i]==3&&s[j]==3)return -1;
  if(s[i]==3||s[j]==3){int a=s[i]==3?i:j,k=s[a==i?j:i];if(w>=375||!may(c,a,k))return -1;d e=.7225*w*w-4*mx(Hh(c,a,k),0);if(e<0)return -1;s[a]=k;return sqrt(e)/w;}
  int ri=rest(c,i),rj=rest(c,j);
  if(w<750){if(s[i]!=s[j]&&(ri||rj)&&!(c->loc&&c->open[i]&&c->open[j]))return -1;   /* LBL1: but for places where the two kinds are at rest against each other */
    if(c->setP&&w*w<.1*(Yy(c,i)+Yy(c,j)))return -1;
    if(s[i]!=s[j]){d fi=Hh(c,i,s[i])-Hh(c,i,s[j]),fj=Hh(c,j,s[j])-Hh(c,j,s[i]);int a=fi>=fj?i:j,k=s[a==i?j:i];if(mx(fi,fj)>0&&may(c,a,k))s[a]=k;}
    return .85;}
  if(ri&&rj)return -1;d co=(ri?0:mx(-Hh(c,i,s[i]),0))+(rj?0:mx(-Hh(c,j,s[j]),0));if(w*w<4*co)return -1;
  if(!ri)s[i]=3;if(!rj)s[j]=3;return sqrt(w*w-4*co)/w;}
static d clus(ctx*c,int i,int kind,const d*vp,d w){ /* kind 0 loose 1 C 2 other galaxy 3 X */
  int8_t*s=c->st;d R=c->R[i];
  if(s[i]==3){if(kind>1||w>=375)return -1;int k=c->loc?c->home[i]:c->held[i]?1:2;if(!k||(kind==1&&k==1))return -1;d e=.7225*w*w-4*mx(Hh(c,i,k),0);if(e<0)return -1;s[i]=k;return sqrt(e)/w;}
  if(kind==3)return w<375?.85:-1;
  int mi=!rest(c,i),mp=1;if(kind==1)mp=36*(vp[0]*vp[0]+vp[1]*vp[1]+vp[2]*vp[2])>c->vr[i]*c->vr[i];if(kind==2)mp=rnd()<c->gmov;
  if(w<750){if(!(kind==0||(kind==1&&s[i]==2)||(mi&&mp)))return -1;
    if(c->setP&&w*w<.1*(Yy(c,i)+(kind==2?Yy(c,i):ct(Tyl,R))))return -1;
    if(s[i]==1&&kind==1&&c->hc[i]<c->hg[i]&&may(c,i,2))s[i]=2;return .85;}
  if(!mi||(kind==1&&mp))return -1;d a=mx(-Hh(c,i,s[i]),0),co=a+((kind==2&&mp)?a:0);if(w*w<4*co)return -1;s[i]=3;return sqrt(w*w-4*co)/w;}
/* LBL1: a calm bit that its own kind does not hold, where that kind has no field (lg), is let go in a touch: broken, and the pair pays what its height lay below nil. s: what the touch made of w; was: its state before */
static d lgo(ctx*c,int i,int was,d w,d s,int8_t*tch){if(!c->loc||!c->lg[i]||c->st[i]!=was)return s;d a=s<0?1:s,co=mx(-Hh(c,i,was),0),e=a*a*w*w-4*co;if(e<0)return s;c->st[i]=3;tch[i]=2;return sqrt(e)/w;}
/* TOR1: a calm bit of the galaxy's that RULES.md would let go (lg) goes only if this touch can pay for it, from all of w^2/4; if the touch has already changed a state, from what that left. j < 0: the cluster's charge */
static d pay(ctx*c,int i,int j,int si,int sj,d w,d s,int8_t*tch){int ch=c->st[i]!=si||(j>=0&&c->st[j]!=sj),go=0;d e=ch?s*s*w*w:w*w;
  for(int a=0;a<2;a++){int k=a?j:i,was=a?sj:si;if(k<0||was!=1||!c->lg[k]||c->st[k]!=1)continue;d co=4*c->fac*mx(-Hh(c,k,1),0);if(e<co)continue;e-=co;c->st[k]=3;tch[k]=j<0?3:2;go=1;}
  return go?sqrt(e)/w:s;}
void meet(int n,ctx*c,const int*nb,const d*rho,d h,long*cnt,int8_t*tch){ /* cnt: own meetings, own changed, cluster meetings, changed; LBL1: tch marks who met */
  d*v=c->v;
  if(nb){int*o=malloc(n*sizeof(int));int8_t*u=calloc(n,1);for(int i=0;i<n;i++)o[i]=i;for(int i=n-1;i>0;i--){int j=(int)(rnd()*(i+1)),t=o[i];o[i]=o[j];o[j]=t;}
  for(int t=0;t<n;t++){int i=o[t];if(u[i]||rnd()>=1-exp(-.5*2.0889e-5*rho[i]*h))continue;
    int f[16],k=0;for(int a=0;a<16;a++)if(!u[nb[16*i+a]])f[k++]=nb[16*i+a];if(!k)continue;int j=f[(int)(rnd()*k)];u[i]=u[j]=1;cnt[0]++;if(tch)tch[i]=tch[j]=1;
    d w=0;for(int a=0;a<3;a++)w+=(v[3*i+a]-v[3*j+a])*(v[3*i+a]-v[3*j+a]);w=sqrt(w)+1e-12;int si=c->st[i],sj=c->st[j];d s=own(c,i,j,w);if(c->paid)s=pay(c,i,j,si,sj,w,s,tch);else{s=lgo(c,i,si,w,s,tch);s=lgo(c,j,sj,w,s,tch);}if(s<0)continue;cnt[1]++;
    for(int a=0;a<3;a++){d V=.5*(v[3*i+a]+v[3*j+a]),e=.5*s*(v[3*i+a]-v[3*j+a]);v[3*i+a]=V+e;v[3*j+a]=V-e;}
    if(w>30)c->fresh[i]=c->fresh[j]=1;}
  free(o);free(u);}
  if(cl)for(int i=0;i<n;i++){d R=c->R[i];if(rnd()>=1-exp(-2.0889e-5*ct(Trho,R)*h))continue;cnt[2]++;if(tch&&tch[i]<2)tch[i]=1;
    d z=rnd(),fl=ct(Tfl,R),fs=ct(Tfs,R);int k=z<fl?0:z<fl+fs?1:z<fl+fs+.18*c->calm?2:3;d sg=ct(Tsig,R)*(k==0?1.25:1),p[3],w=0;
    for(int a=0;a<3;a++){p[a]=sg*gau();w+=(v[3*i+a]-p[a])*(v[3*i+a]-p[a]);}w=sqrt(w)+1e-12;int si=c->st[i];d s=clus(c,i,k,p,w);s=c->paid?pay(c,i,-1,si,0,w,s,tch):lgo(c,i,si,w,s,tch);if(s<0)continue;cnt[3]++;
    for(int a=0;a<3;a++)v[3*i+a]=.5*(v[3*i+a]+p[a])+.5*s*(v[3*i+a]-p[a]);if(w>30)c->fresh[i]=1;}}
/* LBL1: fields at the place of a bit. Eh: the law's curve without its floor. */
d fEh(d x){if(x<=0)return 0;d b=1+EPS-x;return 2*x/(b+sqrt(b*b+4*EPS*x));}
static void push3(int k,const d*cen,d qk[NS][NA],d yy3[][NS][NA]){   /* 0 push, 1 wall (as a pull inward); the same sums as push() */
  static d A[NS][NA],Bb[NS][NA],al[2][NS][NA],be[2][NS][NA];d c[NA];memset(c,0,sizeof c);
  for(int s=0;s<NS;s++){for(int a=0;a<NA;a++)c[a]+=RSl[s][LA[a]]*qk[s][a];memcpy(A[s],c,sizeof c);}
  memset(c,0,sizeof c);
  for(int s=NS-1;s>0;s--){for(int a=0;a<NA;a++)c[a]+=RSi[s][LA[a]]*qk[s][a];memcpy(Bb[s-1],c,sizeof c);}
  for(int p=0;p<NS-1;p++){d f[NA],f1[NA],r=RP[p],vol=r*r*r*DL;
    for(int a=0;a<NA;a++){int l=LA[a];d u=RPi[p][l+2]*A[p][a],v=RPl[p][l]*Bb[p][a];f1[a]=-G/A0*(-(l+1)*u+l*v);f[a]=-G/A0*(u+v);}
    d pr[2][NA],pt[2][NA];memset(pr,0,sizeof pr);memset(pt,0,sizeof pt);
    for(int n=0;n<NN;n++){d dr=0,x=0,yy=0,z=0;const d*Q=NQ[n],*X=NT3[0][n],*Y=NT3[1][n],*Z=NT3[2][n],*nv=NV[n];
      for(int a=0;a<NA;a++){dr+=Q[a]*f1[a];x+=X[a]*f[a];yy+=Y[a]*f[a];z+=Z[a]*f[a];}
      d D[3]={x+dr*nv[0],yy+dr*nv[1],z+dr*nv[2]},P[2][3],Rh[3]={0,0,0},DD=0,Dw=0,t=0,w=0;
      if(cl){d R=0;for(int i=0;i<3;i++){Rh[i]=cen[i]+r*nv[i];R+=Rh[i]*Rh[i];}R=sqrt(R)+1e-9;for(int i=0;i<3;i++)Rh[i]/=R;DD=ct(Tl,R);if(k==2){Dw=ct(Ts,R);DD+=Dw;}}
      d T[3],W[3];for(int i=0;i<3;i++){T[i]=D[i]+DD*Rh[i];W[i]=D[i]+Dw*Rh[i];t+=T[i]*T[i];w+=W[i]*W[i];}
      t=sqrt(t)+1e-30;w=sqrt(w)+1e-30;d a=fE(t)/t,b=fbS1(w)/w,e0=fE(DD),b0=fbS1(Dw);
      for(int i=0;i<3;i++){P[0][i]=a*T[i]-e0*Rh[i];P[1][i]=b*W[i]-b0*Rh[i];}
      for(int j=0;j<2;j++){d g=NW[n]*(P[j][0]*nv[0]+P[j][1]*nv[1]+P[j][2]*nv[2]),px=NW[n]*P[j][0],py=NW[n]*P[j][1],pz=NW[n]*P[j][2];
        if(g!=0||px!=0||py!=0||pz!=0)for(int a=0;a<NA;a++){pr[j][a]+=g*Q[a];pt[j][a]+=px*X[a]+py*Y[a]+pz*Z[a];}}}
    for(int j=0;j<2;j++)for(int a=0;a<NA;a++){int l=LA[a];al[j][p][a]=vol*RPi[p][l+2]*(-(l+1)*pr[j][a]+pt[j][a]);be[j][p][a]=vol*RPl[p][l]*(l*pr[j][a]+pt[j][a]);}}
  for(int j=0;j<2;j++){
    memset(c,0,sizeof c);for(int s=NS-1;s>=0;s--){if(s<NS-1)for(int a=0;a<NA;a++)c[a]+=al[j][s][a];for(int a=0;a<NA;a++)yy3[j][s][a]=A0/(4*PI)*RSl[s][LA[a]]*c[a];}
    memset(c,0,sizeof c);for(int s=1;s<NS;s++)for(int a=0;a<NA;a++){c[a]+=be[j][s-1][a];yy3[j][s][a]+=A0/(4*PI)*RSi[s][LA[a]]*c[a];}}}
/* out, 8 numbers for each kind: depth of push Y, depth of wall W, climb P out of its own calm charge (minus that charge's Newton potential), own calm pull D,
   the whole pull that goes with D by the law of galaxies, a0 Eh(D), and the frame its push carries:
   (potential of rho Y v) / (potential of rho Y). lf: shapes up to lf only; lf = 0 is the reading on spheres of RULES.md */
static void pot(d qk[NS][NA],d ph[NS][NA]){d c[NA];
  memset(c,0,sizeof c);for(int s=0;s<NS;s++)for(int a=0;a<NA;a++){c[a]+=RSl[s][LA[a]]*qk[s][a];ph[s][a]=-G*RSi[s][LA[a]]*c[a];}
  memset(c,0,sizeof c);for(int s=NS-1;s>=0;s--)for(int a=0;a<NA;a++){ph[s][a]-=G*RSl[s][LA[a]]*c[a];c[a]+=RSi[s][LA[a]]*qk[s][a];}}
void fields(int n,const d*x,const d*v,const int8_t*st,const d*m,const d*cen,d*out,int lf){
  static d qk[3][NS][NA],tb3[3][3][NS][NA],qf[3][4][NS][NA],tf[3][4][NS][NA];int cnt[3]={0,0,0},na=(lf+1)*(lf+1);memset(qk,0,sizeof qk);memset(qf,0,sizeof qf);
  int*is=malloc(n*sizeof(int));d*ws=malloc(7*n*sizeof(d)),*qs=malloc((long)n*4*NA*sizeof(d));
  for(int i=0;i<n;i++){d s[3],r=S2;for(int c=0;c<3;c++){s[c]=x[3*i+c]-cen[c];r+=s[c]*s[c];}r=sqrt(r);for(int c=0;c<3;c++)s[c]/=r;
    d*w=ws+7*i,*Q=qs+(long)4*NA*i;w[6]=r;int k=st[i]==3?0:st[i],b=is[i]=wts(r,w,w+3);harm(s,Q,Q+NA,Q+2*NA,Q+3*NA);
    if(k){cnt[k]++;for(int j=0;j<3;j++){d f=m[i]*w[j];d*t=qk[k][b+j];for(int a=0;a<na;a++)t[a]+=f*Q[a];}}}
  for(int k=1;k<3;k++)if(cnt[k]){push3(k,cen,qk[k],tb3[k]);pot(qk[k],tb3[k][2]);}
  for(int i=0;i<n;i++)for(int k=1;k<3;k++){d*o=out+16*(long)i+8*(k-1);for(int j=0;j<8;j++)o[j]=0;if(!cnt[k])continue;
    int b=is[i];d*w=ws+7*i,*Q=qs+(long)4*NA*i,*X=Q+NA,*Y=X+NA,*Z=Y+NA,ir=1/w[6];const d*p=x+3*i;
    for(int j=0;j<3;j++){d*t0=tb3[k][j][b],*t1=tb3[k][j][b+1],*t2=tb3[k][j][b+2],u=0,h=0,gx=0,gy=0,gz=0;
      if(j<2){for(int a=0;a<NA;a++)u+=(w[0]*t0[a]+w[1]*t1[a]+w[2]*t2[a])*Q[a];o[j]=-u;continue;}
      for(int a=0;a<NA;a++){d f=w[0]*t0[a]+w[1]*t1[a]+w[2]*t2[a],f1=w[3]*t0[a]+w[4]*t1[a]+w[5]*t2[a];u+=f*Q[a];h+=(f1-LA[a]*f)*Q[a];gx+=f*X[a];gy+=f*Y[a];gz+=f*Z[a];}
      h*=ir;gx=ir*(gx+h*(p[0]-cen[0]));gy=ir*(gy+h*(p[1]-cen[1]));gz=ir*(gz+h*(p[2]-cen[2]));o[2]=-u;o[3]=sqrt(gx*gx+gy*gy+gz*gz)/A0;o[4]=A0*fEh(o[3]);}
    if(st[i]==k&&o[0]>0)for(int j=0;j<3;j++)for(int c=0;c<4;c++){d f=m[i]*w[j]*o[0]*(c?v[3*i+c-1]:1);d*t=qf[k][c][b+j];for(int a=0;a<na;a++)t[a]+=f*Q[a];}}
  for(int k=1;k<3;k++)if(cnt[k]){for(int c=0;c<4;c++)pot(qf[k][c],tf[k][c]);
    for(int i=0;i<n;i++){int b=is[i];d*w=ws+7*i,*Q=qs+(long)4*NA*i,u[4]={0,0,0,0};
      for(int c=0;c<4;c++)for(int j=0;j<3;j++){d*t=tf[k][c][b+j];for(int a=0;a<na;a++)u[c]+=w[j]*t[a]*Q[a];}
      if(u[0]<0)for(int c=0;c<3;c++)out[16*(long)i+8*(k-1)+5+c]=u[c+1]/u[0];else out[16*(long)i+8*(k-1)+5]=1e9;}}
  free(is);free(ws);free(qs);}
/* set J: shapes h (xx,xy,xz,yy,yz,zz packed as 9), n shaped bits ids, nb 32 global ids */
d shape(int ns,const int*id,const int*nb,const d*h2,const d*vw,const d*x,const d*v,const d*cen,d*h,d dt,d mb,d*acc,d*gd){
  d Et=0;
  for(int q_=0;q_<ns;q_++){int i=id[q_];d M[6]={0,0,0,0,0,0},V[9]={0,0,0,0,0,0,0,0,0},dd[32][3],w[32];
    for(int j=0;j<32;j++){int k=nb[32*q_+j];d a=x[3*k]-x[3*i],b=x[3*k+1]-x[3*i+1],c=x[3*k+2]-x[3*i+2],t=1-(a*a+b*b+c*c)/h2[q_];t=t>0?t*t:0;w[j]=t;dd[j][0]=a;dd[j][1]=b;dd[j][2]=c;
      M[0]+=t*a*a;M[1]+=t*a*b;M[2]+=t*a*c;M[3]+=t*b*b;M[4]+=t*b*c;M[5]+=t*c*c;
      for(int e=0;e<3;e++){d u=t*(v[3*k+e]-v[3*i+e]);V[3*e]+=u*a;V[3*e+1]+=u*b;V[3*e+2]+=u*c;}}
    d tr=1e-9*(M[0]+M[3]+M[5]);M[0]+=tr;M[3]+=tr;M[5]+=tr;
#define INV(M,I,det) {d c0=M[3]*M[5]-M[4]*M[4],c1=M[2]*M[4]-M[1]*M[5],c2=M[1]*M[4]-M[2]*M[3];det=M[0]*c0+M[1]*c1+M[2]*c2;d z=1/det;I[0]=c0*z;I[1]=I[3]=c1*z;I[2]=I[6]=c2*z;I[4]=(M[0]*M[5]-M[2]*M[2])*z;I[5]=I[7]=(M[1]*M[2]-M[0]*M[4])*z;I[8]=(M[0]*M[3]-M[1]*M[1])*z;}
#define MUL(A,B,C) for(int a=0;a<3;a++)for(int b=0;b<3;b++)C[3*a+b]=A[3*a]*B[b]+A[3*a+1]*B[3+b]+A[3*a+2]*B[6+b];
    d I[9],det,L[9],Lq[9],F[9],t[9],*H=h+9*i;INV(M,I,det);if(!(det>0))continue;MUL(V,I,L);MUL(L,L,Lq);
    for(int a=0;a<9;a++)F[a]=(a%4==0)-dt*L[a]+.5*dt*dt*Lq[a];
    MUL(H,F,t);for(int a=0;a<3;a++)for(int b=0;b<3;b++)H[3*a+b]=F[a]*t[b]+F[3+a]*t[3+b]+F[6+a]*t[6+b];
    d hs[6]={H[0],.5*(H[1]+H[3]),.5*(H[2]+H[6]),H[4],.5*(H[5]+H[7]),H[8]},K[9],dh;H[1]=H[3]=hs[1];H[2]=H[6]=hs[2];H[5]=H[7]=hs[4];INV(hs,K,dh);
    d n[3],r=1e-20,g[3],gm=0,hnn=0;for(int a=0;a<3;a++){n[a]=x[3*i+a]-cen[a];r+=n[a]*n[a];}r=1/sqrt(r);for(int a=0;a<3;a++)n[a]*=r;
    for(int a=0;a<3;a++){g[a]=K[3*a]*n[0]+K[3*a+1]*n[1]+K[3*a+2]*n[2];hnn+=n[a]*(H[3*a]*n[0]+H[3*a+1]*n[1]+H[3*a+2]*n[2]);}gm=n[0]*g[0]+n[1]*g[1]+n[2]*g[2];
    d Dl=dh*gm,T=H[0]+H[4]+H[8]-hnn,S=T*T/(8*Dl)+.5*hnn*gm-1;
    if(!(S<=100)){gd[0]+=1;if(S==S)gd[1]+=vw[q_]*S;for(int a=0;a<9;a++)H[a]=a%4==0;continue;}
    Et+=vw[q_]*S;d A[9],Bm[9],C[9],f=2*vw[q_]/mb;
    for(int a=0;a<3;a++)for(int b=0;b<3;b++)A[3*a+b]=T/(4*Dl)*((a==b)-n[a]*n[b])-T*T/(8*Dl)*(K[3*a+b]-g[a]*g[b]/gm)+.5*gm*n[a]*n[b]-.5*hnn*g[a]*g[b];
    MUL(H,A,Bm);MUL(Bm,I,C);
    for(int j=0;j<32;j++)if(w[j]>0){d*a=acc+3*nb[32*q_+j],*b=acc+3*i,s=f*w[j];for(int e=0;e<3;e++){d u=s*(C[3*e]*dd[j][0]+C[3*e+1]*dd[j][1]+C[3*e+2]*dd[j][2]);a[e]+=u;b[e]-=u;}}}
  return Et;}
/* leapfrog, acc is kept from the last call */
void steps(int k,int n,int ns,d*x,d*v,const int8_t*st,const d*m,d*cen,d*vc,d*acc,d dt,int nj,const int*id,const int*nb,const d*h2,const d*vw,d*h,d*gd){
  for(int s=0;s<k;s++){for(int i=0;i<3*n;i++){v[i]+=.5*dt*acc[i];x[i]+=dt*v[i];}
    for(int c=0;c<3;c++)cen[c]+=dt*vc[c];middle(ns,x,v,cen,vc);accel(n,x,st,m,cen,acc,3);
    if(nj)shape(nj,id,nb,h2,vw,x,v,cen,h,dt,m[n-1],acc,gd);
    for(int i=0;i<3*n;i++)v[i]+=.5*dt*acc[i];}
  middle(ns,x,v,cen,vc);}
"""
P_ = lambda a: None if a is None else a.ctypes.data_as(ctypes.c_void_p)
cd = ctypes.c_double
ALONE = ("alone", "two50", "two15", "one50", "one15")   # LBL1
class Ctx(ctypes.Structure):
    _fields_ = [(k, ctypes.c_void_p) for k in "v hg yg hc yc vg vr ug uc R st held fresh home open lg".split()] + [("setP", ctypes.c_int), ("loc", ctypes.c_int), ("calm", cd), ("gmov", cd), ("paid", ctypes.c_int), ("fac", cd)]

def lib(lm=8, ns=256, nth=20):   # ADDENDUM_A1: 6 and 16 as handed over
    fl = ["-O3", "-ffast-math", "-fPIC", "-shared", f"-DLM={lm}", f"-DNS={ns}", f"-DNTH={nth}"]
    os.makedirs(SO, exist_ok=True)
    so = os.path.join(SO, "s_" + hashlib.sha1((SRC+str(fl)).encode()).hexdigest()[:12] + ".so")
    if not os.path.exists(so):
        t = f"{so}.{os.getpid()}"
        subprocess.run(["cc", *fl, "-x", "c", "-", "-o", t, "-lm"], input=SRC.encode(), check=True); os.rename(t, so)
    L = ctypes.CDLL(so); L.lm, L.ns, L.nth = lm, ns, nth
    for f in ("fE", "fU", "fbS", "fbS1", "fEh"): getattr(L, f).restype = cd; getattr(L, f).argtypes = [cd]
    L.shape.restype = cd; L.Eout = (cd*4).in_dll(L, "Eout")
    return L

RL = np.array([50, 150, 250, 400, 600, 720, 960, 1360, 2000.]); LOOSE = [0, .0015, .0126, .0534, .2683]
LO = {"P": LOOSE+[.297, .371, .440, .611], "J": LOOSE+[.275, .347, .463, .605]}
RC, SE = RL[:6], [.388, .2962, .0861, .0657, .0566, 0]
def cum(y, x, out=False):
    c = np.concatenate([[0], np.cumsum(.5*(y[1:]+y[:-1])*np.diff(x))]); return c[-1]-c if out else c
def cluster(L, S):
    """rows: M, D loose, D settled, Hc, yl, depth of E(D loose), sigma, rho cold, f loose, f settled, v round, phi; LBL1: climb out of the cluster's calm charge, a0 Eh(D loose + D settled)"""
    lR = np.linspace(np.log(.5), np.log(3e4), 8001); R = np.exp(lR); rs = 320.
    mu = lambda x: np.log1p(x)-x/(1+x); M = 5e14*mu(R/rs)/mu(5.); r0 = 5e14/(4*np.pi*rs**3*mu(5.)); rho = r0/(R/rs*(1+R/rs)**2)
    fl, fs = np.interp(R, RL, LO[S]), np.interp(R, RC, SE); w = 4*np.pi*R**3*rho*6/7
    Dl, Ds = [G/(R*R*A0)*(cum(w*f, lR)+f[0]*M[0]*6/7) for f in (fl, fs)]
    E = np.vectorize(L.fE); in_ = R <= 3200; e = A0*E(Dl+Ds)*in_; wl = A0*np.vectorize(L.fbS1)(Ds)
    sig = np.sqrt(cum(rho*G*M/R, lR, True)/rho+1e-9); phi = -4*np.pi*G*r0*rs**3*np.log1p(R/rs)/R
    return lR, np.array([M, Dl, Ds, cum((e-wl)*R, lR, True), cum(e*R, lR, True), cum(A0*E(Dl)*in_*R, lR, True), sig, rho*6/7, fl, fs, np.sqrt(G*M/R), phi, cum(A0*(Dl+Ds)*R, lR, True), A0*np.vectorize(L.fEh)(Dl+Ds)])   # LBL1: the last two
def setup(L, S, inside, dl=None):
    lR, L.tb = cluster(L, S); L.tb = np.ascontiguousarray(L.tb); L.lR = lR; mu, wt = np.polynomial.legendre.leggauss(L.nth)
    L.setup(cd(dl or 10.3/(L.ns-3)), P_(mu), P_(wt), len(lR), cd(lR[0]), cd(lR[1]-lR[0]), P_(L.tb), int(inside))

def galaxy(gal, N, rng, ns=8000):
    Ms, Re = {"3e10": (3e10, 3.), "1e11": (1e11, 5.)}[gal]; a = Re/1.8153; cut = 60*a; top = (60/61)**2
    r = np.geomspace(1e-3, 4e3, 6000); ms = Ms*np.minimum((r/(r+a))**2/top, 1)
    def Dof(g):   # E - D = g on the soft branch, the root of E - E/(1+E) - eps E = g
        lo, hi = np.zeros_like(g), 2*g/(1-EPS)+5
        for _ in range(80):
            m = .5*(lo+hi); s = m-m/(1+m)-EPS*m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
        return np.maximum(D0, lo/(1+lo))+EPS*lo
    g = G*ms/(r*r*A0); edge = E1-(D0+EPS*E1); ok = g >= edge; mc = np.where(ok, Dof(g)*A0*r*r/G, 0.)
    redge = np.exp(np.interp(-np.log(edge), -np.log(g), np.log(r))); Mc = (D0+EPS*E1)*A0*redge**2/G; mc = np.where(ok, np.maximum.accumulate(mc), Mc)
    psi = cum(G*(ms+mc)*r/(r*r+SOFT**2)**1.5, r, True)+G*(ms[-1]+mc[-1])/r[-1]
    rho = 1/(r*(r+a)**3)*Ms*a/(2*np.pi*top); dr = -rho*(1/r+3/(r+a)); dp = -G*(ms+mc)*r/(r*r+SOFT**2)**1.5
    d1 = dr/dp; d2 = np.gradient(d1, psi); e = np.geomspace(psi[-1]*1.01, psi[0]*.9999, 700); f = np.empty_like(e)   # Eddington
    th = (np.arange(400)+.5)*np.pi/800; ps, dd = psi[::-1], d2[::-1]
    for i, x in enumerate(e): f[i] = np.sum(np.interp(x*np.sin(th)**2, ps, dd)*np.sin(th), dtype=float)*2*np.sqrt(x)*np.pi/800
    f = np.maximum(f+d1[-1]/np.sqrt(e), 0)
    def iso(k): u = rng.normal(size=(k, 3)); return u/np.linalg.norm(u, axis=1)[:, None]
    s = np.sqrt((rng.permutation(ns)+rng.random(ns))/ns*top); rst = a*s/(1-s); pst = np.interp(rst, r, psi)
    u = np.linspace(0, 1, 301)[1:]; vst = np.empty(ns)
    for i in range(ns): vm = np.sqrt(2*pst[i]); c = np.cumsum(u*u*np.interp(pst[i]*(1-u*u), e, f, left=0)); vst[i] = vm*np.interp(rng.random()*c[-1], c, u)
    rc = np.interp((np.arange(N)+rng.random(N))/N*Mc, mc[ok].tolist()+[Mc], r[ok].tolist()+[redge])
    x = np.vstack([iso(ns)*rst[:, None], iso(N)*rc[:, None]]); v = np.vstack([iso(ns)*vst[:, None], np.zeros((N, 3))])
    v[:ns] -= v[:ns].mean(0)
    return x, v, np.r_[np.full(ns, Ms/ns), np.full(N, Mc/N)], Re
def orbit(L, orb):
    if orb in ALONE: return np.zeros(3), np.zeros(3)
    if orb == "round500": o = 500.; v = np.interp(np.log(o), L.lR, L.tb[10])
    else: o, i = map(float, orb[1:].split("_")); f = np.interp(np.log([o, i]), L.lR, L.tb[11]); v = np.sqrt(2*(f[0]-f[1])/((o/i)**2-1))
    return np.array([o, 0, 0]), np.array([0, v, 0])

class Sim:
    def __init__(s, S, gal, orb, N, draw, nomeet=False, dt=.5, grid={}, tm=4., rule="orig"):
        s.L = L = lib(**grid); s.orb = orb; s.S, s.no, s.N, s.ns, s.tm = S, nomeet, N, 8000, tm; s.cl = orb not in ALONE; s.rule, s.lf = rule, 2 if rule[:5] == "place" else 0; setup(L, S, s.cl)
        rng = np.random.default_rng(draw); s.x, s.v, s.m, s.Re = galaxy(gal, N, rng); c, u = orbit(L, orb); s.x += c; s.v += u
        s.n = N+s.ns; s.st = np.r_[np.zeros(s.ns, np.int8), np.ones(N, np.int8)]; s.cen, s.vc = c.copy(), u.copy(); s.k = round(tm/dt); s.dt = tm/s.k*GYR/1e3
        s.acc = np.zeros_like(s.x); s.sp = {k: np.zeros(s.n) for k in "hg yg hc yc vg vr d1".split()}; s.held = np.ones(s.n, np.int8); s.fresh = np.zeros(s.n, np.int8)
        s.h = np.tile(np.eye(3).ravel(), (s.n, 1)); s.has = np.zeros(s.n, bool); s.gd = np.zeros(2); s.nj = 0; s.j = [None]*4; s.cnt = np.zeros(4, np.int64)
        s.letgo = np.zeros(3); s.paid = dict(paid=1., nil=0., dear=1000.).get(rule); s.book = np.zeros(10); s.dump = None   # TOR1
        if orb in ALONE[1:]: s.marks(orb, draw)   # LBL1
        L.seed(ctypes.c_uint64(draw+1000)); s.mid(); s.force(); s.U0 = L.Eout[1]+L.Eout[3]; s.F0 = s.U0+L.Eout[2]
        s.spheres()
        if S == "J" and not nomeet: s.shapes()
    def mid(s): s.L.middle(s.ns, P_(s.x), P_(s.v), P_(s.cen), P_(s.vc))
    def force(s, parts=3): s.L.accel(s.n, P_(s.x), P_(s.st), P_(s.m), P_(s.cen), P_(s.acc), parts)
    def spheres(s): return s.L.spheres(s.n, P_(s.x), P_(s.v), P_(s.st), P_(s.m), P_(s.cen), P_(s.vc), *[P_(s.sp[k]) for k in "hg yg hc yc vg vr d1".split()], P_(s.held))
    def grest(s):
        g = s.st == 1
        if s.rule != "orig" and s.paid is None: q = s.loc["rest1"][g[s.ns:]]; return float(q.mean()) if len(q) else 1.
        return float(np.mean(np.linalg.norm(s.v[g]-s.vc, axis=1) <= s.sp["vg"][g]/6)) if g.any() else 1.
    # ---- LBL1 from here
    def marks(s, orb, draw):
        """every cold bit gets one of two kinds (share x of kind 2); warmth of a merger as GRH6 section 4: [1-x^1.5-(1-x)^1.5]|E| + U before - U after"""
        x = int(orb[3:])/100; rng = np.random.default_rng(draw+5000); L = s.L; c = slice(s.ns, None); s.mid(); s.force(); e = [L.Eout[0], L.Eout[1]]
        t = s.m.copy(); t[c] = 0; a = s.acc.copy(); L.accel(s.n, P_(s.x), P_(s.st), P_(t), P_(s.cen), P_(a), 1); E = e[0]-L.Eout[0]+e[1]
        two = rng.random(s.N) < x; st = s.st.copy(); st[c] = np.where(two, 2, 1); L.accel(s.n, P_(s.x), P_(st), P_(s.m), P_(s.cen), P_(a), 2); K = (1-x**1.5-(1-x)**1.5)*abs(E)+e[1]-L.Eout[1]
        k = rng.normal(size=(s.N, 3)); k -= k.mean(0); k *= np.sqrt(2*K/(s.m[c]*(k**2).sum(1)).sum()); s.v[c] += k; s.warm = [E, K, float(np.sqrt((k**2).sum(1).mean()/3))]
        if orb[:3] == "two": s.st = st
    def flow(s, X, V, on):
        """mean velocity of the 16 nearest bits of a kind, the bit itself left out (only for the lead by the letter, L0 and L1)"""
        i = np.flatnonzero(on)
        if len(i) < 17: return np.full_like(V, 1e9)
        j = cKDTree(X[i]).query(X, 17)[1]; return V[i][np.where(on[:, None], j[:, 1:], j[:, :16])].mean(1)
    def local(s, lf=None, flow=False):
        """what the fields at the place of each cold bit say. Kind 1: the galaxy's. Kind 2: the cluster's, or a second one in a lone galaxy"""
        c = slice(s.ns, None); X, V, st = s.x[c], s.v[c], s.st[c]; o = np.zeros((s.N, 16)); L = s.L
        L.fields(s.N, P_(X), P_(V), P_(st), P_(s.m[c]), P_(s.cen), P_(o), s.lf if lf is None else lf); r = np.sqrt(((X-s.cen)**2).sum(1)+SOFT**2)
        q = dict(zip("Y1 W1 P1 D1 g1".split(), o.T[:5])); q.update(zip("Y2 W2 P2 D2 g2".split(), o.T[8:13])); u1, u2 = o[:, 5:8].copy(), o[:, 13:].copy()
        if flow: u1, u2 = s.flow(X, V, st == 1), s.flow(X, V, st == 2)
        if s.cl:
            R = np.linalg.norm(X, axis=1)+1e-9; t = lambda k: np.interp(np.log(R), L.lR, L.tb[k]); u2[:] = 0; yl = t(4)
            H2 = t(3)+q["Y2"]-q["W2"]; q["Y2"] = yl+q["Y2"]; q["W2"] = q["Y2"]-H2; q["P2"] = t(12)+q["P2"]; v2 = np.sqrt(t(13)*R)
        else: v2 = np.sqrt(q["g2"]*r)
        q.update(H1=q["Y1"]-q["W1"], H2=q["Y2"]-q["W2"], v1=np.sqrt(q["g1"]*r), v2=v2, u1=u1, u2=u2, w1=np.linalg.norm(V-u1, axis=1), w2=np.linalg.norm(V-u2, axis=1))
        q["rest1"] = 6*q["w1"] <= q["v1"]; q["rest2"] = 6*q["w2"] <= v2
        q["open"] = 6*np.linalg.norm(u1-u2, axis=1) <= np.minimum(q["v1"], v2); return q   # the two kinds are at rest against each other there
    def hold(s, rule, q):
        """held by kind 1, held by kind 2, home. L0: the lead by the letter. LBL: w^2/2 + (height in its own kind) < climb out of the kind's own calm charge.
        home: for a calm bit its own kind if that holds it, else the other if that does; for a broken one the kind that holds it and against which it moves slowest"""
        st = s.st[s.ns:]; e1, e2 = .5*q["w1"]**2, .5*q["w2"]**2; c1, c2 = (st == 1)*q["H1"], (st == 2)*q["H2"]
        h1, h2 = (e1 < q["Y1"], e2 < q["Y2"]) if rule == "L0" else (e1+c1 < q["P1"], e2+c2 < q["P2"])
        one = np.where(st == 1, h1, np.where(st == 2, h1 & ~h2, h1 & (~h2 | (q["w1"] <= q["w2"])))); home = np.where(one, 1, np.where(h2, 2, 0))
        if s.rule[:4] == "deep": home = np.where(h2 & (~h1 | (q["P2"]-e2 > q["P1"]-e1)), 2, np.where(h1, 1, 0))   # sabotage: every bit belongs to the kind that holds it deepest
        if s.rule[:4] == "lock": home = np.where(st < 3, st, home); q["open"] = q["open"] & False                    # sabotage: a calm bit never changes its kind
        return h1, h2, home.astype(np.int8)
    def meet(s):
        c, a = slice(s.ns, None), s.ns; loc = s.rule != "orig" and s.paid is None; fr = np.zeros(s.N, np.int8); tch = np.zeros(s.N, np.int8)
        if loc: q = s.loc = s.local(); h1, h2, home = s.hold("LBL", q); held = h1.astype(np.int8); opn = (q["open"]*(h1+2*h2)).astype(np.int8)   # hold() first: the sabotage "lock" shuts the open places
        else: s.spheres(); held = s.held[c].copy(); home = opn = held
        X = s.x[c]; s.tree(X); st = s.st[c].copy(); v = s.v[c].copy(); R = np.linalg.norm(X, axis=1)+1e-9
        if loc: sp = dict(hg=q["H1"], yg=q["Y1"], hc=q["H2"], yc=q["Y2"], vg=q["v1"], vr=q["v2"]); ug, uc = q["u1"], q["u2"]
        else: sp = {k: s.sp[k][c].copy() for k in "hg yg hc yc vg vr".split()}; ug, uc = np.tile(s.vc, (s.N, 1)), np.zeros((s.N, 3))
        sp = {k: np.ascontiguousarray(z, float) for k, z in sp.items()}; ug, uc = np.ascontiguousarray(ug), np.ascontiguousarray(uc)
        lg = np.zeros(s.N, np.int8); st0 = st.copy(); hs = sp["hg"]; free = (st == 1) & (held == 0) & (s.sp["d1"][c] < D0/2) & (abs(hs) < 1) if not loc else None   # TOR1: free: RULES.md would let it go now
        if not loc and s.cl: q6 = s.local(6)
        if s.paid is not None and s.cl: lg = free.astype(np.int8); sp["hg"], sp["hc"] = np.ascontiguousarray(q6["H1"]), np.ascontiguousarray(q6["H2"])
        if loc:
            go = (st == 1) & ~h1 & (q["D1"] < D0/2); go2 = (st == 2) & ~h2 & (q["D2"] < D0/2) & (not s.cl)   # the cluster's own charge is a table, not let go here
            if s.rule[-1] == "t": lg = (go | go2).astype(np.int8)   # only in a touch, and paid: between touches no label changes
        C = Ctx(*[P_(z) for z in (v, *[sp[k] for k in "hg yg hc yc vg vr".split()], ug, uc, R, st, held, fr, home, opn, lg)], int(s.S == "P"), int(loc), float(np.mean(st < 3)), 1-s.grest(), int(s.paid is not None), float(s.paid or 0))
        s.L.meet(s.N, ctypes.byref(C), P_(s.nb), P_(s.rho), cd(s.tm*GYR/1e3), P_(s.cnt), P_(tch))
        if not loc:   # TOR1: orig as it was; then the books: let go: how many, sum of H at the place, of max(-H, 0), of what was paid, change of F; waiting; broken in a touch: how many, max(-H, 0) on spheres, at the place; paid by the cluster's charge
            if s.paid is None: gone = free & (st == 1); st[gone] = 3
            else: gone = tch >= 2
            if s.cl:
                H = q6["H1"]; brk = (st0 == 1) & (st == 3) & ~gone; co = np.maximum(-H, 0); s.book += [gone.sum(), H[gone].sum(), co[gone].sum(), 0 if s.paid is None else s.paid*co[gone].sum(), s.dF(st, gone) if s.paid is None and gone.any() else 0, (free & (st == 1)).sum(), brk.sum(), np.maximum(-hs[brk], 0).sum(), co[brk].sum(), (tch == 3).sum()]
                if s.dump is not None and gone.any(): s.dump.append(dict(x=np.float32(X-s.cen), cen=s.cen.copy(), st=st0.copy(), stm=np.where(gone, 1, st).astype(np.int8), gone=gone.copy(), H6=np.float32(H), v=np.float32(s.v[c]-s.vc), vc=s.vc.copy(), held=held.copy()))
        else:   # count, sum of the heights, sum paid for them (each for one unit of a bit's mass)
            if s.rule[-1] == "t": g1, g2 = go & (tch == 2), go2 & (tch == 2)
            else: g1, g2 = go & (st == 1), go2 & (st == 2); st[g1 | g2] = 3   # at once and unpaid, not used for a vote
            h = np.r_[q["H1"][g1], q["H2"][g2]]; s.letgo += [len(h), h.sum(), np.maximum(-h, 0).sum() if s.rule[-1] == "t" else 0]
        s.st[c], s.v[c] = st, v; s.fresh[c] |= fr
    def dF(s, st, gone):   # TOR1: F of the galaxy's calm bits after less before the letting go of this round, by the program's own sum, for one unit of a bit's mass
        c = slice(s.ns, None); o = []
        for k in (gone | (st == 1), st == 1):
            x = np.ascontiguousarray(s.x[c][k]); m = np.ascontiguousarray(s.m[c][k]); s.L.accel(len(x), P_(x), P_(np.ones(len(x), np.int8)), P_(m), P_(s.cen), P_(np.zeros_like(x)), 2); o.append(s.L.Eout[1]+s.L.Eout[2]+s.L.Eout[3])
        return (o[1]-o[0])/s.m[-1]
    def tree(s, X):
        d, i = cKDTree(X, leafsize=12, balanced_tree=False, compact_nodes=False).query(X, 17); s.nb = i[:, 1:].astype(np.int32).copy(); hh = np.maximum(d[:, 16], .3)
        s.rho = s.m[-1]*np.where(d[:, 16] > .3, 15, 16)/(4/3*np.pi*hh**3)
    def shapes(s):
        if not hasattr(s, "rho"): s.tree(s.x[s.ns:])
        on = (s.st == 1) & (np.linalg.norm(s.v-s.vc, axis=1) <= 30); new = on & (~s.has | (s.fresh > 0)); s.h[new] = np.eye(3).ravel(); s.has = on; s.fresh[:] = 0
        i = np.flatnonzero(on).astype(np.int32); s.nj = len(i) if len(i) > 60 else 0
        if not s.nj: return
        X = s.x[i]; d, k = cKDTree(X, leafsize=12, balanced_tree=False, compact_nodes=False).query(X, 33); W = A0**2/(4*np.pi*G)*np.interp(s.sp["d1"][i], s.dU[0], s.dU[1])
        s.j = [i, i[k[:, 1:]].astype(np.int32).copy(), (1.2*d[:, 32])**2, s.m[-1]/s.rho[i-s.ns]*W]
    @property
    def dU(s):
        if not hasattr(s, "_u"): q = np.r_[np.linspace(0, .08, 4000), np.geomspace(.0801, 50, 4000)]; s._u = q, np.array([s.L.fU(z) for z in q])
        return s._u
    def go(s, blocks):
        for _ in range(blocks):
            s.L.steps(s.k, s.n, s.ns, P_(s.x), P_(s.v), P_(s.st), P_(s.m), P_(s.cen), P_(s.vc), P_(s.acc), cd(s.dt), s.nj, *map(P_, s.j), P_(s.h), P_(s.gd))
            if not s.no:
                s.meet()
                if s.S == "J": s.shapes()
                s.force()   # states changed; the shape force enters again at the next step
                if s.nj: s.L.shape(s.nj, *map(P_, s.j), P_(s.x), P_(s.v), P_(s.cen), P_(s.h), cd(0), cd(s.m[-1]), P_(s.acc), P_(s.gd))
    def agree(s):
        """bit by bit, is it held by the galaxy: RULES.md's count over the whole against the fields at the place. rows: calm, all, broken inside 100 kpc; numbers: bits, share that agrees under
        the lead by the letter, the rule on spheres, the rule at the place, and the last two with the middle's own speed"""
        c = slice(s.ns, None); st = s.st[c]; held = s.held[c] > 0; near = np.linalg.norm(s.x[c]-s.cen, axis=1) < 100; o = {}; q0, q2, qf = s.local(0), s.local(2), s.local(0, True)
        h = [s.hold("L0", qf)[0], s.hold("LBL", q0)[0], s.hold("LBL", q2)[0]]
        for q in (q0, q2): q = dict(q); q["w1"] = np.linalg.norm(s.v[c]-s.vc, axis=1); h.append(s.hold("LBL", q)[0])
        for k, m in (("calm", near & (st == 1)), ("all", near), ("X", near & (st == 3))): o[k] = [int(m.sum())]+[round(float(np.mean(z[m] == held[m])), 4) if m.any() else 1. for z in h]
        s.loc = q0 if s.lf == 0 else q2; s.ag = h; return o
    def snap(s, f):
        c = slice(s.ns, None); q = {k: np.float32(z) for k, z in s.local(6).items()}   # TOR1
        np.savez_compressed(f, x=np.float32(s.x-s.cen), v=np.float32(s.v-s.vc), st=s.st, m=np.float32(s.m), cen=s.cen, vc=s.vc, held=s.held, hg=np.float32(s.sp["hg"][c]), yg=np.float32(s.sp["yg"][c]), d1=np.float32(s.sp["d1"][c]), vg=np.float32(s.sp["vg"][c]), **{"l_"+k: z for k, z in q.items()})
    def read(s, t):
        s.spheres(); ag = None; r = np.linalg.norm(s.x-s.cen, axis=1); rad = [4/3*s.Re, 10, 30, 100, 300]; f = lambda q: [float(s.m[q & (r < z)].sum()) for z in rad]
        g = s.st == 1; o = {"t": round(t, 3), "all": f(r >= 0)}
        for i, k in enumerate(("stars", "G", "C", "X")): o[k] = f(s.st == i)
        o.update(share=[float(np.mean(s.st[s.ns:] == i)) for i in (1, 2, 3)], rest=s.grest(), held=float(s.held[g].mean()) if g.any() else 0., agree=ag, letgo=s.letgo.tolist(), book=s.book.tolist(), cnt=s.cnt.tolist(), guard_n=int(s.gd[0]), guard_E=float(s.gd[1])); return o

def run(S, gal, orb, N, draw, nomeet=False, tmax=5., say=True, snap=None, **kw):
    t0 = time.time(); s = Sim(S, gal, orb, N, draw, nomeet, **kw); out = [s.read(0)]
    for i in range(1, round(tmax*10)+1):
        s.go(round(100/s.tm)); out.append(s.read(i/10))
        if snap and i % 10 == 0: s.snap(f"{snap}_t{i//10}.npz")
        if say and i % 10 == 0: print(f"t {i/10:.0f} share G C X {out[-1]['share'][0]:.3f} {out[-1]['share'][1]:.3f} {out[-1]['share'][2]:.3f} books {np.round(s.book).tolist()} {time.time()-t0:.0f} s", flush=True)
    return {"set": S, "gal": gal, "orb": orb, "N": N, "draw": draw, "nomeet": nomeet, "rule": s.rule, "grid": [s.L.lm, s.L.ns, s.L.nth], "sec": time.time()-t0, "U0": s.U0, "F0": s.F0, "warm": getattr(s, "warm", None), "out": out}
if __name__ == "__main__":
    a = sys.argv
    if len(a) < 8 or a[1] not in "PJ" or a[3] not in ALONE+("round500", "o1500_300", "o1000_150") or a[7] not in ("orig", "sph", "place", "sph_t", "place_t", "deep_t", "lock_t", "paid", "nil", "dear"): sys.exit(__doc__)
    g = [int(z) for z in os.environ.get("LBL1_GRID", "6,256,16").split(",")]
    r = run(a[1], a[2], a[3], int(a[4]), int(a[5]), "nomeet" in a[8:], tmax=float(os.environ.get("LTF1_TMAX", 5)), rule=a[7], grid=dict(lm=g[0], ns=g[1], nth=g[2]), snap=a[6][:-5] if os.environ.get("LBL1_SNAP") else None)
    t = f"{a[6]}.{os.getpid()}"
    with open(t, "w") as f: json.dump(r, f)
    os.replace(t, a[6])
