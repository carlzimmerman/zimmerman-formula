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
/* ---- the calm charge's own part. Every calm bit is shared between the middles c_a of the two galaxies' stars (shares p_a, smooth, sum 1) and laid on shells about each, in spherical
   harmonics up to LM. A middle is a galaxy's core, a heavy body of ordinary matter. d_q, the pull of halo q's calm charge, is summed from both. Energy: sum over space of a0^2/(4 pi G) [U(|d_1|/a0) + U(|d_2|/a0)] - |d_1+d_2|^2/(8 pi G).
   All of it is a function of the bits' places and the two middles; the bits feel its exact slope */
#ifndef LM
#define LM 4
#endif
#define NB ((LM+1)*(LM+1))
#define NSH 43
#define NG 33
#define NQ 256
typedef double v8 __attribute__((ext_vector_type(8)));
static int nq=0,NCT=1;static double RS=1,LB=.2,HP=4,rs[NSH],rl[NSH][LM+2],ri[NSH][LM+3],rm_[NSH],vm[NSH],ml[NSH][LM+3],mi_[NSH][LM+3],NL[LM+1][LM+1],Rend;
static double Yr[NB][NQ],Yt[NB][NQ],Yp[NB][NQ],wq[NQ],uv[3][3][NQ];static int bl[NB];
typedef double SH[NB][NSH];static SH Aq[3][3],Ii[3][3],Jj[3][3],Ph[3][3],GI[3][3],GJ[3][3],Gp[3][3],Ps[3][3],Pt[3][3];static double eP=0,eF[3],stiff=0,ETA=.3,HMIN=2e-5;
static inline __attribute__((always_inline)) void solid(const v8*z,v8*R,v8(*D)[3]){v8 P[LM+2][LM+3],c[LM+2],e[LM+2],r2=z[0]*z[0]+z[1]*z[1]+z[2]*z[2];c[0]=1;e[0]=0;for(int a=1;a<=LM;a++){c[a]=c[a-1]*z[0]-e[a-1]*z[1];e[a]=c[a-1]*z[1]+e[a-1]*z[0];}
  double q=1;for(int a=0;a<=LM;a++){P[a][a]=q;q*=2*a+1;if(a<LM)P[a+1][a]=(2.*a+1)*z[2]*P[a][a];for(int l=a+2;l<=LM;l++)P[l][a]=((2.*l-1)*z[2]*P[l-1][a]-(l+a-1.)*r2*P[l-2][a])*(1./(l-a));}
  for(int l=0;l<=LM;l++)for(int a=0;a<=l;a++){double n=NL[l][a];v8 p=P[l][a]*n;int b=l*l+(a?2*a-1:0);R[b]=p*c[a];if(a)R[b+1]=p*e[a];
    if(D){v8 g=0,h=0;if(a+1<=l-1)g=P[l-1][a+1]*n;if(a<=l-1)h=P[l-1][a]*(n*(l+a));D[b][0]=-z[0]*g*c[a];D[b][1]=-z[1]*g*c[a];D[b][2]=h*c[a];if(a){D[b][0]+=p*c[a-1]*(double)a;D[b][1]-=p*e[a-1]*(double)a;D[b+1][0]=-z[0]*g*e[a]+p*e[a-1]*(double)a;D[b+1][1]=-z[1]*g*e[a]+p*c[a-1]*(double)a;D[b+1][2]=h*e[a];}}}}
static void setup(void){for(int l=0;l<=LM;l++)for(int a=0;a<=l;a++){double f=1;for(int i=l-a+1;i<=l+a;i++)f*=i;NL[l][a]=sqrt((2*l+1)/(4*M_PI)/f*(a?2:1));for(int g=0;g<2*l+1;g++)bl[l*l+g]=l;}
  int nt=LM+4,np=2*LM+8;nq=0;for(int i=0;i<nt;i++){double z=cos(M_PI*(i+.75)/(nt+.5)),d=1;for(int g=0;g<50;g++){double p0=1,p1=z;for(int l=2;l<=nt;l++){double p2=((2*l-1)*z*p1-(l-1)*p0)/l;p0=p1;p1=p2;}d=nt*(z*p1-p0)/(z*z-1);z-=p1/d;}double w=2/((1-z*z)*d*d),sn=sqrt(1-z*z);
    for(int j=0;j<np;j++){double f=2*M_PI*(j+.5*(i&1))/np,C=cos(f),S=sin(f);v8 q[3],R[NB],D[NB][3];q[0]=sn*C;q[1]=sn*S;q[2]=z;solid(q,R,D);double U[3][3]={{sn*C,sn*S,z},{z*C,z*S,-sn},{-S,C,0}};for(int o=0;o<3;o++)for(int d=0;d<3;d++)uv[o][d][nq]=U[o][d];
      for(int b=0;b<NB;b++){Yr[b][nq]=R[b][0];Yt[b][nq]=D[b][0][0]*z*C+D[b][1][0]*z*S-D[b][2][0]*sn;Yp[b][nq]=-D[b][0][0]*S+D[b][1][0]*C;}wq[nq++]=w*2*M_PI/np;}}
  if(nq%8){printf("nq %d\n",nq);exit(3);}
  for(int s=0;s<NSH;s++)rs[s]=RS*exp(LB*(s-1));Rend=rs[NG];for(int s=0;s<NSH;s++){for(int l=0;l<=LM+1;l++)rl[s][l]=pow(rs[s],l);for(int l=0;l<=LM+2;l++)ri[s][l]=pow(rs[s],-l);rm_[s]=rs[s]*exp(.5*LB);double a=rs[s],b=a*exp(LB);vm[s]=(b*b*b-a*a*a)/3;for(int l=0;l<=LM+2;l++){ml[s][l]=pow(rm_[s],l-1);mi_[s][l]=pow(rm_[s],-l);}}}
/* place on the shells: three weights and their slopes; -1 beyond the last */
static inline int place(double r2,double*w,double*g,double*iz){double z=sqrt(r2+RS*RS),a=log(z/RS)/LB+1;int s=(int)(a+.5);*iz=1/z;if(s>NSH-2)return -1;double d=a-s;w[0]=.5*(.5-d)*(.5-d);w[1]=.75-d*d;w[2]=.5*(.5+d)*(.5+d);g[0]=(d-.5)/LB;g[1]=-2*d/LB;g[2]=(d+.5)/LB;return s-1;}
static double Ueng(double D){double E=xE(D,D0,SL);if(E<=0)return 0;double E0=D0/(1-D0),w=.5*SL*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}
/* calm bits in order, and where each sits about each middle */
static int cb[NM],ncb=0;static double be[3][3][NM+8],bw[3][3][NM+8],bg[3][3][NM+8],bz[3][NM+8],bp[3][NM+8];static int bs[3][NM+8];
static void spots(void){ncb=0;for(int q=1;q<3;q++)for(int j=0;j<no[q];j++)cb[ncb++]=ord[q][j];
  for(int j=0;j<ncb;j++){int i=cb[j],out=0;double r2[3];for(int a=1;a<=NCT;a++){r2[a]=0;for(int d=0;d<3;d++){double e=x[i][d]-c[a][d];be[a][d][j]=e;r2[a]+=e*e;}double w[3],g[3];bs[a][j]=place(r2[a],w,g,&bz[a][j]);if(bs[a][j]<0)out=1;for(int o=0;o<3;o++){bw[a][o][j]=w[o];bg[a][o][j]=g[o];}}
    if(NCT==1)bp[1][j]=1;else{double A=r2[1]+HP*HP,B=r2[2]+HP*HP;A*=A;B*=B;bp[1][j]=B/(A+B);bp[2][j]=A/(A+B);}if(out)for(int a=1;a<=NCT;a++){bs[a][j]=-1;}}
  for(int j=ncb;j<((ncb+7)&~7);j++)for(int a=1;a<=NCT;a++){bs[a][j]=-1;bz[a][j]=1;for(int d=0;d<3;d++)be[a][d][j]=0;}}
#define LD(p) (*(const v8 __attribute__((aligned(8)))*)(p))
static void own_(int only){spots();memset(Aq,0,sizeof(Aq));memset(GI,0,sizeof(GI));memset(GJ,0,sizeof(GJ));memset(Gp,0,sizeof(Gp));memset(Ps,0,sizeof(Ps));
  for(int a=1;a<=NCT;a++)for(int j=0;j<ncb;j+=8){v8 e[3]={LD(be[a][0]+j),LD(be[a][1]+j),LD(be[a][2]+j)},R[NB],pw=1,iz=LD(bz[a]+j);solid(e,R,0);double y[NB][8];for(int l=0;l<=LM;l++){for(int b=l*l;b<(l+1)*(l+1);b++){v8 z=R[b]*pw;memcpy(y[b],&z,64);}pw*=iz;}
    for(int o=0;o<8&&j+o<ncb;o++){int g=j+o,s=bs[a][g];if(s<0)continue;int i=cb[g];double M=m[i]*bp[a][g],w0=M*bw[a][0][g],w1=M*bw[a][1][g],w2=M*bw[a][2][g];SH*A=&Aq[k[i]][a];for(int b=0;b<NB;b++){double*f=(*A)[b]+s;f[0]+=w0*y[b][o];f[1]+=w1*y[b][o];f[2]+=w2*y[b][o];}}}
  double k4[NB],M=0;for(int b=0;b<NB;b++)k4[b]=G*4*M_PI/(2*bl[b]+1);
  for(int q=1;q<3;q++)for(int a=1;a<=NCT;a++)for(int b=0;b<NB;b++){int l=bl[b];double y=0;for(int s=0;s<NSH;s++){y+=Aq[q][a][b][s]*rl[s][l];Ii[q][a][b][s]=y;}if(!b)M+=y*sqrt(4*M_PI);y=0;for(int s=NSH-1;s>=0;s--){Jj[q][a][b][s]=y;y+=Aq[q][a][b][s]*ri[s][l+1];Ph[q][a][b][s]=-k4[b]*(ri[s][l+1]*Ii[q][a][b][s]+rl[s][l]*Jj[q][a][b][s]);}}
  if(!only)stiff=0;eP=eF[1]=eF[2]=0;const double iG=1/(4*M_PI*G);
  for(int a=1;a<=NCT;a++){int z=3-a;double off[3]={0};if(NCT==2)for(int d=0;d<3;d++)off[d]=c[a][d]-c[z][d];
    for(int s=0;s<NG;s++){static double v[3][3][NQ],gv[3][3][NQ];double W[NQ];v8 XB[NQ/8][NB],XD[NQ/8][NB][3],XE[NQ/8][3];static double tw[3][NQ],tg[3][NQ];static int ts[NQ];
      for(int q=1;q<3;q++){double u[3][NQ];memset(u,0,sizeof(u));if(no[q])for(int b=0;b<NB;b++){int l=bl[b];double i4=k4[b]*mi_[s][l+2]*Ii[q][a][b][s],o4=k4[b]*ml[s][l]*Jj[q][a][b][s],u1=l*o4-(l+1)*i4,u2=i4+o4;const double*y=Yr[b],*yt=Yt[b],*yp=Yp[b];for(int j=0;j<nq;j++){u[0][j]+=u1*y[j];u[1][j]+=u2*yt[j];u[2][j]+=u2*yp[j];}}
        for(int d=0;d<3;d++)for(int j=0;j<nq;j++)v[q][d][j]=u[0][j]*uv[0][d][j]+u[1][j]*uv[1][d][j]+u[2][j]*uv[2][d][j];}
      if(NCT==1)for(int j=0;j<nq;j++)W[j]=vm[s]*wq[j];
      else{double ez[3][NQ],iz[NQ];for(int j=0;j<nq;j++){double r=0,w[3],g[3];for(int d=0;d<3;d++){ez[d][j]=off[d]+rm_[s]*uv[0][d][j];r+=ez[d][j]*ez[d][j];}double A=rm_[s]*rm_[s]+HP*HP,B=r+HP*HP;A*=A;B*=B;W[j]=vm[s]*wq[j]*B/(A+B);ts[j]=place(r,w,g,iz+j);if(ts[j]<0){printf("node out\n");exit(4);}for(int o=0;o<3;o++){tw[o][j]=w[o];tg[o][j]=g[o];}}
        for(int j=0;j<nq;j+=8){v8 e[3]={LD(ez[0]+j),LD(ez[1]+j),LD(ez[2]+j)},R[NB],pw=1,I=LD(iz+j);v8(*D)[3]=XD[j/8];solid(e,R,D);for(int d=0;d<3;d++)XE[j/8][d]=e[d]*I*I;for(int l=0;l<=LM;l++){for(int b=l*l;b<(l+1)*(l+1);b++){XB[j/8][b]=R[b]*pw;for(int d=0;d<3;d++)D[b][d]*=pw;}pw*=I;}
          for(int q=1;q<3;q++)if(no[q]){v8 A[3]={0},rad=0;for(int b=0;b<NB;b++){v8 Q,Q1;double l=bl[b];for(int o=0;o<8;o++){const double*f=Ph[q][z][b]+ts[j+o];Q[o]=tw[0][j+o]*f[0]+tw[1][j+o]*f[1]+tw[2][j+o]*f[2];Q1[o]=tg[0][j+o]*f[0]+tg[1][j+o]*f[1]+tg[2][j+o]*f[2];}for(int d=0;d<3;d++)A[d]+=Q*D[b][d];rad+=XB[j/8][b]*(Q1-l*Q);}
            for(int d=0;d<3;d++){v8 t=A[d]+rad*XE[j/8][d];for(int o=0;o<8;o++)v[q][d][j+o]-=t[o];}}}}
      int on[3]={1,0,0};for(int j=0;j<nq;j++){double t[3],y=0;for(int d=0;d<3;d++){t[d]=v[1][d][j]+v[2][d][j];y+=t[d]*t[d];gv[0][d][j]=-W[j]*iG*t[d];}eP-=.5*W[j]*iG*y;}
      for(int q=1;q<3;q++)if(no[q])for(int j=0;j<nq;j++){double y=sqrt(v[q][0][j]*v[q][0][j]+v[q][1][j]*v[q][1][j]+v[q][2][j]*v[q][2][j])+1e-30,E=xE(y/A0,D0,SL),f=W[j]*iG*A0*E/y;if(E>0){on[q]=1;eF[q]+=W[j]*iG*A0*A0*Ueng(y/A0);if(!only){double st=(xE(y/A0+1e-4,D0,SL)-E)*1e4*3*y/rm_[s];if(st>stiff)stiff=st;}}for(int d=0;d<3;d++)gv[q][d][j]=f*v[q][d][j];}
      if(!only)for(int p=0;p<3;p++)if(on[p]){double u[3][NQ];for(int o=0;o<3;o++)for(int j=0;j<nq;j++)u[o][j]=gv[p][0][j]*uv[o][0][j]+gv[p][1][j]*uv[o][1][j]+gv[p][2][j]*uv[o][2][j];
        for(int b=0;b<NB;b++){int l=bl[b];double A=0,O=0;const double*y=Yr[b],*yt=Yt[b],*yp=Yp[b];for(int j=0;j<nq;j++){A+=u[0][j]*y[j];O+=u[1][j]*yt[j]+u[2][j]*yp[j];}GI[p][a][b][s]=k4[b]*mi_[s][l+2]*(O-(l+1)*A);GJ[p][a][b][s]=k4[b]*ml[s][l]*(O+l*A);}
        if(NCT==2)for(int j=0;j<nq;j+=8){v8 g[3]={LD(gv[p][0]+j),LD(gv[p][1]+j),LD(gv[p][2]+j)},ge=g[0]*XE[j/8][0]+g[1]*XE[j/8][1]+g[2]*XE[j/8][2];for(int b=0;b<NB;b++){double l=bl[b];v8*D=XD[j/8][b],be_=-XB[j/8][b]*ge,al=-(g[0]*D[0]+g[1]*D[1]+g[2]*D[2])-l*be_;for(int o=0;o<8;o++){double*f=Gp[p][z][b]+ts[j+o];f[0]+=al[o]*tw[0][j+o]+be_[o]*tg[0][j+o];f[1]+=al[o]*tw[1][j+o]+be_[o]*tg[1][j+o];f[2]+=al[o]*tw[2][j+o]+be_[o]*tg[2][j+o];}}}}}}
  eP-=.5*G*M*M/Rend;if(only)return;
  for(int p=0;p<3;p++)for(int a=1;a<=NCT;a++)for(int b=0;b<NB;b++){int l=bl[b];double y=0,t=0;for(int s=NSH-1;s>=0;s--){y+=GI[p][a][b][s];Ps[p][a][b][s]=rl[s][l]*(y-k4[b]*t);t+=ri[s][l+1]*Gp[p][a][b][s];}y=0;t=0;for(int s=0;s<NSH;s++){t+=rl[s][l]*Gp[p][a][b][s];Ps[p][a][b][s]+=ri[s][l+1]*(y-k4[b]*t);y+=GJ[p][a][b][s];if(!p&&!b)Ps[p][a][b][s]-=G*M/Rend*sqrt(4*M_PI);}}
  for(int q=1;q<3;q++)for(int a=1;a<=NCT;a++)for(int b=0;b<NB;b++)for(int s=0;s<NSH;s++)Pt[q][a][b][s]=Ps[0][a][b][s]+Ps[q][a][b][s];}
static void own(void){own_(0);}
/* slope of the energy with the first middle's place, bits held (the second's follows, for the energy knows no absolute place) */
static double Gc[3]={0};
/* the push's potential of halo q at a bit */
static double dep(int q,int i){if(!no[q])return 0;double o=0,r2[3],E[3][3];for(int a=1;a<=NCT;a++){r2[a]=0;for(int d=0;d<3;d++){E[a][d]=x[i][d]-c[a][d];r2[a]+=E[a][d]*E[a][d];}}
  for(int a=1;a<=NCT;a++){double p=1,w[3],g[3],iz,pw=1;if(NCT==2){double A=r2[a]+HP*HP,B=r2[3-a]+HP*HP;A*=A;B*=B;p=B/(A+B);}int s=place(r2[a],w,g,&iz);if(s<0)return 0;v8 e[3],R[NB];for(int d=0;d<3;d++)e[d]=E[a][d];solid(e,R,0);for(int l=0;l<=LM;l++){for(int b=l*l;b<(l+1)*(l+1);b++){const double*f=Ps[q][a][b]+s;o+=p*pw*R[b][0]*(w[0]*f[0]+w[1]*f[1]+w[2]*f[2]);}pw*=iz;}}return o;}
static double EPS=2e-5;static void fastf(void){double q_[3];const double e_=EPS;if(NCT==2)for(int d=0;d<3;d++){double z=c[1][d];c[1][d]=z+e_;own_(1);q_[d]=eP+eF[1]+eF[2];c[1][d]=z;}own();if(NCT==2)for(int d=0;d<3;d++)Gc[d]=(q_[d]-eP-eF[1]-eF[2])/e_;for(int i=0;i<N;i++)as_[i][0]=as_[i][1]=as_[i][2]=0;static double pot[3][NM+8];double S[3]={0};
  for(int a=1;a<=NCT;a++)for(int j=0;j<ncb;j+=8){v8 e[3]={LD(be[a][0]+j),LD(be[a][1]+j),LD(be[a][2]+j)},R[NB],D[NB][3],pw=1,iz=LD(bz[a]+j),A[3]={0},rad=0,po=0;solid(e,R,D);
    for(int l=0;l<=LM;l++){v8 x0=0,B[3]={0},p0=0;for(int b=l*l;b<(l+1)*(l+1);b++){v8 Q=0,Q1=0;for(int o=0;o<8&&j+o<ncb;o++){int g=j+o,s=bs[a][g];if(s<0)continue;const double*f=Pt[k[cb[g]]][a][b]+s;Q[o]=bw[a][0][g]*f[0]+bw[a][1][g]*f[1]+bw[a][2][g]*f[2];Q1[o]=bg[a][0][g]*f[0]+bg[a][1][g]*f[1]+bg[a][2][g]*f[2];}
        for(int d=0;d<3;d++)B[d]+=Q*D[b][d];p0+=R[b]*Q;x0+=R[b]*(Q1-(double)l*Q);}for(int d=0;d<3;d++)A[d]+=pw*B[d];rad+=pw*x0;po+=pw*p0;pw*=iz;}
    for(int o=0;o<8&&j+o<ncb;o++){int g=j+o,i=cb[g];pot[a][g]=po[o];for(int d=0;d<3;d++)as_[i][d]-=bp[a][g]*(A[d][o]+rad[o]*e[d][o]*iz[o]*iz[o]);}}
  double Mc=0;for(int j=0;j<ncb;j++)Mc+=m[cb[j]];
  for(int j=0;j<ncb;j++){int i=cb[j];if(bs[1][j]<0){double r2=0;for(int d=0;d<3;d++)r2+=be[1][d][j]*be[1][d][j];double y=G*Mc/(r2*sqrt(r2));for(int d=0;d<3;d++)as_[i][d]=-y*be[1][d][j];}
    else if(NCT==2){double r1=HP*HP,r2=HP*HP;for(int d=0;d<3;d++){r1+=be[1][d][j]*be[1][d][j];r2+=be[2][d][j]*be[2][d][j];}double f=4*bp[1][j]*bp[2][j]*(pot[1][j]-pot[2][j]);for(int d=0;d<3;d++)as_[i][d]+=f*(be[1][d][j]/r1-be[2][d][j]/r2);}
    for(int d=0;d<3;d++)S[d]+=m[i]*as_[i][d];}
  /* the slope with the middles' places is the force on the cores; the whole force vanishes */
  for(int a=1;a<=NCT;a++)for(int d=0;d<3;d++)as_[anc[a]][d]-=(NCT==1?S[d]:a==1?Gc[d]:S[d]-Gc[d])/m[anc[a]];}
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
static long undone=0,joins;
static double goes(int i,int q,double*y){static SH P_s[3][3];const double F[4]={eP,eF[1],eF[2],stiff};const int l=k[i];double z=m[i]*dcs(l,q,m[i]);memcpy(P_s,Ps,sizeof(Ps));k[i]=q;lists();own_(1);*y=eF[1]+eF[2]-F[1]-F[2];z-=*y;
  if(z>0){own();MN_[l]-=m[i];MN_[q]+=m[i];joins++;return z;}k[i]=l;lists();memcpy(Ps,P_s,sizeof(Ps));eP=F[0];eF[1]=F[1];eF[2]=F[2];stiff=F[3];undone++;return 0;}
static long pairs=0;static int chg[NM],nch=0;static double paid=0,owed=0,lent=0;static int COLL=1;
/* OWH5: only the motion of the two bits against each other pays. gain: motion lost in this round, on its way to becoming warmth */
static int MOTION=0;static long poor=0,fell=0;static double gain[NM],owmax=0;
static void touch(double h){if(NOTOUCH)return;static double uw[NM];if(SIZE){masses();memcpy(uw,u,sizeof(double)*N);}mk(&Q,3,12);if(Q.n<2)return;nch=0;paid=0;static double u0_[NM];if(MOTION){memset(gain,0,sizeof(double)*N);memcpy(u0_,u,sizeof(double)*N);}const double F0=eF[1]+eF[2];double mm=0;int ch=0;
  for(int e=0;e<Q.nd;e++){ND*d=Q.d+e;int n=d->n;if(n<4)continue;int*ix=Q.ix+d->a;double lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30};for(int j=0;j<n;j++)for(int q=0;q<3;q++){double z=x[ix[j]][q];if(z<lo[q])lo[q]=z;if(z>hi[q])hi[q]=z;}
    double f=(n-2.)/n,iv=f*f*f/((hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])),w=.5*n*(n-1)*(1+CAL/n)*X.k*m[ix[0]]*h*iv;long J=(long)w;if(U01()<w-J)J++;if(J>40*n)J=40*n;
    while(J-->0){int a=(int)(U01()*n),b=(int)(U01()*(n-1));if(b>=a)b++;int i=ix[a],j=ix[b];if(t[i]!=1||t[j]!=1)continue;double w2=0,dv[3];for(int q=0;q<3;q++){dv[q]=v[i][q]-v[j][q];w2+=dv[q]*dv[q];}pairs++;
      double need=0;if(SIZE&&w2>=X.wb*X.wb){need=lone_(k[i],m[i])+lone_(k[j],m[j]);if(.25*w2<need-dep(k[i],i)-dep(k[j],j)){held++;need=-1;}}if(w2>=X.wb*X.wb&&need>=0){double a=dep(k[i],i),o=dep(k[j],j);if(SIZE){double le=need-a-o;if(le<0)le=0;double f=1-sqrt(1-4*le/w2);for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}MN_[k[i]]-=m[i];MN_[k[j]]-=m[j];if(need<a+o){u[i]+=.5*(a+o-need);u[j]+=.5*(a+o-need);}}else{u[i]+=a;u[j]+=o;}paid-=m[i]*a+m[j]*o;chg[nch++]=i;chg[nch++]=j;t[i]=t[j]=2;brk++;ch=1;if(SIZE){lists();own();}continue;}
      int ot=k[i]!=k[j];if(ot&&!(moves(i)&&moves(j))){rests++;continue;}
      if(MOTION){double Y=-1,Em=.25*w2,L=Em*X.q*(2-X.q);int S=i,P=j,go=0;if(ot){cross++;double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);S=Yi>Yj?i:j;P=S==i?j:i;Y=S==i?Yi:Yj;go=!NOJOIN&&Y>=0&&Em>=Y;if(!go)poor++;}
        if(go&&Y>L)L=Y;double f=Em>0?1-sqrt(1-L/Em):0;for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}soft++;double E=L-(go?Y:0);if(E<0)E=0;gain[i]+=.5*E;gain[j]+=.5*E;if(go){paid+=m[S]*Y;chg[nch++]=S;k[S]=k[P];joins++;ch=1;}continue;}
      for(int q=0;q<3;q++){v[i][q]-=.5*X.q*dv[q];v[j][q]+=.5*X.q*dv[q];}double E=.25*X.q*(2-X.q)*w2;soft++;warmth+=m[i]*E;
      if(!ot){u[i]+=.5*E;u[j]+=.5*E;continue;}cross++;
      double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);if(SIZE){u[i]+=.5*E;u[j]+=.5*E;double gi=dcs(k[i],k[j],m[i])-Yi,gj=dcs(k[j],k[i],m[j])-Yj,g=gi>gj?gi:gj,b=gi>gj?gj:gi;int S=gi>gj?i:j,P=S==i?j:i;if(b<0&&.25*w2>=-b)back++;if(!NOJOIN&&g>0){double y,z=goes(S,k[P],&y);if(z>0){u[S]+=.5*z/m[S];u[P]+=.5*z/m[P];paid+=y;chg[nch++]=S;ch=1;}}continue;}int S=Yi>Yj?i:j,P=S==i?j:i;double Y=S==i?Yi:Yj;u[S]+=E;
      if(!NOJOIN&&Y>=0&&u[S]+u[P]>=Y){if(u[S]>=Y)u[S]-=Y;else{u[P]-=Y-u[S];u[S]=0;}warmth-=m[S]*Y;paid+=m[S]*Y;chg[nch++]=S;k[S]=k[P];joins++;ch=1;}}
    if(!NOJOIN&&!MOTION){int z[3]={0};for(int j=0;j<n;j++)if(t[ix[j]]==1)z[k[ix[j]]]++;int g=z[1]>=z[2]?1:2,l=3-g;if(z[l]&&z[g]>z[l])for(int j=0;j<n;j++){int i=ix[j];if(t[i]!=1||k[i]!=l||moves(i))continue;double Y=dep(g,i)-dep(l,i);if(SIZE){double w=0;for(int d=0;d<3;d++){double e=v[i][d]-V[g][d];w+=e*e;}double z_=dcs(l,g,m[i])-Y;if(w<LINE*LINE&&z_>0){double y,z=goes(i,g,&y);if(z>0){u[i]+=z/m[i];paid+=y;chg[nch++]=i;ch=1;}}continue;}if(Y>=0&&u[i]>=Y){u[i]-=Y;warmth-=m[i]*Y;paid+=m[i]*Y;chg[nch++]=i;k[i]=g;joins++;ch=1;}}}}
  if(MOTION){double o=owed,W=0;if(ch){lists();own();o+=eF[1]+eF[2]-F0-paid;}for(int i=0;i<N;i++)W+=m[i]*gain[i];double f=0;if(o>0&&W>0){f=o<W?o/W:1;o-=f*W;}if(o<0&&nch){for(int g=0;g<nch;g++)u[chg[g]]-=o/nch/m[chg[g]];o=0;}for(int i=0;i<N;i++)u[i]+=(1-f)*gain[i];owed=o;if(fabs(o)>owmax)owmax=fabs(o);for(int i=0;i<N;i++)if(u[i]<u0_[i])fell++;return;}
  if(ch){lists();own();double F1=eF[1]+eF[2];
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
int main(int ac,char**av){double seed=1,rp=0,tend=6.5,h=5e-4,kc=500,wb=900,q=.15,one=0,nc=4000,ns=4000,uf=.5,tr=0,test=0,ah=0,resp=2,tq=0,FS=0;
  for(int i=1;i<ac;i++){char*s=av[i],*e=strchr(s,'=');if(!e){printf("unknown %s\n",s);return 3;}double z=atof(e+1);*e=0;
#define P_(n,w) else if(!strcmp(s,n))w=z;
    if(0);P_("mb",MB)P_("a0",A0)P_("rp",rp)P_("seed",seed)P_("tend",tend)P_("h",h)P_("k",kc)P_("wb",wb)P_("q",q)P_("one",one)P_("nc",nc)P_("ns",ns)P_("uf",uf)P_("tr",tr)P_("test",test)P_("nojoin",NOJOIN)P_("notouch",NOTOUCH)P_("rest",REST)P_("ah",ah)P_("resp",resp)P_("es",ES)P_("hc",HC)P_("th",TH)P_("lf",LF)P_("cal",CAL)P_("coll",COLL)P_("core",CORE)P_("eta",ETA)P_("free",FREE)P_("motion",MOTION)P_("hmin",HMIN)P_("rs",RS)P_("lb",LB)P_("calm0",tq)P_("f",FS)P_("size",SIZE)P_("eps",EPS)P_("alpha",ALPHA)P_("vf",VF)P_("joint",JOINT)P_("prof",PROF)else{printf("unknown %s\n",s);return 3;}}
  A0RAW=A0;A0*=3.15576e16*3.15576e16/3.08568e19;setup();X.k=kc*CM*200*KMS;X.wb=wb*KMS;X.q=q;X.G=G;X.a0=A0;X.e2=EP2;X.bg=0;X.D0=D0;X.sl=SL;LINE=REST*pow(G*MB*A0,.25);X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int i=0;i<20;i++)U01();
  if(test==2){NCT=one?1:2;double off=one?0:rp*20;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);if(!one){int n1=N;galaxy(MB*.6,8/(1+sqrt(2.)),(int)nc,200,0,2);for(int i=n1;i<N;i++){x[i][0]+=off;x[i][1]-=.3*off;}c[2][0]=off;c[2][1]=-.3*off;for(int i=0;i<N;i++)if(t[i]==1&&U01()<.3)k[i]=3-k[i];}
    lists();for(int i=0;i<N;i++)if(t[i]==1){x[i][0]*=1.1;x[i][1]+=.002*x[i][0]*x[i][0];x[i][2]*=.8;}middles();fastf();double worst=0,wy=0,Sx[3]={0};for(int i=0;i<N;i++)for(int d=0;d<3;d++)Sx[d]+=m[i]*as_[i][d];
    for(int g=0;g<12;g++){int i=cb[(int)(U01()*ncb)];double a[3],b[3],nn=0,dd=0;fastf();memcpy(a,as_[i],24);double y1=dep(1,i),y2=dep(2,i),e=1e-3*sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]);
      for(int d=0;d<3;d++){double z=x[i][d];x[i][d]=z+e;own();double p=eP+eF[1]+eF[2];x[i][d]=z-e;own();double o=eP+eF[1]+eF[2];x[i][d]=z;b[d]=-(p-o)/(2*e*m[i]);dd+=(a[d]-b[d])*(a[d]-b[d]);nn+=b[d]*b[d];}double q=sqrt(dd/nn);if(q>worst)worst=q;
      double M=m[i],w1,w2;m[i]=M*1.001;own();w1=eF[k[i]];m[i]=M*.999;own();w2=eF[k[i]];m[i]=M;double yy=(w1-w2)/(.002*M),yo=k[i]==1?y1:y2,qy=fabs(yy/yo-1);if(qy>wy)wy=qy;printf("  r %.1f force/slope off by %.1e, push's potential by %.1e\n",e*1e3,q,qy);}
    fastf();books((double[4]){0});printf("SLOPE worst %.2e, potential %.1e, whole force %.1e of one bit's\n",worst,wy,(fabs(Sx[0])+fabs(Sx[1])+fabs(Sx[2]))/m[cb[50]]/fabs(as_[cb[50]][0]));return 0;}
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
  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;
  lists();middles();slowf();fastf();static int st[NM];int nst=0;double sc[3]={0},o[4],E0=0,emax=0;
  double rm[11],sp[11]={0};for(int g=0;g<10;g++)rm[g]=2*pow(RL/4,g/9.);rm[10]=RL;int cnt=0;double tt=-tq,nb=0,P0[3]={0};long step=0;books(o);E0=o[0]+o[1]+o[2]+o[3];double bind=fabs(o[1]+o[2]);double wo[11]={0},mnr=0,far=0,farm=0;for(int i=0;i<N;i++)for(int d=0;d<3;d++)P0[d]+=m[i]*v[i][d];
  int sub=(int)resp;long nstep=0;double owedt=0;double H=h*sub;
  while(tt<tend){for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];
    /* the inner step follows the stiffest place of the push: where a halo's own pull comes near a0 the push is a wall */
    double left=H;while(left>1e-9*H){double hs=ETA/sqrt(stiff+1e-9);if(hs>h)hs=h;if(hs<HMIN)hs=HMIN;int n=(int)ceil(left/hs-1e-9);hs=left/n;left=n>1?left-hs:0;nstep++;
      for(int i=0;i<N;i++){for(int d=0;d<3;d++){v[i][d]+=.5*hs*as_[i][d];x[i][d]+=hs*v[i][d];}}
      middles();owedt+=hs;fastf();for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*hs*as_[i][d];if(owedt>=1.99*h||!left){int j0=joins+brk;touch(owedt);owedt=0;if(FREE)even();if(joins+brk!=j0)fastf();}}
    middles();slowf();for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];tt+=H;step++;
    int late=tt>tend-1&&step%8==0,show=tr>0&&tt>=nb;if(late||show){nst=0;for(int i=0;i<N;i++)if(t[i]==0)st[nst++]=i;int big=no[1]>=no[2]?1:2;if(!cnt&&!(tt>nb&&nb>0&&0))for(int d=0;d<3;d++)sc[d]=c[1][d];mid(st,nst,sc,0,1,4);double ms[11]={0},ma[11]={0},mi[2]={0},mn[11]={0};int sm=3-big;
      for(int i=0;i<N;i++){double r2=0;for(int d=0;d<3;d++){double e=x[i][d]-sc[d];r2+=e*e;}for(int g=0;g<11;g++)if(r2<rm[g]*rm[g]){ma[g]+=m[i];if(t[i]==0)ms[g]+=m[i];else if(k[i]==sm)mn[g]+=m[i];}if(t[i]==1&&r2<RL*RL)mi[k[i]==sm]+=m[i];}
      double mis[11];for(int g=0;g<11;g++){double R2=rm[g]*rm[g];mis[g]=log10(G*ma[g]/R2/(A0*lawy(G*ms[g]/R2/A0)));}if(late){cnt++;for(int g=0;g<11;g++)sp[g]+=mis[g];mnr+=mi[1]/MB;for(int g=0;g<11;g++)wo[g]+=log10((ma[g]-mn[g])/ma[g]);if(!one){double w=0;for(int d=0;d<3;d++)w+=(c[1][d]-c[2][d])*(c[1][d]-c[2][d]);w=sqrt(w);far+=w;if(w>farm)farm=w;}}
      if(show){books(o);double E=o[0]+o[1]+o[2]+o[3],p=0,Mt=0,dd=0;for(int i=0;i<N;i++)Mt+=m[i];for(int d=0;d<3;d++){double z=0;for(int i=0;i<N;i++)z+=m[i]*v[i][d];p+=fabs(z-P0[d])/Mt;double e=c[1][d]-c[2][d];dd+=e*e;}if(fabs(E-E0)>emax)emax=fabs(E-E0);
        printf("t %.2f apart %.1f marks %d %d energy strays %.4f of binding, momentum %.3f km/s; motion %.3e pull %.3e field %.3e warmth %.3e; cross %ld joins %ld broke %ld steps %ld | miss",tt,sqrt(dd),no[1],no[2],(E-E0)/bind,p/KMS,o[0],o[1],o[2],o[3],cross,joins,brk,nstep);for(int g=0;g<11;g++)printf(" %+.3f",mis[g]);printf("\n");fflush(stdout);nb+=tr;}}}
  int ok=1,iw=0;double w=0;for(int g=0;g<11;g++){sp[g]/=cnt;if(g<10&&!(fabs(sp[g])<=.1))ok=0;if(g<10&&fabs(sp[g])>fabs(w)){w=sp[g];iw=g;}}
  books(o);printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f edge=%.4f steps=%ld minor=%.4f far=%.2f farmost=%.2f lent=%.4f owed=%.4f owmax=%.4f poor=%ld fell=%ld joins=%ld cross=%ld soft=%ld brk=%ld undone=%ld back=%ld held=%ld fells=%.5f stray=%.4f lm=",RL,ok,w,rm[iw],sp[10],nstep,mnr/cnt,far/cnt,farm,lent/bind,owed/bind,owmax/bind,poor,fell,joins,cross,soft,brk,undone,back,held,fells/bind,(o[0]+o[1]+o[2]+o[3]-E0)/bind);for(int g=0;g<11;g++)printf("%s%.4f",g?",":"",sp[g]);printf(" others=");for(int g=0;g<11;g++)printf("%s%.4f",g?",":"",-wo[g]/cnt);printf("\n");return 0;}
