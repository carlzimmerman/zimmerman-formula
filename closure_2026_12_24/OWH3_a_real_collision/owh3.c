/* OWH3 (FROZEN_CRITERIA.md): two galaxies with calm halos at rest fall together on an orbit, three dimensions, OWH2's rules 1 to 4 and 6. Units kpc, Gyr, Msun.
   Bits: t 0 ordinary, 1 calm, 2 broken. The calm charge of halo k is laid on shells about its own middle, in spherical harmonics up to LM. Its pull d on itself and
   the energy of its push, the sum of a0^2/(4 pi G) U(|d|/a0) over space, are both functions of those numbers, and its bits feel the exact slope of the two. Every other pull goes through a tree.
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
static void slowf(void){for(int q=0;q<3;q++)mk(T+q,q,LF);for(int i=0;i<N;i++){ae[i][0]=ae[i][1]=ae[i][2]=0;for(int q=0;q<3;q++)if(!(t[i]==1&&q==k[i]))pull(T+q,x[i],ae[i],0);}}
/* ---- round part of each halo */
static int ord[3][NM],no[3];
static void lists(void){no[1]=no[2]=0;for(int i=0;i<N;i++)if(t[i]==1)ord[k[i]][no[k[i]]++]=i;}
static double mid(const int*ix,int n,double*C,double*W,double h2,int it){double w=0;for(int g=0;g<it;g++){double s[3]={0},z[3]={0};w=0;for(int j=0;j<n;j++){int i=ix[j];double r2=h2;for(int d=0;d<3;d++){double e=x[i][d]-C[d];r2+=e*e;}double q=m[i]/r2;w+=q;for(int d=0;d<3;d++){s[d]+=q*x[i][d];z[d]+=q*v[i][d];}}for(int d=0;d<3;d++){C[d]=s[d]/w;if(W)W[d]=z[d]/w;}}return w;}
static void inv3(double A[3][3],const double*b,double*o){double d=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
  o[0]=(b[0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(b[1]*A[2][2]-A[1][2]*b[2])+A[0][2]*(b[1]*A[2][1]-A[1][1]*b[2]))/d;
  o[1]=(A[0][0]*(b[1]*A[2][2]-A[1][2]*b[2])-b[0]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*b[2]-b[1]*A[2][0]))/d;
  o[2]=(A[0][0]*(A[1][1]*b[2]-b[1]*A[2][1])-A[0][1]*(A[1][0]*b[2]-b[1]*A[2][0])+b[0]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))/d;}
static double AA[3][3][3];
static void middle(int q){int n=no[q],*o=ord[q];double h2=HC*HC,W[3]={0},w=0;for(int g=0;g<8;g++){double b[3]={0},A[3][3]={{0}},z[3];int last=g==7;for(int j=0;j<n;j++){int i=o[j];double e[3],r2=h2;for(int d=0;d<3;d++){e[d]=x[i][d]-c[q][d];r2+=e[d]*e[d];}double y=m[i]/r2,f=2*y/r2;for(int d=0;d<3;d++){b[d]+=y*e[d];A[d][d]+=y;for(int l=0;l<3;l++)A[d][l]-=f*e[d]*e[l];}}
    inv3(A,b,z);double s=0;for(int d=0;d<3;d++)s+=z[d]*z[d];double L=sqrt(s),cut=L>2*HC?2*HC/L:1;memcpy(AA[q],A,sizeof(A));for(int d=0;d<3;d++)c[q][d]+=cut*z[d];if(L<1e-7)break;}
  for(int j=0;j<n;j++){int i=o[j];double r2=h2;for(int d=0;d<3;d++){double e=x[i][d]-c[q][d];r2+=e*e;}double y=m[i]/r2;w+=y;for(int d=0;d<3;d++)W[d]+=y*v[i][d];}for(int d=0;d<3;d++)V[q][d]=W[d]/w;}
/* ---- a halo's own part. A[s][b]: charge on shell s times harmonic b; I, J the moments inside and outside the space between shells s and s+1 */
#define LMX 8
#define NB ((LMX+1)*(LMX+1))
#define NSH 80
#define NQ 512
static int LM=4,nb_=25,nq=0,ns_=37;static double RS=1,LB=.2,rs[NSH],rl[NSH][LMX+2],ri[NSH][LMX+3],rm_[NSH],vm[NSH],ml[NSH][LMX+3],mi_[NSH][LMX+3],NL[LMX+1][LMX+1];
static double Yr[NB][NQ],Yt[NB][NQ],Yp[NB][NQ],wq[NQ];static int bl[NB];static double psi[3][NB][NSH],psF[3][NB][NSH],eP[3],eF[3];
/* solid harmonics r^l Y and their slopes at a point */
static inline void solid(const double*z,double*R,double(*D)[3]){double P[LMX+2][LMX+3],c[LMX+2],e[LMX+2],r2=z[0]*z[0]+z[1]*z[1]+z[2]*z[2];memset(P,0,sizeof(P));c[0]=1;e[0]=0;for(int a=1;a<=LM;a++){c[a]=c[a-1]*z[0]-e[a-1]*z[1];e[a]=c[a-1]*z[1]+e[a-1]*z[0];}
  double q=1;for(int a=0;a<=LM;a++){P[a][a]=q;q*=2*a+1;if(a<LM)P[a+1][a]=(2*a+1)*z[2]*P[a][a];for(int l=a+2;l<=LM;l++)P[l][a]=((2*l-1)*z[2]*P[l-1][a]-(l+a-1)*r2*P[l-2][a])/(l-a);}
  for(int l=0;l<=LM;l++)for(int a=0;a<=l;a++){double n=NL[l][a],p=P[l][a],g=l&&a+1<=l-1?P[l-1][a+1]:0,h=l&&a<=l-1?(l+a)*P[l-1][a]:0;int b=l*l+(a?2*a-1:0);
    R[b]=n*p*c[a];if(D){D[b][0]=n*(-z[0]*g*c[a]+(a?p*a*c[a-1]:0));D[b][1]=n*(-z[1]*g*c[a]-(a?p*a*e[a-1]:0));D[b][2]=n*h*c[a];}
    if(a){R[b+1]=n*p*e[a];if(D){D[b+1][0]=n*(-z[0]*g*e[a]+p*a*e[a-1]);D[b+1][1]=n*(-z[1]*g*e[a]+p*a*c[a-1]);D[b+1][2]=n*h*e[a];}}}}
static void setup(void){nb_=(LM+1)*(LM+1);for(int l=0;l<=LM;l++)for(int a=0;a<=l;a++){double f=1;for(int i=l-a+1;i<=l+a;i++)f*=i;NL[l][a]=sqrt((2*l+1)/(4*M_PI)/f*(a?2:1));for(int g=0;g<2*l+1;g++)bl[l*l+g]=l;}
  int nt=LM+4,np=2*LM+6;nq=0;for(int i=0;i<nt;i++){double z=cos(M_PI*(i+.75)/(nt+.5)),d=1;for(int g=0;g<50;g++){double p0=1,p1=z;for(int l=2;l<=nt;l++){double p2=((2*l-1)*z*p1-(l-1)*p0)/l;p0=p1;p1=p2;}d=nt*(z*p1-p0)/(z*z-1);z-=p1/d;}double w=2/((1-z*z)*d*d),sn=sqrt(1-z*z);
    for(int j=0;j<np;j++){double f=2*M_PI*(j+.5*(i&1))/np,q[3]={sn*cos(f),sn*sin(f),z},R[NB],D[NB][3];solid(q,R,D);for(int b=0;b<nb_;b++){Yr[b][nq]=R[b];Yt[b][nq]=D[b][0]*z*cos(f)+D[b][1]*z*sin(f)-D[b][2]*sn;Yp[b][nq]=-D[b][0]*sin(f)+D[b][1]*cos(f);}wq[nq++]=w*2*M_PI/np;}}
  for(int s=0;s<ns_;s++)rs[s]=RS*exp(LB*(s-1));for(int s=0;s<ns_;s++){for(int l=0;l<=LM+1;l++)rl[s][l]=pow(rs[s],l);for(int l=0;l<=LM+2;l++)ri[s][l]=pow(rs[s],-l);rm_[s]=rs[s]*exp(.5*LB);double a=rs[s],b=a*exp(LB);vm[s]=(b*b*b-a*a*a)/3;for(int l=0;l<=LM+2;l++){ml[s][l]=pow(rm_[s],l-1);mi_[s][l]=pow(rm_[s],-l);}}}
static inline int place(double r2,double*w,double*g,double*q){double z=sqrt(r2+RS*RS),a=log(z/RS)/LB+1;int s=(int)(a+.5);if(s>ns_-2)return -1;double d=a-s;w[0]=.5*(.5-d)*(.5-d);w[1]=.75-d*d;w[2]=.5*(.5+d)*(.5+d);g[0]=d-.5;g[1]=-2*d;g[2]=d+.5;*q=z;return s-1;}
static double Ueng(double D){double E=xE(D,D0,SL);if(E<=0)return 0;double E0=D0/(1-D0),w=.5*SL*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}
static void own(int q,int want){static double A[NB][NSH],I[NB][NSH],J[NB][NSH],GI[NB][NSH],GJ[NB][NSH];int n=no[q];memset(A,0,sizeof(A));
  for(int j=0;j<n;j++){int i=ord[q][j];double e[3],w[3],g[3],z,R[NB],pw=1;for(int d=0;d<3;d++)e[d]=x[i][d]-c[q][d];int s=place(e[0]*e[0]+e[1]*e[1]+e[2]*e[2],w,g,&z);if(s<0)continue;solid(e,R,0);double iz=1/z;for(int l=0;l<=LM;l++){for(int b=l*l;b<(l+1)*(l+1);b++){double y=m[i]*R[b]*pw;A[b][s]+=w[0]*y;A[b][s+1]+=w[1]*y;A[b][s+2]+=w[2]*y;}pw*=iz;}}
  for(int b=0;b<nb_;b++){int l=bl[b];double y=0;for(int s=0;s<ns_;s++){y+=A[b][s]*rl[s][l];I[b][s]=y;}y=0;for(int s=ns_-1;s>=0;s--){J[b][s]=y;y+=A[b][s]*ri[s][l+1];}}
  double F=0;for(int s=0;s<ns_;s++){double dr[NQ]={0},dt[NQ]={0},dp[NQ]={0},ga[NQ];for(int b=0;b<nb_;b++){int l=bl[b];double k4=G*4*M_PI/(2*l+1),a=k4*mi_[s][l+2]*I[b][s],o=k4*ml[s][l]*J[b][s],u1=l*o-(l+1)*a,u2=a+o;const double*y=Yr[b],*yt=Yt[b],*yp=Yp[b];for(int j=0;j<nq;j++){dr[j]+=u1*y[j];dt[j]+=u2*yt[j];dp[j]+=u2*yp[j];}}
    double top=0;for(int j=0;j<nq;j++){double d=sqrt(dr[j]*dr[j]+dt[j]*dt[j]+dp[j]*dp[j])+1e-30;if(d>top)top=d;ga[j]=d;}
    if(top<=A0*D0){for(int b=0;b<nb_;b++)GI[b][s]=GJ[b][s]=0;continue;}
    for(int j=0;j<nq;j++){double d=ga[j];if(want)F+=vm[s]*wq[j]*A0*A0/(4*M_PI*G)*Ueng(d/A0);double g=vm[s]*wq[j]*A0*xE(d/A0,D0,SL)/(4*M_PI*G*d);dr[j]*=g;dt[j]*=g;dp[j]*=g;}
    for(int b=0;b<nb_;b++){int l=bl[b];double a=0,o=0;const double*y=Yr[b],*yt=Yt[b],*yp=Yp[b];for(int j=0;j<nq;j++){a+=dr[j]*y[j];o+=dt[j]*yt[j]+dp[j]*yp[j];}double k4=G*4*M_PI/(2*l+1);GI[b][s]=k4*mi_[s][l+2]*(o-(l+1)*a);GJ[b][s]=k4*ml[s][l]*(o+l*a);}}
  double P=0;for(int b=0;b<nb_;b++){int l=bl[b];double k4=G*4*M_PI/(2*l+1),y=0;for(int s=ns_-1;s>=0;s--){y+=GI[b][s];psF[q][b][s]=rl[s][l]*y;}y=0;for(int s=0;s<ns_;s++){psF[q][b][s]+=ri[s][l+1]*y;y+=GJ[b][s];double f=-k4*(ri[s][l+1]*I[b][s]+rl[s][l]*J[b][s]);P+=.5*A[b][s]*f;psi[q][b][s]=psF[q][b][s]+f;}}
  eP[q]=P;eF[q]=F;}
/* the push's potential of halo q at a bit */
static double dep(int q,int i){if(!no[q])return 0;double e[3],w[3],g[3],z,R[NB],o=0,pw=1;for(int d=0;d<3;d++)e[d]=x[i][d]-c[q][d];int s=place(e[0]*e[0]+e[1]*e[1]+e[2]*e[2],w,g,&z);if(s<0)return 0;solid(e,R,0);for(int l=0;l<=LM;l++){for(int b=l*l;b<(l+1)*(l+1);b++){const double*f=psF[q][b]+s;o+=pw*R[b]*(w[0]*f[0]+w[1]*f[1]+w[2]*f[2]);}pw/=z;}return o;}
static void fastf(void){for(int q=1;q<3;q++){int n=no[q];if(!n)continue;middle(q);own(q,0);double S[3]={0},L[3];
    for(int j=0;j<n;j++){int i=ord[q][j];double e[3],w[3],g[3],z,R[NB],D[NB][3],a[3]={0},rad=0,pw=1;for(int d=0;d<3;d++)e[d]=x[i][d]-c[q][d];double r2=e[0]*e[0]+e[1]*e[1]+e[2]*e[2];int s=place(r2,w,g,&z);
      if(s<0){double M=n*m[i],y=G*M/(r2*sqrt(r2));for(int d=0;d<3;d++)as_[i][d]=-y*e[d];}
      else{solid(e,R,D);for(int l=0;l<=LM;l++){double x0=0;for(int b=l*l;b<(l+1)*(l+1);b++){const double*f=psi[q][b]+s;double Q=w[0]*f[0]+w[1]*f[1]+w[2]*f[2],Q1=(g[0]*f[0]+g[1]*f[1]+g[2]*f[2])/LB;for(int d=0;d<3;d++)a[d]+=pw*Q*D[b][d];x0+=R[b]*(Q1-l*Q);}rad+=pw*x0;pw/=z;}
        for(int d=0;d<3;d++)as_[i][d]=-(a[d]+rad*e[d]/(z*z));}
      for(int d=0;d<3;d++)S[d]+=m[i]*as_[i][d];}
    inv3(AA[q],S,L);double h2=HC*HC;for(int j=0;j<n;j++){int i=ord[q][j];double e[3],r2=h2,a=0;for(int d=0;d<3;d++){e[d]=x[i][d]-c[q][d];r2+=e[d]*e[d];a+=e[d]*L[d];}for(int d=0;d<3;d++)as_[i][d]-=L[d]/r2-2*e[d]*a/(r2*r2);}}}
static void middles(void){for(int q=1;q<3;q++)if(no[q])middle(q);}
static double itp(const double*r,const double*y,int n,double z){if(z<=r[0])return y[0];if(z>=r[n-1])return y[n-1];int a=0,b=n-1;while(b-a>1){int s=(a+b)/2;if(r[s]<=z)a=s;else b=s;}return y[a]+(y[b]-y[a])*(z-r[a])/(r[b]-r[a]+1e-30);}
/* ---- touches between near neighbours */
static int moves(int i){double w=0;for(int d=0;d<3;d++){double e=v[i][d]-V[k[i]][d];w+=e*e;}return w>=LINE*LINE;}
static long pairs=0;static void touch(double h){if(NOTOUCH)return;mk(&Q,3,12);if(Q.n<2)return;double mm=0;int ch=0;
  for(int e=0;e<Q.nd;e++){ND*d=Q.d+e;int n=d->n;if(n<4)continue;int*ix=Q.ix+d->a;double lo[3]={1e30,1e30,1e30},hi[3]={-1e30,-1e30,-1e30};for(int j=0;j<n;j++)for(int q=0;q<3;q++){double z=x[ix[j]][q];if(z<lo[q])lo[q]=z;if(z>hi[q])hi[q]=z;}
    double f=(n-2.)/n,iv=f*f*f/((hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])),w=.5*n*(n-1)*(1+CAL/n)*X.k*m[ix[0]]*h*iv;long J=(long)w;if(U01()<w-J)J++;if(J>40*n)J=40*n;
    while(J-->0){int a=(int)(U01()*n),b=(int)(U01()*(n-1));if(b>=a)b++;int i=ix[a],j=ix[b];if(t[i]!=1||t[j]!=1)continue;double w2=0,dv[3];for(int q=0;q<3;q++){dv[q]=v[i][q]-v[j][q];w2+=dv[q]*dv[q];}pairs++;
      if(w2>=X.wb*X.wb){u[i]+=dep(k[i],i);u[j]+=dep(k[j],j);t[i]=t[j]=2;brk++;ch=1;continue;}
      int ot=k[i]!=k[j];if(ot&&!(moves(i)&&moves(j))){rests++;continue;}
      for(int q=0;q<3;q++){v[i][q]-=.5*X.q*dv[q];v[j][q]+=.5*X.q*dv[q];}double E=.25*X.q*(2-X.q)*w2;soft++;warmth+=m[i]*E;
      if(!ot){u[i]+=.5*E;u[j]+=.5*E;continue;}cross++;
      double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);int S=Yi>Yj?i:j,P=S==i?j:i;double Y=S==i?Yi:Yj;u[S]+=E;
      if(!NOJOIN&&Y>=0&&u[S]+u[P]>=Y){if(u[S]>=Y)u[S]-=Y;else{u[P]-=Y-u[S];u[S]=0;}warmth-=m[S]*Y;k[S]=k[P];joins++;ch=1;}}
    if(!NOJOIN){int z[3]={0};for(int j=0;j<n;j++)if(t[ix[j]]==1)z[k[ix[j]]]++;int g=z[1]>=z[2]?1:2,l=3-g;if(z[l]&&z[g]>z[l])for(int j=0;j<n;j++){int i=ix[j];if(t[i]!=1||k[i]!=l||moves(i))continue;double Y=dep(g,i)-dep(l,i);if(Y>=0&&u[i]>=Y){u[i]-=Y;warmth-=m[i]*Y;k[i]=g;joins++;ch=1;}}}}
  if(ch)lists();}
/* ---- books */
static void books(double*o){double K=0,P=0,F=0,W=0;for(int q=0;q<3;q++)mk(T+q,q,LF);for(int i=0;i<N;i++){double a[3]={0},p=0,p2=0;K+=.5*m[i]*(v[i][0]*v[i][0]+v[i][1]*v[i][1]+v[i][2]*v[i][2]);W+=m[i]*u[i];
    pull(T,x[i],a,t[i]==1?&p:&p2);for(int q=1;q<3;q++)if(!(t[i]==1&&q==k[i]))pull(T+q,x[i],a,t[i]==1?&p2:&p);P+=m[i]*(p+p2)*.5;}
  for(int q=1;q<3;q++)if(no[q]){middle(q);own(q,1);P+=eP[q];F+=eF[q];}
  o[0]=K;o[1]=P;o[2]=F;o[3]=W;}
/* ---- a galaxy at rest on the law */
static double hern(double M,double a,double r){double z=r/(r+a);return M*z*z;}
static double calmD(double gN){double lo=D0,hi=50;for(int g=0;g<80;g++){double D=.5*(lo+hi);if(xE(D,D0,SL)-D-gN/A0>0)hi=D;else lo=D;}return .5*(lo+hi);}
static double edge(double M,double a){double y=.08*.08/1.08,R=1;for(int g=0;g<300;g++)R=sqrt(G*hern(M,a,R)/(A0*y));return R;}
static double galaxy(double M,double a,int nc,int ns,double u0,int mark){double R=edge(M,a),Ms=hern(M,a,R),Mc=0;static double tr[4001],tc[4001],sg[4001];int nt=4000;
  for(int j=0;j<=nt;j++){double r=R*pow(1e-4,1-j/(double)nt),g=G*hern(M,a,r)/(r*r+EP2);tr[j]=r;tc[j]=calmD(g)*A0*(r*r+EP2)/G;}Mc=tc[nt];double s=0;sg[nt]=0;
  for(int j=nt-1;j>=0;j--){double r=.5*(tr[j]+tr[j+1]),g=G*(hern(M,a,r)+.5*(tc[j]+tc[j+1]))/(r*r),ro=1/(r*pow(r+a,3));s+=ro*g*(tr[j+1]-tr[j]);sg[j]=sqrt(s*tr[j]*pow(tr[j]+a,3));}
  int n0=N;for(int i=0;i<nc;i++){int h=i/2;double f=(h+.5)/(nc/2)*Mc,r,z,ph,q;if(i%2==0){int lo=0,hi=nt;while(hi-lo>1){int b=(lo+hi)/2;if(tc[b]<f)lo=b;else hi=b;}r=f<=tc[0]?tr[0]*sqrt(f/tc[0]):tr[lo]+(f-tc[lo])/(tc[hi]-tc[lo])*(tr[hi]-tr[lo]);z=2*U01()-1;ph=2*M_PI*U01();q=sqrt(1-z*z);x[N][0]=r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;}else for(int d=0;d<3;d++)x[N][d]=-x[N-1][d];
    v[N][0]=v[N][1]=v[N][2]=0;m[N]=Mc/nc;u[N]=u0;t[N]=1;k[N]=mark;N++;}
  double fR=sqrt(Ms/M);for(int i=0;i<ns;i++){if(i%2==0){double z=fR*sqrt((i/2+U01())/(ns/2)),r=a*z/(1-z),ph=2*M_PI*U01(),w=2*U01()-1,q=sqrt(1-w*w);double S=itp(tr,sg,nt+1,r);x[N][0]=r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*w;for(int d=0;d<3;d++)v[N][d]=S*fmax(-2.2,fmin(2.2,gau()));}else for(int d=0;d<3;d++){x[N][d]=-x[N-1][d];v[N][d]=-v[N-1][d];}
    m[N]=Ms/ns;u[N]=0;t[N]=0;k[N]=mark;N++;}
  c[mark][0]=c[mark][1]=c[mark][2]=0;(void)n0;return Mc+Ms;}
static double lawy(double y){return .5*(y+sqrt(y*y+4*y));}
int main(int ac,char**av){double seed=1,rp=0,tend=6.5,h=5e-4,kc=500,wb=900,q=.15,one=0,nc=4000,ns=4000,uf=.5,tr=0,test=0,ah=0,resp=4,tq=0;
  for(int i=1;i<ac;i++){char*s=av[i],*e=strchr(s,'=');if(!e){printf("unknown %s\n",s);return 3;}double z=atof(e+1);*e=0;
#define P_(n,w) else if(!strcmp(s,n))w=z;
    if(0);P_("mb",MB)P_("a0",A0)P_("rp",rp)P_("seed",seed)P_("tend",tend)P_("h",h)P_("k",kc)P_("wb",wb)P_("q",q)P_("one",one)P_("nc",nc)P_("ns",ns)P_("uf",uf)P_("tr",tr)P_("test",test)P_("nojoin",NOJOIN)P_("notouch",NOTOUCH)P_("rest",REST)P_("ah",ah)P_("resp",resp)P_("es",ES)P_("hc",HC)P_("th",TH)P_("lf",LF)P_("cal",CAL)P_("lm",LM)P_("rs",RS)P_("lb",LB)P_("calm0",tq)else{printf("unknown %s\n",s);return 3;}}
  A0*=3.15576e16*3.15576e16/3.08568e19;setup();X.k=kc*CM*200*KMS;X.wb=wb*KMS;X.q=q;X.G=G;X.a0=A0;X.e2=EP2;X.bg=0;X.D0=D0;X.sl=SL;LINE=REST*pow(G*MB*A0,.25);X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int i=0;i<20;i++)U01();
  if(test==2){galaxy(MB,8/(1+sqrt(2.)),(int)nc,2,0,1);lists();for(int i=0;i<N;i++)if(t[i]==1){x[i][0]*=1.3;x[i][1]+=.004*x[i][0]*x[i][0];x[i][2]*=.8;}middles();fastf();double worst=0;for(int g=0;g<12;g++){int i=ord[1][(int)(U01()*no[1])];double a[3],b[3],nn=0,dd=0;memcpy(a,as_[i],24);double e=1e-3*sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]);
      for(int d=0;d<3;d++){double z=x[i][d];x[i][d]=z+e;middle(1);own(1,1);double p=eP[1]+eF[1];x[i][d]=z-e;middle(1);own(1,1);double o=eP[1]+eF[1];x[i][d]=z;b[d]=-(p-o)/(2*e*m[i]);dd+=(a[d]-b[d])*(a[d]-b[d]);nn+=b[d]*b[d];}double q=sqrt(dd/nn);if(q>worst)worst=q;printf("  r %.2f force/slope off by %.1e, force %.3e\n",e*1e3,q,sqrt(nn));}double S[3]={0};for(int i=0;i<N;i++)if(t[i]==1)for(int d=0;d<3;d++)S[d]+=as_[i][d];printf("SLOPE worst %.2e, whole force %.1e of one bit's\n",worst,(fabs(S[0])+fabs(S[1])+fabs(S[2]))/fabs(as_[ord[1][50]][0]));return 0;}
  if(test==1){N=(int)nc;double L=100,M=1e11,S=50*KMS,P0[3]={0},P1[3]={0};LINE=0;for(int i=0;i<N;i++){t[i]=1;k[i]=1;m[i]=M/N;u[i]=0;for(int d=0;d<3;d++)v[i][d]=S*gau();}NOJOIN=1;double want=0;for(int g=0;g<600;g++){for(int i=0;i<N;i++)for(int d=0;d<3;d++)x[i][d]=L*(U01()-.5);lists();if(!g)for(int i=0;i<N;i++)for(int d=0;d<3;d++)P0[d]+=v[i][d];double dt=2e-2;want+=.5*N*X.k*M/(L*L*L)*dt;touch(dt);}
    for(int i=0;i<N;i++)for(int d=0;d<3;d++)P1[d]+=v[i][d];printf("GAS touches over textbook %.4f (%ld) momentum kept to %.1e of one bit's speed\n",pairs/want,pairs,(fabs(P1[0]-P0[0])+fabs(P1[1]-P0[1])+fabs(P1[2]-P0[2]))/S);return 0;}
  double AH=(ah>0?ah:MB<3e9?2.:MB<3e10?4.:MB<2e11?8.:11.)/(1+sqrt(2.)),RL=edge(MB,AH);
  if(one){galaxy(MB,AH,nc,ns,uf*sqrt(G*MB*A0),1);}
  else{two=1;double Mh=MB/2,ha=(ah>0?ah:Mh<3e9?2.:Mh<3e10?4.:Mh<2e11?8.:11.)/(1+sqrt(2.)),u0=uf*sqrt(G*Mh*A0),Mt=galaxy(Mh,ha,nc,ns,u0,1);int n1=N;galaxy(Mh,ha,nc,ns,u0,2);double d0=2*edge(Mh,ha),R0=rp*RL,vv=sqrt(2*G*2*Mt/d0),vt=sqrt(2*G*2*Mt*R0)/d0,vr=sqrt(vv*vv-vt*vt);
    for(int i=0;i<N;i++){double s=i<n1?-.5:.5;x[i][0]+=s*d0;v[i][0]-=s*vr;v[i][1]+=s*vt;}c[1][0]=-.5*d0;c[2][0]=.5*d0;}
  lists();middles();slowf();fastf();static int st[NM];int nst=0;double sc[3]={0},o[4],E0=0,emax=0;
  double rm[11],sp[11]={0};for(int g=0;g<10;g++)rm[g]=2*pow(RL/4,g/9.);rm[10]=RL;int cnt=0;double tt=-tq,nb=0,P0[3]={0};long step=0;books(o);E0=o[0]+o[1]+o[2]+o[3];double bind=fabs(o[1]+o[2]);double mnr=0;for(int i=0;i<N;i++)for(int d=0;d<3;d++)P0[d]+=m[i]*v[i][d];
  int sub=(int)resp;double H=h*sub;
  while(tt<tend){for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];
    for(int g=0;g<sub;g++){for(int i=0;i<N;i++){int s=t[i]==1;for(int d=0;d<3;d++){if(s)v[i][d]+=.5*h*as_[i][d];x[i][d]+=h*v[i][d];}}for(int q=1;q<3;q++)for(int d=0;d<3;d++)c[q][d]+=h*V[q][d];
      fastf();for(int i=0;i<N;i++)if(t[i]==1)for(int d=0;d<3;d++)v[i][d]+=.5*h*as_[i][d];if(g%2){touch(2*h);fastf();}}
    middles();slowf();for(int i=0;i<N;i++)for(int d=0;d<3;d++)v[i][d]+=.5*H*ae[i][d];tt+=H;step++;
    int late=tt>tend-1&&step%8==0,show=tr>0&&tt>=nb;if(late||show){nst=0;for(int i=0;i<N;i++)if(t[i]==0)st[nst++]=i;int big=no[1]>=no[2]?1:2;if(!cnt&&!(tt>nb&&nb>0&&0))for(int d=0;d<3;d++)sc[d]=c[big][d];mid(st,nst,sc,0,1,4);double ms[11]={0},ma[11]={0},mi[2]={0};int sm=3-big;
      for(int i=0;i<N;i++){double r2=0;for(int d=0;d<3;d++){double e=x[i][d]-sc[d];r2+=e*e;}for(int g=0;g<11;g++)if(r2<rm[g]*rm[g]){ma[g]+=m[i];if(t[i]==0)ms[g]+=m[i];}if(t[i]==1&&r2<RL*RL)mi[k[i]==sm]+=m[i];}
      double mis[11];for(int g=0;g<11;g++){double R2=rm[g]*rm[g];mis[g]=log10(G*ma[g]/R2/(A0*lawy(G*ms[g]/R2/A0)));}if(late){cnt++;for(int g=0;g<11;g++)sp[g]+=mis[g];mnr+=mi[1]/MB;}
      if(show){books(o);double E=o[0]+o[1]+o[2]+o[3],p=0,Mt=0,dd=0;for(int i=0;i<N;i++)Mt+=m[i];for(int d=0;d<3;d++){double z=0;for(int i=0;i<N;i++)z+=m[i]*v[i][d];p+=fabs(z-P0[d])/Mt;double e=c[1][d]-c[2][d];dd+=e*e;}if(fabs(E-E0)>emax)emax=fabs(E-E0);
        printf("t %.2f apart %.1f marks %d %d energy strays %.4f of binding, momentum %.3f km/s; motion %.3e pull %.3e field %.3e warmth %.3e; cross %ld joins %ld broke %ld | miss",tt,sqrt(dd),no[1],no[2],(E-E0)/bind,p/KMS,o[0],o[1],o[2],o[3],cross,joins,brk);for(int g=0;g<11;g++)printf(" %+.3f",mis[g]);printf("\n");fflush(stdout);nb+=tr;}}}
  int ok=1,iw=0;double w=0;for(int g=0;g<11;g++){sp[g]/=cnt;if(g<10&&!(fabs(sp[g])<=.1))ok=0;if(g<10&&fabs(sp[g])>fabs(w)){w=sp[g];iw=g;}}
  books(o);printf("RUN R=%.1f OK=%d worst=%.4f at=%.1f edge=%.4f minor=%.4f joins=%ld cross=%ld soft=%ld brk=%ld stray=%.4f lm=",RL,ok,w,rm[iw],sp[10],mnr/cnt,joins,cross,soft,brk,(o[0]+o[1]+o[2]+o[3]-E0)/bind);for(int g=0;g<11;g++)printf("%s%.4f",g?",":"",sp[g]);printf("\n");return 0;}
