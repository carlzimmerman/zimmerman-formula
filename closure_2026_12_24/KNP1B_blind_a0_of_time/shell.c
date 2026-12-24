/* KNP1B: GWP14B's shell.c with a0 of time (pp) and a rate of meetings that falls as 1/H (rate); sab: threshold not divided. What follows is GWP14B's.
   GWP14B clusters and groups: round shells of cold dark energy (gravity, threshold push while calm, sideways motion, meetings by meet.h) and ordinary shells
   that join a body of given shape. Everything calm at the start. From GWP9B's shell.c (switch, loss, throws, pools taken out). Units kpc, Gyr, 1e12 Msun. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "meet.h"
typedef struct {double G,a0,OmL,H0,Om,rhoc0,eps,d0fac,d0const,j,rmin,Mt,Rb0,Hobs,eta,t0,t1,dtmax,k,wb,wid,seed,q,pp;
  int push,body,cosmo,grav,nohand,st0,law,cancel,rdir,both0,allfree,rate,sab;} P;
typedef struct {double r;int i;} KEY;
#define NT 16000
static int kc(const void*a,const void*b){double x=((KEY*)a)->r,y=((KEY*)b)->r;return (x>y)-(x<y);}
static void isort(KEY*k,int n){for(int a=1;a<n;a++){KEY x=k[a];int b=a-1;while(b>=0&&k[b].r>x.r){k[b+1]=k[b];b--;}k[b+1]=x;}}
static double ha(const P*p,double t,double*z1){ /* H, and 1+z */
  if(!p->cosmo){*z1=0;return p->H0;} double s=sqrt(p->OmL),x=1.5*s*p->H0*t;
  *z1=1/(pow(p->Om/p->OmL,1./3)*pow(sinh(x),2./3)); return p->H0*s/tanh(x);}
/* f: body's mass share inside x kpc of the unstretched body, even table on 0..2000 kpc */
static inline double fb(const double*f,double x){if(x>=2000)return 1;double u=x*(NT/2000.);int i=(int)u;return f[i]+(u-i)*(f[i+1]-f[i]);}
static double thr(const P*p,double H){return p->d0const>0?p->d0const:p->d0fac*(p->cosmo?H/p->H0:1);}
/* KNP1B: scale of the push a0 e^pp, threshold flux as before (its share divided by e^pp), meetings K/e with rate; e = H/H0 */
static void setx(XC*X,const P*p,double H,double rhom){double e=p->cosmo?H/p->H0:1,s=pow(e,p->pp);X->G=p->G;X->a0=p->a0*s;X->e2=0;X->bg=p->G*4*M_PI/3*rhom;X->D0=thr(p,H)/(p->sab?1:s);X->sl=p->eps;if(p->rate)X->k=p->k/e;}
/* the push of calm charge C inside r at time t, and the strength of the meetings there, by the functions the runs use */
void probe(const P*p,int n,const double*t,const double*r,const double*C,double*o,double*k){static XC X;for(int i=0;i<n;i++){double z1,H=ha(p,t[i],&z1);X.k=p->k;setx(&X,p,H,p->rhoc0*z1*z1*z1);o[i]=X.a0*xEr(&X,C[i],r[i]);k[i]=X.k;}}
/* per snapshot and radius: K, b ; mb: body mass ; tt: first turn time ; stat: steps, largest E, ordinary shells left, body */
int run(const P*p,int n,double*r,double*v,double*m,double*L,int no,double*ro,double*vo,double*mo,const double*f,
        int ns,const double*ts,int nr,const double*R,double*outK,double*outb,double*mb,double*tt,double*stat,double*eng,double*ff,double*hh){
  static XC X;memset(&X,0,sizeof X);X.g=88172645463325252ULL*(2*(uint64_t)p->seed+1);for(int i=0;i<20;i++)xrnd(&X);X.k=p->k;X.wb=p->wb;X.wid=p->wid;X.r0=p->rmin;X.nohand=p->nohand;X.law=p->law;X.q=p->q;X.cancel=p->cancel;X.rdir=p->rdir;X.both0=p->both0;char*got=calloc(n,1);
  double*f1=malloc(n*8),*yy=calloc(n+1,8),*xr=malloc(n*8),*xv=malloc(n*8),*xL=malloc(n*8),*xm=malloc(n*8),*xf=malloc(n*8),*xC=malloc(n*8);int*wi=malloc(n*4);BR*wB=malloc(n*sizeof(BR));double*yo=malloc(n*8);char*xs=malloc(n);for(int i=0;i<n;i++)f1[i]=!p->allfree;
  KEY*k=malloc(n*sizeof(KEY)),*q=malloc((no+1)*sizeof(KEY));
  double*a=calloc(n,8),*ao=calloc(no+1,8),*pm=malloc((n+1)*8),*rt=calloc(n,8);
  char*st=calloc(n,1);double Mb=0,t=p->t0,dt=0,Emax=0; int is=0,first=1; long step=0;
  for(int i=0;i<n;i++){k[i].r=r[i];k[i].i=i;tt[i]=-1;if(p->st0){st[i]=p->st0;rt[i]=r[i];}}
  for(int i=0;i<no;i++){q[i].r=ro[i];q[i].i=i;}
  qsort(k,n,sizeof(KEY),kc);qsort(q,no,sizeof(KEY),kc);
  double G=p->grav?p->G:0;
  while(1){
    double z1,H=ha(p,t,&z1),Rb=0, rhom=p->cosmo?p->rhoc0*z1*z1*z1:0,lam=p->cosmo?p->OmL*p->H0*p->H0:0;
    if(p->body){ int again=1; while(again){again=0; double x=Mb/p->Mt;if(x<.01)x=.01;
        Rb=p->cosmo?p->Rb0*cbrt(x)*pow(p->Hobs/H,2./3):p->Rb0;
        int c=0;while(c<no&&q[c].r<Rb){Mb+=mo[q[c].i];c++;}
        if(c){memmove(q,q+c,(no-c)*sizeof(KEY));no-=c;again=p->cosmo;}}}
    setx(&X,p,H,rhom);
    double sx=Rb>0?2000/Rb:0;for(int pass=0;pass<2;pass++){
    double cum=0,cf=0,co=0;int o=0;
#define ORD(lim) while(o<no&&q[o].r<(lim)){int w=q[o].i;double y=q[o].r,Mo=cum+co+.5*mo[w]+(Rb>0?Mb*fb(f,y*sx):0);\
        ao[w]=-G*Mo/(y*y)+lam*y;co+=mo[w];o++;}
    for(int s=0;s<n;s++){int i=k[s].i;double x=k[s].r,ir=1/x; ORD(x)
      double Mf=cf+.5*m[i]*f1[i];cf+=m[i]*f1[i];
      double Mc=cum+.5*m[i],M=Mc+co+(Rb>0?Mb*fb(f,x*sx):0); cum+=m[i];
      double g=-G*M*ir*ir+lam*x+L[i]*L[i]*ir*ir*ir;
      if(p->push){double E=xEr(&X,Mf,x)*f1[i];g+=X.a0*E;if(E>Emax)Emax=E;}
      a[i]=g; pm[s]=M; }
    ORD(1e300)
    if(pass||first)break;
    { /* second half kick, turning points, meetings */
      for(int s=0;s<n;s++){int i=k[s].i;double nv=v[i]+a[i]*dt*.5;
        if(st[i]==0&&nv<0){st[i]=1;got[i]=1;rt[i]=r[i];tt[i]=t;L[i]=p->j*sqrt(p->G*pm[s]*r[i]);a[i]+=L[i]*L[i]/(r[i]*r[i]*r[i]);}
        else if(st[i]==1&&nv>0&&r[i]<.9*rt[i])st[i]=2;
        v[i]=nv;}
      for(int s=0;s<no;s++){int i=q[s].i;vo[i]+=ao[i]*dt*.5;}
      if(!p->push)break;   /* control: no push, no meetings */
      if(p->k<=0)break;
      for(int s=0;s<n;s++){int i=k[s].i;xr[s]=k[s].r;xv[s]=v[i];xL[s]=L[i];xm[s]=m[i];xf[s]=f1[i];xs[s]=st[i];}
      if(!(p->law==2?xmeet14(&X,n,xr,xv,xL,xm,xf,xs,dt,wi,xC,yy,yo):p->law?xmeet13(&X,n,xr,xv,xL,xm,xf,xs,dt,wB,xC,yy,yo):xmeet(&X,n,xr,xv,xL,xm,xf,xs,dt,wi,wB,xC,yy,yo)))break;
      for(int s=0;s<n;s++){int i=k[s].i;v[i]=xv[s];L[i]=xL[s];f1[i]=xf[s];if(st[i]==0&&xs[s])rt[i]=r[i];st[i]=xs[s];}
    }
    }
    first=0;double mn=1e30;
    while(is<ns&&t>=ts[is]-1e-10){
      if(p->push){double*o=eng+10*is,k0=0,g0=0,z=0,fa=0,ma=0,mr=0,fr=0,m5=0,f5=0;for(int s=0;s<n;s++){int i=k[s].i;xr[s]=r[i];xm[s]=m[i];xf[s]=f1[i];k0+=.5*m[i]*(v[i]*v[i]+L[i]*L[i]/(r[i]*r[i]));g0-=p->G*m[i]*(z+.5*m[i])/r[i];z+=m[i];if(r[i]<300){ma+=m[i];fa+=m[i]*f1[i];}if(r[i]<R[nr-1]){m5+=m[i];f5+=m[i]*f1[i];}if(st[i]){mr+=m[i];fr+=m[i]*(1-f1[i]);}}
        xdepth(&X,n,xr,xm,xf,xC,yy);double y1=0;for(int s=0;s<n&&xr[s]<100;s++)y1=yy[s];o[0]=k0;o[1]=g0;o[2]=p->cosmo?0:xfield(&X,n,xr,xC);o[3]=X.warm+X.heat;o[4]=X.freed;o[5]=ma>0?fa/ma:1;o[6]=m5>0?f5/m5:1;o[7]=mr>0?fr/mr:0;o[8]=y1;o[9]=yy[0];
        {double g0=0,g1=0;for(int i=0;i<n;i++)if(st[i]){g0+=m[i];g1+=got[i]*m[i];}hh[6]=g0>0?g1/g0:1;hh[7]=X.heat;}hh[0]=X.warm;hh[1]=X.freed;hh[2]=X.soft;hh[3]=X.brk;hh[4]=X.uneq;hh[5]=X.bfree;}
      int s=0,w=0;double c=0,d=0;
      for(int h=0;h<nr;h++){while(s<n&&k[s].r<R[h])c+=m[k[s++].i];while(w<no&&q[w].r<R[h])d+=mo[q[w++].i];
        double u=p->G/(p->a0*R[h]*R[h]);outK[is*nr+h]=u*c;outb[is*nr+h]=u*(d+(Rb>0?Mb*fb(f,R[h]*sx):0));}
      mb[is]=Mb;is++;}
    if(t>=p->t1-1e-10)break;
    for(int i=0;i<n;i++){double x=fabs(a[i])/r[i],y=v[i]/r[i];y*=y;if(y>x)x=y;x=1/x;if(x<mn)mn=x;}
    for(int s=0;s<no;s++){int i=q[s].i;double x=fabs(ao[i])/ro[i],y=vo[i]/ro[i];y*=y;if(y>x)x=y;x=1/x;if(x<mn)mn=x;}
    dt=p->eta*sqrt(mn);if(dt>p->dtmax)dt=p->dtmax;if(p->cosmo&&dt>.1*p->eta*t)dt=.1*p->eta*t;
    double te=is<ns?ts[is]:p->t1; if(t+dt>te)dt=te-t; else if(t+2*dt>te)dt=.5*(te-t);
    for(int i=0;i<n;i++){v[i]+=a[i]*dt*.5;r[i]+=v[i]*dt;
      if(r[i]<p->rmin){r[i]=2*p->rmin-r[i];v[i]=-v[i];if(st[i]==1)st[i]=2;}}
    for(int s=0;s<no;s++){int i=q[s].i;vo[i]+=ao[i]*dt*.5;ro[i]+=vo[i]*dt;q[s].r=ro[i];}
    for(int s=0;s<n;s++)k[s].r=r[k[s].i];
    isort(k,n);isort(q,no); t+=dt; step++; }
  for(int i=0;i<n;i++)ff[i]=f1[i];free(f1);free(xr);free(xv);free(xL);free(xm);free(xf);free(xC);free(wi);free(wB);free(yo);free(xs);free(yy);
  stat[0]=step;stat[1]=Emax;stat[2]=no;stat[3]=Mb;
  free(k);free(q);free(a);free(ao);free(pm);free(rt);free(got);free(st);return 0;}
