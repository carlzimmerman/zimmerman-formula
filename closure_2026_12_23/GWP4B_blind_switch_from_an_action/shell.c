/* GWP4B: GWP3B's shell.c; if calm=1 the flux counts each cold charge times its F; band = instability test M. GWP3B: GWP2B's shell.c, switch speed falling as H0/H(z) if fall=1. GWP2B: GWP1B's shellx.c with loss form l2=3 (rate F/tau, same smooth F as the push). TCL2 blind: round shells of cold matter (gravity, push of the threshold clock, loss, sideways motion)
   and ordinary shells (gravity only) that join a body of given shape. Units kpc, Gyr, 1e12 Msun. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef struct {double G,a0,OmL,H0,Om,rhoc0,eps,d0fac,d0const,tau,j,rmin,Mt,Rb0,Hobs,eta,t0,t1,win,dtmax,sc,swin,ex;
  int push,body,cosmo,grav,l2,nmin,sline,fall,calm;} P;
typedef struct {double r;int i;} KEY;
#define NT 16000
static void isort(KEY*k,int n){for(int a=1;a<n;a++){KEY x=k[a];int b=a-1;while(b>=0&&k[b].r>x.r){k[b+1]=k[b];b--;}k[b+1]=x;}}
static int kc(const void*a,const void*b){double x=((KEY*)a)->r,y=((KEY*)b)->r;return (x>y)-(x<y);}
/* solves max(D0, E/(1+E)) + eps E = D, no push while D <= D0 */
double push_E(double D,double D0,double eps){
  if(D<=D0)return 0; double E=(D-D0)/eps; if(D0>=1||E<=D0*(1+E))return E;
  double B=1+eps-D,S=sqrt(B*B+4*eps*D); return B>0?2*D/(B+S):(S-B)/(2*eps);}
static double ha(const P*p,double t,double*z1){ /* H, and 1+z */
  if(!p->cosmo){*z1=0;return p->H0;} double s=sqrt(p->OmL),x=1.5*s*p->H0*t;
  *z1=1/(pow(p->Om/p->OmL,1./3)*pow(sinh(x),2./3)); return p->H0*s/tanh(x);}
/* switch speed at time t */
double scz(const P*p,double t){double z1;return p->fall?p->sc*p->H0/ha(p,t,&z1):p->sc;}
/* f: body's mass share inside x kpc of the unstretched body, even table on 0..2000 kpc */
static inline double fb(const double*f,double x){if(x>=2000)return 1;double u=x*(NT/2000.);int i=(int)u;return f[i]+(u-i)*(f[i+1]-f[i]);}
/* random speed in one direction at each shell (k sorted); own block of GWP1B. sline: speeds about a line fit, not the mean */
static void rnd(const P*p,int n,const KEY*k,const double*v,const double*m,const double*L,double*s,double*W){
  double*A=W,*B=W+n+1,*Cc=W+2*(n+1),*D=W+3*(n+1),*F=W+4*(n+1);A[0]=B[0]=Cc[0]=D[0]=F[0]=0;
  for(int q=0;q<n;q++){int i=k[q].i;double u=L[i]/k[q].r,l=log(k[q].r);A[q+1]=A[q]+m[i];B[q+1]=B[q]+m[i]*v[i];Cc[q+1]=Cc[q]+m[i]*(v[i]*v[i]+u*u);
    if(p->sline){D[q+1]=D[q]+m[i]*l;F[q+1]=F[q]+m[i]*l*l;}}
  double*E=W+5*(n+1);if(p->sline){E[0]=0;for(int q=0;q<n;q++){int i=k[q].i;E[q+1]=E[q]+m[i]*v[i]*log(k[q].r);}}
  int lo=0,hi=0;for(int q=0;q<n;q++){double x=k[q].r;while(k[lo].r<x*(1-p->swin))lo++;while(hi<n&&k[hi].r<=x*(1+p->swin))hi++;
    int l=lo,h=hi;if(l>q-p->nmin)l=q-p->nmin;if(l<0)l=0;if(h<q+p->nmin+1)h=q+p->nmin+1;if(h>n)h=n;
    double M=A[h]-A[l],V=(B[h]-B[l])/M,y=(Cc[h]-Cc[l])/M-V*V;
    if(p->sline){double X=(D[h]-D[l])/M,xx=(F[h]-F[l])/M-X*X,xv=(E[h]-E[l])/M-X*V;if(xx>1e-12)y-=xv*xv/xx;}
    s[q]=y>0?sqrt(y/3):0;}}
double test_s(const P*p,int n,double*r,double*v,double*m,double*L,double*s){KEY*k=malloc(n*sizeof(KEY));double*W=malloc(6*(n+1)*8);
  for(int i=0;i<n;i++){k[i].r=r[i];k[i].i=i;}qsort(k,n,sizeof(KEY),kc);rnd(p,n,k,v,m,L,s,W);free(k);free(W);return 0;}
/* per snapshot and radius: K, b ; mb: body mass ; tt: first turn time ; stat: steps, largest E, ordinary shells left, body */
int run(const P*p,int n,double*r,double*v,double*m,double*L,int no,double*ro,double*vo,double*mo,const double*f,
        int ns,const double*ts,int nr,const double*R,double*outK,double*outb,double*mb,double*tt,double*stat,double*outs,double*fs,double*fE,double*band){double*er=calloc(n+1,8),*yy=calloc(n+1,8);
  KEY*k=malloc(n*sizeof(KEY)),*q=malloc((no+1)*sizeof(KEY));
  double*a=calloc(n,8),*ao=calloc(no+1,8),*pm=malloc((n+1)*8),*pv=malloc((n+1)*8),*rt=calloc(n,8);
  char*st=calloc(n,1);double*ss=calloc(n+1,8),*W=malloc(6*(n+1)*8),*ee=calloc(n+1,8); double Mb=0,t=p->t0,dt=0,Emax=0; int is=0,first=1; long step=0;
  for(int i=0;i<n;i++){k[i].r=r[i];k[i].i=i;tt[i]=-1;}
  for(int i=0;i<no;i++){q[i].r=ro[i];q[i].i=i;}
  qsort(k,n,sizeof(KEY),kc);qsort(q,no,sizeof(KEY),kc);
  double G=p->grav?p->G:0;
  while(1){
    double z1,H=ha(p,t,&z1),Rb=0, rhom=p->cosmo?p->rhoc0*z1*z1*z1:0,lam=p->cosmo?p->OmL*p->H0*p->H0:0;
    double SCT=scz(p,t);double D0=p->d0const>0?p->d0const:p->d0fac*(p->cosmo?H/p->H0:1);
    if(p->body){ int again=1; while(again){again=0; double x=Mb/p->Mt;if(x<.01)x=.01;
        Rb=p->cosmo?p->Rb0*cbrt(x)*pow(p->Hobs/H,2./3):p->Rb0;
        int c=0;while(c<no&&q[c].r<Rb){Mb+=mo[q[c].i];c++;}
        if(c){memmove(q,q+c,(no-c)*sizeof(KEY));no-=c;again=p->cosmo;}}}
    rnd(p,n,k,v,m,L,ss,W);
    double sx=Rb>0?2000/Rb:0,cum=0,cf=0,co=0,mn=1e30,ck=4*M_PI/3*rhom; int o=0;
#define ORD(lim) while(o<no&&q[o].r<(lim)){int w=q[o].i;double y=q[o].r,Mo=cum+co+.5*mo[w]+(Rb>0?Mb*fb(f,y*sx):0);\
        ao[w]=-G*Mo/(y*y)+lam*y;co+=mo[w];o++;}
    for(int s=0;s<n;s++){int i=k[s].i;double x=k[s].r,ir=1/x; ORD(x)
      double Fs=1;if(p->calm&&p->push){double z=ss[s]/SCT;if(p->ex==8){z*=z;z*=z;z*=z;}else z=pow(z,p->ex);Fs=1/(1+z);}
      double Mf=cf+.5*m[i]*Fs;cf+=m[i]*Fs;
      double Mc=cum+.5*m[i],M=Mc+co+(Rb>0?Mb*fb(f,x*sx):0); cum+=m[i];
      double g=-G*M*ir*ir+lam*x+L[i]*L[i]*ir*ir*ir;
      if(p->push){double D=p->G*((p->calm?Mf:Mc)-ck*x*x*x)*ir*ir/p->a0,E=push_E(D,D0,p->eps);er[s]=E;double z=ss[s]/SCT;if(p->ex==8){z*=z;z*=z;z*=z;}else z=pow(z,p->ex);E/=1+z;ee[s]=E;g+=p->a0*E;if(E>Emax)Emax=E;}
      a[i]=g; pm[s]=M; }
    ORD(1e300)
    if(!first){ /* second half kick, turning points, loss */
      for(int s=0;s<n;s++){int i=k[s].i;double nv=v[i]+a[i]*dt*.5;
        if(st[i]==0&&nv<0){st[i]=1;rt[i]=r[i];tt[i]=t;L[i]=p->j*sqrt(p->G*pm[s]*r[i]);a[i]+=L[i]*L[i]/(r[i]*r[i]*r[i]);}
        else if(st[i]==1&&nv>0&&r[i]<.9*rt[i])st[i]=2;
        v[i]=nv;}
      for(int s=0;s<no;s++){int i=q[s].i;vo[i]+=ao[i]*dt*.5;}
      if(p->tau>0){double fac=exp(-dt/p->tau);pm[0]=pv[0]=0;
        for(int s=0;s<n;s++){int i=k[s].i;pm[s+1]=pm[s]+m[i];pv[s+1]=pv[s]+m[i]*v[i];}
        int lo=0,hi=0;for(int s=0;s<n;s++){double x=k[s].r;int i=k[s].i;
          while(k[lo].r<x*(1-p->win))lo++; while(hi<n&&k[hi].r<=x*(1+p->win))hi++;
          double fc=fac;if(p->l2==3){double z=ss[s]/SCT;if(p->ex==8){z*=z;z*=z;z*=z;}else z=pow(z,p->ex);fc=exp(-dt/p->tau/(1+z));}
          else if(p->l2&&!((p->l2==2||ee[s]>0)&&ss[s]<SCT))continue;
          double V=(pv[hi]-pv[lo])/(pm[hi]-pm[lo]); v[i]=V+(v[i]-V)*fc; if(st[i]==2)L[i]*=fc;}}
    }
    first=0;
    while(is<ns&&t>=ts[is]-1e-10){
      if(p->push){/* y, M = 1+(2/3)y d(qF')/dq; band: share of cold mass inside 1000 kpc with M<=0, smallest M there, largest y/s_c^2, y/s_c^2 at 100 kpc */
        double Q=SCT*SCT,A=0,B=0,mm=1e9,ym=0,y1=0;yy[n-1]=0;for(int s=n-2;s>=0;s--)yy[s]=yy[s+1]+p->a0*.5*(er[s]+er[s+1])*(k[s+1].r-k[s].r);
        for(int s=0;s<n&&k[s].r<1000;s++){double x=ss[s]*ss[s]/Q,u=x*x*x*x,Y=yy[s]/Q,M=1-2./3*Y*16*x*x*x*(1-u)/((1+u)*(1+u)*(1+u)),w=m[k[s].i];A+=w;if(M<=0)B+=w;if(M<mm)mm=M;if(Y>ym)ym=Y;if(k[s].r<100)y1=Y;}
        band[4*is]=A>0?B/A:0;band[4*is+1]=mm;band[4*is+2]=ym;band[4*is+3]=y1;}
      int s=0,w=0;double c=0,d=0;
      for(int h=0;h<nr;h++){while(s<n&&k[s].r<R[h])c+=m[k[s++].i];while(w<no&&q[w].r<R[h])d+=mo[q[w++].i];
        {int c0=s-1;if(c0<0)c0=0;outs[is*nr+h]=ss[c0];}
        double u=p->G/(p->a0*R[h]*R[h]);outK[is*nr+h]=u*c;outb[is*nr+h]=u*(d+(Rb>0?Mb*fb(f,R[h]*sx):0));}
      mb[is]=Mb;is++;}
    if(t>=p->t1-1e-10)break;
    for(int i=0;i<n;i++){double x=fabs(a[i])/r[i],y=v[i]/r[i];y*=y;if(y>x)x=y;x=1/x;if(x<mn)mn=x;}
    for(int s=0;s<no;s++){int i=q[s].i;double x=fabs(ao[i])/ro[i],y=vo[i]/ro[i];y*=y;if(y>x)x=y;x=1/x;if(x<mn)mn=x;}
    dt=p->eta*sqrt(mn);if(dt>p->dtmax)dt=p->dtmax;if(p->cosmo&&dt>.1*p->eta*t)dt=.1*p->eta*t;if(p->tau>0&&dt>.05*p->tau)dt=.05*p->tau;
    double te=is<ns?ts[is]:p->t1; if(t+dt>te)dt=te-t; else if(t+2*dt>te)dt=.5*(te-t);
    for(int i=0;i<n;i++){v[i]+=a[i]*dt*.5;r[i]+=v[i]*dt;
      if(r[i]<p->rmin){r[i]=2*p->rmin-r[i];v[i]=-v[i];if(st[i]==1)st[i]=2;}}
    for(int s=0;s<no;s++){int i=q[s].i;vo[i]+=ao[i]*dt*.5;ro[i]+=vo[i]*dt;q[s].r=ro[i];}
    for(int s=0;s<n;s++)k[s].r=r[k[s].i];
    isort(k,n);isort(q,no); t+=dt; step++; }
  for(int s=0;s<n;s++){fs[k[s].i]=ss[s];fE[k[s].i]=ee[s];}free(ss);free(W);free(ee);free(er);free(yy);
  stat[0]=step;stat[1]=Emax;stat[2]=no;stat[3]=Mb;
  free(k);free(q);free(a);free(ao);free(pm);free(pv);free(rt);free(st);return 0;}
