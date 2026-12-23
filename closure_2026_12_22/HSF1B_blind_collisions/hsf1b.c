/* HSF1B core. Sticky shells in fixed order; the clock's field on its own grid, even in ln r out to the last shell, found by lowering its energy;
   the push on a shell then follows from the exact charge inside it less the stiffness inside it (D2).
   kpc, km/s, Msun, time in kpc/(km/s). x = Xi/a0 (kpc), push a0 u with u = -x', S = mu x. Term: CLF3 (theta). */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <Accelerate/Accelerate.h>
#define NM 3000
#define NT 60000
#define UC 20.0   /* the cap acts above this push only (D1) */
#define CP(w) ((w)>UC?(w)-UC:0.0)
static double th, eps, tU[NT], lo, hi; static int its, bad;
static double Th(double u){return u<1e-3?u*u*u*(2./3-1.25*u+1.8*u*u):u-log1p(u)-u*u/(2*(1+u)*(1+u));}
void init(double theta,double e){int i,k;eps=e;if(th==theta)return;th=theta;lo=log(Th(1e-13));hi=log(Th(1e6));for(i=0;i<NT;i++){double T=lo+(hi-lo)*i/(NT-1),a=log(1e-13),b=log(1e6);for(k=0;k<60;k++){double m=.5*(a+b);if(log(Th(exp(m)))<T)a=m;else b=m;}tU[i]=.5*(a+b);}}
double u1of(double S){double q;int i;if(S<=0)return 0;q=(2*log(S)-log(2*th)-lo)/(hi-lo)*(NT-1);if(q<0)return exp(tU[0]+q*(hi-lo)/(NT-1)/3);if(q>=NT-1)return exp(tU[NT-1]+(q-(NT-1))*(hi-lo)/(NT-1));i=(int)q;return exp(tU[i]+(q-i)*(tU[i+1]-tU[i]));}
static inline double J(double u,double l){return u<1e-3?u*u*u/3-u*u*u*u/4:u*u/2-u+l;}
/* eta, s, eta_S, s_u, eta_SS, s_S for u of either sign, u1 given; lw = log1p|u|, l1 = log1p(u1) */
static inline void term(double u,double S,double u1,double lw,double l1,double*o){double sg=u<0?-1:1,w=fabs(u),c;if(S<=0||w>=u1){memset(o,0,48);return;}c=u1*u1/(1+u1);
  if(w<c){double f=w/(1+w);o[0]=S*S/2-th*(w<1e-3?w*w/2-w*w*w/3:w-lw);o[1]=sg*th*f;o[2]=S;o[3]=th/((1+w)*(1+w));o[4]=1;o[5]=0;}
  else{double W=(u1-w)*(1+u1)/u1,j1=u1*(2+u1)/((1+u1)*(1+u1)),up=S*(1+u1)/(th*j1*u1);o[0]=th*(c*(u1-w)-(J(u1,l1)-J(w,lw)));if(o[0]<0)o[0]=0;o[1]=sg*th*(c-w*w/(1+w));o[2]=S*W;o[3]=-th*w*(2+w)/((1+w)*(1+w));o[4]=W+S*up*(1+w/(u1*u1));o[5]=sg*th*j1*up;}}
static double A[NM],D[NM],V[NM],Pf[NM],src[NM],g[NM],d[NM],o_[NM],p[NM],y[NM],u1n[NM];
static double grad(int n,const double*x,double mu,int H){static double l1[NM],lw_[NM],uu[NM];double E=0,o1[6],o2[6];int i,n1=n-1;
  for(i=0;i<n;i++){l1[i]=mu*fabs(x[i]);if(l1[i]<1e-300)l1[i]=1e-300;}vvlog(l1,l1,&n);{double c0=log(2*th)+lo,c1=(NT-1)/(hi-lo),c2=1/c1;for(i=0;i<n;i++){double q=(2*l1[i]-c0)*c1;if(q<0)l1[i]=tU[0]+q*c2/3;else if(q>=NT-1)l1[i]=tU[NT-1]+(q-(NT-1))*c2;else{int j=(int)q;l1[i]=tU[j]+(q-j)*(tU[j+1]-tU[j]);}}}vvexp(u1n,l1,&n);vvlog1p(l1,u1n,&n);
  for(i=0;i<n1;i++){uu[i]=(x[i]-x[i+1])/D[i];lw_[i]=fabs(uu[i]);}vvlog1p(lw_,lw_,&n1);for(i=0;i<n;i++){g[i]=-src[i];d[i]=0;o_[i]=0;E-=src[i]*x[i];}
  double S=mu*x[0];g[0]+=.5*V[0]*mu*S;d[0]+=.5*V[0]*mu*mu;E+=.25*V[0]*S*S;S=mu*x[n-1];g[n-1]+=.5*V[n-1]*mu*S;d[n-1]+=.5*V[n-1]*mu*mu;E+=.25*V[n-1]*S*S;
  for(i=0;i<n-1;i++){double u=uu[i],lw=lw_[i],w=fabs(u),j=u/(1+w)+(u<0?-1:1)*eps*CP(w),jj=1/((1+w)*(1+w))+(w>UC?eps:0),P,a=.5*V[i],b=.5*V[i+1],q=D[i];double Sa=mu*x[i],Sb=mu*x[i+1],sa=Sa<0?-1:1,sb=Sb<0?-1:1;term(u,fabs(Sa),u1n[i],lw,l1[i],o1);term(u,fabs(Sb),u1n[i+1],lw,l1[i+1],o2);
    E+=A[i]*q*((w<1e-3?w*w/2-w*w*w/3:w-lw)+eps*CP(w)*CP(w)/2)+a*o1[0]+b*o2[0];P=A[i]*j-(a*o1[1]+b*o2[1])/q;Pf[i]=P;g[i]+=P+a*mu*sa*o1[2];g[i+1]+=-P+b*mu*sb*o2[2];
    if(H){double c=A[i]*jj/q-(a*o1[3]+b*o2[3])/(q*q),ka=a*mu*sa*o1[5]/q,kb=b*mu*sb*o2[5]/q;d[i]+=c-2*ka+a*mu*mu*o1[4];d[i+1]+=c+2*kb+b*mu*mu*o2[4];o_[i]=-c+ka-kb;}}
  return E;}
static int tri(int n,double sh){int i;double c;static double l[NM];for(i=0;i<n;i++){c=d[i]+sh*(fabs(d[i])+fabs(o_[i])+(i?fabs(o_[i-1]):0));if(i)c-=l[i-1]*o_[i-1];if(!(c>1e-14*fabs(d[i])))return 0;y[i]=-g[i];if(i)y[i]-=l[i-1]*y[i-1];if(i<n-1)l[i]=o_[i]/c;p[i]=c;}
  for(i=n-1;i>=0;i--){y[i]/=p[i];if(i<n-1)y[i]-=l[i]*y[i+1];}return 1;}
/* mesh from the borders R; x solved in place; u on borders */
int field(int n,const double*R,const double*m,double mu,double G_a0,double*x,double*u){static double c[NM],xn[NM],gs[NM],ys[NM];int i,k,h;double E,En;
  for(i=0;i<n;i++){c[i]=i?.5*(R[i]+R[i-1]):.5*R[0];V[i]=(R[i]*R[i]*R[i]-(i?R[i-1]*R[i-1]*R[i-1]:0))/3;src[i]=G_a0*m[i];}for(i=0;i<n-1;i++){D[i]=c[i+1]-c[i];A[i]=R[i]*R[i];}
  int fresh=0;for(k=0;k<200;k++){its++;if(!fresh)E=grad(n,x,mu,1);else E=En;fresh=0;double sh=0,g2=0,gn;while(!tri(n,sh)&&sh<1e8)sh=sh?sh*10:1e-6;for(i=0;i<n;i++){g2+=g[i]*g[i]/(d[i]);gs[i]=g[i];ys[i]=y[i];}double sl=0,t=1;for(i=0;i<n;i++)sl+=gs[i]*ys[i];
    static double ds[NM];double sc=0,hp=0;for(i=0;i<n;i++)sc+=fabs(src[i]*x[i]);memcpy(ds,d,n*8);for(h=0;h<30;h++){for(i=0;i<n;i++)xn[i]=x[i]+t*ys[i];En=grad(n,xn,mu,1);gn=0;for(i=0;i<n;i++)gn+=g[i]*g[i]/ds[i];if(En<=E+1e-4*t*sl||(fabs(En-E)<=1e-12*sc&&gn<=1.0001*g2)){hp=1;fresh=1;break;}t*=.5;}if(!hp&&-sl<=1e-10*sc){memcpy(xn,x,n*8);t=1;}
    double w=0;for(i=0;i<n-1;i++){double a=(xn[i]-xn[i+1])/D[i],b=(x[i]-x[i+1])/D[i],e=fabs(a-b)/(1e-2+fabs(a));if(e>w)w=e;}memcpy(x,xn,n*8);if(w<1e-5&&(t==1||-sl<=1e-13*sc))break;}
  if(k==200)bad++;for(i=0;i<n-1;i++)u[i]=(x[i]-x[i+1])/D[i];u[n-1]=0;if(!fresh)grad(n,x,mu,0);return k;}
/* push from the flux f at depth S: the pieces of the term inverted in closed form, the cap above UC */
static double uof(double f,double S){double sg=f<0?-1:1,u1,ux,j1,q,c,u;f=fabs(f);u1=u1of(S);ux=u1*u1/(1+u1);j1=ux;q=f/(1-th);if(q<1){u=q/(1-q);if(u<=ux)return sg*u;}
  c=f+th*j1;q=1-c;u=(sqrt(q*q+4*th*c)-q)/(2*th);if(q>0)u=2*c/(sqrt(q*q+4*th*c)+q);if(u<=u1)return sg*u;
  if(f<UC/(1+UC))return sg*f/(1-f);q=1+eps-eps*UC-f;c=f+eps*UC;return sg*(q>0?2*c/(q+sqrt(q*q+4*eps*c)):(sqrt(q*q+4*eps*c)-q)/(2*eps));}
static double gf[NM],gc[NM],gm[NM],gu[NM],gI[NM],gQ[NM];
/* grid of ng cells; xg: x on its nodes (kept between calls); u: push on the n shells */
int solve(int ng,double rin,int n,const double*R,const double*m,const double*q,double mu,double G_a0,double*xg,double*u){int i,k=0,it;double Q=0,Rn=R[n-1],dl=log(Rn/rin)/(ng-1),Qo=0,cum=0;
  for(i=0;i<ng;i++){gf[i]=i==ng-1?Rn:rin*exp(i*dl);while(k<n-1&&R[k]<gf[i])k++;{double a=k?R[k-1]:0,b=R[k],w=(gf[i]*gf[i]*gf[i]-a*a*a)/(b*b*b-a*a*a);Q=q[k]-m[k]*(1-(w>1?1:w));}gm[i]=Q-Qo;Qo=Q;gQ[i]=Q;gc[i]=i?.5*(gf[i]+gf[i-1]):.5*gf[0];}
  it=field(ng,gf,gm,mu,G_a0,xg,gu);for(i=0;i<ng;i++){cum+=G_a0*gm[i];gI[i]=i<ng-1?cum-Pf[i]:cum;}
  for(i=0;i<n-1;i++){double l=log(R[i]/rin)/dl,I,S;int a;if(l<0){double f=pow(R[i]/rin,3),z=mu*rin,y=gQ[0]>0?q[i]/gQ[0]:f;z=z*z/(1+z*z);if(y>1)y=1;I=gI[0]*(f+z*(y-f));}else{a=(int)l;if(a>ng-2)a=ng-2;double f=(pow(R[i],3)-pow(gf[a],3))/(pow(gf[a+1],3)-pow(gf[a],3));{double z=mu*(gf[a+1]-gf[a]),y,dq=gQ[a+1]-gQ[a];z=z*z/(1+z*z);y=dq>0?(q[i]-gQ[a])/dq:f;if(y<0)y=0;if(y>1)y=1;f+=z*(y-f);}I=gI[a]+f*(gI[a+1]-gI[a]);}
    a=l<0?0:(int)l;if(a>ng-2)a=ng-2;if(a>0&&R[i]<gc[a])a--;else if(a<ng-2&&R[i]>gc[a+1])a++;{double f=(R[i]-gc[a])/(gc[a+1]-gc[a]);if(f<0)f=0;if(f>1)f=1;S=mu*fabs(xg[a]+f*(xg[a+1]-xg[a]));}u[i]=uof((G_a0*q[i]-I)/(R[i]*R[i]),S);}
  u[n-1]=0;return it;}
typedef struct{double G,a0,Mb,ah,lam,ratio,X,rmin,sep,cdt,dtmax,tab0,dtab,push,box,Om,H0,rb0,xR;int n,nmob,nreg,ntab,ng,pad;}Par;
static double tab(const double*T,const Par*P,double t){double q=(t-P->tab0)/P->dtab;int i;if(q<0)q=0;if(q>P->ntab-1.001)q=P->ntab-1.001;i=(int)q;return T[i]+(q-i)*(T[i+1]-T[i]);}
/* from ta to tb. lost: energy lost per border; vin: largest inward speed; first: time of the first sticking of region shells. returns steps, <0 bad */
long advance(const Par*P,double ta,double tb,double*R,double*v,const double*m,const double*q,const double*Tmu,const double*Tw,double*x,double*u,double*lost,double*vin,double*first,double*info){
  static double ac[NM],b[NM],yy[NM],ww[NM],vv[NM],e2[NM],so[NM];static int cnt[NM];int i,k,n=P->n,M=P->nmob;double t=ta,h,mu,w;long st=0;
  for(i=0;i<M;i++)b[i]=.5*(m[i]+(i<n-1?m[i+1]:0));so[0]=1;for(i=1;i<n;i++)so[i]=so[i-1]*(1+P->sep);double qb=0;static double sb[NM],sr[NM];for(i=0;i<n;i++){qb+=m[i]/P->ratio;sb[i]=qb;if(i<P->nreg)sr[i]=qb;else sr[i]=i?sr[i-1]:0;}
#define ACC {mu=tab(Tmu,P,t);w=tab(Tw,P,t);double at=P->pad?cbrt(P->Om/(1-P->Om))*pow(sinh(1.5*sqrt(1-P->Om)*P->H0*t),2./3):1;solve(P->ng,.2,n,R,m,q,mu,P->G/P->a0,x,u);for(i=0;i<M;i++){double f=R[i]/(R[i]+P->ah),B=(P->ratio<1e29?sb[i]-w/P->X*sr[i]:0)+w*P->Mb*f*f;if(P->pad){double c=R[i]/at,e=c/P->xR;B=4*M_PI/3*P->rb0*c*c*c-w*P->Mb*(e<1?e*e*e:1)+w*P->Mb*f*f;}ac[i]=P->push*P->a0*u[i]-P->G*(q[i]+B)/(R[i]*R[i])+P->lam*R[i];}}
  its=bad=0;ACC;
  while(t<tb-1e-12){h=P->dtmax;for(i=0;i<M;i++){double au=fabs(u[i]),F=au/(1+au)+eps*CP(au),om=sqrt(P->a0*2*F/(R[i]*(1/((1+au)*(1+au))+(au>UC?eps:0)))+2*P->G*(q[i]+P->Mb*(R[i]>P->ah?1:R[i]*R[i]/P->ah/P->ah))/(R[i]*R[i]*R[i])*(R[i]>P->ah));double z=P->cdt/om;if(z<h)h=z;z=.75*P->cdt*(R[i]+.5)/(fabs(v[i])+1e-9);if(z<h)h=z;}
    if(.004*t<h&&!P->box)h=.004*t;if(t+h>tb)h=tb-t;
    for(i=0;i<M;i++){v[i]+=.5*h*ac[i];R[i]+=h*v[i];if(v[i]<-vin[i])vin[i]=-v[i];}
    for(i=0;i<M;i++)if(R[i]<P->rmin*so[i]){lost[i]+=.5*b[i]*v[i]*v[i]*(v[i]<0);R[i]=P->rmin*so[i];if(v[i]<0)v[i]=0;}
    k=0;for(i=0;i<M;i++){yy[k]=R[i]/so[i];ww[k]=b[i];vv[k]=v[i];cnt[k]=1;k++;while(k>1&&yy[k-1]<yy[k-2]){double W=ww[k-2]+ww[k-1];yy[k-2]=(yy[k-2]*ww[k-2]+yy[k-1]*ww[k-1])/W;vv[k-2]=(vv[k-2]*ww[k-2]+vv[k-1]*ww[k-1])/W;ww[k-2]=W;cnt[k-2]+=cnt[k-1];k--;}}
    {int a=0,j,l;for(j=0;j<k;j++){if(cnt[j]>1){for(l=a;l<a+cnt[j];l++){double z=v[l]-vv[j];lost[l]+=.5*b[l]*z*z+b[l]*ac[l]*(yy[j]*so[l]-R[l]);v[l]=vv[j];R[l]=yy[j]*so[l];}if(a<P->nreg&&*first<0)*first=t+h;}a+=cnt[j];}}
    if(M<n&&R[M-1]>=R[M])return -2;
    t+=h;st++;ACC;for(i=0;i<M;i++)v[i]+=.5*h*ac[i];if(bad>50)return -1;(void)e2;}
  info[0]=its;info[1]=bad;info[2]=mu;return st;}
double potential(int ng,int n,const double*x,const double*R,const double*m,const double*q,double mu,double G_a0){static double u[NM],xx[NM];memcpy(xx,x,ng*8);solve(ng,.2,n,R,m,q,mu,G_a0,xx,u);return grad(ng,xx,mu,0);}
void nodes(double*c){memcpy(c,gc,NM*8);}
