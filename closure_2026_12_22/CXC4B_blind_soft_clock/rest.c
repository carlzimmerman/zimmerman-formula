/* CXC4 blind: the soft clock at rest in a round cluster. Centre outward; the edge R is where the clock outside, without charge, dies away. */
#include <math.h>
#define PI4 12.566370614359172
static double mu,th,a0,G,Mg,rc,mg,eps,gn;static int plain;
static double Sof(double u){double k=u/(1+u);double e=u<.01?u*u*u*(2./3-1.25*u+1.8*u*u):u-log1p(u)-.5*k*k;return sqrt(2*th*e);}
static double u1x(double S){double l=-20,h=14;for(int i=0;i<50;i++){double m=.5*(l+h);if(Sof(exp(m))<S)l=m;else h=m;}return exp(.5*(l+h));}
static double TT[20002],tth=-1;
static double u1of(double S){if(tth!=th){for(int i=0;i<=20001;i++)TT[i]=log(u1x(exp(-14+i*.0013)));tth=th;}if(S<1e-6)S=1e-6;double q=(log(S)+14)/.0013;int i=q;if(i>20000)i=20000;q-=i;return exp(TT[i]*(1-q)+TT[i+1]*q);}
static double rg(double r){return r<=1?Mg*gn/(1+r*r/rc/rc):0;}
static double mgas(double r){if(r>1)r=1;return Mg*gn*PI4*rc*rc*(r-rc*atan(r/rc));}
static double gg(double r,double mc){return G*(mc+mgas(r))/(r*r)+G*mg*r/pow(r*r+eps*eps,1.5);}
/* density of the clock where it is held: Xi' = Phi' */
static double Nof(double r,double mc,double Xi){double rest=rg(r)+3*mg*eps*eps/(PI4*pow(r*r+eps*eps,2.5));
  if(plain)return -mu*mu*Xi/(PI4*G);if(Xi>=0)return 0;
  double g=gg(r,mc),u=g/a0,S=mu*fabs(Xi)/a0,u1=u1of(S),uc=u1*u1/(1+u1),s,w,fu,fS=0;
  if(u<uc){s=th*u/(1+u);w=1;fu=(1-th)/((1+u)*(1+u));}
  else if(u<u1){s=th*(uc-u*u/(1+u));w=(u1-u)/(u1-uc);double q=1/((1+u)*(1+u));fu=q+th*(1-q);double q1=1+u1;fS=-th*(u1*u1+2*u1)/(q1*q1)*(S/th)/(u1*u1*(2+u1)/(q1*q1*q1));}
  else{s=0;w=0;fu=1/((1+u)*(1+u));}
  double f=u/(1+u)-s;double rhs=a0*fS*(-mu*u)+fu*(PI4*G*rest-2*g/r)+2*a0*f/r-mu*mu*w*Xi;return rhs/(1-fu)/(PI4*G);}
static double uofF(double f,double S,double*w){double u1=u1of(S),uc=u1*u1/(1+u1),u=f/(1-th-f);*w=1;if(f<1-th&&u<uc)return u;
  double k=f+th*uc;/* th u^2 + (1-k) u - k = 0 */ u=(-(1-k)+sqrt((1-k)*(1-k)+4*th*k))/(2*th);if(u<u1){*w=(u1-u)/(u1-uc);return u;}*w=0;return f<1?f/(1-f):1e9;}
/* outside: +1 the clock overshoots zero, -1 it turns back */
static int out(double R,double Xi,double u,double*xs,double*us,double*rs,int*n){double S=mu*fabs(Xi)/a0,u1=u1of(S),uc=u1*u1/(1+u1),s=u<uc?th*u/(1+u):u<u1?th*(uc-u*u/(1+u)):0;
  double F=R*R*(u/(1+u)-s),r=R,h=.001;*n=0;while(r<R+1.5){double k[2],x=Xi,f=F,w;if(rs){rs[*n]=r;xs[*n]=x;us[*n]=uofF(f/(r*r),mu*fabs(x)/a0,&w);(*n)++;}
    double ua=uofF(f/(r*r),mu*fabs(x)/a0,&w);k[0]=a0*ua;k[1]=r*r*mu*mu*w*x/a0;double rm=r+h/2,xm=x+k[0]*h/2,fm=f+k[1]*h/2;if(xm>=0)return 1;if(fm<=0)return -1;
    ua=uofF(fm/(rm*rm),mu*fabs(xm)/a0,&w);Xi=x+h*a0*ua;F=f+h*rm*rm*mu*mu*w*xm/a0;r+=h;if(Xi>=0)return 1;if(F<=0)return -1;}return -1;}
/* returns number of points; r,N,mc,Xi,u out. info: R, Mc, edge density */
int rest(double mu_,double th_,double a_,double G_,int pl,double Xic,double Mg_,double rc_,double mg_,double eps_,double*r,double*N,double*mc,double*Xi,double*info,double*ro,double*xo,double*uo,int*no){
  mu=mu_;th=th_;a0=a_;G=G_;plain=pl;Mg=Mg_;rc=rc_;mg=mg_;eps=eps_;gn=1/(PI4*rc*rc*(1-rc*atan(1/rc)));double h=.001;int n=0;
  double x=Xic,m=0,q=h;double N0=plain?-mu*mu*x/(PI4*G):((1-th)*PI4*G*(rg(0)+3*mg/(PI4*eps*eps*eps))-mu*mu*x)/(th*PI4*G);m=PI4/3*N0*h*h*h;x+=.5*h*gg(h,m);
  while(q<2.5&&n<5000){double k=Nof(q,m,x);if(x>=0||k<=0)break;r[n]=q;N[n]=k;mc[n]=m;Xi[n]=x;n++;double qm=q+h/2,mm=m+h/2*PI4*q*q*k,xm=x+h/2*gg(q,m);double k2=Nof(qm,mm,xm);if(k2<0)k2=0;m+=h*PI4*qm*qm*k2;x+=h*gg(qm,mm);q+=h;}
  int i=n-1;if(!plain){int a=4,b=n-1,d;if(out(r[b],Xi[b],gg(r[b],mc[b])/a0,0,0,0,&d)<0)a=b;else while(b-a>1){int c=(a+b)/2;if(out(r[c],Xi[c],gg(r[c],mc[c])/a0,0,0,0,&d)>0)b=c;else a=c;}i=a;out(r[i],Xi[i],gg(r[i],mc[i])/a0,xo,uo,ro,no);}
  info[0]=r[i];info[1]=mc[i];info[2]=N[i];info[3]=Xi[i];return i+1;}
