/* DWP1 blind second program: pair orbits in the plane, Cartesian x,y.
   Units kpc, km/s; time in kpc/(km/s). Dormand-Prince 5(4), adaptive.
   Pull given as a table of g/r (softened) against 0.5*ln(r^2+eps^2), cubic interpolation. */
#include <math.h>
typedef struct { const double *f; int n; double x0, dx, eps2, H0, Om, OL; int mean, lam; double hdot, tm; } P;
static double pull_over_r(const P*p,double r2){
  double x=(0.5*log(r2+p->eps2)-p->x0)/p->dx; int i=(int)floor(x);
  if(i<1)i=1; if(i>p->n-3)i=p->n-3;
  double u=x-i; if(u>1)u=1; if(u<0)u=0; const double*f=p->f+i;
  double m0=0.5*(f[1]-f[-1]), m1=0.5*(f[2]-f[0]);
  double u2=u*u,u3=u2*u;
  return (2*u3-3*u2+1)*f[0]+(u3-2*u2+u)*m0+(-2*u3+3*u2)*f[1]+(u3-u2)*m1;
}
static void rhs(const P*p,double t,const double*s,double*d){
  double r2=s[0]*s[0]+s[1]*s[1];
  double k=-pull_over_r(p,r2);
  if(p->mean){ double sh=sinh(1.5*sqrt(p->OL)*p->H0*t); k-=0.5*p->H0*p->H0*p->OL/(sh*sh);} /* Om/(2a^3)=OL/(2 sinh^2) */
  if(p->lam) k+=p->OL*p->H0*p->H0;
  double q=(p->hdot!=0.0)? p->hdot/r2:0.0;     /* torque hdot = r * a_t */
  d[0]=s[2]; d[1]=s[3];
  d[2]=k*s[0]-q*s[1]; d[3]=k*s[1]+q*s[0];
}
static const double A[7][6]={{0},{1./5},{3./40,9./40},{44./45,-56./15,32./9},
 {19372./6561,-25360./2187,64448./6561,-212./729},
 {9017./3168,-355./33,46732./5247,49./176,-5103./18656},
 {35./384,0,500./1113,125./192,-2187./6784,11./84}};
static const double C[7]={0,.2,.3,.8,8./9,1,1};
static const double E[7]={71./57600,0,-71./16695,71./1920,-17253./339200,22./525,-1./40};
/* integrate from t to t1. If stopmax: stop at first outward->inward turn, return 1 with *tt,*rr */
static int go(const P*p,double*s,double t,double t1,double tol,int stopmax,double*tt,double*rr,long*ns){
  double k[7][4],y[4],h=1e-3*(t1-t)+1e-12; if(h>0.02*t)h=0.02*t;
  rhs(p,t,s,k[0]);
  double dot0=s[0]*s[2]+s[1]*s[3];
  while(t<t1){
    int last=0; if(t+h>=t1){h=t1-t;last=1;}
    for(int i=1;i<7;i++){ for(int j=0;j<4;j++){double a=0;for(int m=0;m<i;m++)a+=A[i][m]*k[m][j];y[j]=s[j]+h*a;} rhs(p,t+C[i]*h,y,k[i]); }
    double e[4]; for(int j=0;j<4;j++){e[j]=0;for(int m=0;m<7;m++)e[j]+=E[m]*k[m][j];e[j]*=h;}
    double r=sqrt(s[0]*s[0]+s[1]*s[1]), v=sqrt(s[2]*s[2]+s[3]*s[3]);
    double er=hypot(e[0],e[1])/(tol*(r+0.5)), ev=hypot(e[2],e[3])/(tol*(v+1.0));
    double err=er>ev?er:ev; (*ns)++; if(!(err<1e30))err=1e30;
    if(err<=1.0){
      double dot1=y[0]*y[2]+y[1]*y[3];
      if(stopmax&&dot0>0&&dot1<=0){ /* root of r.v by Hermite interpolation and bisection */
        double lo=0,hi=1; double q[4];
        for(int b=0;b<50;b++){ double u=.5*(lo+hi),u2=u*u,u3=u2*u;
          for(int j=0;j<4;j++) q[j]=(2*u3-3*u2+1)*s[j]+(u3-2*u2+u)*h*k[0][j]+(-2*u3+3*u2)*y[j]+(u3-u2)*h*k[6][j];
          if(q[0]*q[2]+q[1]*q[3]>0)lo=u;else hi=u; }
        *tt=t+h*hi; *rr=hypot(q[0],q[1]); return 1; }
      t+=h; for(int j=0;j<4;j++){s[j]=y[j];k[0][j]=k[6][j];} dot0=dot1; if(last)break;
    }
    double fac=0.9*pow(err+1e-12,-0.2); if(fac>5)fac=5; if(fac<0.2)fac=0.2; h*=fac;
  }
  *tt=t1; *rr=hypot(s[0],s[1]); return 0;
}
/* out per orbit: r, vr, vt, rm, tm, last relative change of rm in the iteration */
long orbits(int n,const double*ri,const double*eta,int nt,double x0,double dx,double eps2,const double*f,
            double H0,double Om,double ts,double t0,int mean,int lam,int nit,double tol,double*out){
  P p={f,nt,x0,dx,eps2,H0,Om,1-Om,mean,lam,0,0}; long ns=0;
  double Hs=H0*sqrt(1-Om)/tanh(1.5*sqrt(1-Om)*H0*ts);
  for(int i=0;i<n;i++){
    double s[4],rm=0,tm=t0,hf=0,ch=0,rmo;
    for(int it=0;it<=nit;it++){
      if(it>0) hf=eta[i]*rm*rm*sqrt(pull_over_r(&p,rm*rm));  /* sqrt(a r) r, a=(g/r) r */
      s[0]=ri[i];s[1]=0;s[2]=Hs*ri[i];s[3]=hf*ts/tm/ri[i];
      p.hdot=hf/tm; rmo=rm; double tt,rr;
      if(it>0){ /* the torque lasts to the assumed tm only */
        double tmo=tm; int got=go(&p,s,ts,tmo,tol,1,&tt,&rr,&ns);
        if(!got&&tmo<t0){p.hdot=0; go(&p,s,tmo,t0,tol,1,&tt,&rr,&ns);}
      } else { p.hdot=0; go(&p,s,ts,t0,tol,1,&tt,&rr,&ns);}
      rm=rr;tm=tt; if(it>0)ch=fabs(rm-rmo)/rm;
      if(eta[i]==0)break; if(it>0&&ch<1e-4)break;
    }
    hf=eta[i]*rm*rm*sqrt(pull_over_r(&p,rm*rm));
    s[0]=ri[i];s[1]=0;s[2]=Hs*ri[i];s[3]=hf*ts/tm/ri[i]; double tt,rr;
    p.hdot=hf/tm; go(&p,s,ts,tm,tol,0,&tt,&rr,&ns);
    p.hdot=0; if(tm<t0)go(&p,s,tm,t0,tol,0,&tt,&rr,&ns);
    double r=hypot(s[0],s[1]); double*o=out+6*i;
    o[0]=r;o[1]=(s[0]*s[2]+s[1]*s[3])/r;o[2]=fabs(s[0]*s[3]-s[1]*s[2])/r;o[3]=rm;o[4]=tm;o[5]=ch;
  }
  return ns;
}
/* plain run from a given state, no expansion terms, for the checks */
long plain(const double*s0,double t1,int nt,double x0,double dx,double eps2,const double*f,double tol,double*s){
  P p={f,nt,x0,dx,eps2,0.0674,0.315,0.685,0,0,0,0}; long ns=0; double a,b;
  for(int j=0;j<4;j++)s[j]=s0[j]; go(&p,s,1e-3,1e-3+t1,tol,0,&a,&b,&ns); return ns; }
