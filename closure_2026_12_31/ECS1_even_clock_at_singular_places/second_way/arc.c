/* arc.c : zero-mean-curvature slices as curves in the (t,R) plane (Painleve-Gullstrand-like form)
   ds^2 = -dt^2 + (dR + v dt)^2 + R^2 dOmega^2,  v = sqrt(F/R), F=2 m(t,R).
   Parameter sigma:  d sigma = cosh(chi) ds / R   (s = arc length), chi = boost of the slice against the dust.
     d del/d sig = R th           (del = t - ts(0), th = tanh chi)
     d lnR/d sig = 1 - v th
     d chi/d sig = R v_R + 2 v - 2 th ,   R v_R = (F_R - v^2)/(2 v)
   F_R = dF/dR at fixed t; the shell label r is found by solving R(t,r)=R (never integrated).
   extra: Mn = int rho cosh(chi) dV, Mr = int rho dV, lapse N with J=dN/dsig, s (arc length), Vol/4pi
*/
#include <math.h>
#include <string.h>
#define NV 9
typedef struct {int n; double b,a,ts0,F0;} Cl;
static void setc(Cl*c,int n,double b){c->n=n;c->b=b;c->a=n?3.0/(3.0+n):0.0;c->ts0=(2.0/3.0)*pow(b,1.5)*sqrt((1.0-c->a)/2.0);c->F0=2.0/(b*b*b*(1.0-c->a));}
static double ipow(double x,int n){double y=1;while(n-->0)y*=x;return y;}
static void fun(const Cl*c,double r,double*F,double*dF,double*lag,double*dts){
  double z=r/c->b,x=c->n?ipow(z,c->n):0.0,ax=c->a*x;
  *F=2.0*z*z*z*(1.0-ax)/(1.0-c->a);
  *dF=6.0*z*z*(c->n?(1.0-x):1.0)/(c->b*(1.0-c->a));
  *lag=c->ts0*expm1(-0.5*log1p(-ax));
  *dts=c->n? c->ts0*pow(1.0-ax,-1.5)*c->n*ax/(2.0*r):0.0;
}
/* solve 1.5 sqrt(F(r)) (lag(r)-del) = R^1.5 for r, starting near r0 */
static double shell(const Cl*c,double del,double R,double r0,int*bad){
  double target=1.5*log(R),lr=log(r0<c->b?r0:c->b),lo=-1e300,hi=1e300; int k;
  for(k=0;k<200;k++){
    double r=exp(lr),F,dF,lag,dts; fun(c,r,&F,&dF,&lag,&dts);
    double tau=lag-del;
    if(!(tau>0)||!(F>0)){ if(r>1.3*c->b){hi=lr;} else lo=lr; /* too small r when del>0 */
       double nl=(hi<1e299)?0.5*(lo+hi):lr+0.05; if(nl==lr) break; lr=nl; continue;}
    double g=log(1.5*sqrt(F)*tau)-target;
    double dg=r*(0.5*dF/F+dts/tau);
    double st=-g/dg;
    if(fabs(st)<=4e-16*(1+fabs(lr))) return exp(lr+st);      /* converged: test BEFORE any bracket move */
    if(g>0) {if(lr<hi) hi=lr;} else {if(lr>lo) lo=lr;}
    if(hi<1e299&&lo>-1e299&&hi-lo<4e-16*(1+fabs(lr))) return exp(lr);
    if(st>0.5) st=0.5; if(st<-0.5) st=-0.5;
    double nl=lr+st;
    if(nl<=lo||nl>=hi){ if(lo>-1e299&&hi<1e299) nl=0.5*(lo+hi);}
    if(nl==lr) return exp(lr);
    lr=nl;
  }
  if(k>=200) *bad=1;
  return exp(lr);
}
static void geom(const Cl*c,int vac,double del,double R,double*rg,double*v,double*FR,int*bad){
  if(vac){*v=sqrt(2.0/R);*FR=0.0;return;}
  double F,dF,lag,dts; double r=shell(c,del,R,*rg,bad); *rg=r;
  fun(c,r,&F,&dF,&lag,&dts);
  double Rp=R*(dF/(3.0*F)+(2.0/3.0)*dts/(lag-del));
  *v=sqrt(F/R); *FR=dF/Rp;
}
static void rhs(const Cl*c,int vac,const double*y,double*f,double*rg,int*bad){
  double R=exp(y[1]),v,FR,th=tanh(y[2]),sech=1.0/cosh(y[2]);
  geom(c,vac,y[0],R,rg,&v,&FR,bad);
  double rvr=(FR-v*v)/(2.0*v);
  double a=1.0-v*th, d=rvr+2.0*v-2.0*th;
  f[0]=R*th; f[1]=a; f[2]=d;
  f[3]=0.5*FR*R; f[4]=f[3]*sech;
  f[5]=y[6]; f[6]=-y[6]*(a+th*d)+y[5]*(6.0*(th-v)*(th-v)+0.5*FR*(1.0+th*th));
  f[7]=R*sech; f[8]=R*R*R*sech;
}
/* Dormand-Prince 5(4) */
static const double A21=1./5,A31=3./40,A32=9./40,A41=44./45,A42=-56./15,A43=32./9,A51=19372./6561,A52=-25360./2187,A53=64448./6561,A54=-212./729,
A61=9017./3168,A62=-355./33,A63=46732./5247,A64=49./176,A65=-5103./18656,B1=35./384,B3=500./1113,B4=125./192,B5=-2187./6784,B6=11./84,
E1=71./57600,E3=-71./16695,E4=71./1920,E5=-17253./339200,E6=22./525,E7=-1./40;
static int step(const Cl*c,int vac,const double*y,const double*k1,double h,double*yn,double*k7,double*rg,double*err,double rtol){
  double k2[NV],k3[NV],k4[NV],k5[NV],k6[NV],t[NV],r=*rg;int i,bad=0;
  for(i=0;i<NV;i++)t[i]=y[i]+h*A21*k1[i]; rhs(c,vac,t,k2,&r,&bad);
  for(i=0;i<NV;i++)t[i]=y[i]+h*(A31*k1[i]+A32*k2[i]); rhs(c,vac,t,k3,&r,&bad);
  for(i=0;i<NV;i++)t[i]=y[i]+h*(A41*k1[i]+A42*k2[i]+A43*k3[i]); rhs(c,vac,t,k4,&r,&bad);
  for(i=0;i<NV;i++)t[i]=y[i]+h*(A51*k1[i]+A52*k2[i]+A53*k3[i]+A54*k4[i]); rhs(c,vac,t,k5,&r,&bad);
  for(i=0;i<NV;i++)t[i]=y[i]+h*(A61*k1[i]+A62*k2[i]+A63*k3[i]+A64*k4[i]+A65*k5[i]); rhs(c,vac,t,k6,&r,&bad);
  for(i=0;i<NV;i++)yn[i]=y[i]+h*(B1*k1[i]+B3*k3[i]+B4*k4[i]+B5*k5[i]+B6*k6[i]); rhs(c,vac,yn,k7,&r,&bad);
  double e[NV],m=0,R=exp(y[1]);
  for(i=0;i<NV;i++)e[i]=h*(E1*k1[i]+E3*k3[i]+E4*k4[i]+E5*k5[i]+E6*k6[i]+E7*k7[i]);
  double sc[NV]={R,1,1,1e300,1e300,fabs(y[5])+fabs(y[6])+1e-300,fabs(y[5])+fabs(y[6])+1e-300,1e300,1e300};
  int nc=7;
  for(i=0;i<nc;i++){double q=fabs(e[i])/(rtol*sc[i]); if(!(q<=m))m=q;}
  *err=m; *rg=r;
  for(i=0;i<3;i++) if(!isfinite(yn[i])||!isfinite(k7[i])) return 1;
  return bad;
}
/* integrate. dir=+1 outward, -1 inward. stops:
   1: r reaches rstop (outward: from below, inward: from above), 2: R falls under Rstop, 3: |chi|>chimax, 4: sigma range used up, 5: too many steps/step too small, 6: dR/ds changes sign (only if stopthroat)
   out rows: sigma,del,R,chi,r,v,FR,Mn,Mr,N,J,s,V  (13 numbers)                                                  */
int integ(int n,double b,int vac,double*y,double*rg,int dir,double sigmax,double rstop,double Rstop,double chimax,int stopthroat,double rtol,double hmax,
          long maxsteps,double*out,long maxout,long stride,long*nout,double*sigend,long*nsteps){
  Cl c; setc(&c,n,b); double k1[NV],k7[NV],yn[NV]; int bad=0; double sig=0,h=1e-3*dir,err; long ns=0,no=0; int code=5;
  rhs(&c,vac,y,k1,rg,&bad);
  double a0=k1[1];
  #define PUT() do{ if(out&&no<maxout){double v_,F_,r_=*rg;int bb=0;geom(&c,vac,y[0],exp(y[1]),&r_,&v_,&F_,&bb);double*o=out+13*no;o[0]=sig;o[1]=y[0];o[2]=exp(y[1]);o[3]=y[2];o[4]=vac?0:r_;o[5]=v_;o[6]=F_;o[7]=y[3];o[8]=y[4];o[9]=y[5];o[10]=y[6];o[11]=y[7];o[12]=y[8];no++;} }while(0)
  PUT();
  while(ns<maxsteps){
    if(fabs(h)>hmax) h=hmax*dir;
    if(fabs(sig)+fabs(h)>sigmax) h=(sigmax-fabs(sig))*dir;
    double rn=*rg; int bd=step(&c,vac,y,k1,h,yn,k7,&rn,&err,rtol);
    if(bd||!(err<=1.0)){ double f=bd?0.2:0.9*pow(err,-0.2); if(!(f>0.1))f=0.1; if(f>0.9)f=0.9; h*=f; if(fabs(h)<1e-15*(1+fabs(sig))){code=5;break;} continue; }
    /* event: shell label */
    int ev=0;
    if(!vac && ((dir>0&&rn>=rstop)||(dir<0&&rn<=rstop))) ev=1;
    if(exp(yn[1])<=Rstop && dir*0==0 && exp(y[1])>Rstop) ev=2;
    if(vac && dir>0 && exp(yn[1])>=rstop) ev=1;             /* in vacuum rstop means R */
    if(stopthroat && k7[1]*a0<0) ev=6;
    if(ev){
      double lo=0,hi=h; int it;
      double yy[NV],kk[NV],rr,e2;
      for(it=0;it<200;it++){ double mid=0.5*(lo+hi); rr=*rg; step(&c,vac,y,k1,mid,yy,kk,&rr,&e2,rtol);
        int in=(ev==1)?( vac? exp(yy[1])>=rstop : (dir>0?rr>=rstop:rr<=rstop)) : (ev==2? exp(yy[1])<=Rstop : kk[1]*a0<0);
        if(in) hi=mid; else lo=mid; if(fabs(hi-lo)<1e-16*(1+fabs(hi))) break; }
      step(&c,vac,y,k1,hi,yy,kk,&rr,&e2,rtol);
      memcpy(y,yy,sizeof yy); *rg=rr; sig+=hi; ns++; code=ev; break;
    }
    memcpy(y,yn,sizeof yn); memcpy(k1,k7,sizeof k7); *rg=rn; sig+=h; ns++;
    if(stride>0 && ns%stride==0) PUT();
    if(fabs(y[2])>chimax){code=3;break;}
    if(fabs(sig)>=sigmax*(1-1e-15)){code=4;break;}
    double f=(err>0)?0.9*pow(err,-0.2):5.0; if(f>5)f=5; if(f<0.2)f=0.2; h*=f;
  }
  PUT();
  *nout=no; *sigend=sig; *nsteps=ns; return code;
}
/* radial light rays in the same plane: dR/dt = e - v, e=+1 outgoing, -1 ingoing; dirt=+1 forward in t, -1 backward.
   parameter lam: dt = dirt R/(1+v) dlam.  state: del, lnR, lnw  (w = frequency seen by the dust: dlnw/dt = v_R for radial rays)
   stops 1: shell label reaches rstop (from below if dr/dlam>0, from above otherwise), 2: R falls to Rstop, 4: lam used up, 5: failure */
#define NR 3
static void rayrhs(const Cl*c,int vac,const double*y,double*f,double*rg,int e,int dirt,int*bad){
  double R=exp(y[1]),v,FR; geom(c,vac,y[0],R,rg,&v,&FR,bad);
  double rvr=(FR-v*v)/(2*v), w=dirt/(1+v);
  f[0]=w*R; f[1]=w*(e-v); f[2]=w*rvr;
}
static double raystep(const Cl*c,int vac,const double*y,const double*k1,double h,double*yn,double*k7,double*rg,int e,int dirt,double rtol,int*bad){
  double k2[NR],k3[NR],k4[NR],k5[NR],k6[NR],t[NR],r=*rg;int i;
  for(i=0;i<NR;i++)t[i]=y[i]+h*A21*k1[i]; rayrhs(c,vac,t,k2,&r,e,dirt,bad);
  for(i=0;i<NR;i++)t[i]=y[i]+h*(A31*k1[i]+A32*k2[i]); rayrhs(c,vac,t,k3,&r,e,dirt,bad);
  for(i=0;i<NR;i++)t[i]=y[i]+h*(A41*k1[i]+A42*k2[i]+A43*k3[i]); rayrhs(c,vac,t,k4,&r,e,dirt,bad);
  for(i=0;i<NR;i++)t[i]=y[i]+h*(A51*k1[i]+A52*k2[i]+A53*k3[i]+A54*k4[i]); rayrhs(c,vac,t,k5,&r,e,dirt,bad);
  for(i=0;i<NR;i++)t[i]=y[i]+h*(A61*k1[i]+A62*k2[i]+A63*k3[i]+A64*k4[i]+A65*k5[i]); rayrhs(c,vac,t,k6,&r,e,dirt,bad);
  for(i=0;i<NR;i++)yn[i]=y[i]+h*(B1*k1[i]+B3*k3[i]+B4*k4[i]+B5*k5[i]+B6*k6[i]); rayrhs(c,vac,yn,k7,&r,e,dirt,bad);
  double R=exp(y[1]),er0=h*(E1*k1[0]+E3*k3[0]+E4*k4[0]+E5*k5[0]+E6*k6[0]+E7*k7[0])/(rtol*R),er1=h*(E1*k1[1]+E3*k3[1]+E4*k4[1]+E5*k5[1]+E6*k6[1]+E7*k7[1])/rtol;
  *rg=r; double m=fabs(er0); if(!(fabs(er1)<=m)) m=fabs(er1); 
  for(i=0;i<NR;i++) if(!isfinite(yn[i])||!isfinite(k7[i])) *bad=1;
  return m;
}
int ray(int n,double b,int vac,double*y,double*rg,int e,int dirt,double lmax,double rstop,double Rstop,double rtol,long maxsteps,double*out,long maxout,long stride,long*nout,long*nsteps){
  Cl c; setc(&c,n,b); double k1[NR],k7[NR],yn[NR],h=1e-3,lam=0; long ns=0,no=0; int code=5,bad=0;
  rayrhs(&c,vac,y,k1,rg,e,dirt,&bad); long tries=0;
  while(ns<maxsteps && tries<20*maxsteps){
    tries++;
    if(h>0.25)h=0.25; if(lam+h>lmax)h=lmax-lam;
    double rn=*rg; bad=0; double err=raystep(&c,vac,y,k1,h,yn,k7,&rn,e,dirt,rtol,&bad);
    if(bad||!(err<=1.0)){ double f=bad?0.2:0.9*pow(err,-0.2); if(!(f>0.1))f=0.1; if(f>0.9)f=0.9; h*=f; if(h<1e-15*(1+lam)){code=5;break;} continue; }
    int ev=0;
    if(!vac&&((dirt>0&&*rg<rstop&&rn>=rstop)||(dirt<0&&*rg>rstop&&rn<=rstop))) ev=1;
    if(vac&&((dirt>0&&exp(y[1])<rstop&&exp(yn[1])>=rstop))) ev=1;
    if(exp(yn[1])<=Rstop) ev=2;
    if(ev){ double lo=0,hi=h,yy[NR],kk[NR],rr; int it,bb=0;
      for(it=0;it<100;it++){ double mid=0.5*(lo+hi); rr=*rg; raystep(&c,vac,y,k1,mid,yy,kk,&rr,e,dirt,rtol,&bb);
        int in=(ev==1)?(vac?exp(yy[1])>=rstop:(dirt>0?rr>=rstop:rr<=rstop)):(exp(yy[1])<=Rstop);
        if(in)hi=mid; else lo=mid; if(hi-lo<1e-16*(1+hi))break; }
      rr=*rg; raystep(&c,vac,y,k1,hi,yy,kk,&rr,e,dirt,rtol,&bb); memcpy(y,yy,sizeof yy); *rg=rr; lam+=hi; ns++; code=ev; }
    else { memcpy(y,yn,sizeof yn); memcpy(k1,k7,sizeof k7); *rg=rn; lam+=h; ns++; }
    if(out&&stride>0&&(ns%stride==0||ev)&&no<maxout){double*o=out+6*no;double v,FR,rr=*rg;int bb=0;geom(&c,vac,y[0],exp(y[1]),&rr,&v,&FR,&bb);o[0]=y[0];o[1]=exp(y[1]);o[2]=vac?0:rr;o[3]=v;o[4]=FR;o[5]=y[2];no++;}
    if(ev)break;
    if(lam>=lmax){code=4;break;}
    double f=(err>0)?0.9*pow(err,-0.2):5.0; if(f>5)f=5; if(f<0.2)f=0.2; h*=f;
  }
  *nout=no;*nsteps=ns; return code;
}
double shell_of(int n,double b,double del,double R,double r0){Cl c;setc(&c,n,b);int bad=0;return shell(&c,del,R,r0,&bad);}
