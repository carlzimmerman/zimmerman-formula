/* BRK1 blind: one companion on its orbit in a growing round host (NFW halo + Hernquist stars), braked (Chandrasekhar) and stripped.
   Units kpc, km/s, solar masses; time in kpc/(km/s) = 0.9778 Gyr. Own code. */
#include <math.h>
#include <stdlib.h>
#define G 4.30091e-6
static double mu(double c){return log1p(c)-c/(1+c);}
/* table: enclosed-mass shape of an NFW companion against its mean density q = mu(y)/y^3, even steps in ln q */
#define NT 6000
static double lm0[NT],Q0,DQ; static int ready=0;
static double lqy(double ly){ double y=exp(ly); double m=y<1e-3?y*y/2-2*y*y*y/3:mu(y); return log(m)-3*ly; }
static void tab(void){ Q0=lqy(5); double Q1=lqy(-12); DQ=(Q1-Q0)/(NT-1); for(int i=0;i<NT;i++){ double q=Q0+i*DQ,a=-12.5,b=5.5; for(int k=0;k<60;k++){double c=(a+b)/2; if(lqy(c)>q)a=c; else b=c;} double y=exp((a+b)/2); lm0[i]=q+3*(a+b)/2; (void)y; } ready=1; }
static double mofq(double q){ double u=(log(q)-Q0)/DQ; if(u<0)u=0; if(u>NT-1.001)u=NT-1.001; int i=(int)u; u-=i; return exp(lm0[i]+u*(lm0[i+1]-lm0[i])); }
static double FX(double X){ if(X<0.03) return 4/(3*sqrt(M_PI))*X*X*X; return erf(X)-2*X/sqrt(M_PI)*exp(-X*X); }
/* host track arrays, equal steps dT from T0: Mv, rs, m0 (NFW mass unit), Ms, as */
void prep(void){ if(!ready)tab(); }
/* out: final distance (kpc; -1 merged, -2 stripped), final mass share, closest approach */
void orbits(int n,const double*t0,const double*r0,const double*vr0,const double*vt0,const double*msat,const double*csat,const double*rvsat,
  int nT,double T0,double dT,const double*Mv,const double*rs,const double*m0,const double*Ms,const double*as,
  double tend,double K,double S,double alpha,double lost,double rmerge,double eta,double*rf,double*mf,double*rp,long*nstep)
{
  prep(); long ns=0;
  for(int i=0;i<n;i++){
    double x=r0[i],y=0,vx=vr0[i],vy=vt0[i],t=t0[i],m=msat[i],rmin=x; double rss=rvsat[i]/csat[i],m0s=msat[i]/mu(csat[i]); int end=0;
    for(long k=0;k<400000;k++){
      double u=(t-T0)/dT; int j=(int)u; if(j<0)j=0; if(j>nT-2)j=nT-2; double w=u-j;
      double MV=Mv[j]+w*(Mv[j+1]-Mv[j]),RS=rs[j]+w*(rs[j+1]-rs[j]),M0=m0[j]+w*(m0[j+1]-m0[j]),MS=Ms[j]+w*(Ms[j+1]-Ms[j]),A=as[j]+w*(as[j+1]-as[j]);
      double r=sqrt(x*x+y*y); if(r<0.05)r=0.05; double s=r/RS; double Me=M0*(log1p(s)-s/(1+s))+MS*r*r/((r+A)*(r+A));
      double tn=sqrt(r*r*r/(G*Me)),dt=eta*tn; double v=sqrt(vx*vx+vy*vy); double d2=0.25*eta*20*r/(v+1e-9)*0.2; if(dt>d2)dt=d2; int last=0; if(t+dt>=tend){dt=tend-t;last=1;}
      /* kick half */
      double g=G*Me/(r*r*r); vx-=0.5*dt*g*x; vy-=0.5*dt*g*y;
      x+=dt*vx; y+=dt*vy; r=sqrt(x*x+y*y); if(r<0.05)r=0.05; if(r<rmin)rmin=r;
      s=r/RS; Me=M0*(log1p(s)-s/(1+s))+MS*r*r/((r+A)*(r+A)); g=G*Me/(r*r*r); vx-=0.5*dt*g*x; vy-=0.5*dt*g*y;
      double rh=M0/(4*M_PI*r*(r+RS)*(r+RS)),rst=MS*A/(2*M_PI*r*(r+A)*(r+A)*(r+A));
      v=sqrt(vx*vx+vy*vy);
      if(K>0||S>0){ double Vm=sqrt(0.21622*G*M0/RS),ls=log(s),sg=Vm*1.4393*exp(0.354*ls)/(1+1.1756*exp(0.725*ls)); double X=v/(1.41421356*sg);
        double lnL=log1p(MV/m); double ka=4*M_PI*G*G*m*lnL*(K*rh+S*rst)*FX(X)/(v*v*v); double q=exp(-ka*dt); vx*=q; vy*=q; v*=q; }
      if(alpha>0){ double vc2=G*Me/r,l=(x*vy-y*vx)/r; double ge=2-4*M_PI*r*r*r*(rh+rst)/Me+l*l/vc2; if(ge<0.2)ge=0.2;
        double q=ge*Me/(r*r*r)*rss*rss*rss/m0s; double mt=m0s*mofq(q); if(m>mt) m-=(m-mt)*(1-exp(-alpha*dt/(1.5708*sqrt(r*r*r/(G*Me))))); 
        if(m<lost*msat[i]){end=-2;break;} }
      if(r<4*rmerge && (K>0||S>0)){ /* merged: energy of a circular orbit at rmerge */
        double sm=rmerge/RS; double phi=-G*M0*log1p(s)/r-G*MS/(r+A),phm=-G*M0*log1p(sm)/rmerge-G*MS/(rmerge+A); double Mm=M0*(log1p(sm)-sm/(1+sm))+MS*rmerge*rmerge/((rmerge+A)*(rmerge+A));
        if(0.5*v*v+phi<phm+0.5*G*Mm/rmerge){end=-1;break;} }
      t+=dt; ns++; if(last)break;
    }
    rf[i]=end?end:sqrt(x*x+y*y); mf[i]=m/msat[i]; rp[i]=rmin;
  }
  *nstep=ns;
}
