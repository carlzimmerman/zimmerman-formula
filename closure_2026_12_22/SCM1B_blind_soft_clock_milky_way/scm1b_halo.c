/* SCM1B, blind second program: halos of the clock that is soft where it is held.
   Scaled units: x = mu r, S = mu W, masses times m^2 (m = mu r_M). Then m enters only through the ordinary mass, m^2.
   f = u - H_u is the clock's flux; gap and outside: (x^2 f)' = -x^2 S w, S' = -u; charge at rest: u = M/x^2, (x^2 H_u)' = +x^2 S w. */
#include <math.h>
static double th; static const double *TU; static int nT; static double T0,dT;      /* ln u1 against ln[S^2/(2 theta)] */
static const double *TD; static int nx,nS; static double X0,dX,S0,dS;               /* ln u of the dying outside solution, (ln x, ln S) */
void setup(double theta,const double*tu,int n,double t0,double dt,const double*td,int nx_,double x0,double dx,int ns_,double s0,double ds){
  th=theta;TU=tu;nT=n;T0=t0;dT=dt;TD=td;nx=nx_;X0=x0;dX=dx;nS=ns_;S0=s0;dS=ds;}
double u1_of(double S){ double t=(log(S*S/(2*th))-T0)/dT; int i=(int)t; if(i<0)i=0; if(i>nT-2)i=nT-2; t-=i; return exp(TU[i]*(1-t)+TU[i+1]*t); }
static double wt(double u,double u1,double uc){ return u<uc?1:(u<u1?(u1-u)/(u1-uc):0); }
double u_from_f(double z,double S,double*w){                    /* invert the flux */
  double u1=u1_of(S),uc=u1*u1/(1+u1),u;
  if(z<=(1-th)*uc/(1+uc)){ double F=z/(1-th); u=F/(1-F);} 
  else if(z<u1/(1+u1)){ double A=z+th*uc,b=1-A; u=2*A/(b+sqrt(b*b+4*th*A)); }
  else u=z<1?z/(1-z):1e9;
  *w=wt(u,u1,uc); return u; }
double u_from_H(double h,double S,double*w){                    /* invert H_u */
  double u1=u1_of(S),uc=u1*u1/(1+u1),u,a;
  if(h<=uc*(uc+th)/(1+uc)){ double b=th-h; u=(-b+sqrt(b*b+4*h))/2; }
  else { a=h<uc?(h-th*uc)/(1-th):h; u=(a+sqrt(a*a+4*a))/2; }
  *w=wt(u,u1,uc); return u; }
double udec(double x,double S){                                  /* outside solution that dies away */
  double a=(log(x)-X0)/dX,b=(log(S)-S0)/dS; int i=(int)a,j=(int)b;
  if(i<0)i=0; if(i>nx-2)i=nx-2; if(j<0)j=0; if(j>nS-2)j=nS-2; a-=i;b-=j;
  const double*p=TD+(long)i*nS+j,*q=p+nS; return exp((1-a)*((1-b)*p[0]+b*p[1])+a*((1-b)*q[0]+b*q[1])); }
static double law(double m2,double x){ double a=m2/(x*x); return (a+sqrt(a*a+4*a))/2; }
static double depth(double m2,double a,double b){ int n=60; double h=log(b/a)/n,s=0; for(int i=0;i<=n;i++){double x=a*exp(i*h); s+=(i==0||i==n?1:(i%2?4:2))*law(m2,x)*x;} return s*h/3; }
static int soft_inside(double m2,double xc,double Sc){            /* u above u1 everywhere inside xc ? */
  double S=Sc,x=xc; for(int i=0;i<40;i++){ double xn=x*0.9; S+=(law(m2,x)+law(m2,xn))/2*(x-xn); x=xn; if(law(m2,x)<u1_of(S)*0.999999) return 0; } return 1; }
/* one step of either equation in ln x. y0 = S, y1 = x^2 f (gap) or x^2 H_u (rest) */
static void rhs(int rest,double x,double S,double Y,double*dSx,double*dY,double*u){
  double w; if(S<1e-12)S=1e-12; if(Y<0)Y=0; *u=rest?u_from_H(Y/(x*x),S,&w):u_from_f(Y/(x*x),S,&w);
  *dSx=-*u*x; *dY=(rest?1:-1)*x*x*x*S*w; }
static double step(int rest,double*x,double*S,double*Y,double h){
  double k1,l1,k2,l2,k3,l3,k4,l4,u,xm=*x*exp(h/2),xe=*x*exp(h);
  rhs(rest,*x,*S,*Y,&k1,&l1,&u); rhs(rest,xm,*S+h/2*k1,*Y+h/2*l1,&k2,&l2,&u); rhs(rest,xm,*S+h/2*k2,*Y+h/2*l2,&k3,&l3,&u);
  rhs(rest,xe,*S+h*k3,*Y+h*l3,&k4,&l4,&u); *S+=h/6*(k1+2*k2+2*k3+k4); *Y+=h/6*(l1+2*l2+2*l3+l4); *x=xe; 
  double w; if(*S<=1e-12||*Y<=0) return -1; return rest?u_from_H(*Y/(xe*xe),*S,&w):u_from_f(*Y/(xe*xe),*S,&w); }
/* row: kind(fraction, 0 = core only), xc, xshell, xout, X, dip (least u/law in the gap), masses at xr (units of M_b) */
#define NC 6
static double Cm2,Cxc,Cmc;
static double coremass(double x){ return (x<Cxc? x*x*law(Cm2,x):Cmc)/Cm2; }
int halos(double m,const double*xs,int ns,const double*fr,int nf,double Xmax,const double*xr,int nr,double h,double*out,int maxrow){
  int row=0; double m2=m*m; Cm2=m2;
  for(int is=0;is<ns;is++) for(int k=-1;k<nf;k++){
    double u,xc,S;
    if(k<0){ /* core only: ends at xs, where the outside solution has the law's pull */
      xc=xs[is]; u=law(m2,xc); double a=S0,b=S0+dS*(nS-1); for(int i=0;i<60;i++){double c=(a+b)/2; if(udec(xc,exp(c))<u)a=c; else b=c;}
      S=exp((a+b)/2); if(fabs(udec(xc,S)/u-1)>1e-3) continue; if(u<u1_of(S)) continue; if(!soft_inside(m2,xc,S)) continue;
      Cxc=xc;Cmc=xc*xc*u; double X=Cmc/m2-1; if(X>Xmax||row>=maxrow) continue; double*o=out+(long)row++*(NC+nr);
      o[0]=0;o[1]=xc;o[2]=0;o[3]=xc;o[4]=X;o[5]=0; for(int i=0;i<nr;i++)o[NC+i]=coremass(xr[i]); continue; }
    double xsoft=xs[is]; u=law(m2,xsoft); double T=u<0.02?0:u-log(1+u)-u*u/(1+u)/(1+u)/2; 
    if(u<0.02){ double p=u*u; for(int n=3;n<12;n++){p*=u; T+=(n%2?-1:1)*(1.0/n-(n-1)/2.0)*p;} }
    double Ss=sqrt(2*th*T); if(!soft_inside(m2,xsoft,Ss)) continue;
    xc=xsoft*fr[k]; S=Ss+(fr[k]<1?depth(m2,xc,xsoft):0); u=law(m2,xc); Cxc=xc; Cmc=xc*xc*u; if(Cmc/m2-1>Xmax) continue;
    double x=xc,Y=Cmc-m2,D=0,dip=1; int up=0,found=0; if(Y<=0) continue;
    for(int i=0;i<4000;i++){ double x0=x,S00=S,Y0=Y,D0=D; u=step(0,&x,&S,&Y,h); if(u<0||x>50) break; D=x*x*u-Cmc;
      double q=u/law(m2,x); if(q<dip)dip=q; q=Cmc/(x*x)/law(m2,x); if(q<dip)dip=q;
      if(D>1e-9*Cmc) up=1; else if(up){ double hh=h; /* downward crossing: bisect the step */
        double a=0,b=h; for(int j=0;j<30;j++){ hh=(a+b)/2; x=x0;S=S00;Y=Y0; u=step(0,&x,&S,&Y,hh); if(u>0&&x*x*u-Cmc>0)a=hh; else b=hh; } (void)D0; found=u>0; break; } }
    if(!found) continue;
    double xsh=x,M=Cmc,mr[64]; for(int i=0;i<nr;i++) mr[i]=coremass(xr[i]);
    Y=x*x*u-Y; /* q = M - Z */ double G=log(u/udec(x,S)); if(G>=0) continue;
    for(int i=0;i<4000;i++){ double x0=x,M0=M,G0=G; u=step(1,&x,&S,&Y,h); if(u<0||x>50) break; M=x*x*u; if(M<M0*(1-1e-12)) break; G=log(u/udec(x,S));
      int cross=(G0<0)!=(G<0); double t=cross?G0/(G0-G):1, xo=x0*exp(t*h), Mo=M0+(M-M0)*t;
      if(cross){ double X=Mo/m2-1; if(X<=Xmax&&row<maxrow){ double*o=out+(long)row++*(NC+nr); o[0]=fr[k];o[1]=xc;o[2]=xsh;o[3]=xo;o[4]=X;o[5]=dip;
          for(int j=0;j<nr;j++) o[NC+j]= xr[j]<=x0?mr[j]:(xr[j]<xo?(M0+(M-M0)*log(xr[j]/x0)/h)/m2:Mo/m2); } }
      for(int j=0;j<nr;j++) if(xr[j]>x0) mr[j]=xr[j]<x?(M0+(M-M0)*log(xr[j]/x0)/h)/m2:M/m2;
      if(M/m2-1>Xmax) break; } }
  return row; }
