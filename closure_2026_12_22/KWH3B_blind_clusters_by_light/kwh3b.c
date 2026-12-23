/* KWH3B, blind second program. The term H_u(u,S), eta_S(u,S) from KWH1's page (CLF3's words), the statistic A, and planted standing halos.
   Written fresh. Lengths kpc, pulls u in a0, depth W = integral of u dr, S = mu W, masses as r^2 pull.
   Closed form used for the switch: theta F(u1) = S^2/2, F(v) = v - ln t + 1/t - 1/(2 t^2) - 1/2, t = 1 + v (from dF/dv = J''(v) v/(1+v)). */
#include <math.h>
#include <stdlib.h>
static double J1(double u){ return u*u/(1+u); }
static double J1inv(double y){ return y<=0? 0: .5*(y+sqrt(y*y+4*y)); }
double Fsw(double v){ if(v<.02) return v*v*v*(2./3+v*(-5./4+v*(9./5+v*(-7./3+v*20./7)))); double t=1+v; return v-log(t)+1/t-.5/(t*t)-.5; }
#define N1 40000
static double tl[N1+1], ylo=-60, yhi=25; static int up=0;
void setup(void){ int k,i; for(k=0;k<=N1;k++){ double y=exp(ylo+(yhi-ylo)*k/N1),a=-25,b=26; for(i=0;i<60;i++){ double c=.5*(a+b); if(Fsw(exp(c))<y)a=c; else b=c; } tl[k]=.5*(a+b);} up=1; }
double usw(double S,double th){ double x; int k; if(!(S>0)) return 0; x=(log(S*S/2/th)-ylo)/(yhi-ylo)*N1; if(x<0) return 0; if(x>=N1) x=N1-1e-6; k=(int)x; x-=k; return exp(tl[k]*(1-x)+tl[k+1]*x); }
void term(double u,double S,double th,double*H,double*E){ double w=usw(S,th),v=J1(w),j=J1(u); if(u>=w){*H=j;*E=0;return;} double a=u/(1+u),b=v-j; if(a<=b){*H=j+th*a;*E=S;} else {*H=j+th*b;*E=S*(w-u)*(1+w)/w;} }
/* pull u with H_u(u,S) = y; H_u rises with u: bisection between the law's bounds, closed form is not used */
static double solveu(double y,double S,double th){ double b=J1inv(y),a=0,H,E,c; int i; if(y<=0) return 0; if(b>=usw(S,th)) return b; for(i=0;i<46;i++){ c=.5*(a+b); term(c,S,th,&H,&E); if(H<y)a=c; else b=c; } return .5*(a+b); }
/* A for one profile. n radii r (any spacing), u, b=r^2 pull of ordinary matter; ic: 100 kpc; im: radius of E; far: 1 = edges beyond im are compared at im (lensing), 0 = compared at the edge itself (gas)
   edges: nodes e[0..ne-1]. out: A, edge, found, D, E */
void stat(int n,const double*r,const double*u,const double*b,double mu,double th,int ic,int im,int far,int ne,const int*e,double*out){
 double*P=malloc(n*sizeof(double)); int i,k,have=0,any=0; double x0=0,D0=0,E0=0,l0=0,Af=0,Rf=0,xf=0,Df=0,Ef=0,Al=0,Rl=0,xl=0,Dl=0,El=0,best=1e99;
 P[0]=u[0]*r[0]; for(i=1;i<n;i++) P[i]=P[i-1]+.5*(u[i]*r[i]+u[i-1]*r[i-1])*log(r[i]/r[i-1]);
 double mm=r[im]*r[im]*J1(u[im])-b[im];
 for(k=0;k<ne;k++){ int j=e[k],q=(far&&j>im)?im:j; double I=0,pv=0,Ic=0,mc=0,m=0,H,E,y;
  for(i=0;i<=q;i++){ term(u[i],mu*(P[j]-P[i]),th,&H,&E); y=r[i]*r[i]*r[i]*E; I=i? I+.5*(y+pv)*log(r[i]/r[i-1]): y/3; pv=y; if(i==ic){Ic=I;mc=r[i]*r[i]*H-b[i];} if(i==q) m=r[i]*r[i]*H-b[i]; }
  if(!(m>0)||!(I>0)){have=0;continue;}
  double x=log(m/(mu*I)),DD=mc>0? log(mc/Ic)-log(m/I): -5,EE=(j<im&&mm>0)? log(mm/m): 0,l=log(r[j]),a=fmax(fmax(DD,EE),0);
  if(!any){any=1;xf=x;Af=a;Rf=r[j];Df=DD;Ef=EE;} xl=x;Al=a;Rl=r[j];Dl=DD;El=EE;
  if(have&&((x<=0)!=(x0<=0))){ double t=x0/(x0-x),d=D0+t*(DD-D0),g=E0+t*(EE-E0),v=fmax(fmax(d,g),0); if(v<best){best=v;out[0]=v;out[1]=exp(l0+t*(l-l0));out[2]=1;out[3]=d;out[4]=g;} }
  x0=x;D0=DD;E0=EE;l0=l;have=1; }
 if(best>1e98){ out[2]=0; if(!any){out[0]=5;out[1]=0;out[3]=out[4]=0;} else if(fabs(xf)<=fabs(xl)){out[0]=Af;out[1]=Rf;out[3]=Df;out[4]=Ef;} else {out[0]=Al;out[1]=Rl;out[3]=Dl;out[4]=El;} }
 free(P); }
void statmany(int nd,int n,const double*r,const double*u,const double*b,double mu,double th,int ic,int im,int far,int ne,const int*e,double*out){ int d; if(!up)setup(); for(d=0;d<nd;d++) stat(n,r,u+(long)d*n,b+(long)d*n,mu,th,ic,im,far,ne,e,out+5*d); }
/* standing halo of depth W0 round b. Inside r[i0] (30 kpc) one constant pull. Fourth-order steps in ln r. Returns the edge (last radius if the depth is not used up) */
static double inner(double g,double W0,double b0,double R,double mu,double th){ double I=0,H,E; int s,m=60; for(s=0;s<m;s++){ double x=R*(s+.5)/m; term(g,mu*fmax(W0-g*x,0),th,&H,&E); I+=x*x*E*R/m; } term(g,mu*fmax(W0-g*R,0),th,&H,&E); return R*R*H-b0-mu*I; }
static void rate(double l,double W,double q,double b,double mu,double th,double*dW,double*dq){ double r=exp(l),S=mu*fmax(W,0),u=solveu((b+q)/(r*r),S,th),H,E; term(u,S,th,&H,&E); *dW=-u*r; *dq=W>0? mu*r*r*r*E: 0; }
double plant(int n,const double*r,const double*b,double mu,double th,int i0,double W0,double*u){
 if(!up)setup(); double R=r[i0],lo=1e-4,g=lo,f0=inner(lo,W0,b[i0],R,mu,th),W,q,edge=0,H,E; int i,s;
 for(i=1;i<=160;i++){ double g2=1e-4*exp(i*log(1e7)/160),f=inner(g2,W0,b[i0],R,mu,th); if(f0<0&&f>=0){ double a=g,c=g2; for(s=0;s<45;s++){ double m=.5*(a+c); if(inner(m,W0,b[i0],R,mu,th)<0)a=m; else c=m; } g=.5*(a+c); break; } g=g2;f0=f; }
 for(i=0;i<=i0;i++)u[i]=g; W=W0-g*R; term(g,mu*fmax(W,0),th,&H,&E); q=R*R*H-b[i0]; if(W<=0){edge=W0/g;}
 for(i=i0;i<n-1;i++){ double la=log(r[i]),h=log(r[i+1]/r[i])/2,lb0=log(b[i]),sl=(log(b[i+1])-lb0)/2;
  for(s=0;s<2;s++){ double l=la+s*h,B0=exp(lb0+s*sl),B1=exp(lb0+(s+.5)*sl),B2=exp(lb0+(s+1)*sl),a1,a2,a3,a4,c1,c2,c3,c4,Wn; if(W<=0)break;
   rate(l,W,q,B0,mu,th,&a1,&c1); rate(l+h/2,W+h/2*a1,q+h/2*c1,B1,mu,th,&a2,&c2); rate(l+h/2,W+h/2*a2,q+h/2*c2,B1,mu,th,&a3,&c3); rate(l+h,W+h*a3,q+h*c3,B2,mu,th,&a4,&c4);
   Wn=W+h/6*(a1+2*a2+2*a3+a4); q+=h/6*(c1+2*c2+2*c3+c4); if(Wn<=0)edge=exp(l+h*W/(W-Wn)); W=Wn; }
  u[i+1]=solveu((b[i+1]+q)/(r[i+1]*r[i+1]),mu*fmax(W,0),th); }
 return edge>0? edge: r[n-1]; }
