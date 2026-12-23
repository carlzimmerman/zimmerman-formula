/* KWH1: every halo at rest that CLF3's term allows round a point mass: core, empty gap, shell, outside. FROZEN_CRITERIA.md section 3.
   Units r_M = sqrt(G M_b/a0), a0. W = |Xi|/(a0 r_M), S = m W, m = mu r_M, u = -dW/dr. J' = u^2/(1+u). H_u(u,S), E = eta_S.
   With charge at rest: q = r^2 H_u, dq/dr = r^2 m E, enclosed mass M = r^2 u. Without: Z = r^2 (u - H_u), dZ/dr = -r^2 m E, M held.
   The outside depends on y = m r alone, so one table per theta serves every m. */
#include <math.h>
#include <stdlib.h>
static double Jp(double u){return u*u/(1+u);} static double invJ(double y){return (y+sqrt(y*y+4*y))/2;}
/* integral_0^v J' and the condition S^2/2 = th F(u1) that fixes u1 */
static double Pk(double v){return v<1e-3? v*v*v/3*(1-0.75*v): v*v/2-v+log1p(v);}
double Fk(double u){double j=Jp(u),a=j<1e-3? j*j/2*(1-2*j/3): j-log1p(j); return a+j*(u-j)-(Pk(u)-Pk(j));}
static double U1x(double y){double lo=0,hi,c;int i; if(!(y>0)||y>1e200)return 0; hi=10*cbrt(y)+10*sqrt(y); while(Fk(hi)<y)hi*=2; for(i=0;i<70;i++){c=(lo+hi)/2; if(Fk(c)<y)lo=c;else hi=c;} return (lo+hi)/2;}
#define NT 60000
static double TB[NT+1]; static int ready=0; static const double L0=-90,L1=30;
double U1(double S,double th){double y=S*S/2/th,x;int k; if(!ready){for(k=0;k<=NT;k++)TB[k]=log(U1x(exp(L0+(L1-L0)*k/NT)));ready=1;} if(y<=0)return 0; x=(log(y)-L0)/(L1-L0)*NT; if(x<0||x>=NT)return U1x(y); k=(int)x; x-=k; return exp(TB[k]*(1-x)+TB[k+1]*x);}
void HE(double u,double S,double th,double*H,double*E){double u1,v; if(th==0){*H=Jp(u);*E=S;return;} u1=U1(S,th); if(u>=u1){*H=Jp(u);*E=0;return;} v=Jp(u1); if(u<=v){*H=Jp(u)+th*u/(1+u);*E=S;return;} *H=(1-th)*Jp(u)+th*v;*E=S*(u1-u)*(1+u1)/u1;}
/* H_u = y solved for u */
static double invH(double y,double S,double th,double*E){double u,u1,v; if(th==0){*E=S;return invJ(y);} u1=U1(S,th);v=Jp(u1); if(y>=v){*E=0;return invJ(y);} if(y<=Jp(v)+th*v/(1+v)){*E=S;return ((y-th)+sqrt((y-th)*(y-th)+4*y))/2;} u=invJ((y-th*v)/(1-th));*E=S*fmax(u1-u,0)*(1+u1)/u1;return u;}
/* u - H_u = z solved for u: closed form on each piece */
static double invQ(double z,double S,double th,double*E){double u,u1,v,p; if(z<=0){*E=S;return 0;} if(th==0){*E=S;return z<1? z/(1-z): 1e9;}
 u1=U1(S,th);v=Jp(u1); if(z>=u1/(1+u1)){*E=0;return z<1? z/(1-z): 1e9;} if(z<=(1-th)*v/(1+v)){*E=S;return z/(1-th-z);}
 p=z+th*v; u=(-(1-p)+sqrt((1-p)*(1-p)+4*th*p))/(2*th); *E=S*fmax(u1-u,0)*(1+u1)/u1;return u;}
/* ---- outside table: ln u and ln S on NL values of ln y for NA amplitudes, integrated inward from y = 25 with S = A exp(-y)/y */
#define NL 1001
#define NA 900
static const double YA=-9.5,YB=3.0; double OU[NL][NA],OS[NL][NA],othet=-1;   /* saved and read back by kwh1_lib.py */
/* a curve whose flux Z/y^2 comes to 1 has no pull further in: it is ended there and filled with large values, so that the table stays in order */
static int ostep(double*l,double*S,double*Z,double th,double h){ double y=exp(*l),y2=exp(*l+h/2),u,E,u2,E2,S2,Z2; if(!(*Z/y/y<.99999)||*S>1e6)return 0; u=invQ(*Z/y/y,*S,th,&E); S2=*S-h/2*y*u;Z2=*Z-h/2*y*y*y*E; if(!(Z2/y2/y2<.99999))return 0; u2=invQ(Z2/y2/y2,S2,th,&E2); *S-=h*y2*u2;*Z-=h*y2*y2*y2*E2;*l+=h; return 1; }
void outside(double th){ int a,k,j,ok,sub=2,n0=400; double y0=25,l0=log(25.),dl=(YB-YA)/(NL-1),A,S,u,H,E,Z,l,y; if(othet==th)return;
 for(a=0;a<NA;a++){ A=exp(-32+60.*a/(NA-1));S=A*exp(-y0)/y0;u=S*(1+1/y0);l=l0; HE(u,S,th,&H,&E); Z=y0*y0*(u-H); ok=1;
  for(k=0;k<n0&&ok;k++)ok=ostep(&l,&S,&Z,th,(YB-l0)/n0);
  for(j=NL-1;j>=0;j--){ y=exp(l); if(ok&&Z/y/y<.99999&&S<1e6){ u=invQ(Z/y/y,S,th,&E);OU[j][a]=log(u);OS[j][a]=log(S); for(k=0;k<sub&&ok;k++)ok=ostep(&l,&S,&Z,th,-dl/sub); } else { ok=0;OU[j][a]=60+a*1e-2;OS[j][a]=200; } } }
 othet=th; }
static double lk(int j,double lu){int a=0,b=NA-1,c; if(lu<OU[j][0])return OS[j][0]+(lu-OU[j][0]); if(lu>OU[j][NA-1])return 99; while(b-a>1){c=(a+b)/2; if(OU[j][c]<lu)a=c;else b=c;} return OS[j][a]+(OS[j][b]-OS[j][a])*(lu-OU[j][a])/(OU[j][b]-OU[j][a]);}
/* ln S that dies away at infinity, for the pull u at y */
double lSout(double y,double u){double x=(log(y)-YA)/(YB-YA)*(NL-1);int j; if(x<0)x=0; if(x>NL-1.001)x=NL-1.001; j=(int)x;x-=j; return (1-x)*lk(j,log(u))+x*lk(j+1,log(u));}
/* ---- one halo. W0 depth at r = RI. Core to fr times the radius where the soft part ends (no such radius: core for ever); gap; shell.
   out rows: r, M, W, u, phase (0 core, 1 gap, 2 shell), D = ln S - ln S_out (0: all charge may end here). info: soft end, shell start, reason of the end
   (1 rows full, 2 depth gone, 3 the shell's density falls below 0, 4 flux gone). returns the number of rows */
#define RI 3e-2
static void rest(double*l,double*q,double*w,double m,double th,double h,int ns){ int k; double r,u,E,r2,w2,q2,u2,E2,g=h/ns; for(k=0;k<ns;k++){ r=exp(*l);u=invH(*q/r/r,m*fmax(*w,0),th,&E); r2=exp(*l+g/2);w2=fmax(*w-g/2*r*u,0);q2=*q+g/2*r*r*r*m*E;u2=invH(q2/r2/r2,m*w2,th,&E2); *q+=g*r2*r2*r2*m*E2;*w-=g*r2*u2;*l+=g; } }
static void empty(double*l,double*Z,double*w,double m,double th,double h,int ns){ int k; double r,u,E,r2,w2,Z2,u2,E2,g=h/ns; for(k=0;k<ns;k++){ r=exp(*l);u=invQ(*Z/r/r,m*fmax(*w,0),th,&E); r2=exp(*l+g/2);w2=fmax(*w-g/2*r*u,0);Z2=fmax(*Z-g/2*r*r*r*m*E,0);u2=invQ(Z2/r2/r2,m*w2,th,&E2); *Z-=g*r2*r2*r2*m*E2;*w-=g*r2*u2;*l+=g; } }
int halo(double W0,double m,double th,double fr,double h,double*out,int nmax,double*info){
 double l=log(RI),q=1,w=W0,M=0,Z=0,r,u,E,H,rk=-1,lk_=1e9,d0=0,d,x0,x1,l0,w0,Z0,g,t; int ph=0,i=0,k; info[0]=info[1]=-1;info[2]=1; outside(th);
 /* where the soft part ends: the pull falls to u1; placed between two rows by a straight line */
 if(th>0){ double L=l,Q=q,W=w; x0=1; for(k=0;k<nmax;k++){ r=exp(L); if(W<=0)break; u=invH(Q/r/r,m*W,th,&E); x1=log(u/U1(m*W,th)); if(x1<0){lk_=k? L-h*x1/(x1-x0): L;rk=exp(lk_);lk_=log(fr)+lk_;break;} x0=x1; rest(&L,&Q,&W,m,th,h,1); } info[0]=rk; }
 l0=l;w0=w;Z0=Z;
 while(i<nmax){ r=exp(l); if(w<=0){info[2]=2;return i;}
  if(ph!=1){ u=invH(q/r/r,m*w,th,&E);
   if(ph==0&&rk>0&&l>=lk_-1e-12){ HE(u,m*w,th,&H,&E); Z=r*r*(u-H); M=u*r*r; ph=1; d0=0; }
   else { if(ph==2&&i>0&&u*r*r<out[6*i-5]*(1-1e-7)){info[2]=3;return i;}
    out[6*i]=r;out[6*i+1]=u*r*r;out[6*i+2]=w;out[6*i+3]=u;out[6*i+4]=ph;out[6*i+5]=log(m*w)-lSout(m*r,u); i++;
    g=h; if(ph==0&&rk>0&&l+h>lk_)g=lk_-l; rest(&l,&q,&w,m,th,g,ph==2?8:2); continue; } }
  u=invQ(Z/r/r,m*w,th,&E); d=u*r*r/M-1;
  /* equality again, placed between two rows; charge that rests there has positive density */
  if(d0!=0&&d*d0<=0){ double la=l0,wa=w0,Za=Z0,qa,ua,q2,l2,w2; t=d0/(d0-d); empty(&la,&Za,&wa,m,th,t*(l-l0),2); r=exp(la);ua=invQ(Za/r/r,m*wa,th,&E); HE(ua,m*wa,th,&H,&E); qa=r*r*H; l2=la;q2=qa;w2=wa; rest(&l2,&q2,&w2,m,th,h/8,1); u=invH(q2/exp(2*l2),m*w2,th,&E);
   if(u*exp(2*l2)>=ua*r*r*(1-1e-9)){ ph=2;l=la;w=wa;q=qa;info[1]=r;out[6*i-5]=fmin(out[6*i-5],ua*r*r); continue; } u=invQ(Z/exp(2*l),m*w,th,&E); r=exp(l); }
  if(fabs(d)>1e-9)d0=d; if(Z<=0){info[2]=4;return i;}
  out[6*i]=r;out[6*i+1]=M;out[6*i+2]=w;out[6*i+3]=u;out[6*i+4]=1;out[6*i+5]=9; l0=l;w0=w;Z0=Z; empty(&l,&Z,&w,m,th,h,2); i++; }
 return i;}
/* ends of all charge on one halo: sign changes of D inside core or shell. e rows: X, R, core radius, shell start (-1 none), W0, fr */
int ends(double W0,double m,double th,double fr,double h,double*out,int nmax,double*e,int ne){ double inf[3],t; int n=halo(W0,m,th,fr,h,out,nmax,inf),i,k=0; double rc=-1,o,p;
 for(i=1;i<n&&k<ne;i++){ if(out[6*i+4]==1&&rc<0)rc=out[6*i-6]; if(out[6*i]<.25||out[6*i+4]!=out[6*i-2]||out[6*i+4]==1)continue; o=out[6*i-1];p=out[6*i+5]; if((o>0)!=(p>0)&&fabs(o)<50&&fabs(p)<50){ t=o/(o-p); e[6*k]=out[6*i-5]+t*(out[6*i+1]-out[6*i-5])-1; e[6*k+1]=out[6*i-6]*pow(out[6*i]/out[6*i-6],t); e[6*k+2]=rc<0?e[6*k+1]:rc; e[6*k+3]=inf[1]; e[6*k+4]=W0; e[6*k+5]=fr; k++; } }
 return k;}
