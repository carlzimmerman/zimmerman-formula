/* CLF6 blind second program. Fixed grid in ln r; the clock's field is found by lowering its energy
   (safeguarded Newton steps on the discrete energy), not by integrating the equation; shells move with a
   kick / straight-line drift in the plane of their orbit / kick step, so the turning term is exact.
   Units kpc, Myr, Msun. chi = Xi/a0 (kpc), u = -chi', S = mu chi.
   usage: blind key=value ...   (keys in main)                                                       */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 4000
static double G=4.49850e-12, a0, mu0=6.3e-3, pw=1.5, theta=0.8, eps=0.003;
static double H0=65.0*1.02271e-6, Om, OL, Mb=2e10, grow=0.75, Qtot=59.5, Rd0, kap=2.42,emap=0.85, lam=1.0, mbz2=0;
static int clockon=1, NG=360, body=0, mode=0;
static double rn[MAXN],rf[MAXN],Vf[MAXN],Df[MAXN],Af[MAXN],V0,lr0,dl;
static double chi[MAXN],Q[MAXN],qf[MAXN],uf[MAXN];
/* ---- the term ---- */
#define NT 6000
static double tS[NT],tU[NT],tlo=-30,thi=12;
static double eta0(double u1){double c=u1*u1/(1+u1); double a,b;
  if(u1<1e-3) return theta*(2./3*u1*u1*u1 - 0.75*u1*u1*u1*u1);
  a=c-log1p(c); b=c*(u1-c)-((u1*u1/2-u1+log1p(u1))-(c*c/2-c+log1p(c))); return theta*(a+b);}
static void mktab(void){ /* ln u1 grid -> ln S, then invert on an even grid in ln S */
  int i; for(i=0;i<NT;i++){double ls=tlo+(thi-tlo)*i/(NT-1),lo=-40,hi=30; int k;
    for(k=0;k<80;k++){double m=.5*(lo+hi); if(0.5*log(2*eta0(exp(m)))<ls)lo=m;else hi=m;} tU[i]=.5*(lo+hi);} }
static double U1(double S){double x; int i; if(S<=0)return 0; x=(log(S)-tlo)/(thi-tlo)*(NT-1);
  if(x<0)return exp(tU[0]+(x)*(thi-tlo)/(NT-1)*2./3); i=(int)x; if(i>NT-2)i=NT-2; return exp(tU[i]+(x-i)*(tU[i+1]-tU[i]));}
/* eta, s, eta_S and second derivatives at (u>=0,S>=0) */
static void term(double u,double S,double*e,double*s,double*eS,double*su,double*eSS,double*sS){
  double u1=U1(S),c,Jpp,u1p,m;
  *e=*s=*eS=*su=*eSS=*sS=0; if(S<=0||u>=u1)return;
  c=u1*u1/(1+u1); Jpp=u1*(2+u1)/((1+u1)*(1+u1)); u1p=S*(1+u1)/(theta*Jpp*u1);
  if(u<c){*s=theta*u/(1+u); *su=theta/((1+u)*(1+u)); *eS=S; *eSS=1; *e=S*S/2-theta*(u-log1p(u));}
  else {double a; *s=theta*(c-u*u/(1+u)); *su=-theta*u*(2+u)/((1+u)*(1+u)); m=(u1-u)/u1*(1+u1); *eS=S*m;
    a=(u<1e-3&&u1<1e-3)?(u1*u1*u1-u*u*u)/3-(u1*u1*u1*u1-u*u*u*u)/4:(u1*u1/2-u1+log1p(u1))-(u*u/2-u+log1p(u));
    *e=theta*(c*(u1-u)-a); if(*e<0)*e=0;
    *eSS=m+S*u1p*(u/(u1*u1)+1); *sS=theta*Jpp*u1p; }
}
static double base(double u){return (u<1e-3?u*u/2-u*u*u/3:u-log1p(u))+eps*u*u/2;}
static double Efield(double*x,double mu){double E=0,e,s,a,b,c,d;int i;
  term(0,mu*fabs(x[0]),&e,&s,&a,&b,&c,&d);E+=V0*e;
  for(i=0;i<NG-1;i++){double u=fabs(x[i+1]-x[i])/Df[i],e2;
    term(u,mu*fabs(x[i]),&e,&s,&a,&b,&c,&d);term(u,mu*fabs(x[i+1]),&e2,&s,&a,&b,&c,&d);
    E+=Vf[i]*(base(u)+.5*(e+e2));}
  return E;}
static long nit=0,nsol=0,nbad=0,nls=0; static double lastres;
static double nu1[MAXN],nc[MAXN],nJ[MAXN],nup[MAXN],nS[MAXN];
static void node(double*x,double mu){int i;for(i=0;i<NG;i++){double S=mu*fabs(x[i]),u=U1(S);nS[i]=S;nu1[i]=u;
  if(S>0){nc[i]=u*u/(1+u);nJ[i]=u*(2+u)/((1+u)*(1+u));nup[i]=S*(1+u)/(theta*nJ[i]*u);}}}
static inline void tn0(double u,double q1,double p2,int i,double*s,double*eS,double*su,double*eSS,double*sS){double u1=nu1[i],S=nS[i];
  if(fabs(S)<1e-12){*s=*su=*sS=0;*eS=S;*eSS=1;return;} /* far out: no overflow */
  if(u>=u1){*s=*eS=*su=*eSS=*sS=0;return;}
  if(u<nc[i]){*s=theta*u*q1;*su=theta*p2;*eS=S;*eSS=1;*sS=0;}
  else{double m=(u1-u)/u1*(1+u1);*s=theta*(nc[i]-u*u*q1);*su=-theta*u*(2+u)*p2;*eS=S*m;*eSS=m+S*nup[i]*(u/(u1*u1)+1);*sS=theta*nJ[i]*nup[i];}}
static double *cx; static inline void tn(double u,double q1,double p2,int i,double*s,double*eS,double*su,double*eSS,double*sS){tn0(u,q1,p2,i,s,eS,su,eSS,sS);if(cx[i]<0){*eS=-*eS;*sS=-*sS;}}
static double g[MAXN],D[MAXN],O[MAXN],XD[MAXN],XO[MAXN]; /* XD, XO: cross terms, dropped when the full matrix is not positive */
static double resid(double*x,double mu,double src){int i,n=NG-1;double res=0,s,eS,su,eSS,sS,s2,eS2,su2,eSS2,sS2;
  cx=x;node(x,mu);for(i=0;i<NG;i++){g[i]=-G*Q[i]/a0;D[i]=O[i]=XD[i]=XO[i]=0;}
  tn(0,1,1,0,&s,&eS,&su,&eSS,&sS);g[0]+=V0*mu*eS;D[0]+=V0*mu*mu*eSS;
  for(i=0;i<NG-1;i++){double du=x[i]-x[i+1],sg=du<0?-1:1,u=fabs(du)/Df[i],q1=1/(1+u),p2=q1*q1,F=u*q1+eps*u,Fu=p2+eps,h,c1,c2;
    tn(u,q1,p2,i,&s,&eS,&su,&eSS,&sS);tn(u,q1,p2,i+1,&s2,&eS2,&su2,&eSS2,&sS2);
    F-=.5*(s+s2);Fu-=.5*(su+su2);if(Fu<1e-6)Fu=1e-6; h=Af[i]*Fu/Df[i];
    c1=.5*Vf[i]*mu*sS*sg/Df[i];c2=.5*Vf[i]*mu*sS2*sg/Df[i];
    g[i]+=Af[i]*F*sg+.5*Vf[i]*mu*eS;g[i+1]+=-Af[i]*F*sg+.5*Vf[i]*mu*eS2;
    D[i]+=h+.5*Vf[i]*mu*mu*eSS;XD[i]-=2*c1;D[i+1]+=h+.5*Vf[i]*mu*mu*eSS2;XD[i+1]+=2*c2;O[i]-=h;XO[i]+=c1-c2;}
  for(i=0;i<n;i++)res+=fabs(g[i]);return res/src;}
static double tol=3e-6;
static void solve(double mu){ /* minimise Efield - sum (G Q/a0) x */
  static double dx[MAXN],y[MAXN],cp[MAXN],gs[MAXN];int it,i,n=NG-1;double src=0,r0;
  for(i=0;i<n;i++)src+=G*Q[i]/a0; if(src<=0){memset(chi,0,sizeof chi);return;}
  if(nsol==0){ /* first guess: the local balance S W = 4 pi G N / a0 / mu, spread over a length 1/mu */
    for(i=0;i<n;i++)chi[i]=G*Q[i]/a0/(mu*mu*.5*(Vf[i]+(i?Vf[i-1]:V0)));chi[n]=0;
    for(i=1;i<n;i++)chi[i]=fmax(chi[i],chi[i-1]*exp(-mu*Df[i-1])*rn[i-1]/rn[i]);
    for(i=n-2;i>=0;i--)chi[i]=fmax(chi[i],chi[i+1]*exp(-mu*Df[i]));}
  nsol++; r0=resid(chi,mu,src);
  for(it=0;it<300;it++){double sl,t,rn1;int k,damp=0; lastres=r0; if(r0<tol)return; nit++;
  again:{int ok=1;double cr=damp?0:1,lm=damp>1?0.02*pow(10,damp-2):0,b=(D[0]+cr*XD[0])*(1+lm),o,op;if(b<=0)ok=0;op=O[0]+cr*XO[0];cp[0]=op/b;y[0]=-g[0]/b;
      for(i=1;i<n&&ok;i++){b=(D[i]+cr*XD[i])*(1+lm)-op*cp[i-1];if(!(b>1e-14*D[i])){ok=0;break;}o=O[i]+cr*XO[i];cp[i]=o/b;y[i]=(-g[i]-op*y[i-1])/b;op=o;}
      if(!ok){if(damp<8){damp++;goto again;}nbad++;return;}
      dx[n-1]=y[n-1];for(i=n-2;i>=0;i--)dx[i]=y[i]-cp[i]*dx[i+1];dx[n]=0;}
    memcpy(gs,g,sizeof g); for(i=0;i<NG;i++)y[i]=chi[i]+dx[i]; y[n]=0;
    if(!damp){rn1=resid(y,mu,src);if(rn1<.5*r0){memcpy(chi,y,NG*sizeof(double));r0=rn1;continue;}}
    /* full step refused: walk along dx until the slope of the energy there is small */
    nls++; sl=0;for(i=0;i<n;i++)sl+=gs[i]*dx[i]; {double lo=0,hi=1,p; t=1;
    for(k=0;k<25;k++){for(i=0;i<n;i++)y[i]=chi[i]+t*dx[i];y[n]=0;rn1=resid(y,mu,src);p=0;for(i=0;i<n;i++)p+=g[i]*dx[i];
      if(fabs(p)<=.5*fabs(sl)||(p<0&&t==1))break; if(p>0)hi=t;else lo=t; t=.5*(lo+hi);} }
    if(sl>=0||k==25){r0=resid(chi,mu,src);if(damp<8){damp++;goto again;} if(r0>1e-4)nbad++;return;}
    memcpy(chi,y,NG*sizeof(double));r0=resid(chi,mu,src);
  }
  if(r0>1e-4)nbad++;
}
/* ---- background ---- */
static double tofz(double z){return OL>0?2/(3*H0*sqrt(OL))*asinh(sqrt(OL/Om)*pow(1+z,-1.5)):2/(3*H0)*pow(1+z,-1.5);}
static double zoft(double t){return OL>0?pow(sqrt(Om/OL)*sinh(1.5*H0*sqrt(OL)*t),-2./3)-1:pow(1.5*H0*t,-2./3)-1;}
static double mb_t,rd_t;
static void setmb(double t){double z=zoft(t); if(mode==2){mb_t=0;rd_t=1;return;} if(mode==1){mb_t=Mb;rd_t=Rd0;return;}
  if(z<0)z=0; mb_t=Mb*exp(-grow*z);rd_t=Rd0/sqrt(1+z); if(mbz2>0){ /* all in place at z 2 */
    mb_t=z<2?Mb:Mb*exp(-grow*(z-2)); rd_t=z<2?Rd0:Rd0*sqrt(3/(1+z));}}
static double Mbr(double r){double x=r/rd_t; if(x>40)return mb_t; return body?mb_t*(1-(1+x+x*x/2)*exp(-x)):mb_t*(-expm1(-x)-x*exp(-x));}
static double law(double gb){return .5*(gb+sqrt(gb*gb+4*a0*gb));}
/* ---- shells ---- */
static int N; static double *r,*v,*j,*m,*fj,*qlab,*r2; static char *st;
static void deposit(void){int i,k;double x,w; memset(Q,0,sizeof Q);
  for(i=0;i<N;i++){x=(log(r[i])-lr0)/dl; if(x<=0){Q[0]+=m[i];continue;} k=(int)x;if(k>=NG-1){continue;} w=x-k;Q[k]+=m[i]*(1-w);Q[k+1]+=m[i]*w;}
  x=0;for(k=0;k<NG-1;k++){x+=Q[k];qf[k]=x;} }
static void interp(double rr,double*u,double*q){ double x=(log(rr)-lr0)/dl-.5; int k; 
  if(x<=0){double y=rr/rf[0];*u=uf[0]*y;*q=qf[0]*y*y*y;return;} k=(int)x; if(k>=NG-2){*u=uf[NG-2];*q=qf[NG-2];return;}
  x-=k;*u=uf[k]+x*(uf[k+1]-uf[k]);*q=qf[k]+x*(qf[k+1]-qf[k]);}
static double acc(double rr){double u,q;interp(rr,&u,&q);return (clockon?a0*u:0)-G*(q+Mbr(rr))/(rr*rr)+(mode==1?0:lam*OL*H0*H0*rr);}
static double muz(double t){double z=zoft(t);if(mode==1)return mu0;if(z<0)z=0;return mu0*pow(1+z,pw);}
static void field(double t){int k;deposit();if(clockon){solve(muz(t));for(k=0;k<NG-1;k++)uf[k]=(chi[k]-chi[k+1])/Df[k];}}
static double energy(void){double E=0,x;int i,k; for(i=0;i<N;i++)E+=.5*m[i]*(v[i]*v[i]+j[i]*j[i]/(r[i]*r[i]));
  for(i=0;i<NG-1;i++)E-=.5*G*qf[i]*qf[i]*(1/rn[i]-1/rn[i+1]); E-=.5*G*qf[NG-2]*qf[NG-2]/rn[NG-1];
  /* fixed body: potential by summing its pull on a fine table */
  {static double ph[MAXN];static int done=0; if(!done){done=1;ph[NG-1]=-G*Mbr(rn[NG-1])/rn[NG-1];
     for(i=NG-2;i>=0;i--){int c;double s=0;for(c=0;c<20;c++){double q=rn[i]*exp(dl*(c+.5)/20);s+=G*Mbr(q)/q*dl/20;}ph[i]=ph[i+1]-s;}}
   for(i=0;i<N;i++){x=(log(r[i])-lr0)/dl;if(x<0)x=0;k=(int)x;if(k>NG-2)k=NG-2;x-=k;E+=m[i]*(ph[k]+x*(ph[k+1]-ph[k]));}}
  if(clockon){for(i=0;i<NG-1;i++)E+=Q[i]*a0*chi[i];E-=a0*a0/G*Efield(chi,mu0);} return E;}
/* one shell without a clock: time of turnaround for a start (ri, H ri) and mass q */
static double tta(double q,double ri,double ti,double tmax){double t=ti,x=ri,w,h,H;double z=zoft(ti);
  H=H0*sqrt(Om*pow(1+z,3)+OL);w=H*ri;
  while(t<tmax){double a1,xm,wm,M; h=.004*x/fmax(w,.05*sqrt(G*q/x)); if(h>.01*t)h=.01*t;
    setmb(t);M=q+mb_t;a1=-G*M/(x*x)+lam*OL*H0*H0*x;xm=x+.5*h*w;wm=w+.5*h*a1;a1=-G*M/(xm*xm)+lam*OL*H0*H0*xm;
    if(w+h*a1<0)return t+h*w/(-h*a1)*1.0; x+=h*wm;w+=h*a1;t+=h;} return tmax;}
static int prog=0;static double jst=0,stick=0,Elost=0;static double umx(void){double a=0;int k;for(k=0;k<NG-1;k++)if(uf[k]>a)a=uf[k];return a;}
int main(int c,char**V){
  int i,k,ns=1500,s,nj=5; double dtm=0.3,ri=30,fone=-1,a=9.3603e-11,Tstat=3000,rin=0.1,rout=4000,edge=0,sev=0; char out[300]="";
  for(i=1;i<c;i++){char*e=strchr(V[i],'=');double x;if(!e)continue;*e=0;x=atof(e+1);
#define K(n,var) if(!strcmp(V[i],n))var=x;
    K("a0",a)K("mu0",mu0)K("p",pw)K("theta",theta)K("eps",eps)K("Mb",Mb)K("grow",grow)K("Q",Qtot)K("kap",kap)K("emap",emap)K("prog",prog)K("tol",tol)K("jst",jst)K("stick",stick)K("lam",lam)K("mbz2",mbz2)
    K("clock",clockon)K("ng",NG)K("body",body)K("mode",mode)K("ns",ns)K("dt",dtm)K("fj",fone)K("T",Tstat)K("rin",rin)K("edge",edge)K("start",sev)
    if(!strcmp(V[i],"mu"))mu0=x*1e-3; if(!strcmp(V[i],"out"))strcpy(out,e+1);}
  a0=a*3.227358e7; Om=(0.0215+0.11958)/(0.65*0.65);OL=1-Om; if(mode==2){Om=1;OL=0;}
  Rd0=3.2*pow(Mb/1e10,.35); lr0=log(rin);dl=log(rout/rin)/(NG-1);
  for(i=0;i<NG;i++){rn[i]=exp(lr0+i*dl);rf[i]=exp(lr0+(i+.5)*dl);} V0=rn[0]*rn[0]*rn[0]/3;
  for(i=0;i<NG-1;i++){Df[i]=rn[i+1]-rn[i];Vf[i]=(pow(rn[i+1],3)-pow(rn[i],3))/3;Af[i]=Vf[i]/Df[i];}
  mktab(); 
  /* self test of eta: eta(0,S)=S^2/2, derivatives by differences */
  if(mode==9){double S,u,w=0;for(S=1e-4;S<300;S*=3)for(k=1;k<12;k++){double e,s1,eS,su,eSS,sS,e1,e2,d;u=U1(S)*k/11.7;
      term(u,S,&e,&s1,&eS,&su,&eSS,&sS);d=1e-4*u;{double q1,q2,q3,q4,q5;term(u+d,S,&e1,&q1,&q2,&q3,&q4,&q5);term(u-d,S,&e2,&q1,&q2,&q3,&q4,&q5);}
      w=fmax(w,fabs(-(e1-e2)/(2*d)-s1)/s1);d=2e-2*S;{double q1,q2,q3,q4,q5;term(u,S+d,&e1,&q1,&q2,&q3,&q4,&q5);term(u,S-d,&e2,&q1,&q2,&q3,&q4,&q5);}
      printf("S %.3g u/u1 %.3f eta_S %.5g by diff %.5g  s %.5g\n",S,u/U1(S),eS,(e1-e2)/(2*d),s1);}
    printf("worst s mismatch %.2e\n",w);return 0;}
  if(mode==1)nj=1; if(fone>=0&&mode!=1){nj=1;} N=ns*nj;
  r=calloc(N,8);v=calloc(N,8);j=calloc(N,8);m=calloc(N,8);fj=calloc(N,8);qlab=calloc(N,8);r2=calloc(N,8);st=calloc(N,1);
  double t0,t1,M0=Qtot*Mb; double ff[5]={.05,.1,.2,.3,.4};
  if(mode==1){ /* law's halo at rest out to edge */
    double qe,gb; t0=0;t1=Tstat;setmb(0);gb=G*Mbr(edge)/(edge*edge);qe=(law(gb)-gb)*edge*edge/G;
    for(i=0;i<ns;i++){double q=qe*pow((i+.5)/ns,1.5),lo=1e-3,hi=edge*1.01;m[i]=qe*(pow((i+1.)/ns,1.5)-pow((double)i/ns,1.5));
      for(k=0;k<70;k++){double x=.5*(lo+hi),g=G*Mbr(x)/(x*x);if((law(g)-g)*x*x/G<q)lo=x;else hi=x;} r[i]=.5*(lo+hi);
      if(sev!=0)r[i]*=sev; if(jst>0)j[i]=jst*sqrt(G*(q+Mbr(r[i]))*r[i]);}
    printf("static: edge %.2f charge %.4g\n",edge,qe);
  } else { double ti=tofz(ri),z=ri,H=H0*sqrt(Om*pow(1+z,3)+OL),rho=3*H0*H0*Om*pow(1+z,3)/(8*M_PI*G);double dprev=0;
    t0=ti;t1=tofz(0);
    for(s=0;s<ns;s++){double q=M0*pow((s+.5)/ns,1.6),dm=M0*(pow((s+1.)/ns,1.6)-pow((double)s/ns,1.6)),rr;
      if(mode==2){double d=2e10/q;if(d>8)d=8;rr=pow(q/(4*M_PI/3*rho*(1+d)),1./3);dprev=d;}
      else {double zq=-emap*log(q/M0)/grow,tt=tofz(zq)/kap,lo=log(1e-4),hi=log(20.);if(tt<1.15*ti)tt=1.15*ti;
        for(k=0;k<34;k++){double x=.5*(lo+hi);rr=pow(q/(4*M_PI/3*rho*(1+exp(x))),1./3);if(tta(q,rr,ti,tt*1.0001)<tt)hi=x;else lo=x;}
        dprev=exp(lo);}
      if(s%(ns/5)==0)printf("shell q/M0 %.4f start r %.3f dens %.4f\n",q/M0,rr,dprev);
      for(k=0;k<nj;k++){i=s*nj+k;r[i]=rr;v[i]=H*rr;m[i]=dm/nj;fj[i]=fone>=0?fone:ff[k];qlab[i]=q;}}
  }
  /* radii of the score */
  double R8[8],ge[8],mn[8],mx[8],sm[8]; long nav=0; int b;
  if(edge<=0)edge=300; for(b=0;b<8;b++){double lo=2*Rd0,hi=.9*edge;R8[b]=lo*pow(hi/lo,b/7.);mn[b]=1e99;mx[b]=0;sm[b]=0;}
  double hs[60][8];long hn[60];memset(hs,0,sizeof hs);memset(hn,0,sizeof hn);
  double t=t0,E1=0,Eworst=0;long step=0;int n2=0; static double g2t[200],g2q[200],g2l[200];
  setmb(t);field(t); if(mode==1){E1=energy();printf("E0 %.6e\n",E1);} 
  double *ac=calloc(N,8);for(i=0;i<N;i++)ac[i]=acc(r[i]);
  double K0=0,rm2=0;
  while(t<t1-1e-9){double h=fmin(dtm,.002*t+(mode==1?dtm:0)); if(t+h>t1)h=t1-t;
    for(i=0;i<N;i++){double vo=v[i],x,y,w,rr; w=vo+.5*h*ac[i]; x=r[i]+w*h; y=j[i]/r[i]*h; rr=sqrt(x*x+y*y); if(rr<1e-4)rr=1e-4;
      v[i]=(w*x+(j[i]/r[i])*y)/rr; r[i]=rr;}
    t+=h;step++;setmb(t);field(t);
    for(i=0;i<N;i++){double vo=v[i];ac[i]=acc(r[i]);v[i]+=.5*h*ac[i];
      if(mode!=1){ if(st[i]==0&&v[i]<=0){double u,q;st[i]=1;interp(r[i],&u,&q);j[i]=fj[i]*sqrt(G*(q+Mbr(r[i]))*r[i]);}
        else if(st[i]==1&&v[i]>0)st[i]=2;
        else if(st[i]==2&&v[i]<=0){double u,q;st[i]=3;interp(r[i],&u,&q);k=(int)(log(q/M0)/log(10.)*40+160);if(k>=0&&k<200&&(nj==1||i%5==2)){static int cnt[200];cnt[k]++;g2t[k]=t;g2q[k]=q/M0;g2l[k]=qlab[i]/M0;n2++;}}}
      (void)vo;}
    if(prog&&step%prog==0){fprintf(stderr,"t %.1f z %.2f nit %ld nls %ld nbad %ld res %.1e chi0 %.3g u0 %.3g umax %.3g\n",t,zoft(t),nit,nls,nbad,lastres,chi[0],uf[0],umx());}
    if(stick>0){ /* critic's run only: streams that cross share their radial speed (merging instead of summing) */
      static double cm[MAXN],cv[MAXN],cs[MAXN];for(k=0;k<NG;k++)cm[k]=cv[k]=cs[k]=0;
      for(i=0;i<N;i++){k=(int)((log(r[i])-lr0)/dl);if(k<0)k=0;if(k<NG){cm[k]+=m[i];cv[k]+=m[i]*v[i];cs[k]+=m[i]*v[i]*v[i];}}
      for(i=0;i<N;i++)if(st[i]){double vm,sg,w;k=(int)((log(r[i])-lr0)/dl);if(k<0)k=0;if(k>=NG)continue;vm=cv[k]/cm[k];sg=sqrt(fmax(cs[k]/cm[k]-vm*vm,0));
        w=1-exp(-stick*h*sg/(rn[k]*dl));Elost+=.5*m[i]*v[i]*v[i];v[i]+=w*(vm-v[i]);Elost-=.5*m[i]*v[i]*v[i];}}
    k=(int)(t/500);if(k<60){hn[k]++;for(b=0;b<8;b++){double u,q;interp(R8[b],&u,&q);hs[k][b]+=log10(G*(q+Mbr(R8[b]))/(R8[b]*R8[b]));}}
    if(t>t1-1000){nav++;for(b=0;b<8;b++){double u,q,g;interp(R8[b],&u,&q);g=G*(q+Mbr(R8[b]))/(R8[b]*R8[b]);sm[b]+=g;if(g<mn[b])mn[b]=g;if(g>mx[b])mx[b]=g;}}
    if(mode==1&&step%200==0){double E=energy();if(fabs(E/E1-1)>Eworst)Eworst=fabs(E/E1-1);}
  }
  (void)K0;(void)rm2;
  setmb(t1);{double mb0=mb_t;mb_t=Mb;rd_t=Rd0;for(b=0;b<8;b++)ge[b]=law(G*Mbr(R8[b])/(R8[b]*R8[b]));mb_t=mb0;}
  double md=0,wd=0,ws=0; printf("steps %ld newton/solve %.2f linesearch %ld bad %ld of %ld lastres %.1e\n",step,(double)nit/(nsol+1e-9),nls,nbad,nsol,lastres);
  printf("r    ");for(b=0;b<8;b++)printf(" %7.1f",R8[b]);
  printf("\nD    ");for(b=0;b<8;b++){double d=log10(sm[b]/nav/ge[b]);printf(" %7.3f",d);md+=fabs(d)/8;if(fabs(d)>wd)wd=fabs(d);}
  printf("\nswing");for(b=0;b<8;b++){double d=log10(mx[b]/mn[b]);printf(" %7.3f",d);if(d>ws)ws=d;}
  printf("\nmean|D| %.3f max|D| %.3f max swing %.3f  %s\n",md,wd,ws,(wd<=.1&&ws<=.1)?"SETTLES":"MISSES");
  for(k=3;k<60;k+=3)if(hn[k]){printf("t %5.1f Gyr z %.2f D",(k+.5)*.5,zoft((k+.5)*500));for(b=0;b<8;b++)printf(" %6.2f",hs[k][b]/hn[k]-log10(ge[b]));printf("\n");}
  if(mode==1)printf("energy drift worst %.2e\n",Eworst);
  if(mode==0){printf("second turnaround: z, enclosed charge / target\n");for(k=0;k<200;k++)if(g2t[k]>0&&k%5==0){double z=zoft(g2t[k]);printf(" z %.2f t %.0f label %.4f q %.4f target %.4f\n",z,g2t[k],g2l[k],g2q[k],exp(-grow*z));}}
  if(mode==0){setmb(t1);printf("end: total energy per charge %.4g (km/s)^2\n",energy()/M0*9.5606e5);if(stick>0)printf("radial energy lost by merging per charge %.4g (km/s)^2\n",Elost/M0*9.5606e5);}
  { double K=0,Kr=0,un=0;for(i=0;i<N;i++){Kr+=m[i]*v[i]*v[i]*.5;K+=m[i]*.5*j[i]*j[i]/(r[i]*r[i]);if(st[i]==0)un+=m[i];}
    printf("end: radial KE per charge %.4g (km/s)^2, turning %.4g, never turned %.3f\n",Kr/M0*9.5606e5,K/M0*9.5606e5,un/M0);}
  if(out[0]){FILE*f=fopen(out,"w");for(k=0;k<NG-1;k++)fprintf(f,"%.5g %.6g %.6g %.6g %.6g\n",rf[k],qf[k],uf[k],chi[k],Mbr(rf[k]));fclose(f);
    char o2[320];sprintf(o2,"%s.sh",out);f=fopen(o2,"w");for(i=0;i<N;i++)fprintf(f,"%.5g %.5g %.5g %.5g %.5g\n",r[i],v[i],j[i],m[i],fj[i]);fclose(f);}
  return 0;}
