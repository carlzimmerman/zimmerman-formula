/* DHC1, second program: a round halo of calm charge that breaks bit by bit.
 * Units G = a0 = ordinary mass = 1; length r_M, time t_M = r_M / V, V = (G M a0)^(1/4).
 * usage: halo2 starfile < jobs > out
 * starfile: n lines "r/Re  fraction of the stars inside r" on a grid even in q = sqrt(r/(r+Re)), q from 0 to 1.
 * job: id x rout Gam s kd N dtfac U0 nT T1..TnT Tw   (Gam: breakings per time unit; Gam < 0: all broken at t = 0;
 *      kd: drag so that dv/dt = -kd*rho*(v - vmean)/2;  Tw: half width of the averaging window)
 * out per job and time: id T Mb_before Mc_before(Re) Mc_after(Re) calm_after(Re) then NP cold masses before, NP after */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define D0 0.0741
#define EPS 0.003
#define NP 48
#define MAXN 40000
static int nq; static double *fq;
static double Re, soft2;
static inline double Mstar(double r){
  double q = sqrt(r/(r+Re))*(nq-1); int i=(int)q; if(i>nq-2) i=nq-2; double w=q-i;
  return fq[i]*(1-w)+fq[i+1]*w; }
static inline double E_of_D(double D){           /* the push for a pull D of calm charge */
  if(D<=D0) return 0;
  double e=(D-D0)/EPS;
  double ec=D0/(1-D0);
  if(e<=ec) return e;
  double b=1+EPS-D;                              /* eps E^2 + b E - D = 0 */
  double disc=sqrt(b*b+4*EPS*D);
  return b>0 ? 2*D/(b+disc) : (disc-b)/(2*EPS); }
static double D_of_E(double E){ double a=E/(1+E); if(a<D0) a=D0; return a+EPS*E; }
static double law_g(double gN){                  /* g with g = gN + D(g) */
  double lo=gN, hi=gN+2+0.01*gN+1; for(int i=0;i<200;i++){ double m=.5*(lo+hi); if(m-D_of_E(m)<gN) lo=m; else hi=m; } return .5*(lo+hi); }
static double law_mc(double r){ double r2=r*r+soft2; return D_of_E(law_g(Mstar(r)/r2))*r2; }
static double r_[MAXN],v[MAXN],m[MAXN],L2[MAXN],tb[MAXN],acc[MAXN],gg[MAXN]; static int calm[MAXN],idx[MAXN],cl[MAXN];
static double cm[MAXN+1],cmv[MAXN+1];
static int N; static double Mcore;               /* cold mass inside the innermost shell edge (tiny) */
static void sortr(void){ for(int k=1;k<N;k++){ int i=idx[k]; double x=r_[i]; int j=k-1; while(j>=0&&r_[idx[j]]>x){ idx[j+1]=idx[j]; j--; } idx[j+1]=i; } }
static void force(double fcore){ double c=Mcore, cc=Mcore*fcore;
  for(int k=0;k<N;k++){ int i=idx[k]; double r=r_[i], h=.5*m[i], r2=r*r+soft2;
    double g=(Mstar(r)+c+h)/r2; gg[i]=g; c+=2*h; double a=-g;
    if(calm[i]){ a+=E_of_D((cc+h)/r2); cc+=2*h; }
    acc[i]=a; } }
static double *phq;                              /* star potential on the q grid, for the energy check only */
static double energy(void){                      /* free shells only: motion + stars + shells on shells */
  double e=0,c=Mcore, es=sqrt(soft2);
  if(!phq){ int n=400000; phq=malloc(8*(n+1)); double rm=60,h=rm/n; phq[n]=-1/rm; for(int i=n-1;i>=0;i--){ double r=(i+.5)*h; phq[i]=phq[i+1]-h*Mstar(r)/(r*r+soft2); } }
  for(int k=0;k<N;k++){ int i=idx[k]; double r=r_[i]; double y=r/60*400000; int q=(int)y; double w=y-q; double ps=q<400000?phq[q]*(1-w)+phq[q+1]*w:-1/r;
    e+=m[i]*(.5*v[i]*v[i]+.5*L2[i]/(r*r+1e-300)+ps-(c+.5*m[i])*(M_PI_2-atan(r/es))/es); c+=m[i]; }
  return e; }
int main(int argc,char**argv){
  int chk=argc>2;
  FILE*f=fopen(argv[1],"r"); double a,b; fq=malloc(8*2000000); nq=0; while(fscanf(f,"%lf %lf",&a,&b)==2) fq[nq++]=b; fclose(f);
  char id[64]; double x,rout,Gam,s,kd,dtf,U0,T[8],Tw; int nT;
  while(scanf("%63s %lf %lf %lf %lf %lf %d %lf %lf %d",id,&x,&rout,&Gam,&s,&kd,&N,&dtf,&U0,&nT)==10){
    for(int i=0;i<nT;i++) if(scanf("%lf",&T[i])!=1) return 2;
    if(scanf("%lf",&Tw)!=1) return 2;
    if(N>MAXN) return 3;
    Re=x; soft2=(.02*x)*(.02*x);
    /* shells: how many per radius ~ sqrt(r) near Re, ~ 1/r beyond 6 Re */
    int ng=20000; static double cg[20001]; cg[0]=0;
    for(int i=1;i<=ng;i++){ double r=rout*(i-.5)/ng, q=r>.3*x?r:.3*x; cg[i]=cg[i-1]+sqrt(q)/(1+pow(r/(6*x),1.5)); }
    double rb0=0, mb0=law_mc(0); Mcore=mb0; int ig=0;
    for(int i=0;i<N;i++){ double want=cg[ng]*(i+1)/N; while(ig<ng-1&&cg[ig+1]<want) ig++;
      double rb1=rout*(ig+(want-cg[ig])/(cg[ig+1]-cg[ig]))/ng; if(i==N-1) rb1=rout; double mb1=law_mc(rb1);
      m[i]=mb1-mb0; double tgt=mb0+.5*m[i], lo=rb0, hi=rb1; for(int k=0;k<60;k++){ double q=.5*(lo+hi); if(law_mc(q)<tgt) lo=q; else hi=q; }
      r_[i]=.5*(lo+hi); v[i]=0; L2[i]=0; calm[i]=1; idx[i]=i; mb0=mb1; rb0=rb1;
      double U=fmod((i+1)*0.6180339887498949+U0,1.0); tb[i]=Gam>0?-log(1-U)/Gam:(Gam<0?0:1e30); }
    double Mbefore=law_mc(x<rout?x:rout);
    double pr[NP],pb[NP],acp[8][NP],amr[8],amc[8]; long ns[8]; memset(acp,0,sizeof acp); memset(amr,0,sizeof amr); memset(amc,0,sizeof amc); memset(ns,0,sizeof ns);
    for(int k=0;k<NP;k++){ pr[k]=x*pow(10,-1.7+3.4*k/(NP-1)); pb[k]=law_mc(pr[k]<rout?pr[k]:rout); }
    force(1.0);
    double wm=0; for(int i=0;i<N;i++){ double r=sqrt(r_[i]*r_[i]+soft2), D=(law_mc(r_[i]))/(r*r), e1=E_of_D(D*1.0005), e0=E_of_D(D*.9995); double w=sqrt((e1-e0)/(.001*D)*2*D/r); if(w>wm) wm=w; double wf=sqrt(gg[i]/r); if(wf>wm) wm=wf; }
    double gRe=(Mstar(x)+Mbefore)/(x*x), dt=.02*sqrt(x/gRe); if(dt>.35/wm) dt=.35/wm; dt*=dtf;
    double tend=T[nT-1]+Tw; long nst=(long)ceil(tend/dt); int every=(int)(Tw/60/dt); if(every<1) every=1;
    double t=0; 
    for(long st=0;st<nst;st++){
      int nb=0; for(int i=0;i<N;i++) if(calm[i]&&tb[i]<=t){ calm[i]=0; L2[i]=s*s*gg[i]*r_[i]*r_[i]*r_[i]; nb++; }
      double fc=Gam>0?exp(-Gam*t):(Gam<0?0:1);
      if(nb) force(fc);
      if(chk&&st%(nst/8)==0) fprintf(stderr,"energy %s t %.2f %.6f\n",id,t,energy());
      for(int i=0;i<N;i++) v[i]+=.5*dt*acc[i];
      for(int i=0;i<N;i++){ double y=r_[i]+dt*v[i];       /* drift: a straight line in the shell's own plane, sideways motion kept */
        if(calm[i]){ if(y<0){ y=-y; v[i]=-v[i]; } r_[i]=y; }
        else { double vt2=L2[i]/(r_[i]*r_[i]+1e-300), rn=sqrt(y*y+vt2*dt*dt)+1e-300; v[i]=(y*v[i]+vt2*dt)/rn; r_[i]=rn; } }
      t+=dt; sortr(); force(fc);
      for(int i=0;i<N;i++) v[i]+=.5*dt*acc[i];
      if(kd>0){ int nc=0; cm[0]=cmv[0]=0; for(int k=0;k<N;k++){ int i=idx[k]; if(calm[i]){ cl[nc]=i; cm[nc+1]=cm[nc]+m[i]; cmv[nc+1]=cmv[nc]+m[i]*v[i]; nc++; } }
        int W=12; if(nc>2) for(int k=0;k<nc;k++){ int p=k-W<0?0:k-W, q=k+W>nc-1?nc-1:k+W; double ra=r_[cl[p]], rb=r_[cl[q]]; if(p==0) ra=0;
          double M=cm[q+1]-cm[p], vb=(cmv[q+1]-cmv[p])/M, rho=(M-.5*m[cl[q]])/(4.18879020479*(rb*rb*rb-ra*ra*ra)+1e-30);
          double e=.5*kd*rho*dt; v[cl[k]]=vb+(v[cl[k]]-vb)*(e<1e-3?1-e:exp(-e)); } }
      if(st%every==0) for(int j=0;j<nT;j++) if(fabs(t-T[j])<=Tw){ double c=Mcore,cc=Mcore*fc; int k=0,pi=0,dn=0;
          for(k=0;k<N;k++){ int i=idx[k]; double r=r_[i]; while(pi<NP&&pr[pi]<r){ acp[j][pi]+=c; pi++; } if(!dn&&r>x){ amr[j]+=c; amc[j]+=cc; dn=1; } c+=m[i]; if(calm[i]) cc+=m[i]; }
          while(pi<NP){ acp[j][pi]+=c; pi++; } if(!dn){ amr[j]+=c; amc[j]+=cc; } ns[j]++; }
    }
    for(int j=0;j<nT;j++){ printf("%s %.6g %.8g %.8g %.8g %.8g",id,T[j],Mstar(x),Mbefore,amr[j]/ns[j],amc[j]/ns[j]);
      for(int k=0;k<NP;k++) printf(" %.7g",pb[k]); for(int k=0;k<NP;k++) printf(" %.7g",acp[j][k]/ns[j]); printf("\n"); }
    fflush(stdout);
  } return 0; }
