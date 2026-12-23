/* SYN26, round shells with several clocks. Clock k pushes only its own charge: beyond its own pull a0 s_k^2/(1-s_k), s_k = G Q_k(<r)/(r^2 a0), taken from the energy k0 Int r^2 h(s_k) dr as in SYN25. Clock -1: loose streams, each a tiny clock of its own, whose push is nothing. All charge pulls all other charge.
   A shell is inactive until its start time. way: 0 never join; 1 join clock 0 wherever its push has a solution (s < cap); 2 join only where w^2/2 >= sgn * Xi. Joining at the rate alpha sqrt(4 pi G rho). kpc, km/s, Msun, times in kpc/(km/s).
   cc -O3 -march=native -ffast-math -shared -fPIC syn26_shells.c -o $SYN26_SCRATCH/shells26.dylib */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define G 4.30091727e-6
#define NC 16
static double cap=.97,hc,sc;
static inline double h(double s){ return s<cap? (s<1e-3? s*s*s*(1./3+s/4+s*s/5) : -s-log1p(-s)-s*s/2) : hc+sc*(s-cap); }
static double hint(double c,double r1,double r2,int n){ if(r2<=r1||c<=0)return 0; double L=log(r2/r1)/n,q=0; for(int i=0;i<n;i++){ double x=r1*exp((i+.5)*L); q+=x*x*x*h(c/(x*x))*L; } return q; }
static inline double push_int(double Q,double A,double a,double b){ /* Int_a^b A s/(1-s) dr with Q inside; b<0: to infinity */ double c=G*Q/A,q=sqrt(c); if(Q<=0)return 0; if(a<=q*1.0155){ a=q*1.0155; if(b>0&&b<=a)return 0; } double f=(b<0?0:log((b-q)/(b+q)))-log((a-q)/(a+q)); return A*q/2*f; }
static unsigned long long sd; static double rnd(void){ sd^=sd<<13; sd^=sd>>7; sd^=sd<<17; return (sd>>11)*1.1102230246251565e-16; }
typedef struct{double r,u,J,m,ts;int c;} P;
int run(int n,double*r,double*u,double*J,double*m,int*cl,double*ts,double Mb,double a,double A,double alpha,int way,double sgn,double t0,double tend,double dtout,int H,int nr,const double*R,double*out,double eta,int seed,double*joinlog){
  sd=88172645463325252ULL+7919ULL*seed; hc=-cap-log1p(-cap)-cap*cap/2; sc=cap*cap/(1-cap); P*p=malloc(n*sizeof(P)); double*acc=malloc(8*n),*X=malloc(8*n),*V=malloc(8*n); int*ix=malloc(4*n); for(int i=0;i<n;i++){p[i]=(P){r[i],u[i],J[i],m[i],ts[i],cl[i]};}
  double t=t0,next=t0,lost=0,sup=0,over=0; int row=0; double k0=A*A/G; int nj=0;
  for(long step=0;;step++){
    for(int i=1;i<n;i++){ P x=p[i]; int j=i-1; if(p[j].r<=x.r)continue; while(j>=0&&p[j].r>x.r){p[j+1]=p[j];j--;} p[j+1]=x; }
    double dt=.005;
    { double Q[NC]={0},T=0; for(int i=0;i<n;i++){ double x=p[i].r,mi=p[i].m; int k=p[i].c; double g=G*Mb/((x+a)*(x+a)),q=G/(x*x),pu=0,gr; if(k>=0){ double s1=q/A*Q[k],s2=q/A*(Q[k]+mi); pu=x*x*k0*(h(s2)-h(s1))/mi; gr=q*(T-Q[k]); if(s2>cap)over+=0; } else gr=q*(T+mi/2); double c=p[i].J*p[i].J/(x*x*x); acc[i]=pu-g-gr+c; if(k>=0)Q[k]+=mi; T+=mi; if(p[i].ts<=t){ double w=sqrt(x/(g+gr+pu+c+1e-9)),e=eta*fmin(w,3*x/(fabs(p[i].u)+1e-9)); if(e<dt)dt=e; } } }
    if(t>=next-1e-12){ double*o=out+row*(2*nr+5); o[0]=t; double Q[NC]={0},T=0; int i=0; for(int j=0;j<nr;j++){ while(i<n&&p[i].r<R[j]){ T+=p[i].m; if(p[i].c==0)Q[0]+=p[i].m; i++; } o[1+j]=T; o[1+nr+j]=Q[0]; }
      double E=0,jm=0; T=0; memset(Q,0,sizeof Q); double last[NC]; for(int k=0;k<NC;k++)last[k]=-1; for(i=0;i<n;i++){ double x=p[i].r,mi=p[i].m; int k=p[i].c; E+=mi*(.5*p[i].u*p[i].u+.5*p[i].J*p[i].J/(x*x)-G*Mb/(x+a)-G*(T+mi/2)/x); if(k>=0){ E+=G*mi*(Q[k]+mi/2)/x; if(last[k]>0)E+=k0*hint(G*Q[k]/A,last[k],x,4); last[k]=x; Q[k]+=mi; } if(k==0)jm+=mi; T+=mi; } for(int k=0;k<NC;k++)if(last[k]>0)E+=k0*hint(G*Q[k]/A,last[k],last[k]*300,3000); o[1+2*nr]=E;o[2+2*nr]=lost;o[3+2*nr]=sup;o[4+2*nr]=jm; row++; next+=dtout; if(t>=tend-1e-9)break; }
    if(t+dt>next)dt=next-t+1e-15;
    /* lining up inside each clock */
    if(alpha>0)for(int k=0;k<NC;k++){ int c=0; for(int i=0;i<n;i++)if(p[i].c==k&&p[i].ts<=t)ix[c++]=i; if(c<3)continue; double*S=X; /* prefix sums */ static double*Z=0,*M=0; static int zn=0; if(zn<n+1){Z=realloc(Z,8*(n+1));M=realloc(M,8*(n+1));zn=n+1;} Z[0]=M[0]=0; for(int i=0;i<c;i++){Z[i+1]=Z[i]+p[ix[i]].m*p[ix[i]].u;M[i+1]=M[i]+p[ix[i]].m;} (void)S;
      for(int i=0;i<c;i++){ int b=i-H<0?0:i-H,e=i+H+1>c?c:i+H+1; double v=4*M_PI/3*(pow(p[ix[e-1]].r,3)-(b?pow(p[ix[b]].r,3):0)),q=M[e]-M[b]-(b?p[ix[b]].m/2:0)-p[ix[e-1]].m/2; V[i]=alpha*sqrt(4*M_PI*G*q/(v+1e-30)); X[i]=(Z[e]-Z[b])/(M[e]-M[b]); }
      for(int i=0;i<c;i++){ P*q=p+ix[i]; double f=exp(-V[i]*dt),v=q->u; q->u=X[i]+(v-X[i])*f; double j=q->J/q->r; lost+=.5*q->m*(v*v-q->u*q->u+j*j*(1-f*f)); acc[ix[i]]-=q->J*q->J*(1-f*f)/(q->r*q->r*q->r); q->J*=f; } }
    /* joining clock 0 */
    if(way){ int c=0; for(int i=0;i<n;i++)if(p[i].c==0&&p[i].ts<=t)ix[c++]=i; if(c>2){ double Qj=0; for(int i=0;i<c;i++)Qj+=p[ix[i]].m; /* Xi at the joined shells, from outside inward */ double q=Qj; V[c-1]=push_int(q,A,p[ix[c-1]].r,-1); for(int i=c-2;i>=0;i--){ q-=p[ix[i+1]].m; V[i]=V[i+1]+push_int(q,A,p[ix[i]].r,p[ix[i+1]].r); } q=0; int j=0;
        for(int i=0;i<n;i++){ if(p[i].c==0){ if(p[i].ts<=t){j++;q+=p[i].m;} continue; } if(p[i].c!=-1||p[i].ts>t)continue; double x=p[i].r,s=G*(q+p[i].m)/(x*x*A); if(s>=cap)continue; double xi=j<c? V[j]+push_int(q,A,x,p[ix[j]].r) : push_int(q,A,x,-1); int b=j-H<0?0:j-H,e=j+H>c?c:j+H; double S=0,M=0; for(int k=b;k<e;k++){S+=p[ix[k]].m*p[ix[k]].u;M+=p[ix[k]].m;} double mi=p[i].m,Uj=S/M,du=p[i].u-Uj,jt=p[i].J/x,w2=du*du*M/(M+mi)+jt*jt; /* recoil: the clock near x takes up the shell's momentum */ if(way==2&&.5*w2<sgn*xi)continue; int bb=i-H<0?0:i-H,ee=i+H+1>n?n:i+H+1; double vv=4*M_PI/3*(pow(p[ee-1].r,3)-(bb?pow(p[bb].r,3):0)),mm=0; for(int k=bb;k<ee;k++)mm+=p[k].m; double gam=alpha*sqrt(4*M_PI*G*mm/(vv+1e-30)); if(rnd()<1-exp(-gam*dt)){ /* exact cost of a whole shell: Xi with half of it in place */ if(1){ double qq=q+mi/2,x0=x,xm=0; for(int k=j;k<c;k++){ xm+=push_int(qq,A,x0,p[ix[k]].r); qq+=p[ix[k]].m; x0=p[ix[k]].r; } xm+=push_int(qq,A,x0,-1); xi=xm; } if(way==2&&.5*w2<sgn*xi)continue; double un=(S+mi*p[i].u)/(M+mi),e0=0; for(int k=b;k<e;k++){ double*v=&p[ix[k]].u,o=*v; *v+=un-Uj; e0+=.5*p[ix[k]].m*(o*o-*v**v); } e0+=.5*mi*(p[i].u*p[i].u+jt*jt-un*un)-mi*xi; if(e0>0)lost+=e0; else sup-=e0; if(joinlog&&nj<n){joinlog[4*nj]=t;joinlog[4*nj+1]=x;joinlog[4*nj+2]=.5*w2;joinlog[4*nj+3]=xi;} nj++; p[i].c=0;p[i].u=un;p[i].J=0; acc[i]-=jt*jt/x; } } } }
    for(int i=0;i<n;i++)if(p[i].ts<=t){ p[i].u+=dt/2*acc[i]; p[i].r+=dt*p[i].u; if(p[i].r<1e-3){p[i].r=2e-3-p[i].r;p[i].u=fabs(p[i].u);} }
    for(int i=1;i<n;i++){ P x=p[i]; int j=i-1; if(p[j].r<=x.r)continue; while(j>=0&&p[j].r>x.r){p[j+1]=p[j];j--;} p[j+1]=x; }
    { double Q[NC]={0},T=0; for(int i=0;i<n;i++){ double x=p[i].r,mi=p[i].m; int k=p[i].c; double q=G/(x*x),pu=0,gr; if(k>=0){ pu=x*x*k0*(h(q/A*(Q[k]+mi))-h(q/A*Q[k]))/mi; gr=q*(T-Q[k]); Q[k]+=mi; } else gr=q*(T+mi/2); T+=mi; if(p[i].ts<=t)p[i].u+=dt/2*(pu-G*Mb/((x+a)*(x+a))-gr+p[i].J*p[i].J/(x*x*x)); } }
    t+=dt; if(step>60000000)return -1;
  }
  for(int i=0;i<n;i++){r[i]=p[i].r;u[i]=p[i].u;J[i]=p[i].J;m[i]=p[i].m;cl[i]=p[i].c;} free(p);free(acc);free(X);free(V);free(ix); return row;
}
