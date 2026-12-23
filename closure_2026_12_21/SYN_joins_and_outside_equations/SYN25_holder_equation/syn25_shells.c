/* SYN25 part 2: round shells of held charge. Each feels ordinary matter (Hernquist), the push of its own halo beyond the pull of its own halo, its turning, and the lining-up with the mean of its neighbours.
   The push comes from the energy  E = Int r^2 dr (a0^2/G) h(s),  s = G Q(<r)/(r^2 a0),  h = -s - ln(1-s) - s^2/2  (push energy minus the halo's own pull), so energy is kept but for the friction.
   Beyond s = cap the curve h goes on as a straight line; the uses are counted. Lengths kpc, speeds km/s, masses Msun.
   cc -O3 -march=native -ffast-math -shared -fPIC syn25_shells.c -o $SCRATCH/shells.dylib */
#include <math.h>
#include <stdlib.h>
#define G 4.30091727e-6
static double cap=.97,hc,sc; 
static inline double h(double s){ return s<cap? (s<1e-3? s*s*s*(1./3+s/4+s*s/5) : -s-log1p(-s)-s*s/2) : hc+sc*(s-cap); }
static double hint(double c,double r1,double r2,int n){ /* Int_{r1}^{r2} r^2 h(c/r^2) dr */ if(r2<=r1||c<=0)return 0; double L=log(r2/r1)/n,q=0; for(int i=0;i<n;i++){ double x=r1*exp((i+.5)*L); q+=x*x*x*h(c/(x*x))*L; } return q; }
/* n shells: r,u (inward -), J (turning), m. out: rows of (t, Q inside the nr radii, energy, lost). kind 1 friction on all motion, 2 on the inward motion only. push scales the push's curve (sabotage) */
int run(int n,double*r,double*u,double*J,double*m,double Mb,double a,double A0,double alpha,int kind,double push,double tend,double dtout,double cap_,int nr,const double*R,double*out,long*uses,double eta){
  cap=cap_; hc=-cap-log1p(-cap)-cap*cap/2; sc=cap*cap/(1-cap); double*acc=malloc(8*n),*Q=malloc(8*(n+1)),*gm=malloc(8*n),*U=malloc(8*n),*S=malloc(8*(n+1)),*Z=malloc(8*(n+1)); double t=0,next=0,lost=0; int row=0; *uses=0; double k=A0*A0/G; const double TU=.9777922;
  for(long step=0;;step++){
    for(int i=1;i<n;i++){ double x=r[i],b=u[i],c=J[i],d=m[i]; int j=i-1; if(r[j]<=x)continue; while(j>=0&&r[j]>x){r[j+1]=r[j];u[j+1]=u[j];J[j+1]=J[j];m[j+1]=m[j];j--;} r[j+1]=x;u[j+1]=b;J[j+1]=c;m[j+1]=d; }
    Q[0]=0;S[0]=0;Z[0]=0; for(int i=0;i<n;i++){Q[i+1]=Q[i]+m[i];S[i+1]=S[i]+m[i]*u[i];}
    double dt=5e-3; 
    for(int i=0;i<n;i++){ double x=r[i],q=G/(x*x*A0),s1=q*Q[i],s2=q*Q[i+1]; if(s2>cap)(*uses)++; double g=G*Mb/((x+a)*(x+a)),p=push*x*x*k*(h(s2)-h(s1))/m[i],c=J[i]*J[i]/(x*x*x); acc[i]=p-g+c; double w=sqrt(x/(g+p+c+1e-9)); double e=eta*fmin(w,x/(fabs(u[i])+1e-9)*3); if(e<dt)dt=e; }
    if(t>=next-1e-12){ out[row*(nr+3)]=t*TU; int i=0; for(int j=0;j<nr;j++){ while(i<n&&r[i]<R[j])i++; out[row*(nr+3)+1+j]=Q[i]; } double E=0; for(i=0;i<n;i++)E+=m[i]*(.5*u[i]*u[i]+.5*J[i]*J[i]/r[i]/r[i]-G*Mb/(r[i]+a)); for(i=0;i<n;i++)E+=push*k*hint(G*Q[i+1]/A0,r[i],i<n-1?r[i+1]:r[i]*300,i<n-1?4:4000); out[row*(nr+3)+1+nr]=E; out[row*(nr+3)+2+nr]=lost; row++; next+=dtout/TU; if(t*TU>=tend-1e-9)break; }
    if(t+dt>next)dt=next-t+1e-15;
    if(alpha>0){ int H=20; for(int i=0;i<n;i++){ int b=i-H<0?0:i-H,c=i+H+1>n?n:i+H+1; double v=4*M_PI/3*(pow(r[c-1],3)-(b?pow(r[b],3):0)),M=Q[c]-Q[b]-(b?m[b]/2:0)-m[c-1]/2; gm[i]=alpha*sqrt(4*M_PI*G*M/v); U[i]=(S[c]-S[b])/(Q[c]-Q[b]); }
      for(int i=0;i<n;i++){ double f=exp(-gm[i]*dt),v=u[i]; u[i]=U[i]+(v-U[i])*f; double e=v*v-u[i]*u[i]; if(kind==1){ double j=J[i]/r[i]; e+=j*j*(1-f*f); acc[i]-=J[i]*J[i]*(1-f*f)/(r[i]*r[i]*r[i]); J[i]*=f; } lost+=.5*m[i]*e; } }
    for(int i=0;i<n;i++){ u[i]+=dt/2*acc[i]; r[i]+=dt*u[i]; if(r[i]<1e-3){r[i]=2e-3-r[i];u[i]=fabs(u[i]);} }
    /* second half kick with the order of the shells after the move */
    for(int i=1;i<n;i++){ double x=r[i],b=u[i],c=J[i],d=m[i]; int j=i-1; if(r[j]<=x)continue; while(j>=0&&r[j]>x){r[j+1]=r[j];u[j+1]=u[j];J[j+1]=J[j];m[j+1]=m[j];j--;} r[j+1]=x;u[j+1]=b;J[j+1]=c;m[j+1]=d; }
    double qq=0; for(int i=0;i<n;i++){ double x=r[i],q=G/(x*x*A0),s1=q*qq,s2=q*(qq+m[i]); qq+=m[i]; u[i]+=dt/2*(push*x*x*k*(h(s2)-h(s1))/m[i]-G*Mb/((x+a)*(x+a))+J[i]*J[i]/(x*x*x)); }
    t+=dt; if(step>40000000)return -1;
  }
  free(acc);free(Q);free(gm);free(U);free(S);free(Z); return row;
}
