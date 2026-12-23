/* BRK1: one falling companion in a growing NFW halo plus Hernquist stars; Chandrasekhar braking times f (halo) and fs (stars); tides. Units kpc, km/s, Msun, time kpc/(km/s). cc -O2 -shared -fPIC -o brk1_orbit.so brk1_orbit.c -lm */
#include <math.h>
#define G 4.30091e-6
static void force(double X,double Y,double U,double W,double m,double Mh,double R,double s,double mm,double Ms,double aH,double f,double fs,double beta,double *au,double *aw){
  double r=sqrt(X*X+Y*Y),v=sqrt(U*U+W*W),a=r/s,Mi=Mh*(log1p(a)-a/(1+a))/mm,Mst=Ms*r*r/((r+aH)*(r+aH)),g=G*(Mi+Mst)/(r*r*r);
  double rho=Mh/mm/(4*M_PI*s*s*s*a*(1+a)*(1+a))*(r<R?1.:.5),rst=Ms*aH/(2*M_PI*r*(r+aH)*(r+aH)*(r+aH)),sig=sqrt(fmax(G*(Mi+Mst)/r,1.)/2),Q=v/(M_SQRT2*sig),ch=erf(Q)-M_2_SQRTPI*Q*exp(-Q*Q);
  double d=4*M_PI*G*G*m*log1p(Mh/m)*beta*(f*rho+fs*rst)*ch/pow(fmax(v,1.),3); *au=-g*X-d*U; *aw=-g*Y-d*W; }
/* N companions; each has start r0,vr,vt,m0 and first grid index k0; host tracks on grid t[n]. out: r, state (0 alive, 1 merged, 2 stripped), m, end time */
void orbits(int N,const double*r0,const double*vr,const double*vt,const double*m0,const int*k0,int n,const double*t,const double*M,const double*Rv,const double*rs,const double*mu,const double*Ms,const double*aH,const double*td,double f,double fs,double beta,double A,double zeta,double jend,double rend,double mend,double*ro,int*st,double*mo,double*to){
  for(int i=0;i<N;i++){ double x=r0[i],y=0,u=vr[i],w=vt[i],m=m0[i],T=t[k0[i]],j0=r0[i]*vt[i]; int k=k0[i],S=0;
    while(T<t[n-1]-1e-9){ while(k<n-2&&t[k+1]<=T)k++; double q=(T-t[k])/(t[k+1]-t[k]);
#define IP(a) (a[k]+q*(a[k+1]-a[k]))
      double Mh=IP(M),R=IP(Rv),s=IP(rs),mm=IP(mu),Mst=IP(Ms),ah=IP(aH),tdd=IP(td),r=sqrt(x*x+y*y),v=sqrt(u*u+w*w),vc=sqrt(G*(Mh*(log1p(r/s)-r/(r+s))/mm+Mst*r*r/((r+ah)*(r+ah)))/r);
      double dt=.03*r/fmax(v,vc),dm=2e-5*R/sqrt(G*Mh/R); if(dt<dm)dt=dm; if(dt>t[n-1]-T)dt=t[n-1]-T; if(dt>.02*tdd)dt=.02*tdd; double au,aw,bu,bw;
      force(x,y,u,w,m,Mh,R,s,mm,Mst,ah,f,fs,beta,&au,&aw); double X=x+.5*dt*u,Y=y+.5*dt*w,U=u+.5*dt*au,W=w+.5*dt*aw; force(X,Y,U,W,m,Mh,R,s,mm,Mst,ah,f,fs,beta,&bu,&bw);
      x+=dt*U; y+=dt*W; u+=dt*bu; w+=dt*bw; T+=dt; m-=A*m/tdd*pow(m/Mh,zeta)*dt; if(m<mend*m0[i]){S=2;break;} if(fabs(x*w-y*u)<jend*j0){S=1;break;}
      r=sqrt(x*x+y*y); if(r<rend&&.5*(u*u+w*w)<.5*vc*vc){S=1;break;} }
    ro[i]=sqrt(x*x+y*y); st[i]=S; mo[i]=m; to[i]=T; } }
