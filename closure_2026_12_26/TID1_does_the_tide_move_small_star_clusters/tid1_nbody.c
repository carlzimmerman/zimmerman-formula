/* small star cluster in the Galaxy's tide, plain Newton, every star pulls every star. Hill's equations, leapfrog, Coriolis turn after Boris.
   pc, km/s, solar masses; time in pc/(km/s) = 0.9778 Myr. x points away from the Galaxy's centre, y along its turning, z up. */
#include <math.h>
#include <stdlib.h>
static const double G=4.30091e-3;
static void acc(int n,const double*restrict x,const double*restrict y,const double*restrict z,const float*restrict mf,double e2,double*restrict ax,double*restrict ay,double*restrict az,float*restrict fx,float*restrict fy,float*restrict fz){
  float E=(float)e2; for(int i=0;i<n;i++){fx[i]=(float)x[i];fy[i]=(float)y[i];fz[i]=(float)z[i];}
  for(int i=0;i<n;i++){float sx=0,sy=0,sz=0,xi=fx[i],yi=fy[i],zi=fz[i];
    #pragma clang loop vectorize(enable) interleave(enable)
    for(int j=0;j<n;j++){float dx=fx[j]-xi,dy=fy[j]-yi,dz=fz[j]-zi,r2=dx*dx+dy*dy+dz*dz+E,q=1.0f/sqrtf(r2),f=mf[j]*q*q*q;sx+=f*dx;sy+=f*dy;sz+=f*dz;}
    ax[i]=G*sx;ay[i]=G*sy;az[i]=G*sz;}
}
/* X,V: n*3 arrays; out: nout*n*6 */
int run(int n,double*X,double*V,const double*m,double dt,int ns,int every,double e2,double OM,double TX,double NU2,double*out){
  float*u=malloc(sizeof(float)*4*n);double*w=malloc(sizeof(double)*9*n),*x=w,*y=w+n,*z=w+2*n,*vx=w+3*n,*vy=w+4*n,*vz=w+5*n,*ax=w+6*n,*ay=w+7*n,*az=w+8*n;int k=0;
  for(int i=0;i<n;i++)u[i]=(float)m[i];
  for(int i=0;i<n;i++){x[i]=X[3*i];y[i]=X[3*i+1];z[i]=X[3*i+2];vx[i]=V[3*i];vy[i]=V[3*i+1];vz[i]=V[3*i+2];}
  double t=OM*dt,s=2*t/(1+t*t),h=.5*dt; acc(n,x,y,z,u,e2,ax,ay,az,u+n,u+2*n,u+3*n);
  for(int q=0;q<ns;q++){
    /* symmetric: half kick (gravity+tide), full Coriolis turn split evenly round the drift */
    double t2=OM*h,s2=2*t2/(1+t2*t2);
    for(int i=0;i<n;i++){double a=vx[i]+h*(ax[i]+TX*x[i]),b=vy[i]+h*ay[i],c=vz[i]+h*(az[i]-NU2*z[i]);double p=a+b*t2,r=b-a*t2;a+=r*s2;b-=p*s2;vx[i]=a;vy[i]=b;vz[i]=c;x[i]+=dt*a;y[i]+=dt*b;z[i]+=dt*c;}
    acc(n,x,y,z,u,e2,ax,ay,az,u+n,u+2*n,u+3*n);
    for(int i=0;i<n;i++){double a=vx[i],b=vy[i];double p=a+b*t2,r=b-a*t2;a+=r*s2;b-=p*s2;vx[i]=a+h*(ax[i]+TX*x[i]);vy[i]=b+h*ay[i];vz[i]+=h*(az[i]-NU2*z[i]);}
    if((q+1)%every==0){double*o=out+(long)k*n*6;for(int i=0;i<n;i++){o[6*i]=x[i];o[6*i+1]=y[i];o[6*i+2]=z[i];o[6*i+3]=vx[i];o[6*i+4]=vy[i];o[6*i+5]=vz[i];}k++;}
  }
  free(w);free(u);return k;
}
