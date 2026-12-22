/* NWT34 shell code: cold shells crossing freely in their own mean field, a given baryon table, Lambda and orbital motion.
 * Each shell is a point in its orbital plane (x,y): angular momentum is kept exactly by the kick-drift-kick step.
 * Units kpc, km/s, Msun; time kpc/(km/s).  Compiled at run time by lib34.py into cache/. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef struct {
  double G, H0, OL, Om, eps, epsc, eta, l0, dl, xwall, qb; /* eps physical, epsc comoving softening; qb: baryons = qb x cold */
  int32_t n, ng, nstep, btab, kick1, nout, wall, ncold;       /* btab 1: use baryon table; kick1 1: kick on crossing R200(t) */
} Par;
static double aoft(const Par *P, double t){
  if (P->OL <= 0) return P->Om > 0 ? pow(1.5*P->H0*sqrt(P->Om)*t, 2./3.) : 1.0;
  return pow(P->Om/P->OL,1./3.)*pow(sinh(1.5*sqrt(P->OL)*P->H0*t),2./3.);
}
static void deposit(const Par *P, const double *x, const double *y, const double *m, double *M){
  int ng=P->ng; memset(M,0,ng*sizeof(double));
  for(int i=0;i<P->n;i++){
    double u=(0.5*log(x[i]*x[i]+y[i]*y[i]+1e-300)-P->l0)/P->dl;
    if(u<0){M[0]+=m[i];continue;}
    if(u>=ng-1) continue;
    int k=(int)u; double f=u-k; M[k]+=m[i]*(1-f); M[k+1]+=m[i]*f;
  }
  /* mass at node k is spread over the cell around it: half counts inside node k */
  double s=0; for(int k=0;k<ng;k++){double d=M[k]; M[k]=s+0.5*d; s+=d;}
}
static inline double look(const Par *P,const double *A,double u){
  if(u<0) return A[0]*exp(3*u*P->dl);
  if(u>=P->ng-1) return A[P->ng-1];
  int k=(int)u; double f=u-k; return A[k]*(1-f)+A[k+1]*f;
}
static void kickv(double *x,double *y,double *vx,double *vy,double v,double mu,double cph){
  double r=sqrt(*x**x+*y**y); double vr=(*x**vx+*y**vy)/r, vt=fabs(*x**vy-*y**vx)/r;
  double s=sqrt(fmax(0,1-mu*mu)); vr+=v*mu; double t2=vt*vt+v*v*s*s+2*vt*v*s*cph;
  *x=r;*y=0;*vx=vr;*vy=sqrt(fmax(t2,0));
}
/* t[0..nstep]; Mb[(nstep+1)*ng] baryon table; R2,M2 [nstep+1]: R200 and M200 of the lump.
 * per shell: tta,vtx (tangential speed given at tta), tk (time of kick in a small lump or at z_k), vsub (speed left after leaving it),
 * mode 0 none, 1 main lump always (v_k at tk), 2 small lump (vsub at tk), 3 decide by place: v_k inside R200(t), vsub outside. */
int run34(const Par *P,const double *t,double *x,double *y,double *vx,double *vy,const double *m,
  const double *tta,const double *rta,const double *vtx,const double *cph0,
  const double *tk,const double *vsub,const int32_t *mode,double vk,double Mmin,const double *mu,const double *cph,
  const double *Mb,const double *R2,const double *M2,
  const double *tout0,const double *tout1,double *Mavg,double *rsnap,
  double *Mtab,int32_t *kicked,double *tkick,double *twall,double *uwall,double *led,double *Etr,int64_t *nsub)
{
  int n=P->n,ng=P->ng; double *M0=malloc(ng*8),*M1=malloc(ng*8),*Mp=malloc(ng*8),wsum[16]={0};
  char *ta=calloc(n,1); int64_t ns=0; led[0]=led[1]=led[2]=0;
  memset(Mavg,0,(size_t)P->nout*ng*8);
  deposit(P,x,y,m,M1); memcpy(M0,M1,ng*8);
  double dtp=1;
  for(int s=0;s<P->nstep;s++){
    double t0=t[s],dt=t[s+1]-t0,tm=t0+0.5*dt,a=aoft(P,tm),e=P->epsc>0?P->epsc*a:P->eps,e2=e*e;
    if(Mtab) memcpy(Mtab+(size_t)s*ng,M1,ng*8);
    if(Etr){ /* total energy with baryons following the cold part */
      double K=0,W=0,phi=0; double *ph=Mp; ph[ng-1]=-M1[ng-1]*exp(-(P->l0+P->dl*(ng-1)));
      for(int k=ng-2;k>=0;k--){double ra=exp(P->l0+P->dl*k),rb=exp(P->l0+P->dl*(k+1));ph[k]=ph[k+1]-0.5*(M1[k]+M1[k+1])*(1/ra-1/rb);}
      for(int i=0;i<n;i++){double r2=x[i]*x[i]+y[i]*y[i],u=(0.5*log(r2+1e-300)-P->l0)/P->dl;if(u<0)u=0;
        phi=look(P,ph,u); K+=m[i]*(0.5*(vx[i]*vx[i]+vy[i]*vy[i])-0.5*P->OL*P->H0*P->H0*r2); W+=0.5*m[i]*phi;}
      Etr[2*s]=K; Etr[2*s+1]=W*P->G*(1+P->qb);
    }
    const double *b0=P->btab?Mb+(size_t)s*ng:0,*b1=P->btab?Mb+(size_t)(s+1)*ng:0;
    double L=P->OL*P->H0*P->H0, rw=P->wall?P->xwall*aoft(P,t[s+1]):0, Hw=P->H0*sqrt(P->Om*pow(aoft(P,t[s+1]),-3)+P->OL);
    for(int i=0;i<n;i++){
      double X=x[i],Y=y[i],U=vx[i],V=vy[i],tl=0;
      if(!ta[i]&&t0>=tta[i]){ ta[i]=1; double r=sqrt(X*X+Y*Y),v0=U*U+V*V;
        kickv(&X,&Y,&U,&V,vtx[i]*fmin(1,rta[i]/r),0.0,cph0[i]); led[0]+=0.5*m[i]*(U*U+V*V-v0);}
      if(!kicked[i]&&mode[i]>0&&t0>=tk[i]){ double r=sqrt(X*X+Y*Y),v0=U*U+V*V,v=mode[i]==1?vk:(mode[i]==2?vsub[i]:(r<R2[s]?vk:vsub[i]));
        kicked[i]=1; tkick[i]=t0; if(v>0){kickv(&X,&Y,&U,&V,v,mu[i],cph[i]);led[1]+=0.5*m[i]*(U*U+V*V-v0);} }
      if(P->kick1&&!kicked[i]&&M2[s]>=Mmin){ double r=sqrt(X*X+Y*Y); if(r<R2[s]){double v0=U*U+V*V;
        kicked[i]=2; tkick[i]=t0; kickv(&X,&Y,&U,&V,vk,mu[i],cph[i]);led[1]+=0.5*m[i]*(U*U+V*V-v0);} }
      double r2=X*X+Y*Y; double ac;
      #define ACC(TL) { double u_=(0.5*log(r2+1e-300)-P->l0)/P->dl; double f_=(TL)/dtp,g_=(TL)/dt; \
         double mc=look(P,M1,u_),mo=look(P,M0,u_); mc+=(mc-mo)*f_; if(mc<0)mc=0; \
         double mt=mc*(1+P->qb); if(P->btab) mt+=look(P,b0,u_)*(1-g_)+look(P,b1,u_)*g_; \
         double q=r2+e2; ac=P->G*mt/(q*sqrt(q)); }
      ACC(0)
      while(tl<dt){
        double w2=ac+1e-30, v2=U*U+V*V, h=P->eta/sqrt(w2+v2/(r2+e2)); if(tl+h>dt*(1-1e-9)) h=dt-tl; else if(tl+2*h>dt) h=0.5*(dt-tl);
        U+=0.5*h*(-ac+L)*X; V+=0.5*h*(-ac+L)*Y; X+=h*U; Y+=h*V; r2=X*X+Y*Y; tl+=h;
        ACC(tl)
        U+=0.5*h*(-ac+L)*X; V+=0.5*h*(-ac+L)*Y; ns++;
      }
      if(P->wall&&r2>rw*rw){ double r=sqrt(r2),vr=(X*U+Y*V)/r,vp=vr-Hw*r,v2_=U*U+V*V; if(vp>0){ if(twall[i]<0){twall[i]=t[s+1];uwall[i]=vp;}
          double d=-2*vp; U+=d*X/r; V+=d*Y/r; led[2]+=0.5*m[i]*(U*U+V*V-v2_); } }
      x[i]=X;y[i]=Y;vx[i]=U;vy[i]=V;
    }
    memcpy(M0,M1,ng*8); deposit(P,x,y,m,M1); dtp=dt;
    for(int o=0;o<P->nout;o++){ double te=t[s+1];
      if(te>=tout0[o]-1e-12&&te<=tout1[o]+1e-9){ wsum[o]+=dt; if(P->ncold>0){Par Q=*P;Q.n=P->ncold;deposit(&Q,x,y,m,Mp);} const double *Mo=P->ncold>0?Mp:M1; for(int k=0;k<ng;k++) Mavg[(size_t)o*ng+k]+=dt*Mo[k]; }
      if(te<=tout1[o]+1e-9) for(int i=0;i<n;i++) rsnap[(size_t)o*n+i]=sqrt(x[i]*x[i]+y[i]*y[i]); }
  }
  if(Mtab) memcpy(Mtab+(size_t)P->nstep*ng,M1,ng*8);
  for(int o=0;o<P->nout;o++) for(int k=0;k<ng;k++) Mavg[(size_t)o*ng+k]/=(wsum[o]>0?wsum[o]:1);
  *nsub=ns; free(M0);free(M1);free(Mp);free(ta); return 0;
}
