/* BLW1: mass in a window, and the pull of the window law. Units kpc, km/s, Msun. Shapes: 0 ball, 1 gauss exp(-s^2/2), 2 poisson (1+s^2)^-2.
   A disc component = surface density Sig(r) (rings) x vertical profile (vt 0 exp(-|z|/h)/2h, 1 sech^2(z/h)/2h, 2 two thin layers at +-h, half each). A sphere component = shells. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
static const double GX[6]={0.033765242898424,0.169395306766868,0.380690406958402,0.619309593041598,0.830604693233132,0.966234757101576},GW[6]={0.085662246189585,0.180380786524069,0.233956967286346,0.233956967286346,0.180380786524069,0.085662246189585};
typedef struct {
  int kind,vt,nr; double h; const double *r,*m,*sig; double *cum,mtot,rmin,rmax;   /* rings / shells: radius, mass, surface (volume) density */
  int nx,ny,nd,nz; double x0,dx,yA0,dyA,d0,dd,ell,y0,dy,zs,z0,dz; double *A,*B,*E,*V,*T3; } Comp;
static double i0e_(double x){ double t; if(x<3.75){t=x/3.75;t*=t;return exp(-x)*(1+t*(3.5156229+t*(3.0899424+t*(1.2067492+t*(.2659732+t*(.0360768+t*.0045813))))));}
  t=3.75/x; return (.39894228+t*(.01328592+t*(.00225319+t*(-.00157565+t*(.00916281+t*(-.02057706+t*(.02635537+t*(-.01647633+t*.00392377))))))))/sqrt(x);}
static double sigat(const Comp*c,double r){ if(r>=c->rmax||r<=0)return 0; if(r<=c->r[0])return c->sig[0]; double f=log(r/c->r[0])/log(c->r[c->nr-1]/c->r[0])*(c->nr-1); int i=(int)f; if(i>=c->nr-1)return c->sig[c->nr-1]; f-=i; return (1-f)*c->sig[i]+f*c->sig[i+1]; }
static double cumat(const Comp*c,double r){ if(r<=0)return 0; if(r>=c->rmax)return c->mtot; if(r<=c->rmin)return 0; /* cum[i] = mass inside the outer edge of ring i; edges log-spaced */
  double f=log(r/c->rmin)/log(c->rmax/c->rmin)*c->nr; int i=(int)f; if(i>=c->nr)return c->mtot; f-=i; double lo=i?c->cum[i-1]:0; return lo+f*(c->cum[i]-lo); }
/* ---- thin disc / sphere kernels at (rho, q); ball: q = circle radius a; gauss: q = R; poisson: q = sqrt(R^2+h^2) */
static double disc_kernel(const Comp*c,int shape,double p,double q,const double*gx,const double*gw,int ng){
  double S=0; int k;
  if(shape==0){ if(q<=0||q<=p-c->rmax)return 0; if(q>=p+c->rmax)return c->mtot;
    if(q<.12*p){ for(k=0;k<ng;k++){double psi=PI*gx[k],r=p-q*cos(psi),cc=(r*r+p*p-q*q)/(2*r*p); S+=gw[k]*PI*q*sin(psi)*sigat(c,r)*2*r*acos(cc<-1?-1:cc>1?1:cc);} return S; }
    double lo=fabs(p-q),hi=p+q; int i0=(int)(log(lo/c->rmin)/log(c->rmax/c->rmin)*c->nr)-1,i1; if(lo<=c->rmin||i0<0)i0=0; if(i0>c->nr)i0=c->nr; i1=hi>=c->rmax?c->nr:(int)(log(hi/c->rmin)/log(c->rmax/c->rmin)*c->nr)+2; if(i1>c->nr)i1=c->nr;
    if(q>p&&i0>0)S=c->cum[i0-1];
    for(k=i0;k<i1;k++){double r=c->r[k],cc=(r*r+p*p-q*q)/(2*r*p); if(cc<=-1)S+=c->m[k]; else if(cc<1)S+=c->m[k]*acos(cc)/PI;} return S; }
  if(shape==1){ double i2=1/(q*q);
    if(q<.1*p){ for(k=0;k<ng;k++){double t=-7+14*gx[k],r=p+t*q; if(r>0)S+=gw[k]*14*q*2*PI*r*sigat(c,r)*exp(-.5*t*t)*i0e_(p*r*i2);} }
    else for(k=0;k<c->nr;k++){double r=c->r[k],t=(p-r)/q; if(t*t<1400)S+=c->m[k]*exp(-.5*t*t)*i0e_(p*r*i2);} return S; }
  double q2=q*q,q4=q2*q2;
#define PK(r) ({double d_=(p-(r)),e_=(p+(r)),v_=(d_*d_+q2)*(e_*e_+q2); q4*(q2+p*p+(r)*(r))/(v_*sqrt(v_));})
  if(q<.1*p){ double t0=asinh(-p/q),t1=asinh((c->rmax-p)/q); if(p>c->rmax*1.0001){ for(k=0;k<c->nr;k++)S+=c->m[k]*PK(c->r[k]); return S; } double b[3]={t0,0,t1}; if(t1<0)b[1]=.5*(t0+t1); for(int s=0;s<2;s++)for(k=0;k<ng;k++){double t=b[s]+(b[s+1]-b[s])*gx[k],r=p+q*sinh(t); if(r>0)S+=gw[k]*(b[s+1]-b[s])*q*cosh(t)*2*PI*r*sigat(c,r)*PK(r);} }
  else for(k=0;k<c->nr;k++)S+=c->m[k]*PK(c->r[k]); return S; }
static double sph_kernel(const Comp*c,int shape,double p,double R){ double S=0; int k;
  if(p<1e-3*R)p=1e-3*R;
  if(shape==0){ if(R<=p-c->rmax)return 0; if(R>=p+c->rmax)return c->mtot; if(R<.05*p)return 4*PI/3*R*R*R*sigat(c,p); for(k=0;k<c->nr;k++){double r=c->r[k],f=(R*R-(r-p)*(r-p))/(4*r*p); if(p+r<=R)f=1; S+=c->m[k]*(f<0?0:f>1?1:f);} return S; }
  if(shape==1){ if(R<.05*p&&p<.8*c->rmax)return pow(2*PI,1.5)*R*R*R*sigat(c,p); for(k=0;k<c->nr;k++){double r=c->r[k],a=(r-p)/R,b=(r+p)/R,x=2*r*p/(R*R); S+=c->m[k]*(x<1e-5?exp(-.5*(a*a)):exp(-.5*a*a)*(-expm1(-x))/x);} return S; }
  if(R<.02*p&&p<.8*c->rmax)return PI*PI*R*R*R*sigat(c,p); for(k=0;k<c->nr;k++){double r=c->r[k],R2=R*R; S+=c->m[k]*R2*R2/((R2+(r-p)*(r-p))*(R2+(r+p)*(r+p)));} return S; }
static double lk2(const double*T,int nx,int ny,double fx,double fy){ if(fx<0)fx=0; if(fx>nx-1.0001)fx=nx-1.0001; if(fy<0)fy=0; if(fy>ny-1.0001)fy=ny-1.0001; int i=(int)fx,j=(int)fy; fx-=i; fy-=j; const double*t=T+i*(long)ny+j; return (1-fx)*((1-fy)*t[0]+fy*t[1])+fx*((1-fy)*t[ny]+fy*t[ny+1]); }
static double SL(double x){return log(x>1e-300?x:1e-300);}
/* ball lookup for disc or sphere */
static double lkball(const Comp*c,double p,double q){ if(q<=0)return 0; if(q>=p+c->rmax)return c->mtot; if(q<=p-c->rmax)return 0; double x=(log(p>1e-12?p:1e-12)-c->x0)/c->dx;
  if(q<.5*p&&x>0){ double y=(log(q/p)-c->yA0)/c->dyA,v=lk2(c->A,c->nx,c->ny,x,y); return v*(c->kind?4*PI/3*q*q*q:PI*q*q); }
  return lk2(c->B,c->nx,c->nd,x,(asinh((q-p)/c->ell)-c->d0)/c->dd); }
static double lkE(const Comp*c,double p,double q){ return lk2(c->E,c->nx,c->ny,(log(p>1e-12?p:1e-12)-c->x0)/c->dx,(log(q)-c->y0)/c->dy); }
static double fz(const Comp*c,double z){ z=fabs(z)/c->h; if(c->vt==0)return exp(-z)/(2*c->h); double e=exp(-2*z); return 4*e/((1+e)*(1+e))/(2*c->h); }
static double Sf(const Comp*c,double z){ if(c->vt==0)return .5*exp(-z/c->h); double e=exp(-2*z/c->h); return e/(1+e); }
static double Si(const Comp*c,double S){ if(S<1e-300)S=1e-300; if(c->vt==0)return -c->h*log(2*S); return .5*c->h*log((1-S)/S); }
double mass(const Comp*c,int shape,double p,double z,double R){
  int k; z=fabs(z);
  if(c->kind){ double s=sqrt(p*p+z*z); return shape==0?lkball(c,s,R):exp(lkE(c,s<1e-3*R?1e-3*R:s,R)); }
  if(c->vt==2){ double M=0; for(k=-1;k<2;k+=2){double h=z-k*c->h; if(shape==0){double a2=R*R-h*h; if(a2>0)M+=.5*lkball(c,p,sqrt(a2));} else if(shape==1)M+=.5*exp(lkE(c,p,R)-.5*h*h/(R*R)); else {double q2=R*R+h*h; M+=.5*exp(lkE(c,p,sqrt(q2)))*pow(R*R/q2,2);} } return M; }
  if(shape==0){ double M=0,za,zb; for(int side=0;side<2;side++){ double zz=side?-z:z; za=zz-R; zb=zz+R; if(zb<=0)continue; if(za<0)za=0; double S1=Sf(c,za),S2=Sf(c,zb),d=S1-S2; if(d<=0)continue; double s=0; for(k=0;k<6;k++){double h=zz-Si(c,S2+d*GX[k]),a2=R*R-h*h; if(a2>0)s+=GW[k]*lkball(c,p,sqrt(a2));} M+=d*s; } return M; }
  double x=(log(p>1e-12?p:1e-12)-c->x0)/c->dx,y=(log(R)-c->y0)/c->dy,w=(asinh(z/c->zs)-c->z0)/c->dz;
  if(shape==1)return exp(lk2(c->E,c->nx,c->ny,x,y)+lk2(c->V,c->nz,c->ny,w,y));
  if(x<0)x=0; if(x>c->nx-1.0001)x=c->nx-1.0001; int i=(int)x; x-=i; long s=(long)c->nz*c->ny; return exp((1-x)*lk2(c->T3+i*s,c->nz,c->ny,w,y)+x*lk2(c->T3+(i+1)*s,c->nz,c->ny,w,y)); }
Comp* comp_new(int kind,int vt,double h,int nr,const double*r,const double*m,const double*sig,double rmin,double rmax,int shape,double R0,double Rlo,double Rhi,double refine,const double*gx,const double*gw,int ng){
  Comp*c=calloc(1,sizeof(Comp)); c->kind=kind;c->vt=vt;c->h=h;c->nr=nr;c->r=r;c->m=m;c->sig=sig;c->rmin=rmin;c->rmax=rmax; c->cum=malloc(nr*8); double s=0; int i,j,l; for(i=0;i<nr;i++){s+=m[i];c->cum[i]=s;} c->mtot=s;
  double dx=(shape==0?.02:.06)/refine; c->x0=log(.02*R0); c->nx=(int)((log(3*Rhi)-c->x0)/dx)+2; c->dx=dx;
  if(shape==0){ c->ell=.05*R0; c->yA0=log(1e-3); c->ny=(int)(60*refine); c->dyA=(log(.5)-c->yA0)/(c->ny-1); c->A=malloc(sizeof(double)*c->nx*c->ny);
    double dm=asinh(1.6*Rhi/c->ell); c->nd=(int)(2*dm/(.05/refine))|1; c->d0=-dm; c->dd=2*dm/(c->nd-1); c->B=malloc(sizeof(double)*c->nx*c->nd);
    for(i=0;i<c->nx;i++){double p=exp(c->x0+i*dx); for(j=0;j<c->ny;j++){double q=p*exp(c->yA0+j*c->dyA); c->A[i*(long)c->ny+j]=kind?sph_kernel(c,0,p,q)/(4*PI/3*q*q*q):disc_kernel(c,0,p,q,gx,gw,ng)/(PI*q*q);}
      for(j=0;j<c->nd;j++){double q=p+c->ell*sinh(c->d0+j*c->dd); c->B[i*(long)c->nd+j]=q<=0?0:kind?sph_kernel(c,0,p,q):disc_kernel(c,0,p,q,gx,gw,ng);} } return c; }
  c->dy=dx; c->y0=log(Rlo); c->ny=(int)((log(3*Rhi)-c->y0)/dx)+2; if(shape==2)c->ny+=(int)(1./dx); c->E=malloc(sizeof(double)*c->nx*c->ny);
  for(i=0;i<c->nx;i++)for(j=0;j<c->ny;j++){double p=exp(c->x0+i*dx),q=exp(c->y0+j*c->dy); c->E[i*(long)c->ny+j]=SL(kind?sph_kernel(c,shape,p,q):disc_kernel(c,shape,p,q,gx,gw,ng));}
  if(kind||vt==2)return c;
  c->zs=.3*h; c->z0=0; double zm=asinh(6*Rhi/c->zs); c->nz=(int)(zm/(dx*1.3))+2; c->dz=zm/(c->nz-1); double*NZ=malloc(sizeof(double)*200),*NW=malloc(sizeof(double)*200);
  if(shape==1)c->V=malloc(sizeof(double)*c->nz*c->ny); else c->T3=malloc(sizeof(double)*(long)c->nx*c->nz*c->ny);
  for(i=0;i<c->nz;i++)for(j=0;j<c->ny;j++){ double z=c->zs*sinh(i*c->dz),R=exp(c->y0+j*c->dy),b[40]; int nb=0; static const double u1[6]={0,.3,1,2.5,6,14},u2[6]={0,.5,1.3,3,7,20};
    for(l=0;l<6;l++){b[nb++]=u1[l]*h; if(l)b[nb++]=-u1[l]*h;} b[nb++]=20*h;b[nb++]=-20*h; for(l=0;l<6;l++)for(int sg=-1;sg<2;sg+=2){double v=z+sg*u2[l]*R; if(fabs(v)<20*h&&(l||sg>0))b[nb++]=v;}
    for(int a=1;a<nb;a++){double v=b[a];int e=a-1;while(e>=0&&b[e]>v){b[e+1]=b[e];e--;}b[e+1]=v;}
    int nn=0; for(int a=0;a<nb-1;a++){double L=b[a+1]-b[a]; if(L>1e-12*h)for(l=0;l<6;l++){double zz=b[a]+L*GX[l]; NZ[nn]=z-zz; NW[nn++]=L*GW[l]*fz(c,zz);} }
    if(shape==1){double s1=0; for(l=0;l<nn;l++)s1+=NW[l]*exp(-.5*NZ[l]*NZ[l]/(R*R)); double far=-.5*z*z/(R*R); c->V[i*(long)c->ny+j]=s1>1e-280?log(s1):far;}
    else for(int ix=0;ix<c->nx;ix++){double s1=0; for(l=0;l<nn;l++){double q2=R*R+NZ[l]*NZ[l],fy=(.5*log(q2)-c->y0)/c->dy,t=R*R/q2; int jj=(int)fy; if(jj>c->ny-2)jj=c->ny-2; fy-=jj; const double*e=c->E+ix*(long)c->ny+jj; if(jj==c->ny-2&&fy>1)fy=1; s1+=NW[l]*t*t*exp((1-fy)*e[0]+fy*e[1]);} c->T3[((long)ix*c->nz+i)*c->ny+j]=SL(s1);} }
  free(NZ);free(NW); return c; }
void comp_free(Comp*c){ free(c->cum);free(c->A);free(c->B);free(c->E);free(c->V);free(c->T3);free(c); }
double comp_mass(Comp*c,int shape,double p,double z,double R){return mass(c,shape,p,z,R);}
/* pull at (X,0,Z). nodes: R, s (1 for the ball), cos(alpha) from the direction to the centre, weight. out[mix][0..2nf][3]: Newton, then (H-1) part for each a0, then the same from R < Lcut. */
void pull(int nc,Comp**c,int shape,double X,double Z,int nn,const double*R,const double*s,const double*ca,const double*w,int np,const double*psi,const double*wp,int nm,const double*mix,int nf,const double*a0,double G,double CW,int nH,double lu0,double dlu,const double*H,double Lcut,double*out){
  double r=sqrt(X*X+Z*Z),e1x=-X/r,e1z=-Z/r,e3x=-e1z,e3z=e1x; int nt=1+2*nf; memset(out,0,sizeof(double)*nm*nt*3); double mc[64];
  if(e3z<0){e3z=-e3z;e3x=-e3x;}
  for(int i=0;i<nn;i++){ double sa=sqrt(fmax(0,1-ca[i]*ca[i])),d=R[i]*s[i],pre=CW*G*w[i]/(R[i]*R[i]);
    for(int j=0;j<np;j++){ double cp=cos(psi[j]),sp=sin(psi[j]),nx=ca[i]*e1x+sa*cp*e3x,ny=sa*sp,nz=ca[i]*e1z+sa*cp*e3z,x=X+d*nx,y=d*ny,z=Z+d*nz,p=sqrt(x*x+y*y); int k,m;
      for(k=0;k<nc;k++)mc[k]=mass(c[k],shape,p,z,R[i]);
      for(m=0;m<nm;m++){ double M=0; for(k=0;k<nc;k++)M+=mix[m*nc+k]*mc[k]; if(M<=0)continue; double W=pre*wp[j]*M,lM=log(G*M/(R[i]*R[i])),*o=out+m*nt*3; o[0]+=W*nx;o[2]+=W*nz;
        for(int f=0;f<nf;f++){ double t=(lM-a0[f]-lu0)/dlu; double h; if(t<=0)h=H[0]*exp(-.5*t*dlu); else if(t>=nH-1)h=0; else {int q=(int)t; t-=q; h=(1-t)*H[q]+t*H[q+1];} h*=W; double*u=o+3*(1+f); u[0]+=h*nx;u[2]+=h*nz; if(R[i]<Lcut){u=o+3*(1+nf+f);u[0]+=h*nx;u[2]+=h*nz;} } } } } }
