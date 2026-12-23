/* WFI20 blind: ring-mean surface density of other halos round hosts; bilinear table in (ln c, ln x) */
#include <math.h>
void add(int nh,const double*hx,const double*hy,long np,const int*ih,const int*jo,
 const double*ox,const double*oy,const double*om,const double*orv,const double*lc,double box,
 int na,const double*ra,int nphi,int nc,double lc0,double dlc,int nx,double lx0,double dlx,double xt,const double*tab,double*out){
 double cs[64],sn[64];
 for(int k=0;k<nphi;k++){double p=2*M_PI*(k+.5)/nphi;cs[k]=cos(p);sn[k]=sin(p);}
 for(long q=0;q<np;q++){
  int i=ih[q],j=jo[q];
  double dx=ox[j]-hx[i],dy=oy[j]-hy[i];
  dx-=box*rint(dx/box);dy-=box*rint(dy/box);
  double d=sqrt(dx*dx+dy*dy),R=orv[j],amp=om[j]/(R*R);
  double fc=(lc[j]-lc0)/dlc;
  if(fc<0)fc=0;
  if(fc>nc-1.001)fc=nc-1.001;
  int c=(int)fc;fc-=c;
  const double*A=tab+(long)c*nx,*B=A+nx;
  for(int a=0;a<na;a++){
   if(fabs(d-ra[a])>=xt*R)continue;
   double s=0;
   for(int k=0;k<nphi;k++){
    double ux=ra[a]*cs[k]-dx,uy=ra[a]*sn[k]-dy,r2=(ux*ux+uy*uy)/(R*R);
    if(r2>=xt*xt)continue;
    double f=(0.5*log(r2+1e-12)-lx0)/dlx;
    if(f<0)f=0;
    int x=(int)f;if(x>nx-2)x=nx-2;
    f-=x;
    s+=(1-fc)*(A[x]*(1-f)+A[x+1]*f)+fc*(B[x]*(1-f)+B[x+1]*f);
   }
   out[(long)i*na+a]+=amp*s/nphi;
  }
 }
}
