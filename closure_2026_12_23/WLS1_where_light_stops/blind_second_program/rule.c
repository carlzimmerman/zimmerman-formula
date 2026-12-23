/* How many catalogue objects lie within rad[i] of a place, with key above thr[i] and |z - zl| below dz[i]; catalogue sorted in cells of 0.1 deg */
#include <math.h>
#define CELL 0.1
#define NX 3600
#define D2R (M_PI/180.0)
void count(long n,const double*ra,const double*dec,const double*rad,const double*thr,const double*zl,const double*dz,
 long ny,double dmin,const long*st,const double*cra,const double*cdec,const double*key,const double*cz,int*out)
{
 for(long i=0;i<n;i++){
  double r=rad[i],dl=dec[i]*D2R,cd=cos(dl),q0=sin(.5*r*D2R);q0*=q0;
  int y0=(int)floor((dec[i]-r-dmin)/CELL),y1=(int)floor((dec[i]+r-dmin)/CELL);
  if(y0<0)y0=0;if(y1>=ny)y1=ny-1;
  double h=asin(fmin(1,sin(r*D2R)/cd))/D2R;int x0=(int)floor((ra[i]-h)/CELL),x1=(int)floor((ra[i]+h)/CELL),c=0;
  for(int y=y0;y<=y1;y++)for(int xx=x0;xx<=x1;xx++){
   long k=(long)y*NX+((xx%NX)+NX)%NX;
   for(long s=st[k];s<st[k+1];s++){
    if(!(key[s]>thr[i])||!(fabs(cz[s]-zl[i])<dz[i]))continue;
    double a=sin(.5*(cdec[s]*D2R-dl)),b=sin(.5*(cra[s]-ra[i])*D2R);
    if(a*a+cd*cos(cdec[s]*D2R)*b*b<q0)c++;
   }}
  out[i]=c;
 }
}
