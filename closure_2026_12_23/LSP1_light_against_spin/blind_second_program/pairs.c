/* Blind second program: tangential shear pair sums and planted light.
   Sources sorted by cells of 0.1 deg in dec and ra. */
#include <math.h>
#include <stdlib.h>
#define NR 10
#define CELL 0.1
#define NX 3600
#define D2R (M_PI/180.0)
static double lin(const double*t,int n,double x0,double dx,double x){
 double u=(x-x0)/dx;int i;if(u<0)u=0;if(u>n-1.000001)u=n-1.000001;i=(int)u;u-=i;return t[i]*(1-u)+t[i+1]*u;}

/* mode 0 DECADE: aux = bin 0..3, sums of shear; mode 1 KiDS: aux = photometric redshift, chi table */
void measure(int mode,int nl,const double*lra,const double*ldec,const double*lz,const double*lDA,const double*lchi,
 double dzcut,const double*edges,int ny,double decmin,const long*start,
 const double*ra,const double*dec,const float*e1,const float*e2,const float*w,const float*aux,
 const double*chitab,int nchi,double dzchi,double c24pg,int nb,
 double*W,double*T,double*X,double*V,long*N,long*oct)
{
 double e2r[NR+1];
 for(int i=0;i<nl;i++){
  double tmax=edges[NR]/lDA[i];
  double dl=ldec[i]*D2R,sdl=sin(dl),cdl=cos(dl),tdeg=tmax/D2R;
  for(int k=0;k<=NR;k++){double s=sin(0.5*edges[k]/lDA[i]);e2r[k]=s*s;}
  int y0=(int)floor((ldec[i]-tdeg-decmin)/CELL),y1=(int)floor((ldec[i]+tdeg-decmin)/CELL);
  if(y0<0)y0=0; if(y1>=ny)y1=ny-1;
  double h=asin(sin(tmax)/cdl)/D2R; int x0=(int)floor((lra[i]-h)/CELL),x1=(int)floor((lra[i]+h)/CELL);
  double pre=lDA[i]/c24pg; /* 1/Sigma_crit = pre * Dls/Ds */
  for(int y=y0;y<=y1;y++)for(int xx=x0;xx<=x1;xx++){
   int x=((xx%NX)+NX)%NX; long c=(long)y*NX+x;
   for(long s=start[c];s<start[c+1];s++){
    if(mode==1 && !(aux[s]>lz[i]+dzcut)) continue;
    double ds=dec[s]*D2R,da=(ra[s]-lra[i]); if(da>180)da-=360; if(da<-180)da+=360; da*=D2R;
    double cds=cos(ds),a=sin(0.5*(ds-dl)),b=sin(0.5*da),q=a*a+cdl*cds*b*b;
    if(q>=e2r[NR]||q<e2r[0]) continue;
    int k=0; while(q>=e2r[k+1])k++;
    /* direction from lens to source, taken at the source */
    double px=sin(da)*cdl,py=sin(ds)*cdl*cos(da)-cds*sdl;
    double p2=px*px+py*py,c2=(px*px-py*py)/p2,s2=2*px*py/p2;
    double gt=-(e1[s]*c2-e2[s]*s2),gx=e1[s]*s2+e2[s]*c2;
    int bn=0; double ww=w[s],f=1;
    if(mode==0) bn=(int)aux[s];
    else {double cs=lin(chitab,nchi,0,dzchi,aux[s]); f=pre*(1-lchi[i]/cs);}
    long j=((long)i*nb+bn)*NR+k;
    W[j]+=ww*f*f; T[j]+=ww*f*gt; X[j]+=ww*f*gx; V[j]+=ww*ww*f*f*gt*gt; N[j]++;
    if(k>=7){int o=(px>0)*4+(py>0)*2+(fabs(px)>fabs(py)); oct[(long)i*8+o]++;}
   }}
 }
}
/* add the shear of each lens (table of light against log10 R, one per lens) to g1,g2; chis = true distance of each source */
void plant(int nl,const double*lra,const double*ldec,const double*lDA,const double*lchi,double rmax,
 int ny,double decmin,const long*start,const double*ra,const double*dec,const float*chis,double c24pg,
 const double*tab,int nt,double lr0,double dlr,float*g1,float*g2)
{
 for(int i=0;i<nl;i++){
  double tmax=rmax/lDA[i],dl=ldec[i]*D2R,sdl=sin(dl),cdl=cos(dl),tdeg=tmax/D2R,qm=sin(.5*tmax);qm*=qm;
  int y0=(int)floor((ldec[i]-tdeg-decmin)/CELL),y1=(int)floor((ldec[i]+tdeg-decmin)/CELL);
  if(y0<0)y0=0; if(y1>=ny)y1=ny-1;
  double h=asin(sin(tmax)/cdl)/D2R; int x0=(int)floor((lra[i]-h)/CELL),x1=(int)floor((lra[i]+h)/CELL);
  double pre=lDA[i]/c24pg;
  for(int y=y0;y<=y1;y++)for(int xx=x0;xx<=x1;xx++){
   int x=((xx%NX)+NX)%NX; long c=(long)y*NX+x;
   for(long s=start[c];s<start[c+1];s++){
    if(chis[s]<=lchi[i])continue;
    double ds=dec[s]*D2R,da=(ra[s]-lra[i]); if(da>180)da-=360; if(da<-180)da+=360; da*=D2R;
    double cds=cos(ds),a=sin(0.5*(ds-dl)),b=sin(0.5*da),q=a*a+cdl*cds*b*b;
    if(q>=qm||q<=0)continue;
    double R=2*asin(sqrt(q))*lDA[i]; if(R<5)R=5;
    double px=sin(da)*cdl,py=sin(ds)*cdl*cos(da)-cds*sdl,p2=px*px+py*py,c2=(px*px-py*py)/p2,s2=2*px*py/p2;
    double g=lin(tab+(long)i*nt,nt,lr0,dlr,log10(R))*pre*(1-lchi[i]/chis[s]);
    g1[s]-=g*c2; g2[s]+=g*s2;
   }}
 }
}
