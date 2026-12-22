// blind re-measurement core. Catalogue "s" is sorted into dec rows (height H deg, first row at D0), RA ascending inside a row.
#include <math.h>
#include <stdlib.h>
#define D2R 0.017453292519943295
typedef struct {long n,nrow; double D0,H; const long*start; const double*ra; const double*sd; const double*cd;} G;
static long lb(const double*a,long lo,long hi,double v){while(lo<hi){long m=(lo+hi)/2; if(a[m]<v)lo=m+1; else hi=m;} return lo;}
#define LOOP(RA,DEC,TH) \
  double sdl=sin((DEC)*D2R), cdl=cos((DEC)*D2R); double half=(TH)/cos((fabs(DEC)+(TH))*D2R)*1.0001; \
  long r0=(long)floor(((DEC)-(TH)-D0)/H), r1=(long)floor(((DEC)+(TH)-D0)/H); if(r0<0)r0=0; if(r1>=nrow)r1=nrow-1; \
  for(long r=r0;r<=r1;r++){ long a=lb(sra,start[r],start[r+1],(RA)-half), b=lb(sra,start[r],start[r+1],(RA)+half); \
   for(long j=a;j<b;j++){ double da=(sra[j]-(RA))*D2R, sa=sin(da), ca=cos(da); double x=cd[j]*sa, y=sd[j]*cdl-cd[j]*sdl*ca; double s2=x*x+y*y;
#define ENDLOOP }}
#define CATARGS long nrow,double D0,double H,const long*start,const double*sra,const double*sd,const double*cd

// shear pairs. edges in rad of proper kpc: ring k if R in [ed[k],ed[k+1]).  chi in Mpc. K=4piG/c^2 in pc^2/Msun * Mpc -> per (Msun/pc^2)
void shear(CATARGS,const float*e1,const float*e2,const float*w,const float*zb,const double*chis,
  long nl,const double*ra,const double*dec,const double*z,const double*chil,int nr,const double*ed,double dzmin,double K,double e2sign,double rasign,double*out){
  // out[nl][nr][6]: W, W*et*Sc, W*ex*Sc, n, W^2*Sc^2*(e^2)/2, W*R
  for(long i=0;i<nl;i++){ double Da=chil[i]/(1+z[i])*1000.; double th=ed[nr]/Da/D2R; 
   double zmin=z[i]+dzmin;
   LOOP(ra[i],dec[i],th)
     if(zb[j]<=zmin) continue; double R=asin(sqrt(s2))*Da; if(R<ed[0]||R>=ed[nr]) continue; int k=0; while(R>=ed[k+1])k++;
     double iS=K*chil[i]/(1+z[i])*(chis[j]-chil[i])/chis[j]; if(iS<=0) continue;
     double X=rasign*x; double c2=(X*X-y*y)/s2, s_2=2*X*y/s2; double E1=e1[j],E2=e2sign*e2[j];
     double et=-(E1*c2+E2*s_2), ex=E1*s_2-E2*c2; double W=w[j]*iS*iS; double*o=out+(i*nr+k)*6;
     o[0]+=W; o[1]+=W*et/iS; o[2]+=W*ex/iS; o[3]+=1; o[4]+=W*W/iS/iS*(et*et+ex*ex)/2; o[5]+=W*R;
   ENDLOOP
  }}
// plant: add tangential shear DS(R)*iS to (g1,g2) of all sources behind lens; table in log10R (kpc) for each lens via (N*M): tab[nm][nt]
void plant(CATARGS,const float*zb,const double*chis,long nl,const double*ra,const double*dec,const double*z,const double*chil,const double*lm,
  const double*tab,int nm,double lm0,double dlm,int nt,double lr0,double dlr,double Rmin,double Rmax,double K,double e2sign,double rasign,double*g1,double*g2){
  for(long i=0;i<nl;i++){ double Da=chil[i]/(1+z[i])*1000.; double th=Rmax/Da/D2R; double fm=(lm[i]-lm0)/dlm; int im=(int)fm; fm-=im;
   LOOP(ra[i],dec[i],th)
     if(chis[j]<=chil[i]) continue; double R=asin(sqrt(s2))*Da; if(R<Rmin||R>=Rmax) continue;
     double fr=(log10(R)-lr0)/dlr; int ir=(int)fr; fr-=ir;
     double ds=(1-fm)*((1-fr)*tab[im*nt+ir]+fr*tab[im*nt+ir+1])+fm*((1-fr)*tab[(im+1)*nt+ir]+fr*tab[(im+1)*nt+ir+1]);
     double iS=K*chil[i]/(1+z[i])*(chis[j]-chil[i])/chis[j]; double X=rasign*x; double c2=(X*X-y*y)/s2, s_2=2*X*y/s2;
     g1[j]+=-ds*iS*c2; g2[j]+=-e2sign*ds*iS*s_2;
   ENDLOOP
  }}
// counts: galaxies with mag<lim[i] (and mag>=mlo), |zg-z|<f(1+z); disc R<R1, annulus R2..R3; exclude sep<ex arcsec
void counts(CATARGS,const float*mag,const float*zg,long nl,const double*ra,const double*dec,const double*z,const double*DaMpc,const double*lim,
  double mlo,double f,double R1,double R2,double R3,double ex,double*out){
  double exr=ex/3600*D2R; for(long i=0;i<nl;i++){ double Da=DaMpc[i]; double th=R3/Da/D2R, dz=f*(1+z[i]);
   LOOP(ra[i],dec[i],th)
     if(!(mag[j]<lim[i])||mag[j]<mlo||fabs(zg[j]-z[i])>=dz) continue; double s=asin(sqrt(s2)); if(s<exr) continue; double R=s*Da;
     if(R<R1) out[2*i]+=1; else if(R>=R2&&R<R3) out[2*i+1]+=1;
   ENDLOOP
  }}
// isolation: number of galaxies with brighter Mr within R1 Mpc and |dz|<f(1+z)
void isol(CATARGS,const double*mr,const double*zg,long nl,const double*ra,const double*dec,const double*z,const double*DaMpc,const double*mrl,double f,double R1,long*out){
  for(long i=0;i<nl;i++){ double Da=DaMpc[i]; double th=R1/Da/D2R, dz=f*(1+z[i]);
   LOOP(ra[i],dec[i],th)
     if(mr[j]<mrl[i]&&fabs(zg[j]-z[i])<dz&&asin(sqrt(s2))*Da<R1) out[i]++;
   ENDLOOP
  }}
// spectroscopic neighbours: within R1 Mpc at lens zspec and |dz|/(1+z)*c<dv ; excluding sep<1 arcsec
void specn(CATARGS,const double*zg,long nl,const double*ra,const double*dec,const double*z,const double*DaMpc,double dvc,double R1,double ex,long*out){
  double exr=ex/3600*D2R; for(long i=0;i<nl;i++){ double Da=DaMpc[i]; double th=R1/Da/D2R, dz=dvc*(1+z[i]);
   LOOP(ra[i],dec[i],th)
     double s=asin(sqrt(s2)); if(s>=exr&&s*Da<R1&&fabs(zg[j]-z[i])<dz) out[i]++;
   ENDLOOP
  }}
