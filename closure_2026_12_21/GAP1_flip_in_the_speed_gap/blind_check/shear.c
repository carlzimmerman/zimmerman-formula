/* Blind check: pair loops. Written from scratch. Angles in degrees on input. */
#include <math.h>
#include <stdlib.h>
#define D2R 0.017453292519943295
#define NR 8
/* grid: cell = band*nx + ix ; start[] has ncell+1 entries; sources sorted by cell */
static inline long clampl(long a,long lo,long hi){return a<lo?lo:(a>hi?hi:a);}

/* shear stack per lens. edges: NR+1 ring edges in proper kpc.
   src: ra,dec,e1,e2,w,zb,chis (comoving Mpc)
   out: nl x NR x 5  : Sum wl/Sc^2, Sum wl*et/Sc, Sum wl*ex/Sc, npairs, Sum (wl*|e|)^2/2/Sc^2
   s1,s2 : sign applied to e1,e2.  plant: if not NULL, adds into (pe1,pe2) instead of measuring  */
void stack(long nl,const double*lra,const double*ldec,const double*lz,const double*lchi,
  const float*sra,const float*sdec,const float*e1,const float*e2,const float*w,const float*zb,const float*schi,
  const long*start,double ra0,double dec0,double dra,double ddec,long nx,long ny,
  const double*edges,double dzmin,double s1,double s2,double scfac,const double*raoff,const double*decoff,float*out)
{
  /* sra,sdec are float offsets from (ra0,dec0) in degrees: resolution ~ 0.02 arcsec */
  double e2edge[NR+1];
  for(long l=0;l<nl;l++){
    double z=lz[l],chil=lchi[l],Dl=chil/(1+z);           /* Mpc */
    double kpcdeg=Dl*1000.*D2R;                           /* kpc per degree */
    double thmax=edges[NR]/kpcdeg;
    double la=lra[l]-ra0, ld=ldec[l]-dec0;
    double dl=ldec[l]*D2R, sdl=sin(dl), cdl=cos(dl);
    for(int k=0;k<=NR;k++) e2edge[k]=edges[k]*edges[k];
    long b0=clampl((long)floor((ld-thmax)/ddec),0,ny-1), b1=clampl((long)floor((ld+thmax)/ddec),0,ny-1);
    double cmin=cos((fabs(ldec[l])+thmax)*D2R);
    double thx=thmax/cmin;
    long x0=clampl((long)floor((la-thx)/dra),0,nx-1), x1=clampl((long)floor((la+thx)/dra),0,nx-1);
    float*o=out+l*NR*5; double acc[NR][5]={{0}};
    double pref=scfac*Dl;
    for(long b=b0;b<=b1;b++){
      long i0=start[b*nx+x0], i1=start[b*nx+x1+1];
      for(long i=i0;i<i1;i++){
        if(zb[i]<=z+dzmin) continue;
        double da=((double)sra[i]-la)*D2R, dd=((double)sdec[i]-ld)*D2R;
        double ds=dl+dd;
        /* local tangent plane: x along +RA, y along +Dec */
        double cds=cdl*(1-dd*dd/2)-sdl*(dd-dd*dd*dd/6);
        double x=cds*(da-da*da*da/6);
        double y=(dd-dd*dd*dd/6)+cds*sdl*(da*da/2);
        double r2=x*x+y*y, R2=r2*(Dl*1000.)*(Dl*1000.);
        if(R2>=e2edge[NR]||R2<e2edge[0]) continue;
        int k=0; while(R2>=e2edge[k+1]) k++;
        double c2=(x*x-y*y)/r2, s2p=2*x*y/r2;
        double iSc=pref*(1-chil/schi[i]);                 /* 1/Sigma_crit in pc^2/Msun */
        double a=s1*e1[i], c=s2*e2[i];
        double et=-(a*c2+c*s2p), ex=(a*s2p-c*c2);
        double wi=w[i];
        acc[k][0]+=wi*iSc*iSc; acc[k][1]+=wi*et*iSc; acc[k][2]+=wi*ex*iSc; acc[k][3]+=1;
        acc[k][4]+=wi*wi*iSc*iSc*0.5*(a*a+c*c);
      }
    }
    for(int k=0;k<NR;k++) for(int j=0;j<5;j++) o[k*5+j]=(float)acc[k][j];
  }
}

/* add the shear of model lenses to the source ellipticities.
   tab: DeltaSigma [Msun/pc^2] on ngrid log-spaced R (kpc) for each lens via index mass m (interp in logM too) */
void plant(long nl,const double*lra,const double*ldec,const double*lz,const double*lchi,const double*lm,
  const float*sra,const float*sdec,float*pe1,float*pe2,const float*schi,const float*zb,
  const long*start,double ra0,double dec0,double dra,double ddec,long nx,long ny,
  double Rmin,double Rmax,double dzmin,double s1,double s2,double scfac,
  const double*tab,long nm,double m0,double dm,long nR,double lR0,double dlR)
{
  for(long l=0;l<nl;l++){
    double z=lz[l],chil=lchi[l],Dl=chil/(1+z);
    double kpcdeg=Dl*1000.*D2R, thmax=Rmax/kpcdeg;
    double la=lra[l]-ra0, ld=ldec[l]-dec0, dl=ldec[l]*D2R, sdl=sin(dl), cdl=cos(dl);
    long b0=clampl((long)floor((ld-thmax)/ddec),0,ny-1), b1=clampl((long)floor((ld+thmax)/ddec),0,ny-1);
    double thx=thmax/cos((fabs(ldec[l])+thmax)*D2R);
    long x0=clampl((long)floor((la-thx)/dra),0,nx-1), x1=clampl((long)floor((la+thx)/dra),0,nx-1);
    double fm=(lm[l]-m0)/dm; long im=clampl((long)floor(fm),0,nm-2); fm-=im;
    double pref=scfac*Dl;
    for(long b=b0;b<=b1;b++) for(long i=start[b*nx+x0];i<start[b*nx+x1+1];i++){
      if(zb[i]<=z+dzmin) continue;
      double da=((double)sra[i]-la)*D2R, dd=((double)sdec[i]-ld)*D2R;
      double cds=cdl*(1-dd*dd/2)-sdl*(dd-dd*dd*dd/6);
      double x=cds*(da-da*da*da/6), y=(dd-dd*dd*dd/6)+cds*sdl*(da*da/2);
      double r2=x*x+y*y, R=sqrt(r2)*Dl*1000.;
      if(R>=Rmax||R<Rmin) continue;
      double fr=(log(R)-lR0)/dlR; long ir=clampl((long)floor(fr),0,nR-2); fr-=ir;
      double lds=(1-fm)*((1-fr)*tab[im*nR+ir]+fr*tab[im*nR+ir+1])+fm*((1-fr)*tab[(im+1)*nR+ir]+fr*tab[(im+1)*nR+ir+1]);
      double gt=exp(lds)*pref*(1-chil/schi[i]);
      double c2=(x*x-y*y)/r2, s2p=2*x*y/r2;
      pe1[i]+=(float)(-gt*c2*s1); pe2[i]+=(float)(-gt*s2p*s2);
    }
  }
}

/* neighbours: for each target the smallest (M_nb - M_target) inside rmax Mpc and |dz|<dzw*(1+z);
   out: best, and number with M_nb-M_target < thr */
void neigh(long nl,const double*lra,const double*ldec,const double*lz,const double*lchi,const double*lM,const long*selfid,
  long nn,const double*nra,const double*ndec,const double*nz,const double*nM,const long*nid,
  const long*start,double ra0,double dec0,double dra,double ddec,long nx,long ny,
  double rmax,double dzw,double thr,double*best,int*cnt)
{
  for(long l=0;l<nl;l++){
    double z=lz[l],Dl=lchi[l]/(1+z), th=rmax/Dl, thd=th/D2R, dzm=dzw*(1+z);
    double la=lra[l]-ra0, ld=ldec[l]-dec0, sdl=sin(ldec[l]*D2R),cdl=cos(ldec[l]*D2R);
    double thx=thd/cos((fabs(ldec[l])+thd)*D2R);
    long b0=clampl((long)floor((ld-thd)/ddec),0,ny-1), b1=clampl((long)floor((ld+thd)/ddec),0,ny-1);
    long x0=clampl((long)floor((la-thx)/dra),0,nx-1), x1=clampl((long)floor((la+thx)/dra),0,nx-1);
    double h=sin(th/2); h*=h; best[l]=99; cnt[l]=0;
    for(long b=b0;b<=b1;b++) for(long i=start[b*nx+x0];i<start[b*nx+x1+1];i++){
      if(nid[i]==selfid[l]) continue;
      if(fabs(nz[i]-z)>=dzm) continue;
      double a=sin((ndec[i]-ldec[l])*D2R/2), c=sin((nra[i]-lra[l])*D2R/2);
      if(a*a+cdl*cos(ndec[i]*D2R)*c*c>h) continue;
      double d=nM[i]-lM[l]; if(d<best[l]) best[l]=d; if(d<thr) cnt[l]++;
    }
  }
}
