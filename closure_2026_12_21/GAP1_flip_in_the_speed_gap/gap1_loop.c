// GAP1: KSY1's per-lens shear loop, pair by pair (z_B > z_l + 0.2, its weights, signs and distance interpolation). Compiled by gap1_stage.py into the untracked data folder.
#include <math.h>
#include <stdlib.h>
void loop(long g0, long g1, const double*ra, const double*de, const double*zl, const double*chl, const double*S, long ns, const long*ST, long nx, long ny, double ra0, double de0, double CELL,
          const double*ED, long nk, double PREFM, double CH, double lr0, double dlr, long nR, long npl, const double*plT, double*O){
  const double rad = M_PI/180; double*tab = malloc(2048*sizeof(double)); const double*sr=S,*sd=S+ns,*e1=S+2*ns,*e2=S+3*ns,*w=S+4*ns,*zb=S+5*ns; long nq = 5+npl;
  for(long g=g0; g<g1; g++){
    double*o = O+g*nq*nk, th = ED[nk]*(1+zl[g])/chl[g], thd = th/rad, cd = cos(de[g]*rad);
    long i0=(long)floor((ra[g]-thd/cd-ra0)/CELL), i1=(long)floor((ra[g]+thd/cd-ra0)/CELL), j0=(long)floor((de[g]-thd-de0)/CELL), j1=(long)floor((de[g]+thd-de0)/CELL);
    if(i0<0)i0=0; if(j0<0)j0=0; if(i1>nx-1)i1=nx-1; if(j1>ny-1)j1=ny-1; double zm=0, dz=0;
    for(int ps=0; ps<2; ps++){
      if(ps){ if(zm==0) break; dz=zm/2047; tab[0]=0; double pe=1; for(long t=1;t<2048;t++){ double e=1/sqrt(0.3*pow(1+t*dz,3)+0.7); tab[t]=tab[t-1]+0.5*(e+pe)*dz; pe=e; } }
      for(long j=j0;j<=j1;j++) for(long q=ST[j*nx+i0]; q<ST[j*nx+i1+1]; q++){
        if(!(zb[q]>zl[g]+0.2)) continue;
        double dd=(sd[q]-de[g])*rad, d0=(sr[q]-ra[g])*rad; if(d0*d0+dd*dd>th*th) continue;
        if(!ps){ if(zb[q]>zm) zm=zb[q]; continue; }
        double dr=d0*cd, R=hypot(dr,dd)*chl[g]/(1+zl[g]); if(R<ED[0]||R>=ED[nk]) continue;
        long k=0; while(R>=ED[k+1]) k++;
        double ph=atan2(dd,dr), c2=cos(2*ph), s2=sin(2*ph), et=-(e1[q]*c2-e2[q]*s2), ex=e1[q]*s2+e2[q]*c2, f=zb[q]/dz; long t=(long)f; if(t>2046)t=2046;
        double cs=(tab[t]+(f-t)*(tab[t+1]-tab[t]))*CH, isc=PREFM*(chl[g]/(1+zl[g]))*((cs-chl[g])/cs); if(isc<=0) continue;
        double ww=w[q]*isc*isc; o[k]+=ww*et/isc; o[nk+k]+=ww*ex/isc; o[2*nk+k]+=ww; o[3*nk+k]+=1; o[4*nk+k]+=ww*R;
        if(npl){ double y=(log(R*1e3)-lr0)/dlr; long a=(long)y; if(a<0)a=0; if(a>nR-2)a=nR-2; for(long p=0;p<npl;p++){ const double*T=plT+(g*npl+p)*nR; o[(5+p)*nk+k]+=ww*(T[a]+(y-a)*(T[a+1]-T[a])); } }
      }
    }
  } free(tab);
}
