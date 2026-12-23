// WFI17: shear sums per group of lenses, slice of sources and ring. slices: 0 zb < z - .06; 1 |zb - z| <= .06; 2 .06 to .2 behind; 3..3+NB-1 distance bins whose lower edge (or mean, for DECADE) is behind z + .2
// O[group][slice][ring][5]: w et, w ex, w, n, w^2 ex^2 + w^2 et^2 (noise)
#include <math.h>
void loop(long g0,long g1,const double*ra,const double*de,const double*z,const double*DA,const int*grp,const double*sr,const double*sd,const float*e1,const float*e2,const float*w,const float*zb,const int*tb,const long*ST,long NX,long NY,double R0,double D0,double C,const double*ED,long NK,long NS,const double*LOW,double sg,double*O){
 const double rad=M_PI/180;
 for(long g=g0;g<g1;g++){ double*o=O+(long)grp[g]*NS*NK*5; double cd=cos(de[g]*rad),th=ED[NK]/DA[g]/rad,t2=th*th;
  long i0=floor((ra[g]-th/cd-R0)/C),i1=floor((ra[g]+th/cd-R0)/C),j0=floor((de[g]-th-D0)/C),j1=floor((de[g]+th-D0)/C); if(i0<0)i0=0; if(j0<0)j0=0; if(i1>NX-1)i1=NX-1; if(j1>NY-1)j1=NY-1; if(i0>i1)continue;
  for(long j=j0;j<=j1;j++) for(long q=ST[j*NX+i0];q<ST[j*NX+i1+1];q++){
   double dd=sd[q]-de[g],dr=(sr[q]-ra[g])*cos(.5*(sd[q]+de[g])*rad),s=dr*dr+dd*dd; if(s>=t2)continue; double R=sqrt(s)*rad*DA[g]; if(R<ED[0])continue; long k=0; while(k<NK-1&&R>=ED[k+1])k++;
   double c2=(dr*dr-dd*dd)/s,s2=2*dr*dd/s,E2=sg*e2[q],et=-(e1[q]*c2-E2*s2),ex=e1[q]*s2+E2*c2,ww=w[q],dz=zb[q]-z[g]; int sl[2]={-1,-1}; if(dz<-.06)sl[0]=0; else if(dz<=.06)sl[0]=1; else if(dz<=.2)sl[0]=2; if(tb[q]>=1&&LOW[tb[q]-1]>=z[g]+.199)sl[1]=2+tb[q];
   for(int c=0;c<2;c++) if(sl[c]>=0){ double*p=o+(sl[c]*NK+k)*5; p[0]+=ww*et;p[1]+=ww*ex;p[2]+=ww;p[3]+=1;p[4]+=ww*ww*(et*et+ex*ex)/2; } } } }
