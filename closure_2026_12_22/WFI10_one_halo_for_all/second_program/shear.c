// WFI11 blind: per lens, per tomographic bin, per ring sums. O[g][cut2][bin6][ring NK][5]: sum w et, sum w ex, sum w, count, sum w T(R)
#include <math.h>
void loop(long g0,long g1,const double*ra,const double*de,const double*z,const double*DA,const int*own,
  const double*sr,const double*sd,const float*e1,const float*e2,const float*w,const float*zb,const int*tb,const long*ST,long NX,long NY,double R0,double D0,double C,
  const double*ED,long NK,const double*T,long nT,double lT0,double dlT,const int*Ti,float*O){
 const double rad=M_PI/180;
 for(long g=g0;g<g1;g++){
  float*o=O+(long)own[g]*2*6*NK*5; double cd=cos(de[g]*rad),th=ED[NK]/DA[g]/rad; long k;
  long i0=floor((ra[g]-th/cd-R0)/C),i1=floor((ra[g]+th/cd-R0)/C),j0=floor((de[g]-th-D0)/C),j1=floor((de[g]+th-D0)/C);
  if(i0<0)i0=0; if(j0<0)j0=0; if(i1>NX-1)i1=NX-1; if(j1>NY-1)j1=NY-1;
  double t2=th*th;
  for(long j=j0;j<=j1;j++) for(long q=ST[j*NX+i0];q<ST[j*NX+i1+1];q++){
   if(tb[q]<1||tb[q]>6) continue;
   double dd=sd[q]-de[g],dr=(sr[q]-ra[g])*cos(.5*(sd[q]+de[g])*rad),s=dr*dr+dd*dd; if(s>=t2) continue;
   double R=sqrt(s)*rad*DA[g]; if(R<ED[0]) continue; for(k=0;k<NK-1&&R>=ED[k+1];k++);
   // position angle in the frame x=west (KiDS e2 convention: x = -RA): cos2, sin2 with dx=-dr
   double c2=(dr*dr-dd*dd)/s,s2=-2*dr*dd/s,et=-(e1[q]*c2+e2[q]*s2),ex=e1[q]*s2-e2[q]*c2,t=0;
   if(T){double y=(log(R)-lT0)/dlT; long a=(long)y; if(a<0)a=0; if(a>nT-2)a=nT-2; const double*tt=T+(long)Ti[g]*nT; t=tt[a]+(y-a)*(tt[a+1]-tt[a]);}
   for(int c=0;c<2;c++){ if(c&&!(zb[q]>z[g]+.2)) continue; float*p=o+((c*6+tb[q]-1)*NK+k)*5; p[0]+=w[q]*et;p[1]+=w[q]*ex;p[2]+=w[q];p[3]+=1;p[4]+=w[q]*t; }
  }
 }
}
