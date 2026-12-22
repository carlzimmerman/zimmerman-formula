/* ENV2 second program (blind): pair sums per position and ring. Tangent-plane offsets at the position, sources in declination strips sorted by right ascension.
   out[p][ring][4]: sum w et, sum w ex, sum w, sum w^2 (et^2+ex^2)/2. Sources with redshift index below zmin[p] are skipped. inj: adds inj[p]/R to et (test). */
#include <math.h>
#include <stdint.h>
#define NR 15
static int64_t lo(const double*a,int64_t i,int64_t j,double x){while(i<j){int64_t m=(i+j)>>1;if(a[m]<x)i=m+1;else j=m;}return i;}
void pairs(int64_t n,const double*ra,const double*dec,const double*DA,const int32_t*zmin,const double*inj,const int64_t*start,double SW,const double*sra,const double*sdec,
 const float*e1,const float*e2,const float*w,const int32_t*zi,const double*ed,double*out)
{ const double d=M_PI/180; double l2[NR+1];
  for(int64_t p=0;p<n;p++){
    double th=ed[NR]/DA[p],td=th/d,sl=sin(dec[p]*d),cl=cos(dec[p]*d),far=fabs(dec[p])+td,dr=td/cos(far*d)*1.001;
    for(int i=0;i<=NR;i++){double q=ed[i]/DA[p];l2[i]=q*q;}
    double*o=out+p*NR*4; int a=(int)floor((dec[p]-td+90)/SW),b=(int)floor((dec[p]+td+90)/SW);
    for(int s=a;s<=b;s++)for(int k=-1;k<=1;k++){
      double x0=ra[p]-dr+360*k,x1=ra[p]+dr+360*k; if(x1<0||x0>360)continue;
      int64_t i=lo(sra,start[s],start[s+1],x0),j=lo(sra,i,start[s+1],x1);
      for(;i<j;i++){
        if(zi[i]<zmin[p])continue;
        double u=(sra[i]-360*k-ra[p])*d,v=(sdec[i]-dec[p])*d,cd=cl-sl*v-0.5*cl*v*v,x=cd*(u-u*u*u/6),y=v+sl*cd*0.5*u*u,q=x*x+y*y;
        if(q<l2[0]||q>=l2[NR])continue;
        int r=(int)(NR*log(q/l2[0])/log(l2[NR]/l2[0])); if(r>NR-1)r=NR-1; while(r>0&&q<l2[r])r--; while(r<NR-1&&q>=l2[r+1])r++;
        double c2=(x*x-y*y)/q,s2=2*x*y/q,et=-(e1[i]*c2-e2[i]*s2),ex=e1[i]*s2+e2[i]*c2,W=w[i]; double*t=o+4*r;
        if(inj[p]!=0)et+=inj[p]/(sqrt(q)*DA[p]);
        t[0]+=W*et;t[1]+=W*ex;t[2]+=W;t[3]+=W*W*0.5*(et*et+ex*ex); } } } }
