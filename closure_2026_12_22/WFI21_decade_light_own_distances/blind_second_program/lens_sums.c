/* Sums of shape round points. Sources sorted in cells of 0.1 degree (irow*3600+icol). */
#include <math.h>
#include <stdint.h>
#define D2R 0.017453292519943295
#define LOOP_HEAD \
  double e2[32];for(int k=0;k<=nr;k++)e2[k]=edge[k]*edge[k];\
  for(long i=0;i<np;i++){\
    double rm=edge[nr]/kpcdeg[i];double cd=cos(pdec[i]*D2R);\
    int r0=(int)floor((pdec[i]-rm+90)*10),r1=(int)floor((pdec[i]+rm+90)*10);\
    double rr=rm/cos((fabs(pdec[i])+rm)*D2R);\
    int c0=(int)floor((pra[i]-rr)*10),c1=(int)floor((pra[i]+rr)*10);double k2=kpcdeg[i]*kpcdeg[i];\
    for(int r=r0;r<=r1;r++){if(r<0||r>=1800)continue;\
      for(int c=c0;c<=c1;c++){int cc=((c%3600)+3600)%3600;long q=(long)r*3600+cc;\
        for(int64_t s=start[q];s<start[q+1];s++){\
          double dx=sra[s]-pra[i];if(dx>180)dx-=360;if(dx<-180)dx+=360;\
          double y=sdec[s]-pdec[i];\
          double x=dx*(cd-0.5*y*D2R*sin(pdec[i]*D2R));double n=x*x+y*y,d2=n*k2;\
          if(d2<e2[0]||d2>=e2[nr])continue;\
          int k=0;while(d2>=e2[k+1])k++;\
          double cos2=(x*x-y*y)/n,sin2=2*x*y/n;

/* out[slot][4][nr][3] = sum w*et, sum w*ex, sum w */
void sums(long np,const double*pra,const double*pdec,const double*kpcdeg,int nr,const double*edge,
          const int64_t*start,const double*sra,const double*sdec,const float*g1,const float*g2,const float*w,const int8_t*bin,
          const int64_t*slot,double*out){
  LOOP_HEAD
          double*p=out+((slot[i]*4+bin[s])*nr+k)*3;double ww=w[s];
          p[0]-=ww*(g1[s]*cos2-g2[s]*sin2);p[1]+=ww*(g1[s]*sin2+g2[s]*cos2);p[2]+=ww;
        }}}}
}
/* Planted sky. prof[np][nr] in Msun/pc2; each source has its own drawn distance chis;
   shear = prof * Kl * (1 - chil/chis). keep[np][4][nr]: share of sources that carry shear
   (the rest play the extra sources that sit at the lens). */
void plant(long np,const double*pra,const double*pdec,const double*kpcdeg,int nr,const double*edge,
          const int64_t*start,const double*sra,const double*sdec,const float*chis,const float*u,const int8_t*bin,
          const double*chil,const double*Kl,const double*prof,const double*keep,float*g1,float*g2){
  LOOP_HEAD
          if(chis[s]<=chil[i])continue;
          if(u[s]>keep[(i*4+bin[s])*nr+k])continue;
          double g=prof[i*nr+k]*Kl[i]*(1-chil[i]/chis[s]);
          g1[s]+=(float)(-g*cos2);g2[s]+=(float)(g*sin2);
        }}}}
}
