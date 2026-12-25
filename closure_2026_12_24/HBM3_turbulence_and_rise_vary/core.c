/* per galaxy: sum over nodes c of w[c] * sum_u E[j,c,u] kap_j(LU[u]-LV[j,c]), and the same mean of the chance to be found.
   The kernel is laid out by phase (every 8th point together) so that the sum over u runs over neighbours in memory. */
#include <math.h>
#define NK 8
void hbm3(int J,int C,int U,int N,const float*E,const int*r0,const int*r1,const double*LV,const double*w,const double*kap,double d0,double h,double u0,double du,
          const double*Dt,int M,double m0,double mh,double*num,double*den){
  int L=(N-1)/NK; double kr[NK+1][512];
  for(int j=0;j<J;j++){ const double*k=kap+(long)j*N; double a=0,b=0;
    for(int p=0;p<=NK;p++) for(int n=0;n<L;n++) kr[p][n]=k[n*NK+p];
    for(int c=0;c<C;c++){ if(w[c]<1e-14) continue; long jc=(long)j*C+c; double lv=LV[jc];
      double x=(lv-m0)/mh; if(x<0)x=0; if(x>M-1.001)x=M-1.001; int i=(int)x; double t=x-i; b+=w[c]*((1-t)*Dt[j*(long)M+i]+t*Dt[j*(long)M+i+1]);
      const float*e=E+jc*U; double y=(u0-lv-d0)/h; int iy=(int)floor(y); double f=y-iy; int B=(int)floor(iy/(double)NK), p=iy-B*NK;
      int lo=r0[jc], hi=r1[jc]; if(lo<-B) lo=-B; if(hi>L-B) hi=L-B; const double*ka=kr[p]+B,*kb=kr[p+1]+B; double s1=0,s2=0;
      for(int u=lo;u<hi;u++){ s1+=e[u]*ka[u]; s2+=e[u]*kb[u]; }
      a+=w[c]*((1-f)*s1+f*s2); }
    num[j]=a; den[j]=b; } }
