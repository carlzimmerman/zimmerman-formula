/* per galaxy: sum over nodes c of w[c] * sum_u E[j,c,u] kap_j(LU[u]-LV[j,c]), and the same mean of the chance to be found */
#include <math.h>
void hbm3(int J,int C,int U,int N,const float*E,const int*r0,const int*r1,const double*LV,const double*w,const double*kap,double d0,double h,double u0,double du,
          const double*Dt,int M,double m0,double mh,double*num,double*den){
  int step=(int)lround(du/h);
  for(int j=0;j<J;j++){ const double*k=kap+(long)j*N; double a=0,b=0;
    for(int c=0;c<C;c++){ if(w[c]<1e-14) continue; long jc=(long)j*C+c; double lv=LV[jc];
      double x=(lv-m0)/mh; if(x<0)x=0; if(x>M-1.001)x=M-1.001; int i=(int)x; double t=x-i; b+=w[c]*((1-t)*Dt[j*(long)M+i]+t*Dt[j*(long)M+i+1]);
      const float*e=E+jc*U; double y=(u0-lv-d0)/h; int iy=(int)floor(y); double f=y-iy, s=0;
      for(int u=r0[jc];u<r1[jc];u++){ int q=iy+u*step; if(q<0) continue; if(q>=N-1) break; s+=e[u]*((1-f)*k[q]+f*k[q+1]); }
      a+=w[c]*s; }
    num[j]=a; den[j]=b; } }
