/* HBM5 repair of the first program: the mean chance to be found with each turbulence-and-rise node's OWN line width (BRIEF.md 7), in place of the width at the middle node.
   den[j] = sum_c w[c] * [ sum_u Phi(a[j] + b[j]*x[c,u]) k0(LU[u]-LV[j,c]) / sum_u k0(LU[u]-LV[j,c]) ]. Same kernel layout as core.c. */
#include <math.h>
#define NK 8
static double T[4001]; static int ok=0;
static inline double Phi(double z){ if(z<=-10)return 0; if(z>=10)return 1; double x=(z+10)*200; int i=(int)x; double t=x-i; return T[i]+t*(T[i+1]-T[i]); }
void own(int J,int C,int U,int N,const double*LV,const double*w,const double*k0,double d0,double h,double u0,const double*a,const double*b,const double*x,double*den){
  if(!ok){ for(int i=0;i<=4000;i++) T[i]=.5*erfc(-(i/200.-10)/sqrt(2.)); ok=1; }
  int L=(N-1)/NK; double kr[NK+1][512]; for(int p=0;p<=NK;p++) for(int n=0;n<L;n++) kr[p][n]=k0[n*NK+p];
  for(int j=0;j<J;j++){ double B0=0; for(int c=0;c<C;c++){ if(w[c]<1e-7) continue; double lv=LV[(long)j*C+c], y=(u0-lv-d0)/h; int iy=(int)floor(y); double f=y-iy; int B=(int)floor(iy/(double)NK), p=iy-B*NK; int lo=0,hi=U; if(lo<-B)lo=-B; if(hi>L-B)hi=L-B; const double*ka=kr[p]+B,*kb=kr[p+1]+B,*xc=x+(long)c*U; double s=0,n=0;
      for(int u=lo;u<hi;u++){ double k=(1-f)*ka[u]+f*kb[u]; if(k<=0)continue; n+=k; s+=k*Phi(a[j]+b[j]*xc[u]); }
      if(n>1e-9) s/=n; else s=Phi(a[j]+b[j]*xc[0]);           /* everything slower than the table: the line is as wide as its turbulence */
      B0+=w[c]*s; } den[j]=B0; } }
