/* OPR7B: light bending by neighbours, summed over a list of pairs (lens li, neighbour jn, distance d in kpc). Point moved to ndr random places drawn from the neighbour's own halo; exact mean over the cell of a point mass. out[lens*10+cell] in (Msun/kpc^2) * 1/pi, to be multiplied by 4 G. */
#include <math.h>
#include <stdint.h>
static uint64_t s0; static double U(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return (s0>>11)*(1.0/9007199254740992.0); }
void nbterm(long np,const int*li,const int*jn,const double*d,const double*r1,const double*r2,const double*RH,double k,const double*X,const double*rM,const double*M,int ndr,uint64_t seed,double*out){ s0=seed*2654435761u+88172645463325252ull; for(int i=0;i<20;i++) U();
  for(long p=0;p<np;p++){ int i=li[p],j=jn[p]; double x_=X[j],rt=sqrt(x_*(x_+1))*rM[j]; if(d[p]>=RH[i]+rt) continue; double w=(1+x_)*k*M[j]/M_PI/ndr; for(int q=0;q<ndr;q++){ double m=U()*(1+x_),x=m>1?sqrt(fmax((m-0.5)*(m-0.5)-0.25,0)):0,c=2*U()-1,R=x*sqrt(1-c*c)*rM[j],f=2*M_PI*U(),a=d[p]+R*cos(f),b=R*sin(f),D=sqrt(a*a+b*b);
    for(int c_=0;c_<10;c_++){ double A=r1[10*i+c_],B=r2[10*i+c_]; if(!(B>A)||D>=B) continue; double K=D<A?2*log(B/A):2*log(B/D)-1; out[10*i+c_]+=w*K/(B*B-A*A); } } } }
