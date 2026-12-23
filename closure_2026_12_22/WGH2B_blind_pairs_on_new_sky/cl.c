/* shear sums round points: out[own][bin][ring][4] = N, W, W*e_t, W*e_x */
#include <math.h>
typedef long long L;
void sums(const double*ra,const double*de,const float*e1,const float*e2,const float*w,const unsigned char*bin,
 const float*dcs,const L*start,double r0,double d0,double c,L nx,L ny,
 L np,const double*pr,const double*pd,const double*kpd,const double*dcl,const double*dl,const double*T,const L*own,
 int mode,double sg,const double*edge,int nr,int nb,double*out){
 const double D=M_PI/180,K=6.0135e-7; /* 4 pi G/c^2 in pc/Msun, times 1e6 for Mpc */
 double e22[64];for(int k=0;k<=nr;k++)e22[k]=edge[k]*edge[k];
 for(L i=0;i<np;i++){
  double rm=edge[nr]/kpd[i],rx=rm/cos((fabs(pd[i])+rm)*D);
  L x0=(L)floor((pr[i]-rx-r0)/c),x1=(L)floor((pr[i]+rx-r0)/c),y0=(L)floor((pd[i]-rm-d0)/c),y1=(L)floor((pd[i]+rm-d0)/c);
  if(x0<0)x0=0;if(y0<0)y0=0;if(x1>=nx)x1=nx-1;if(y1>=ny)y1=ny-1;
  if(x1<x0)continue;
  double*o=out+own[i]*nb*nr*4;
  for(L y=y0;y<=y1;y++)for(L s=start[y*nx+x0];s<start[y*nx+x1+1];s++){
   double dy=de[s]-pd[i],dx=(ra[s]-pr[i])*cos((pd[i]+.5*dy)*D),q=dx*dx+dy*dy,r2=q*kpd[i]*kpd[i];
   if(r2<e22[0]||r2>=e22[nr])continue;
   int k=0;while(r2>=e22[k+1])k++;
   double c2=(dx*dx-dy*dy)/q,s2=2*dx*dy/q,a=e1[s],b=sg*e2[s];
   if(mode){double g=dcs[s]>dcl[i]?T[i*nr+k]*K*dl[i]*(1-dcl[i]/dcs[s]):0;a=-g*c2;b=-g*s2;}
   double*h=o+(bin[s]*nr+k)*4;
   h[0]+=1;h[1]+=w[s];h[2]-=w[s]*(a*c2+b*s2);h[3]+=w[s]*(a*s2-b*c2);
  }}
}
