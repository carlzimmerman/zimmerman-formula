/* KWH2B: own pair loop. Sources lie sorted in cells of 0.1 degree, one table per distance bin. For each lens and ring it adds plain sums:
   out[lens][0..4][ring] = sum w e_t, sum w e_x, sum w, number, sum w p(R)   (p: planted profile, read off a table in ln R; it is put on both shape numbers first and turned back)
   For DECADE nothing here knows a distance to the source; that is multiplied on afterwards. zs given: sources have their own critical density (KiDS). Small angles, cos(dec) of the lens. */
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
void count(long n,const int32_t*d,int b,double r0,double d0,long nx,long ny,int64_t*c){
  for(long i=0;i<n;i++) if(d[6*i+5]==b){ double r=fmod(d[6*i]/1e5-95.+720.,360.)+95.; long x=(long)((r-r0)/.1),y=(long)((d[6*i+1]/1e5-d0)/.1); c[y*nx+x]++; } }
void place(long n,const int32_t*d,int b,double r0,double d0,long nx,long ny,int64_t*pos,double*ra,double*de,float*e1,float*e2,float*w,const double*resp,double sg){
  for(long i=0;i<n;i++) if(d[6*i+5]==b){ double r=fmod(d[6*i]/1e5-95.+720.,360.)+95.,q=r<285.?resp[0]:resp[1]; long x=(long)((r-r0)/.1),y=(long)((d[6*i+1]/1e5-d0)/.1);
    int64_t k=pos[y*nx+x]++; ra[k]=r; de[k]=d[6*i+1]/1e5; e1[k]=d[6*i+2]/1e4/q; e2[k]=sg*d[6*i+3]/1e4/q; w[k]=d[6*i+4]/100.*q*q; } }
/* own table of comoving distance, flat, matter 0.3, H0 70, Mpc; c = 2.998e8 as in GAP1 and FSK1 */
static double T[4001]; static int ok=0;
void dist(void){ if(ok)return; T[0]=0; double h=.001; for(int i=1;i<=4000;i++){ double z=(i-.5)*h; T[i]=T[i-1]+h/sqrt(.3*(1+z)*(1+z)*(1+z)+.7)*299800./70.; } ok=1; }
double dcom(double z){ dist(); double f=z/.001; int i=(int)f; if(i>3999)i=3999; return T[i]+(f-i)*(T[i+1]-T[i]); }
void pairs(long g0,long g1,const double*lr,const double*ld,const double*lz,const int64_t*st,long nx,long ny,double r0,double d0,const double*ra,const double*de,const float*e1,const float*e2,const float*w,const float*zs,double dz,double pref,
           const double*ed,int nr,const double*plant,int np,double lp0,double dlp,double*out){
  const double D=M_PI/180.; dist();
  for(long g=g0;g<g1;g++){
    double*o=out+g*5*nr,dc=dcom(lz[g]),da=dc/(1+lz[g]),cd=cos(ld[g]*D),th=ed[nr]/1e3/da/D,lo=ed[0]*ed[0],hi=ed[nr]*ed[nr];
    long x0=(long)floor((lr[g]-th/cd-r0)/.1),x1=(long)floor((lr[g]+th/cd-r0)/.1),y0=(long)floor((ld[g]-th-d0)/.1),y1=(long)floor((ld[g]+th-d0)/.1);
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=nx)x1=nx-1; if(y1>=ny)y1=ny-1; if(x1<x0) continue;
    for(long y=y0;y<=y1;y++) for(int64_t s=st[y*nx+x0];s<st[y*nx+x1+1];s++){
      double a=(ra[s]-lr[g])*D*cd*da*1e3,b=(de[s]-ld[g])*D*da*1e3,q=a*a+b*b; if(q<lo||q>=hi) continue;
      double f=1; if(zs){ if(!(zs[s]>lz[g]+dz)) continue; f=pref*da*(1-dc/dcom(zs[s])); if(f<=0) continue; }
      double R=sqrt(q); int k=0; while(k<nr-1&&R>=ed[k+1])k++;
      double c=(a*a-b*b)/q,n=2*a*b/q,u=e1[s],v=e2[s];
      if(plant){ double t=(log(R)-lp0)/dlp; int i=(int)t; if(i<0)i=0; if(i>np-2)i=np-2; const double*P=plant+g*np; double p=P[i]+(t-i)*(P[i+1]-P[i]),pu=-p*c,pv=p*n; o[4*nr+k]+=w[s]*f*f*(-(pu*c-pv*n)); }
      o[k]+=w[s]*f*(-(u*c-v*n)); o[nr+k]+=w[s]*f*(u*n+v*c); o[2*nr+k]+=w[s]*f*f; o[3*nr+k]+=1; } } }
