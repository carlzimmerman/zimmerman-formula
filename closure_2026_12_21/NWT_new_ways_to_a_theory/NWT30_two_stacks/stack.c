/* NWT30: pair sums around positions. Geometry as RAW11 (flat offsets, true cos dec, RA wrap). Tables per position: k[v][zi], W factor g[v][zi] (weight = w g), m[zi].
   keys: 0 W et/k, 1 W ex/k, 2 W, 3 (W/k)^2 (et^2+ex^2)/2, 4 (W/k)^2, 5 pairs, 6 W R, 7 W m ; a variant is skipped at a position with < 5 sources behind the cut (RAW11's rule) */
#include <math.h>
#include <string.h>
#include <stdint.h>
#define NK 8
#define NR 15
static int64_t lb(const double*a,int64_t lo,int64_t hi,double x){while(lo<hi){int64_t m=(lo+hi)/2;if(a[m]<x)lo=m+1;else hi=m;}return lo;}
void stack(int64_t np,const double*pra,const double*pdec,const double*scale,const double*th,const int32_t*grp,
 int nv,int nz,const double*K,const double*GF,const double*mz,const int64_t*start,double SW,const double*sra,const double*sdec,const float*e1,const float*e2,const float*w,const int32_t*zi,
 const double*edges,double inj,double rot,const double*zk0,double*out)
{ const double D2R=M_PI/180.0; double tmp[32][NK][NR]; int cnt[32]; double le2[NR+1]; for(int i=0;i<=NR;i++)le2[i]=edges[i];
 for(int64_t p=0;p<np;p++){ double dl=pdec[p]*D2R,rl=pra[p]*D2R,cd=cos(dl),t=th[p],td=t/D2R; const double*k=K+p*nv*nz,*g=GF+p*nv*nz; memset(tmp,0,sizeof(double)*nv*NK*NR); memset(cnt,0,sizeof(cnt));
  int s0=(int)floor((pdec[p]-td+90)/SW),s1=(int)floor((pdec[p]+td+90)/SW); double cm=cos((fabs(pdec[p])+td)*D2R),dr=td/cd*1.0005; (void)cm;
  for(int s=s0;s<=s1;s++) for(int wr=-1;wr<=1;wr++){ double a=pra[p]-dr+360*wr,b=pra[p]+dr+360*wr; if(b<0||a>360)continue; int64_t i0=lb(sra,start[s],start[s+1],a),i1=lb(sra,i0,start[s+1],b);
   for(int64_t i=i0;i<i1;i++){ double dra=(sra[i]*D2R-rl); dra=fmod(dra+M_PI+2*M_PI,2*M_PI)-M_PI; double x=dra*cd,y=sdec[i]*D2R-dl,q=x*x+y*y; if(q>t*t)continue; double ang=sqrt(q),R=ang*scale[p]; int z=zi[i]; int any=0;
    for(int v=0;v<nv;v++) if(g[v*nz+z]>0||k[v*nz+z]<0){cnt[v]++;any=1;} if(!any)continue; if(R<edges[0]||R>=edges[NR])continue; int r=0; while(R>=edges[r+1])r++;
    double c2=q>0?(x*x-y*y)/q:1,s2=q>0?2*x*y/q:0,a1=e1[i],a2=e2[i]; if(rot>0){double u=fmod(sin((double)(i%1000003)*12.9898+rot*78.233+(double)(i/1000003))*43758.5453,1.0)*2*M_PI,cu=cos(u),su=sin(u),b1=a1*cu-a2*su;a2=a1*su+a2*cu;a1=b1;}
    double et=-(a1*c2-a2*s2),ex=a1*s2+a2*c2,ee=0.5*(et*et+ex*ex),wi=w[i]; if(inj>0) et+=inj/R*zk0[p*nz+z];
    for(int v=0;v<nv;v++){ double kk=k[v*nz+z]; if(!(g[v*nz+z]>0)||!(kk>0))continue; double W=wi*g[v*nz+z],u=W/kk; double(*T)[NR]=tmp[v]; T[0][r]+=u*et;T[1][r]+=u*ex;T[2][r]+=W;T[3][r]+=u*u*ee;T[4][r]+=u*u;T[5][r]+=1;T[6][r]+=W*R;T[7][r]+=W*mz[z]; } } }
  for(int v=0;v<nv;v++) if(cnt[v]>=5){ double*o=out+((int64_t)grp[p]*nv+v)*NK*NR; double*T=&tmp[v][0][0]; for(int j=0;j<NK*NR;j++)o[j]+=T[j]; } } }
