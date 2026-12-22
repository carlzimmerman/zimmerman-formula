#include <math.h>
#include <stdint.h>
#include <string.h>
#define NR 5
#define SUB 4
static inline float be(const uint32_t *p){uint32_t v=__builtin_bswap32(*p);float f;memcpy(&f,&v,4);return f;}
/* one position; returns 1 when good. edges in degrees, NR of them; rings NR; two maps */
static int one(const uint32_t*m1,const uint32_t*m2,int nrow,int ncol,int row0,double ra,double dec,const double*ed,
  const double*prof,int nprof,double dprof,double*out,double*sc){
  const double PD=1.0/120.0; double d2r=M_PI/180.0;
  if(ra>180)ra-=360; double xc=21600.0-120.0*ra, yc=7559.5+120.0*dec-row0;
  double need=ed[NR-2]*120.0; /* the 2000 kpc edge must fit */
  if(yc-need<1||yc+need>nrow-2)return 0;
  double rmax=ed[NR-1]*120.0+1.0, cd=cos(dec*d2r);
  int y0=(int)floor(yc-rmax),y1=(int)ceil(yc+rmax); if(y0<0)y0=0; if(y1>nrow-1)y1=nrow-1;
  int hx=(int)ceil(rmax/cos((fabs(dec)+rmax/120.0)*d2r))+1; int cx=(int)lround(xc);
  double S[2][NR]={{0}},W[NR]={0};
  double bn[9]={0},b1[9]={0},b2[9]={0};
  double e2[NR];for(int k=0;k<NR;k++)e2[k]=ed[k]*ed[k];
  for(int y=y0;y<=y1;y++){
    double dyc=(y-yc)*PD, c=cos((dec+0.5*dyc)*d2r);
    const uint32_t*r1=m1+(size_t)y*ncol,*r2=m2+(size_t)y*ncol;
    for(int x=cx-hx;x<=cx+hx;x++){
      double dxc=(x-xc)*PD*c, q=dxc*dxc+dyc*dyc; double rr=sqrt(q);
      if(rr>ed[NR-1]+PD)continue;
      int xx=((x%ncol)+ncol)%ncol; double v1=be(r1+xx),v2=be(r2+xx);
      if(rr<ed[NR-2]){int bx=(int)floor((dxc/ed[NR-2]+1)*1.5),by=(int)floor((dyc/ed[NR-2]+1)*1.5);
        if(bx<0)bx=0;if(bx>2)bx=2;if(by<0)by=0;if(by>2)by=2;int b=bx+3*by;bn[b]++;b1[b]+=v1;b2[b]+=v1*v1;}
      if(prof){double u=rr/dprof;int i=(int)u;if(i<nprof-1){double a=prof[i]+(u-i)*(prof[i+1]-prof[i]);v1+=a;v2+=a;}}
      int near=0;for(int k=0;k<NR;k++)if(fabs(rr-ed[k])<0.75*PD)near=1;
      if(!near){int k=0;while(k<NR&&q>=e2[k])k++; if(k<NR){S[0][k]+=v1;S[1][k]+=v2;W[k]+=1;}}
      else for(int a=0;a<SUB;a++)for(int b=0;b<SUB;b++){
        double sx=dxc+((a+0.5)/SUB-0.5)*PD*c, sy=dyc+((b+0.5)/SUB-0.5)*PD, s=sx*sx+sy*sy;
        int k=0;while(k<NR&&s>=e2[k])k++; if(k<NR){double w=1.0/(SUB*SUB);S[0][k]+=w*v1;S[1][k]+=w*v2;W[k]+=w;}}
    }}
  double mn=1; for(int b=0;b<9;b++){if(bn[b]<3)continue;double m=b1[b]/bn[b];double s=sqrt(fmax(0,b2[b]/bn[b]-m*m));if(s<mn)mn=s;}
  *sc=mn;
  for(int k=0;k<NR;k++){out[k]=S[0][k]/W[k];out[NR+k]=S[1][k]/W[k];}
  return mn>=1.5e-6;
}
/* n objects, each with ncand candidate places; keep the first nkeep good ones */
void run(const uint32_t*m1,const uint32_t*m2,int nrow,int ncol,int row0,long n,int ncand,int nkeep,
  const double*ra,const double*dec,const double*ed,const double*prof,int nprof,double dprof,const int32_t*pidx,
  double*out,double*sc,int32_t*used,int32_t*ngood){
  for(long i=0;i<n;i++){int g=0;
    for(int c=0;c<ncand&&g<nkeep;c++){long j=i*ncand+c;double s=0;
      const double*p=(prof&&pidx)?prof+(size_t)pidx[i]*nprof:0;
      if(one(m1,m2,nrow,ncol,row0,ra[j],dec[j],ed+i*NR,p,nprof,dprof,out+(i*nkeep+g)*2*NR,&s)){sc[i*nkeep+g]=s;used[i*nkeep+g]=c;g++;}}
    ngood[i]=g;}
}
