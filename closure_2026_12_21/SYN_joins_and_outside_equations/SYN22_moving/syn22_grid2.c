/* SYN22, second version of the pull on a grid, for bodies that approach each other. The first version (syn22_grid.c) sums over a fixed ladder of sizes, so a peak that dies between two rungs is always caught at the wrong size
   and its last, sharp pull is missed or counted twice. Here every peak is followed from rung to rung; when it dies on the way, or two melt into one, the size where that happens is found, and the stretches on both sides are summed with steps that shrink toward it. Information only. */
#include "syn22_grid.c"
typedef struct { double l,p[3],w,m; int up,dead; } Node;
static int pick(const Lev *L,int nl,double s){ int lv=0; for(int i=1;i<nl;i++) if(4*L[i].var<=s) lv=i; return lv; }
/* walk uphill to the maximum for size s; 1 if a true maximum was reached within far*sqrt(s) */
static int settle(const Lev *L,int nl,double s,double *p,double cap,double far,double *r,double *d3,double *l,double Q[3][3]){ const Lev *A=L+pick(L,nl,s); double rv=s-A->var,sg=sqrt(s),d1[3],d2[6],p0[3]={p[0],p[1],p[2]};
  for(int it=0;it<100;it++){ deriv(A,rv,p,r,d1,d2,d3); if(!(*r>0))return 0; jacobi(d2,l,Q); double q[3]={0,0,0},nn=0; int nd=1; for(int i=0;i<3;i++){ double g=Q[0][i]*d1[0]+Q[1][i]*d1[1]+Q[2][i]*d1[2],e; if(l[i]<-1e-12**r/s)e=-g/l[i]; else {nd=0;e=g*s/ *r*2;} for(int k=0;k<3;k++)q[k]+=Q[k][i]*e; } for(int k=0;k<3;k++)nn+=q[k]*q[k]; nn=sqrt(nn);
    double c=nn>cap*sg?cap*sg/nn:1,m=0; if(nd&&nn<1e-7*sg)return 1; for(int k=0;k<3;k++){ p[k]+=c*q[k]; m+=(p[k]-p0[k])*(p[k]-p0[k]); } if(m>far*far*s)return 0; } return 0; }
enum { NSUB=6 }; static const double xg[8]={.0198550718,.1016667613,.2372337950,.4082826788,.5917173212,.7627662050,.8983332387,.9801449282},wg[8]={.0506142681,.1111905172,.1568533229,.1813418917,.1813418917,.1568533229,.1111905172,.0506142681};
double extra2(const double *rho,const int *n,double h,const double *o,double G,double a0,const double *lE,const double *kE,double lu0,double dlu,int nu,double s0,double dl,int ns,double m1,double *phi,double *pk,int maxpk,int *npk){
  Lev L[14]; int nl=1; L[0].h=h; L[0].var=0; L[0].a=(double*)rho; for(int i=0;i<3;i++){L[0].n[i]=n[i];L[0].o[i]=o[i];}
  double U=0; *npk=0; double *b=0; long cap=0; int max=20000,nn=0; Node *N=malloc(max*sizeof(Node)); int *first=calloc(ns+1,sizeof(int)),*down=malloc(max*sizeof(int)),*cnt=calloc(max,sizeof(int)); for(int i=0;i<max;i++)down[i]=-1; double smax=s0*exp((ns-1)*dl);
  while(nl<14&&4*pow(4,nl)*h*h<=smax){ Lev *A=&L[nl-1],*B=&L[nl]; B->h=2*A->h; B->var=pow(4,nl)*h*h; double pad=5*sqrt(B->var); long tot=1; for(int i=0;i<3;i++){ double w=(A->n[i]-1)*A->h; double e=nl==1?pad:3*B->h; B->n[i]=(int)ceil((w+2*e)/B->h)+1; B->o[i]=A->o[i]+w/2-(B->n[i]-1)*B->h/2; tot*=B->n[i]; } B->a=malloc(tot*8); blur(A,B->var-A->var,B->n,B->o,B->h,B->a,B->h*B->h*B->h); nl++; }
  double r,d3[10],l[3],Q[3][3];
  for(int is=0;is<ns;is++){ first[is]=nn; double s=s0*exp(is*dl),sg=sqrt(s); int lv=pick(L,nl,s); const Lev *A=L+lv; double rv=s-A->var; int st=(lv==0&&sg>=3*h)?2:1; int ne[3]; double oe[3],he=st*A->h; long tot=1; for(int i=0;i<3;i++){ ne[i]=(A->n[i]-1)/st+1; oe[i]=A->o[i]; tot*=ne[i]; }
    if(tot>cap){ free(b); b=malloc(tot*8); cap=tot; } blur(A,rv,ne,oe,he,b,1.); double fl=m1/pow(2*PI*s,1.5); long sy=ne[2],sx=(long)ne[1]*ne[2];
    for(int x=0;x<ne[0];x++)for(int y=0;y<ne[1];y++)for(int z=0;z<ne[2];z++){ long c=x*sx+y*sy+z; double v=b[c]; if(v<fl)continue; int ok=1; for(int i=-1;i<2&&ok;i++){ if(x+i<0||x+i>=ne[0])continue; for(int j=-1;j<2&&ok;j++){ if(y+j<0||y+j>=ne[1])continue; for(int k=-1;k<2;k++){ if(z+k<0||z+k>=ne[2]||(!i&&!j&&!k))continue; double w=b[c+i*sx+j*sy+k]; if(w>v||(w==v&&(i*9+j*3+k)<0)){ok=0;break;} } } } if(!ok)continue;
      double p[3]={oe[0]+x*he,oe[1]+y*he,oe[2]+z*he}; if(!settle(L,nl,s,p,.4,1e9,&r,d3,l,Q))continue; int dup=0; for(int i=first[is];i<nn;i++){ double q=0; for(int k=0;k<3;k++)q+=(p[k]-N[i].p[k])*(p[k]-N[i].p[k]); if(q<1e-6*s)dup=1; } if(dup||nn>=max/2)continue;
      N[nn].l=log(s); for(int k=0;k<3;k++)N[nn].p[k]=p[k]; N[nn].w=dl; N[nn].m=r/fl/2; N[nn].up=-1; N[nn].dead=0; nn++; }
    /* follow every peak of the rung below up to this one; a peak the coarse search did not see (two about to melt together look like one to it) is added here */
    if(is>0)for(int i=first[is-1];i<first[is];i++){ if(N[i].m<=.5)continue; double p[3]={N[i].p[0],N[i].p[1],N[i].p[2]},q[3],rr=0; int gone=0; for(int j=1;j<=NSUB&&!gone;j++){ memcpy(q,p,sizeof q); if(settle(L,nl,exp(N[i].l+dl*j/NSUB),q,.15,.45,&r,d3,l,Q)){ memcpy(p,q,sizeof q); rr=r; } else gone=1; }
      if(gone){ N[i].dead=1; continue; } int best=-1; double bd=1e-4*s; for(int j=first[is];j<nn;j++){ double d=0; for(int k=0;k<3;k++)d+=(p[k]-N[j].p[k])*(p[k]-N[j].p[k]); if(d<bd){bd=d;best=j;} }
      if(best<0){ if(nn>=max/2)continue; best=nn; N[nn].l=log(s); memcpy(N[nn].p,p,sizeof p); N[nn].w=dl; N[nn].m=rr/fl/2; N[nn].up=-1; N[nn].dead=0; nn++; } N[i].up=best; down[best]=i; cnt[best]++; } }
  first[ns]=nn; int nr=nn; int *seg=calloc(nr+1,sizeof(int));
  for(int i=0;i<nr;i++) seg[i]=N[i].up>=0&&cnt[N[i].up]==1;                       /* a plain stretch from this rung to the next, summed with half of it at each end */
#define CUT(i) { seg[i]=0; N[i].w-=dl/2; N[N[i].up].w-=dl/2; }
  for(int is=0;is<ns-1;is++) for(int i=first[is];i<first[is+1];i++){ int two=-1; if(N[i].dead==3)continue; if(N[i].dead!=1){ if(N[i].up<0||cnt[N[i].up]<2||N[i].dead)continue; for(int j=i+1;j<first[is+1];j++)if(N[j].up==N[i].up&&N[j].dead==0){two=j;break;} if(two<0)continue; }
      double lo=N[i].l,hi=lo+dl,p[3],p2[3],q[3],q2[3]; memcpy(p,N[i].p,sizeof p); if(two>=0)memcpy(p2,N[two].p,sizeof p2); int alive=1;
      for(int j=0;j<NSUB+28;j++){ double t; if(j<NSUB){ if(!alive)continue; t=N[i].l+dl*(j+1)/NSUB; } else t=(lo+hi)/2; if(j==NSUB&&alive&&two<0)break;
        memcpy(q,p,sizeof q); int ok=settle(L,nl,exp(t),q,.15,.45,&r,d3,l,Q); if(ok&&two>=0){ memcpy(q2,p2,sizeof q2); ok=settle(L,nl,exp(t),q2,.15,.45,&r,d3,l,Q); if(ok){ double d=0; for(int k=0;k<3;k++)d+=(q[k]-q2[k])*(q[k]-q2[k]); ok=d>1e-6*exp(t); } }
        if(ok){ lo=t; memcpy(p,q,sizeof q); if(two>=0)memcpy(p2,q2,sizeof q2); } else { hi=t; alive=0; } }
      double lc=(lo+hi)/2; int part[3]={i,two,two>=0?N[i].up:-1};
      for(int c=0;c<3;c++){ int e=part[c]; if(e<0)continue; int from=e; if(c<2){ N[e].dead=3; N[e].w-=dl/2; int g=down[e]; if(g>=0&&seg[g]){ CUT(g); from=g; } } else { N[e].w-=dl/2; if(seg[e]){ from=N[e].up; CUT(e); } }
        double A0=N[from].l,at=A0,pp[3]; memcpy(pp,N[from].p,sizeof pp);
        for(int j=7;j>=0;j--){ double t=lc-(lc-A0)*xg[j]*xg[j]; int bad=0; for(int guard=0;fabs(at-t)>1e-15&&guard<200;guard++){ double st=t-at,mx=fmin(dl/NSUB,.7*fabs(lc-at)); if(fabs(st)>mx)st=st>0?mx:-mx; double nx=fabs(t-at)<=mx?t:at+st; memcpy(q,pp,sizeof q); if(!settle(L,nl,exp(nx),q,.15,.45,&r,d3,l,Q)){bad=1;break;} memcpy(pp,q,sizeof q); at=nx; } if(bad||nn>=max)break;
          N[nn].l=t; memcpy(N[nn].p,pp,sizeof pp); N[nn].w=2*fabs(lc-A0)*xg[j]*wg[j]; N[nn].m=1e9; N[nn].up=-1; N[nn].dead=2; nn++; } } }
  for(int a=0;a<nn;a++){ if(N[a].w<=1e-12)continue; double s=exp(N[a].l),sg=sqrt(s),d1[3],d2[6],*p=N[a].p; const Lev *A=L+pick(L,nl,s); deriv(A,s-A->var,p,&r,d1,d2,d3); jacobi(d2,l,Q); double fl=m1/pow(2*PI*s,1.5);
      double mp=r/fl/2,t=1,tl=0; if(mp<=.5)continue; if(mp<1){ double q=(mp-.5)*2; t=q*q*(3-2*q); tl=6*q*(1-q)*2*mp/t; }
      double D=-s*s*s*l[0]*l[1]*l[2]/(r*r*r); if(D<=0)continue; double lu=log(G*r*sg/a0),fu=(lu-lu0)/dlu; int iu=(int)fu; if(iu<0)iu=0; if(iu>nu-2)iu=nu-2; fu-=iu; double E=exp(lE[iu]+fu*(lE[iu+1]-lE[iu])),n1=2+kE[iu]+fu*(kE[iu+1]-kE[iu])+tl,q=s*N[a].w*G*r*r*s*sg*E*t*D; U-=q;
      double H3[3][3][3]; H3[0][0][0]=d3[0];H3[1][1][1]=d3[1];H3[2][2][2]=d3[2]; S3(0,0,1,d3[3]);S3(0,0,2,d3[4]);S3(0,1,1,d3[5]);S3(1,1,2,d3[6]);S3(0,2,2,d3[7]);S3(1,2,2,d3[8]);S3(0,1,2,d3[9]);
      double Hi[3][3],T[3]={0,0,0},HT[3]={0,0,0}; int w=0; for(int i=1;i<3;i++)if(l[i]>l[w])w=i; for(int i=0;i<3;i++)for(int j=0;j<3;j++){Hi[i][j]=0;for(int k=0;k<3;k++)Hi[i][j]+=Q[i][k]*Q[j][k]/l[k];}
      for(int c1=0;c1<3;c1++)for(int i=0;i<3;i++)for(int j=0;j<3;j++)T[c1]+=Hi[i][j]*H3[i][j][c1];
      double hw=0,gl=0; for(int i=0;i<3;i++){ gl+=Q[i][w]*(H3[0][0][i]+H3[1][1][i]+H3[2][2][i]); for(int j=0;j<3;j++)for(int k=0;k<3;k++)hw+=Q[i][w]*Q[j][w]*Q[k][w]*H3[i][j][k]; } double lc=N[a].dead==2?0:fabs(hw*gl)*s*dl/64;
      for(int k=0;k<3;k++){ double g=Q[0][k]*T[0]+Q[1][k]*T[1]+Q[2][k]*T[2],iv=k==w?l[k]/(l[k]*l[k]+lc):1/l[k]; for(int i=0;i<3;i++)HT[i]+=Q[i][k]*g*iv; }
      double k0=(n1-3)/r-(Hi[0][0]+Hi[1][1]+Hi[2][2])/s; if(*npk<maxpk){ double *u=pk+6*(*npk)++; u[0]=sg;u[1]=p[0];u[2]=p[1];u[3]=p[2];u[4]=q;u[5]=r*pow(2*PI*s,1.5); }
      double R=6.5*sg; int lo[3],hi[3]; for(int i=0;i<3;i++){ lo[i]=(int)ceil((p[i]-R-o[i])/h); hi[i]=(int)floor((p[i]+R-o[i])/h); if(lo[i]<0)lo[i]=0; if(hi[i]>n[i]-1)hi[i]=n[i]-1; }
      static __thread double gz[4096],az[4096]; for(int k=lo[2];k<=hi[2];k++){ az[k]=p[2]-(o[2]+k*h); gz[k]=exp(-az[k]*az[k]/2/s); } double cq=-q*pow(2*PI*s,-1.5);
      for(int i=lo[0];i<=hi[0];i++){ double ax=p[0]-(o[0]+i*h),ex=exp(-ax*ax/2/s); for(int j=lo[1];j<=hi[1];j++){ double ay=p[1]-(o[1]+j*h),e=cq*ex*exp(-ay*ay/2/s); double c0=k0+(Hi[0][0]*ax*ax+Hi[1][1]*ay*ay+2*Hi[0][1]*ax*ay)/s/s+(HT[0]*ax+HT[1]*ay)/s,c1=2*(Hi[0][2]*ax+Hi[1][2]*ay)/s/s+HT[2]/s,c2=Hi[2][2]/s/s; double *f=phi+((long)i*n[1]+j)*n[2]; for(int k=lo[2];k<=hi[2];k++)f[k]+=e*gz[k]*(c0+az[k]*(c1+c2*az[k])); } } }
  for(int i=1;i<nl;i++)free(L[i].a); free(b); free(N); free(first); free(down); free(cnt); free(seg); return U; }
