/* PWO1: the hand-over in the flat-disc program (FROZEN_CRITERIA.md section 2). Put into FDS1's program (text read only) by pwo1_build.py.
   The push's energy, cell by cell where the push is on (D E less the integral of D dE, D above the threshold), goes to the calm bits: the plane (R, z) is cut in halves until 32 bits or fewer are left in a piece, and a piece's bits share its energy evenly.
   So every bit of energy finds the charge that is nearest, and is given exactly once. Then all charge is free. */
static double TH=0,DTF=.00025,EFH=1;static int HMODE=0,handed=0;
typedef struct{int ax,l,r,n0,n1;double cut,E;}TN;static TN*tn;static int ntn,*hid;static double Wtot=0,Wgot=0,WU=0;
static int cmpR(const void*a,const void*b){double x=R[*(int*)a]-R[*(int*)b];return x<0?-1:x>0;}static int cmpz(const void*a,const void*b){double x=z[*(int*)a]-z[*(int*)b];return x<0?-1:x>0;}
static int grow_tree(int lo,int hi,double Ra,double Rb,double za,double zb){int me=ntn++;tn[me]=(TN){-1,0,0,lo,hi,0,0};if(hi-lo<=32)return me;/* the longer side of what the bits fill */
  double r0=1e30,r1=-1,z0=1e30,z1=-1;for(int k=lo;k<hi;k++){int p=hid[k];if(R[p]<r0)r0=R[p];if(R[p]>r1)r1=R[p];if(z[p]<z0)z0=z[p];if(z[p]>z1)z1=z[p];}int ax=(z1-z0)>(r1-r0),mid=(lo+hi)/2;qsort(hid+lo,hi-lo,sizeof(int),ax?cmpz:cmpR);
  double c=ax?.5*(z[hid[mid-1]]+z[hid[mid]]):.5*(R[hid[mid-1]]+R[hid[mid]]);tn[me].ax=ax;tn[me].cut=c;int a=ax?grow_tree(lo,mid,Ra,Rb,za,c):grow_tree(lo,mid,Ra,c,za,zb),b=ax?grow_tree(mid,hi,Ra,Rb,c,zb):grow_tree(mid,hi,c,Rb,za,zb);tn[me].l=a;tn[me].r=b;return me;}
static int find_leaf(double r,double y){int k=0;while(tn[k].ax>=0)k=(tn[k].ax?y:r)<tn[k].cut?tn[k].l:tn[k].r;return k;}
static double hand_over(double t,double UK){int m=0;hid=malloc(N*sizeof(int));for(int p=0;p<N;p++)if(f[p]&&in[p])hid[m++]=p;tn=malloc((m/4+64)*sizeof(TN));ntn=0;if(m<2)return 0;grow_tree(0,m,0,Rn[nr-1],0,zn[nz-1]);const double ig=1/(4*M_PI*G);
  for(int j=0;j<nz-1;j++){double dz=zn[j+1]-zn[j];for(int i=0;i<nr-1;i++){double dR=Rn[i+1]-Rn[i];int a[4]={j*nr+i,j*nr+i+1,(j+1)*nr+i,(j+1)*nr+i+1};
    for(int s=0;s<2;s++)for(int q=0;q<2;q++){double Sx=gp[s],Q=gp[q],w=4*M_PI*(Rn[i]+Sx*dR)*dR*dz*.25*ig,gR=((1-Q)*(Y[a[1]]-Y[a[0]])+Q*(Y[a[3]]-Y[a[2]]))/dR,gz=((1-Sx)*(Y[a[2]]-Y[a[0]])+Sx*(Y[a[3]]-Y[a[1]]))/dz,e=sqrt(gR*gR+gz*gz)/A0,c1,c2,V;if(e<=E0)continue;law(0,e,&c1,&c2,&V);double W=w*A0*A0*(c1*e*e-V);if(W<=0)continue;Wtot+=W;tn[find_leaf(Rn[i]+Sx*dR,zn[j]+Q*dz)].E+=W;}}}
  for(int k=0;k<ntn;k++){if(tn[k].ax>=0||tn[k].n1<=tn[k].n0)continue;double e=EFH*tn[k].E/((tn[k].n1-tn[k].n0)*mc),w=sqrt(2*e);for(int b=tn[k].n0;b<tn[k].n1;b++){int p=hid[b];double mu=2*rn()-1,si=sqrt(1-mu*mu),ph=2*M_PI*rn(),k0=vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p];if(HMODE==1)continue;vR[p]+=w*si*cos(ph);vz[p]+=w*mu;vp[p]+=w*si*sin(ph);Wgot+=.5*mc*(vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p]-k0);}}
  /* the push is gone from the pulls that the next step starts with */
  for(int p=0;p<N;p++)if(f[p]){if(in[p]){int i=cR(R[p]),j=cz(z[p]),k=j*nr+i;double x=(R[p]-Rn[i])/(Rn[i+1]-Rn[i]),y=(z[p]-zn[j])/(zn[j+1]-zn[j]);aR[p]+=((1-y)*(Y[k+1]-Y[k])+y*(Y[k+nr+1]-Y[k+nr]))/(Rn[i+1]-Rn[i]);az[p]+=((1-x)*(Y[k+nr]-Y[k])+x*(Y[k+nr+1]-Y[k+1]))/(zn[j+1]-zn[j]);}f[p]=0;}
  handed=1;WU=UK;printf("HAND t=%.4f calm bits %d pieces %d push %.5e (the solver's own sum %.5e) given %.5e\n",t,m,ntn,Wtot,UK,Wgot);fflush(stdout);free(hid);free(tn);return Wtot;}
/* the stage without a push: the few bits near the centre that need a smaller step walk through each common step in steps of their own, first in the field of its start (that tells where they go), then again from
   the start in the field between its start and its end. ADS: no small step longer than this share of the time to cross their own radius or to turn; 0 switches it off */
static double ADS=.05,LAM_=0;static int SUBON=0,nfa=0;static int*nsub=0,*fa=0;static double*sv_=0,*PHo=0;
static inline void at_(const double*Q,double r,double y,double*gR,double*gz){int i=cR(r),j=cz(y),k=j*nr+i;double iR=1/(Rn[i+1]-Rn[i]),iz=1/(zn[j+1]-zn[j]),a=(r-Rn[i])*iR,b=(y-zn[j])*iz;*gR=((1-b)*(Q[k+1]-Q[k])+b*(Q[k+nr+1]-Q[k+nr]))*iR;*gz=((1-a)*(Q[k+nr]-Q[k])+a*(Q[k+nr+1]-Q[k+1]))*iz;}
static void stroll(int p,double dt,int m,int both){double h=dt/m,r=R[p],y=z[p],a=vR[p],b=vz[p],c=vp[p],g,k,g1,k1;for(int s=0;s<m;s++){/* half a small step, the pull there, half a small step */
    double x=r+.5*h*a,q=.5*h*c,u=sqrt(x*x+q*q)+1e-12,a2=(a*x+c*q)/u;c=(c*x-a*q)/u;a=a2;r=u;y+=.5*h*b;if(y<0){y=-y;b=-b;}
    at_(PHo,r,y,&g,&k);if(both){double f=(s+.5)/m;at_(PH,r,y,&g1,&k1);g+=f*(g1-g);k+=f*(k1-k);}a+=h*(LAM_*r-g);b+=h*(LAM_*y-k);
    x=r+.5*h*a;q=.5*h*c;u=sqrt(x*x+q*q)+1e-12;a2=(a*x+c*q)/u;c=(c*x-a*q)/u;a=a2;r=u;y+=.5*h*b;if(y<0){y=-y;b=-b;}}R[p]=r;z[p]=y;vR[p]=a;vz[p]=b;vp[p]=c;}
static void fast_pick(double dt){if(!nsub){nsub=malloc((N+5000)*sizeof(int));fa=malloc((N+5000)*sizeof(int));sv_=malloc((N+5000)*5*8);PHo=malloc(n*8);}memcpy(PHo,PH,n*8);nfa=0;for(int p=0;p<N;p++){nsub[p]=1;if(!in[p]||R[p]>8||z[p]>8)continue;
    double q=1/(R[p]*R[p]+z[p]*z[p]+.0225),x=(vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p])*q,y=sqrt((aR[p]*aR[p]+az[p]*az[p])*q);if(y>x)x=y;int m=1+(int)(dt*sqrt(x)/ADS);if(m<2)continue;nsub[p]=m;double*v=sv_+5*nfa;v[0]=R[p];v[1]=z[p];v[2]=vR[p];v[3]=vz[p];v[4]=vp[p];fa[nfa++]=p;}}
static void fast_first(double dt){for(int f=0;f<nfa;f++)stroll(fa[f],dt,nsub[fa[f]],0);}
static void fast_again(double dt){for(int f=0;f<nfa;f++){int p=fa[f];double*v=sv_+5*f,g,k;R[p]=v[0];z[p]=v[1];vR[p]=v[2];vz[p]=v[3];vp[p]=v[4];stroll(p,dt,nsub[p],1);at_(PH,R[p],z[p],&g,&k);aR[p]=LAM_*R[p]-g;az[p]=LAM_*z[p]-k;}}
