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
