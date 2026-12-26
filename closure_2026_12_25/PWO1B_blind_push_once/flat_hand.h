/* PWO1B: the hand-over in the flat program, own code. Energy of the push quarter box by quarter box, given to the cell at that corner;
   cells joined by halving until a block holds 12 to 24 calm bits; w^2/2 = energy of the block over its calm charge; direction even over the sphere. */
static double *hW; static int *hN; static double hGiven=0,hLost=0,hMot=0,hNeed8=0,hW8=0;
static int hcount(int a,int b,int c,int d){int n=0;for(int i=a;i<b;i++)for(int j=c;j<d;j++)n+=hN[UK(i,j)];return n;}
static double *hw2;
static void hshare(int a,int b,int c,int d){int n=hcount(a,b,c,d);
  if(n>=24&&(b-a)*(d-c)>1){int inR=(d-c<2)||(b-a>=2&&(Rf[b]-Rf[a])>=(Zf[d]-Zf[c]));int best=-1,bd=1<<30,s=0;
    if(inR){for(int i=a+1;i<b;i++){s+=hcount(i-1,i,c,d);int q=abs(2*s-n);if(q<bd){bd=q;best=i;}}if(bd<n){hshare(a,best,c,d);hshare(best,b,c,d);return;}}
    else{for(int j=c+1;j<d;j++){s+=hcount(a,b,j-1,j);int q=abs(2*s-n);if(q<bd){bd=q;best=j;}}if(bd<n){hshare(a,b,c,best);hshare(a,b,best,d);return;}}}
  double W=0;for(int i=a;i<b;i++)for(int j=c;j<d;j++)W+=hW[UK(i,j)];
  if(n==0){hLost+=W;return;}hGiven+=W;for(int i=a;i<b;i++)for(int j=c;j<d;j++)hw2[UK(i,j)]=2*W/(n*mb);}
static void handover(int mode){
  hW=calloc(nu,8);hN=calloc(nu,4);hw2=calloc(nu,8);double u=A0*A0/(4*PI*G);
  #define EN(E2) ({double e_=(E2),c_,d_;Dlaw(e_,&c_,&d_);double w_=c_*e_-Phi(sqrt(e_));w_>0?w_:0;})
  law=0;for(int i=1;i<=MR;i++)for(int j=0;j<=MZ;j++){double hr=hR[i],hz=hZ[j],V=PI*Rf[i]*hr*hz*u;int a=ID(i-1,j),b=ID(i,j);double t=(Ycur[a]-Ycur[b])/hr;
    #define TO(I,J,x) {if((I)<MR&&(J)<MZ)hW[UK(I,J)]+=x;}
    if(j==0){double w=V*EN(t*t);TO(i-1,0,w)TO(i,0,w)continue;}
    double q=(Ycur[a-1]-Ycur[b-1])/hr,l=(Ycur[a-1]-Ycur[a])/hz,r=(Ycur[b-1]-Ycur[b])/hz;
    TO(i-1,j,V*EN(t*t+l*l))TO(i,j,V*EN(t*t+r*r))TO(i-1,j-1,V*EN(q*q+l*l))TO(i,j-1,V*EN(q*q+r*r))}
  int nout=0;for(int p=0;p<N;p++)if(calm[p]){if(cell[p]>=0)hN[cell[p]]++;else nout++;}
  hshare(0,MR,0,MZ);double k0=0,k1=0,need=0,g=0;
  for(int p=0;p<N;p++){if(calm[p]&&cell[p]>=0&&mode!=1){double w=sqrt(hw2[cell[p]]),c=2*rnd()-1,s=sqrt(1-c*c),f=2*PI*rnd();
      if(pR[p]*pR[p]+pz[p]*pz[p]<75.*75.){k0+=.5*mb*(vR[p]*vR[p]+vp[p]*vp[p]+vz[p]*vz[p]);g+=.5*mb*w*w;}
      vR[p]+=w*s*cos(f);vp[p]+=w*s*sin(f);vz[p]+=w*c;}}
  pushon=0;Kcs=0;for(int p=0;p<N;p++)calm[p]=0;
  hMot=k0;hW8=g;}
