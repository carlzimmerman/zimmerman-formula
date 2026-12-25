/* HOP3; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
   HOP2's law of meetings for any number of marks. kk: 0 no mark, 1.. NK-1 the mark; negative: goes over to -kk at the end of the step. ym[m][i]: depth of mark m's push at charge i.
   In a touch between marks the one whose own push is the shallower at its place (S) gets all lost motion as warmth and may go over to the other's push. Price: ym[to]-ym[from] at its place, mean of before and after the step.
   OWN 1 (addendum B): slow touches only inside one mark; charge at rest where the other mark is the greater part goes over if its own purse pays. OWN 2, its row (a): moving charge touches across marks too.
   HELP 1 (DEPARTURES D6, beside): the partner's purse helps in every case.
   Inside its own push it pays alone; where it has none, from its own purse and then its partner's. */
/* HOD1: a copy with one law added: two calm parts that meet slower than a floor pass without loss (FL: 0 off). Floor^2 = V^2 + lam y + (C y / wb)^2, y the push's depth, mean of the two. BN 1: below the floor they bounce, no loss, direction at random. YC: a depth given by hand, tests only. */
static double FLV=0,FLY=0,FLS=0,BN=0,YC=-1;static int FL=0;static long nfl=0;
#define NK 3
typedef struct{int purse,nopay,strict;double paid,least;long joins;}HP;
static double ym[NK][60001],ye[NK][60001],REST2=0,NOJOIN=0,HELP=0,OWN=0;static long nrest=0;static int NM_=1; /* NM_: marks in use */
static void depths(const XC*x,int n,const double*r,const double*m,const double*f,const double*kk,double*w,double*C,double Y[NK][60001]){
  for(int k=1;k<=NM_;k++){for(int i=0;i<n;i++)w[i]=(f[i]>0)*(kk[i]==k);xdepth(x,n,r,m,w,C,Y[k]);}}
static long xmeetH(XC*x,HP*hp,int n,const double*r,double*v,double*L,const double*m,double*f,double*kk,double*u_,double*w,char*st,double h,int*bi,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,nj=0,p=0;const double lw=log(1+x->wid),qa=1-.5*x->q,qb=.5*x->q;static int ji[60001],jp[60001];static double jo[60001],jt[60001];int have_y=0;
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double u=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;}
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;if(slow&&OWN>0){if(fabs(kk[i])!=fabs(kk[j])&&(OWN<2||v[i]*v[i]+ui*ui<REST2||v[j]*v[j]+uj*uj<REST2)){nrest++;continue;}}else if(slow&&REST2>0&&(v[i]*v[i]+ui*ui<REST2||v[j]*v[j]+uj*uj<REST2)){nrest++;continue;}
      if(slow&&FL){double yb=YC>0?YC:0;if(YC<0&&(FLY>0||FLS>0)){if(!have_y){depths(x,n,r,m,f,kk,w,C,ym);have_y=1;}yb=.5*(ym[1][i]+ym[1][j]);}double cs=FLS*yb/x->wb;
        if(w2<FLV*FLV+FLY*yb+cs*cs){nfl++;if(BN>0){int bo=m[i]==m[j]||xrnd(x)*m[j]<m[i];double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0),wh=.5*sqrt(w2),k=2*xrnd(x)-1,sn=sqrt(1-k*k),ph=2*M_PI*xrnd(x),a1=wh*sn*cos(ph),a2=wh*sn*sin(ph);
            v[i]=vc+wh*k;L[i]=sqrt((tc+a1)*(tc+a1)+a2*a2)*Ri;if(bo){v[j]=vc-wh*k;L[j]=sqrt((tc-a1)*(tc-a1)+a2*a2)*Rj;}}continue;}}
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;if(x->cancel){if(!st[i])st[i]=2;if(both&&!st[j])st[j]=2;}
      if(slow){double a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui,ti=a*a+b*b+2*a*b*c,tj=d*d+g*g+2*d*g*c,vi=qa*v[i]+qb*v[j],vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;
        double ei=.5*(v[i]*v[i]+ui*ui-vi*vi-ti),ej=.5*(v[j]*v[j]+uj*uj-vj*vj-tj),e=m[i]*ei,E=.5*x->q*(2-x->q)*.5*w2; /* E: warmth of the pair per unit charge of one */
        v[i]=vi;L[i]=sqrt(ti)*Ri;if(both){e+=m[j]*ej;v[j]=vj;L[j]=sqrt(tj)*Rj;}x->warm+=e;x->soft++;x->wsoft+=w2;
        double si=.5;int S=-1;
        if(kk[i]!=kk[j]){int pi=kk[i]<0,pj=kk[j]<0; /* pi: has already decided to go over in this step */
          if(pi&&pj)S=-1;else if(pi||pj)S=pi?j:i;else{if(!have_y){depths(x,n,r,m,f,kk,w,C,ym);have_y=1;}int a=kk[i],b=kk[j];double Yi=ym[b][i]-ym[a][i],Yj=ym[a][j]-ym[b][j];S=Yi>Yj||(Yi==Yj&&a<b)?i:j;}
          if(S>=0)si=S==i;}
        u_[i]+=si*E;if(both)u_[j]+=(1-si)*E;
        if(S>=0&&!(NOJOIN>0)&&(S==i||both)){int t=S==i?j:i,ko=kk[S],kt=kk[t]<0?-kk[t]:kk[t];if(kt>0&&kt!=ko){if(!have_y){depths(x,n,r,m,f,kk,w,C,ym);have_y=1;}
          double Y=ym[kt][S]-ym[ko][S];int alone=ym[ko][S]>0&&!(HELP>0);double have=u_[S]+(!alone?u_[t]:0);
          if(Y>=0&&have>=Y){jo[nj]=ko;jt[nj]=kt;kk[S]=-kt;ji[nj]=S;jp[nj++]=alone?-1:t;}}}}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}}}
    if(OWN>0&&NM_>1&&!(NOJOIN>0)){double M1[NK]={0};for(int i=s;i<p;i++)if(f[i]==1&&kk[i]>0)M1[(int)kk[i]]+=m[i];int g=M1[1]>=M1[2]?1:2,l=3-g;if(M1[l]>0&&M1[g]>M1[l])for(int i=s;i<p;i++)if(f[i]==1&&kk[i]==l){double R2=r[i]*r[i]+x->e2;if(v[i]*v[i]+L[i]*L[i]/R2>=REST2)continue;
        if(!have_y){depths(x,n,r,m,f,kk,w,C,ym);have_y=1;}double Y=ym[g][i]-ym[l][i];if(Y>=0&&u_[i]>=Y){jo[nj]=l;jt[nj]=g;kk[i]=-g;ji[nj]=i;jp[nj++]=-1;}}}}
  /* whoever cannot pay the mean price after all stays where it was, the worst first, until all the rest can; after 40 rounds all that lack at once */
  if(nj){for(int s=0;s<nj;s++)kk[ji[s]]=jt[s];for(int go=0;go<200;go++){depths(x,n,r,m,f,kk,w,C,ye);if(hp->nopay)break;
      int bad=-1,many=0;double worst=0;for(int s=0;s<nj;s++){int i=ji[s],t=jp[s];if(kk[i]!=jt[s])continue;int a=jo[s],b=jt[s];double Y=.5*(ye[b][i]+ym[b][i]-ye[a][i]-ym[a][i]),lack=Y-u_[i]-(t>=0?fmax(u_[t],0):0);if(lack>0&&go>=40){kk[i]=jo[s];many++;}else if(lack>worst){worst=lack;bad=s;}}
      if(many)continue;if(bad<0)break;kk[ji[bad]]=jo[bad];}
    for(int s=0;s<nj;s++){int i=ji[s];if(kk[i]!=jt[s])continue;int a=jo[s],b=jt[s];double Y=.5*(ye[b][i]+ym[b][i]-ye[a][i]-ym[a][i]);hp->joins++;if(hp->nopay)continue;hp->paid+=m[i]*Y;x->warm-=m[i]*Y;if(jp[s]>=0&&u_[i]<Y){u_[jp[s]]-=Y-u_[i];if(u_[jp[s]]<hp->least)hp->least=u_[jp[s]];u_[i]=0;}else u_[i]-=Y;if(u_[i]<hp->least)hp->least=u_[i];}}
  if(nb){depths(x,n,r,m,f,kk,w,C,ym);for(int s=0;s<nb;s++)f[bi[s]]=0;depths(x,n,r,m,f,kk,w,C,ye);
    for(int s=0;s<nb;s++){int i=bi[s];x->broke+=m[i];int k=kk[i];if(k>0){double Y=.5*(ye[k][i]+ym[k][i]);if(!x->nohand)x->heat+=m[i]*Y;u_[i]+=Y;}}}
  return nm;}
