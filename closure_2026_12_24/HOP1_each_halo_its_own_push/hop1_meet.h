/* HOP1; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
   The law of meetings of GWP14 (xmeet14) with a mark on every calm charge: k 1 = on the host's push, 0 = not on it. u: warmth that the charge keeps, per unit mass. w = f k: what makes and feels the push.
   purse 3, the page's rule: in a touch between marks all lost motion stays, as warmth, in the charge without a push (a stranger), which pays from its own purse and then from its partner's. 1: it pays alone. 0: half each, pays alone. 2: half each, both pay.
   A stranger that touches a charge on the host's push (strict 0: any charge) and can pay the depth y of the host's push at its place goes over and pays y (mean of the depths before and after the step's changes). nopay: the sabotage */
typedef struct{int purse,nopay,strict;double paid,least;long joins;}HP;
static long xmeetH(XC*x,HP*hp,int n,const double*r,double*v,double*L,const double*m,double*f,double*kk,double*u_,double*w,char*st,double h,int*bi,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,nj=0,p=0,any=0;const double lw=log(1+x->wid),qa=1-.5*x->q,qb=.5*x->q;static int ji[60001],jp[60001];
  for(int i=0;i<n;i++)if(kk[i]==0&&f[i]>0&&st[i]){any=1;break;}
  int have_y=0;
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;
    double u=.5*N*(N-1.)*x->k*mm*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;}
      if(m[j]<mm&&xrnd(x)*mm>=m[j])continue;
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;
      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;
      int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;if(x->cancel){if(!st[i])st[i]=2;if(both&&!st[j])st[j]=2;}
      if(slow){double a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui,ti=a*a+b*b+2*a*b*c,tj=d*d+g*g+2*d*g*c,vi=qa*v[i]+qb*v[j],vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;
        double ei=.5*(v[i]*v[i]+ui*ui-vi*vi-ti),ej=.5*(v[j]*v[j]+uj*uj-vj*vj-tj),e=m[i]*ei,E=.5*x->q*(2-x->q)*.5*w2; /* E: warmth of the pair per unit charge of one */
        v[i]=vi;L[i]=sqrt(ti)*Ri;if(both){e+=m[j]*ej;v[j]=vj;L[j]=sqrt(tj)*Rj;}x->warm+=e;x->soft++;x->wsoft+=w2;
        double si=.5;if((hp->purse&1)&&kk[i]!=kk[j])si=kk[i]==0?1:0;u_[i]+=si*E;if(both)u_[j]+=(1-si)*E;
        for(int q=0;q<1+both;q++){int o=q?j:i,t=q?i:j;if(kk[o]!=0||(hp->strict&&kk[t]==0))continue;if(!have_y){xdepth(x,n,r,m,w,C,yo);have_y=1;}double Y=yo[o],have=u_[o]+(hp->purse>=2&&(both||q==0)?u_[t]:0);
          if(have>=Y){kk[o]=-1;ji[nj]=o;jp[nj++]=hp->purse>=2?t:-1;}}}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}}}}
  /* the price is the mean depth before and after the step's changes; whoever cannot pay it after all stays a stranger, until all the rest can */
  if(nj){for(int s=0;s<nj;s++)kk[ji[s]]=1;for(int go=0;go<200;go++){for(int i=0;i<n;i++)w[i]=(f[i]>0)*kk[i];xdepth(x,n,r,m,w,C,y);if(hp->nopay)break;
      int bad=-1;double worst=0;for(int s=0;s<nj;s++){int i=ji[s],t=jp[s];double Y=.5*(y[i]+yo[i]),lack=Y-u_[i]-(t>=0?fmax(u_[t],0):0);if(kk[i]>0&&lack>worst){worst=lack;bad=s;}}
      if(bad<0)break;if(go<190)kk[ji[bad]]=0;else for(int s=0;s<nj;s++)kk[ji[s]]=0;}
    for(int s=0;s<nj;s++){int i=ji[s];if(kk[i]==0)continue;double Y=.5*(y[i]+yo[i]);hp->joins++;if(hp->nopay)continue;hp->paid+=m[i]*Y;x->warm-=m[i]*Y;if(jp[s]>=0&&u_[i]<Y){u_[jp[s]]-=Y-u_[i];if(u_[jp[s]]<hp->least)hp->least=u_[jp[s]];u_[i]=0;}else u_[i]-=Y;if(u_[i]<hp->least)hp->least=u_[i];}}
  if(nb){for(int i=0;i<n;i++)w[i]=(f[i]>0)*kk[i];xdepth(x,n,r,m,w,C,yo);for(int s=0;s<nb;s++)f[bi[s]]=0;for(int i=0;i<n;i++)w[i]=(f[i]>0)*kk[i];xdepth(x,n,r,m,w,C,y);
    for(int s=0;s<nb;s++){int i=bi[s];x->broke+=m[i];if(kk[i]>0){double Y=.5*(y[i]+yo[i]);if(!x->nohand)x->heat+=m[i]*Y;u_[i]+=Y;}}}
  return nm;}
