"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23: copies GWP14B's blind program and adds one branch, law=3: meetings of real particles. Every replacement must hit exactly once."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking')
BAN = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
def sub(t, a, b, n=1):
    assert t.count(a) == n, (t.count(a), a[:70]); return t.replace(a, b)
rd = lambda f: open(os.path.join(S, f)).read()
def wr(f, t): open(os.path.join(HERE, f), 'w').write(t)
NEW = r'''
/* PA23, law=3: real particles. Rate factor F(w) = (w/200) size(w)/size(200). form 1: size ~ w^-s (floor 20 km/s); form 2: short-range field of strength b2 at 200 km/s.
   Every meeting is a touch: relative speed (1 - q) w; iso: direction at random, else along the old line. A calm one breaks with odds 1 - (w0/w)^2 (soft) or 1 (sharp) at w >= w0.
   cf: how strongly a calm one meets a broken one. Two broken ones never meet. bad: sabotage, the pair's own motion is not kept. */
#define NF 600
static double Ft[NF],Fm_[NF];static int Fok=0;
static double Bof(const XC*x,double w){double B=pow(w/x->wb,x->s);return B>10?10:B;} /* form 3, ATOM: stripping, over a touch; s is the power */
static double Fof(const XC*x,double w){double u=w/x->v200;if(x->form==3)return 1+Bof(x,w);if(x->form==2){if(u<1e-3)u=1e-3;double b=x->b2/(u*u),c=x->b2;return u*(b*b/(1+1.5*pow(b,1.65)))/(c*c/(1+1.5*pow(c,1.65)));}if(u<.1)u=.1;return pow(u,1-x->s);}
static void Fset(const XC*x){double m=0;for(int i=0;i<NF;i++){Ft[i]=Fof(x,x->v200*exp((i-300)*.02));if(Ft[i]>m)m=Ft[i];Fm_[i]=m;}Fok=1;}
static inline double Fmx(const XC*x,double w){int i=300+(int)ceil(log(w/x->v200+1e-9)*50);return Fm_[i<0?0:i>=NF?NF-1:i];}
static double sp2[70000];
static long xmeetP(XC*x,int n,const double*r,double*v,double*L,const double*m,double*f,char*st,double h,int*bi,double*C,double*y,double*yo){
  if(x->k<=0||h<=0)return 0;if(!Fok)Fset(x);const double iw2=1/(x->wb*x->wb);long nm=0;int nb=0,p=0;const double lw=log(1+x->wid);
  while(p<n){double z=r[p]<=x->r0?-1:floor(log(r[p]/x->r0)/lw),lo=z<0?0:x->r0*exp(lw*z),hi=x->r0*exp(lw*(z+1)),mm=0,um=0;int s=p,Nc=0;
    while(1){while(p<n&&r[p]<hi){if(m[p]>mm)mm=m[p];double u=v[p]*v[p]+L[p]*L[p]/(r[p]*r[p]+x->e2);sp2[p]=u;if(u>um)um=u;Nc+=f[p]==1;p++;}if(p-s>=6||p>=n||(lo>0&&hi>2*lo))break;hi*=1+x->wid;}
    int N=p-s;if(N<2||!Nc)continue;double FM=Fmx(x,(x->iso?2.6:2.0001)*sqrt(um));
    double u=.5*N*(N-1.)*x->k*mm*FM*h/(4*M_PI/3*(hi*hi*hi-lo*lo*lo));long T=(long)u;if(xrnd(x)<u-T)T++;
    while(T-->0){int i=s+(int)(xrnd(x)*N),j=s+(int)(xrnd(x)*(N-1));if(j>=i)j++;double xi=xrnd(x)*mm*FM;if(x->form==3&&xi>=mm){double z2=2*(sp2[i]+sp2[j])*iw2;if(z2<1){double z4=z2*z2,g=x->s>=6?z4*z2:x->s>=4?z4:1;if(xi>=mm*(1+g))continue;}}int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(!x->both0&&st[i]==0&&st[j]==0)continue;
      if(m[i]>m[j]){int c=i;i=j;j=c;c=ci;ci=cj;cj=c;}
      double Ri=sqrt(r[i]*r[i]+x->e2),Rj=sqrt(r[j]*r[j]+x->e2),ui=L[i]/Ri,uj=L[j]/Rj,c=cos(2*M_PI*xrnd(x)),dv=v[i]-v[j],w2=dv*dv+ui*ui+uj*uj-2*ui*uj*c;if(w2<0)w2=0;double w=sqrt(w2);
      if(xi>=m[j]*Fof(x,w)*(ci&&cj?1:x->cf))continue;
      int fast;if(x->form==3){double B=Bof(x,w);fast=xrnd(x)*(1+B)<B;}else fast=w>=x->wb&&(!x->soft||xrnd(x)>x->wb*x->wb/w2);
      if(!fast&&!x->fs&&!(ci&&cj))continue;int both=m[i]==m[j]||xrnd(x)*m[j]<m[i];nm++;if(m[j]>m[i]*(1+1e-6))x->uneq++;
      if(!fast||x->bl){double vc=.5*(v[i]+v[j]),t2=ui*ui+uj*uj+2*ui*uj*c,tc=.5*sqrt(t2>0?t2:0),vi,vj,ti,tj,wn=.5*(1-x->q)*w;
      if(x->iso){double k=2*xrnd(x)-1,sn=sqrt(1-k*k),ph=2*M_PI*xrnd(x),a1=wn*sn*cos(ph),a2=wn*sn*sin(ph);if(x->bad)tc*=.9;
        vi=vc+wn*k;vj=vc-wn*k;ti=(tc+a1)*(tc+a1)+a2*a2;tj=(tc-a1)*(tc-a1)+a2*a2;}
      else{double qa=1-.5*x->q,qb=.5*x->q,a=qa*ui,b=qb*uj,d=qa*uj,g=qb*ui;ti=a*a+b*b+2*a*b*c;tj=d*d+g*g+2*d*g*c;vi=qa*v[i]+qb*v[j];vj=qa*v[j]+qb*v[i];if(ti<0)ti=0;if(tj<0)tj=0;}
      double lost=x->q*(2-x->q)*w2/8;v[i]=vi;L[i]=sqrt(ti)*Ri;x->warm+=m[i]*lost;if(both){v[j]=vj;L[j]=sqrt(tj)*Rj;x->warm+=m[j]*lost;}sp2[i]=v[i]*v[i]+ti;sp2[j]=v[j]*v[j]+L[j]*L[j]/(Rj*Rj);}
      if(!fast){x->soft_++;x->wsoft+=w2;}
      else{x->brk++;if(!(ci&&cj))x->bfree++;x->wbrk+=w2;if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}}}}
  if(nb){for(int s=0;s<nb;s++)f[bi[s]]=1;xdepth(x,n,r,m,f,C,yo);for(int s=0;s<nb;s++)f[bi[s]]=0;xdepth(x,n,r,m,f,C,y);
    for(int s=0;s<nb;s++){int i=bi[s];x->broke+=m[i];x->heat+=m[i]*.5*(y[i]+yo[i]);}}
  return nm;}
'''
t = rd('meet.h'); t = sub(t, 'long soft,brk,uneq,alt,bfree;}XC;', 'long soft,brk,uneq,alt,bfree;double s,b2,cf,v200;int form,iso,soft_thr,bad,bl,fs;}XC;')
NEW = NEW.replace('x->soft||', 'x->soft_thr||').replace('x->soft_++', 'x->soft++')
wr('meet.h', '/* ' + BAN + ' */\n' + t.rstrip('\n') + '\n' + NEW)
t = rd('shell.c')
t = sub(t, 't0,t1,dtmax,k,wb,wid,seed,q;', 't0,t1,dtmax,k,wb,wid,seed,q,s,b2,cf;'); t = sub(t, 'cancel,rdir,both0,allfree;} P;', 'cancel,rdir,both0,allfree,form,iso,soft,bl,fs;} P;')
t = sub(t, 'X.both0=p->both0;', 'X.both0=p->both0;X.s=p->s;X.b2=p->b2;X.cf=p->cf;X.form=p->form;X.iso=p->iso;X.soft_thr=p->soft;X.bl=p->bl;X.fs=p->fs;X.v200=200*1.0227121;Fok=0;')
t = sub(t, 'if(!(p->law==2?', 'if(!(p->law==3?xmeetP(&X,n,xr,xv,xL,xm,xf,xs,dt,wi,xC,yy,yo):p->law==2?')
wr('shell.c', '/* ' + BAN + ' */\n' + t)
t = rd('gal.c'); t = sub(t, 'long c=X.law==2?', 'long c=X.law==3?xmeetP(&X,N,ar,av_,aL,am,af,as,dt,wi,aC,yy,yo):X.law==2?')
t = sub(t, 'P("trials",trial)', 'P("trials",trial)P("s",X.s)P("b2",X.b2)P("cf",X.cf)P("form",X.form)P("iso",X.iso)P("soft",X.soft_thr)P("bad",X.bad)P("bl",X.bl)P("fs",X.fs)')
t = sub(t, 'P("s",sg)', 'P("sg",sg)'); t = sub(t, '.law=2,.q=.15}', '.law=2,.q=.15,.s=1,.b2=5,.cf=1,.bl=1,.fs=1,.v200=200*1.022712}')
t = sub(t, '  if(test==8){', r'''  if(test==9){ /* PA23: gas at rest, counts over .5 N (N-1) k m h / V */
    double S_=sg*KMS,B3=pow(330.75,3),V=4*M_PI/3*(B3-27e6),h=1e-3,nn=0;X.D0=2;X.a0=A0;X.G=G;X.sl=SL;X.r0=300;int bad=0;
    for(int t=0;t<trial;t++){for(int i=0;i<N;i++){double u=(i+xrnd(&X))/N;ar[i]=cbrt(27e6+u*(B3-27e6));am[i]=cm/N;af[i]=1;as[i]=2;av_[i]=S_*gau();aL[i]=S_*sqrt(-2*log(1-xrnd(&X)))*ar[i];}
      double e0=0,e1=0,p0=0,p1=0,wa=X.warm;for(int i=0;i<N;i++){e0+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/ar[i]/ar[i]);p0+=av_[i];}xmeetP(&X,N,ar,av_,aL,am,af,as,h,wi,aC,yy,yo);
      for(int i=0;i<N;i++){e1+=.5*am[i]*(av_[i]*av_[i]+aL[i]*aL[i]/ar[i]/ar[i]);p1+=av_[i];}if(fabs(e0-e1-(X.warm-wa))>1e-9*e0||fabs(p0-p1)>1e-6*N*S_)bad++;nn+=.5*N*(N-1.)*X.k*cm/N*h/V;}
    printf("GASP all %.5f fast %.5f warm %.5f off %d n %ld\n",(X.soft+X.brk)/nn,X.brk/nn,X.warm/(cm/N)/nn/(KMS*KMS),bad,X.soft+X.brk);return 0;}
  if(test==8){''')
wr('gal.c', '/* ' + BAN + ' */\n' + t)
t = rd('model.py'); t = sub(t, "'gwp14b'", "'pa23'"); t = sub(t, "'shell.so'", "'shell5.so'"); t = sub(t, 'k wb wid seed q', 'k wb wid seed q s b2 cf'); t = sub(t, "cancel rdir both0 allfree'", "cancel rdir both0 allfree form iso soft bl fs'")
t = sub(t, 'rdir=0, both0=0, allfree=0, Rb0=None', 'rdir=0, both0=0, allfree=0, s=1., b2=5., cf=1., form=1, iso=1, soft=1, bl=1, fs=1, Rb0=None')
t = sub(t, 'wb * VK, wid, seed, q, push,', 'wb * VK, wid, seed, q, s, b2, cf, push,'); t = sub(t, 'law, cancel, rdir, both0, allfree)\n    o =', 'law, cancel, rdir, both0, allfree, form, iso, soft, bl, fs)\n    o =')
t = sub(t, "wb * VK, wid, seed, q, 1, 0, 0, 1, nohand, 1, law, 0, 0, 0, 0)", "wb * VK, wid, seed, q, 1., 5., 1., 1, 0, 0, 1, nohand, 1, law, 0, 0, 0, 0, 1, 1, 1, 1, 1)")
wr('model.py', '"""' + BAN + '"""\n' + t)
