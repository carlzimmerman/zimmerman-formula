# Forecast only. Real pairs give separation, mass, distance, error; speeds are all made up (mock orbits). 
import numpy as np
rng=np.random.default_rng(5)
B='WORK/wbaudit/blind/stars_%s.npz'
def load(n):
    z=np.load(B%n); g=lambda k:z[k].astype(float)
    d=.5*(1000/g('parallax1')+1000/g('parallax2'))
    r1,d1,r2,d2=[np.radians(g(k)) for k in('ra1','dec1','ra2','dec2')]
    s=np.hypot((r1-r2)*np.cos((d1+d2)/2),d1-d2)*206264.8*d/1000
    m=lambda M:np.interp(M,[2,3.5,4.67,6,7.5,9,11,13],[1.6,1.25,1.0,.80,.66,.55,.35,.2])
    M=m(g('phot_g_mean_mag1')+5*np.log10(g('parallax1')/100))+m(g('phot_g_mean_mag2')+5*np.log10(g('parallax2')/100))
    e=4.74047e-3*d*np.sqrt((g('pmra_error1')**2+g('pmra_error2')**2+g('pmdec_error1')**2+g('pmdec_error2')**2)/2)
    return s,M,d,e
def orbits(n,al):
    e=rng.random(n)**(1/(1+al)); e=np.minimum(e,.9999); m=rng.random(n)*2*np.pi; E=m+e*np.sin(m)
    for _ in range(60): E=E-(E-e*np.sin(E)-m)/(1-e*np.cos(E))*np.where(e>.9,.7,1)
    c,s_=np.cos(E),np.sin(E); q=np.sqrt(1-e*e); x,y=c-e,q*s_; f=1/(1-e*c); vx,vy=-s_*f,q*c*f
    ci=rng.uniform(-1,1,n); w=rng.random(n)*2*np.pi; cw,sw=np.cos(w),np.sin(w)
    X,Y=cw*x-sw*y,(sw*x+cw*y)*ci; VX,VY=cw*vx-sw*vy,(sw*vx+cw*vy)*ci
    r=np.hypot(X,Y); vr=(X*VX+Y*VY)/r; vt=(X*VY-Y*VX)/r
    return r,vr,vt     # units a=1, GM=1; speed scaled by sqrt(GM/s): multiply sqrt(r)
def logp(a,kind):  # d N/d a slope
    if kind=='1.6': lam=np.full_like(a,1.6)
    if kind=='bent': return -(1.40*np.log(a)+ .5*(0.20/np.log(12/3.))*np.log(np.maximum(a,.3)/.8)**2) # local slope 1.4 @.8, ~1.6@3, ~1.8@12
    return -lam*np.log(a)
def draw(s,al,kind='1.6',K=24,trunc=True):
    n=len(s); r,vr,vt=orbits(n*K*6,al); r=r.reshape(n,-1);vr=vr.reshape(n,-1);vt=vt.reshape(n,-1)
    a=s[:,None]/r; lw=logp(a,kind)-np.log(r)
    if trunc: lw=np.where((a<1)|(a>60),-np.inf,lw)
    w=np.exp(lw-lw.max(1)[:,None]); cw=w.cumsum(1); u=rng.random((n,K))*cw[:,-1:]
    j=np.array([np.searchsorted(cw[i],u[i]) for i in range(n)]).clip(0,r.shape[1]-1)
    t=lambda q:np.take_along_axis(q,j,1); k=np.sqrt(t(r)); return t(vr)*k,t(vt)*k
A0=1.2e-10
def wfun(g): return 1/(1+g/(1.5*A0))
if __name__=='__main__':
  for name in('near','far'):
    s,M,d,e=load(name); vc=.942*np.sqrt(M/s); g=6.674e-11*1.989e30*M/(s*1.496e14)**2
    # 1. separation law
    lo=g<A0
    for al in(1.0,1.4):
        md={}
        for k in('1.6','bent'):
            for tr in(True,False):
                a,b=draw(s,al,k,48,tr); v=np.hypot(a,b); md[k,tr]=(np.median(v[lo]),np.median(v[~lo]))
        print(name,'alpha',al,'median v, low g / high g:',{str(k):np.round(v,4) for k,v in md.items()})
    ss=np.sort(s); 
    for x,y in((2,4),(4,10),(10,25)):
        q=s[(s>x)&(s<y)]; lam=np.linspace(.5,3.5,301); L=[len(q)*np.log((1-l)/(y**(1-l)-x**(1-l))+0) - l*np.log(q).sum() if abs(l-1)>1e-6 else -1e99 for l in lam]
        print('   slope of real separations (raw, cuts not corrected)',x,y,len(q),round(lam[int(np.argmax(L))],2),'+-',round(1/np.sqrt(len(q))/np.std(np.log(q)),2))
    # 2. Fisher
    K=48; gb=np.digitize(g,np.array([.1,.3,.6,1,2,4,10])*A0); V=np.r_[0,.15,.3,.45,.6,.75,.9,1.05,1.2,1.35,1.5,1.75,2.1,3]; ev=e/vc
    cap=np.sqrt(5/M)+2*ev
    n1,n2=rng.normal(size=(2,len(s),K)); u1,u2=rng.normal(size=(2,len(s),K)); uc=np.sqrt(rng.random((len(s),K)))*cap[:,None]; pc=rng.random((len(s),K))*np.pi/2
    base={al:None for al in(.9,1.0,1.1)}
    st=rng.bit_generator.state
    for al in base: rng.bit_generator.state=st; base[al]=draw(s,al,'1.6',K)
    kick=np.array([.1,.2,.4,.8,1.6]); pub=np.array([.35,.25,.2,.13,.07])
    def hist(x,y,wt,ang):
        v=np.hypot(x,y); ok=v<cap[:,None]; psi=np.arctan2(abs(y),abs(x)); ib=np.digitize(v,V)-1; ia=np.minimum((psi/(np.pi/2)*6).astype(int),5) if ang else 0*ib
        nb=(len(V)-1)*6; idx=(gb[:,None]*nb+np.minimum(ib,len(V)-2)*6+ia); return np.bincount(idx[ok],weights=np.broadcast_to(wt,v.shape)[ok],minlength=8*nb)/K
    def model(p,ang,free=True):
        A,sc,dal,c=p[:4]; F=p[4:]
        def comp(kv,al):
            x,y=base[al]; f=(1+.15*A*wfun(g))[:,None]*np.exp(sc); x=x*f+ev[:,None]*n1; y=y*f+ev[:,None]*n2
            return hist(x+(kv/vc)[:,None]*u1 if kv else x, y+(kv/vc)[:,None]*u2 if kv else y,1.,ang)
        def mix(al): return (1-c-sum(F))*comp(0,al)+sum(f*comp(k,al) for f,k in zip(F,kick))
        h=mix(1.0)+ (0 if dal==0 else (mix(1.1)-mix(.9))/.2*dal)
        h=h+c*hist(uc*np.cos(pc),uc*np.sin(pc),((s/5)**1.6)[:,None],ang); return h
    p0=np.r_[0.,0.,0.,.01,.18*pub]; st_=np.r_[.5,.04,.05,.01,np.full(5,.02)]
    for ang in(False,True):
        h0=model(p0,ang); J=[]
        for i in range(len(p0)):
            a=p0.copy();b=p0.copy(); a[i]+=st_[i]
            if i<3: b[i]-=st_[i]
            J.append((model(a,ang)-model(b,ang))/(a[i]-b[i]))
        J=np.array(J); m=h0>1; Jn=J[:,m]; tot=h0[m]; I=(Jn/tot)@Jn.T
        sc_prior=np.zeros(len(p0)); 
        def sig(fix,prior={}):
            k=[i for i in range(len(p0)) if i not in fix]; Q=I[np.ix_(k,k)].copy()
            for i,s0 in prior.items(): Q[k.index(i),k.index(i)]+=1/s0**2
            return np.sqrt(np.linalg.inv(Q)[0,0])
        # published-mix: one direction in kick space
        P=np.zeros((5,len(p0))); P[0,0]=P[1,1]=P[2,2]=P[3,3]=1; P[4,4:]=pub; Ip=P@I@P.T
        print(name,'speeds+direction' if ang else 'speeds only     ','sigma(A): all fixed %.3f | published kicks, f,scale,alpha,c free %.3f | five free kicks %.3f | same, scale known 2%% %.3f'%(I[0,0]**-.5,np.sqrt(np.linalg.inv(Ip)[0,0]),sig([]),sig([],{1:.02})))
