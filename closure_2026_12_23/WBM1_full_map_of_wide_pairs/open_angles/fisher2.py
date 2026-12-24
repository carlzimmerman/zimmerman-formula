# Forecast only: eccentricity slope free apart in weak-pull and strong-pull pairs. And: steep orbit-size law.
import numpy as np, sys
sys.path.insert(0,'.'); import fisher as F
rng=F.rng
_old=F.logp
def logp(a,k):
    if k!='steep': return _old(a,k)
    x=np.log(np.maximum(a,.3)); kn=np.log([.3,1,3,7,16,60]); sl=np.array([1.3,1.45,1.55,1.85,2.5,2.8]); g=np.linspace(kn[0],kn[-1]+4,2000); L=np.interp(g,kn,sl); C=-np.r_[0,np.cumsum((L[1:]+L[:-1])/2*np.diff(g))]; return np.interp(x,g,C)
F.logp=logp
for name in('near','far'):
    s,M,d,e=F.load(name); vc=.942*np.sqrt(M/s); g=6.674e-11*1.989e30*M/(s*1.496e14)**2; lo=g<F.A0
    for lab,sel in(('gN<a0',lo),('gN>a0',~lo),('s>10',s>10)):
        m={}
        for k in('1.6','steep'):
            a,b=F.draw(s[sel],1.2,k,64 if sel.sum()<3000 else 16); m[k]=np.median(np.hypot(a,b))
        print(name,lab,'orbit-size law: median speed 1.6 -> %.4f, steep (as separations show, cuts not corrected) -> %.4f, ratio %.3f'%(m['1.6'],m['steep'],m['steep']/m['1.6']),flush=True)
    K=24; s0=s; gb=np.digitize(g,np.array([.1,.3,.6,1,2,4,10])*F.A0); V=np.r_[0,.15,.3,.45,.6,.75,.9,1.05,1.2,1.35,1.5,1.75,2.1,3]; ev=e/vc; cap=np.sqrt(5/M)+2*ev
    n1,n2,u1,u2=rng.normal(size=(4,len(s),K)); uc=np.sqrt(rng.random((len(s),K)))*cap[:,None]; pc=rng.random((len(s),K))*np.pi/2
    st=rng.bit_generator.state; base={}
    for al in(.9,1.,1.1): rng.bit_generator.state=st; base[al]=F.draw(s,al,'1.6',K)
    kick=np.array([.1,.2,.4,.8,1.6]); pub=np.array([.35,.25,.2,.13,.07])
    def hist(x,y,wt,ang):
        v=np.hypot(x,y); ok=v<cap[:,None]; psi=np.arctan2(abs(y),abs(x)); ib=np.digitize(v,V)-1; ia=np.minimum((psi/(np.pi/2)*6).astype(int),5) if ang else 0*ib
        nb=(len(V)-1)*6; idx=gb[:,None]*nb+np.minimum(ib,len(V)-2)*6+ia; return np.bincount(idx[ok],weights=np.broadcast_to(wt,v.shape)[ok],minlength=8*nb)/K
    def model(p,ang):
        A,sc,dl,dh,c=p[:5]; Fk=p[5:]
        def comp(kv,al):
            x,y=base[al]; f=(1+.15*A*F.wfun(g))[:,None]*np.exp(sc); x=x*f+ev[:,None]*n1; y=y*f+ev[:,None]*n2
            return hist(x+(kv/vc)[:,None]*u1,y+(kv/vc)[:,None]*u2,1.,ang)
        mix=lambda al:(1-c-sum(Fk))*comp(0,al)+sum(f*comp(k,al) for f,k in zip(Fk,kick))
        h=mix(1.)
        if dl or dh:
            D=(mix(1.1)-mix(.9))/.2; nb=(len(V)-1)*6; D=D.reshape(8,nb); D[:4]*=dl; D[4:]*=dh; h=h+D.ravel()
        return h+c*hist(uc*np.cos(pc),uc*np.sin(pc),((s/5)**1.6)[:,None],ang)
    p0=np.r_[0.,0,0,0,.01,.18*pub]; stp=np.r_[.5,.04,.05,.05,.01,np.full(5,.02)]
    for ang in(False,True):
        h0=model(p0,ang); J=[]
        for i in range(10):
            a=p0.copy();b=p0.copy();a[i]+=stp[i]
            if i<4:b[i]-=stp[i]
            J.append((model(a,ang)-model(b,ang))/(a[i]-b[i]))
        J=np.array(J);m=h0>1;I=np.einsum('ik,jk->ij',J[:,m]/h0[m],J[:,m]); P=np.zeros((6,10)); P[range(5),range(5)]=1;P[5,5:]=pub
        print(name,'speeds+direction' if ang else 'speeds only','two free eccentricity slopes: published kicks %.3f, free kicks %.3f'%(np.sqrt(np.linalg.inv(P@I@P.T)[0,0]),np.sqrt(np.linalg.inv(I)[0,0])),flush=True)
