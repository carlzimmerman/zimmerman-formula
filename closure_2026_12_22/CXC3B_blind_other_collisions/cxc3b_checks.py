"""CXC3B known answers, before the runs: (a) dam break and Sod's tube, (b) halo left alone, (c') two rigid wells and free galaxies, (d) mass and momentum."""
from cxc3b_lib import *
from scipy.optimize import brentq
from concurrent.futures import ThreadPoolExecutor
import sys
KW=dict(theta=.75,hmin=40,cour=.4)
out=[]
def say(*a): s=' '.join(str(x) for x in a); print(s,flush=True); out.append(s)
def riemann_poly(K,g,rl,rr,xi):
    """barotropic P=K rho^g, no heat: exact solution, left rarefaction and right shock"""
    P=lambda r:K*r**g; c=lambda r:np.sqrt(g*K*r**(g-1))
    ul=lambda r:2/(g-1)*(c(rl)-c(r)); ur=lambda r:np.sqrt((P(r)-P(rr))*(r-rr)/(r*rr))
    r=brentq(lambda q:ul(q)-ur(q),rr*1.0001,rl*.9999); u=ul(r); S=r*u/(r-rr)
    cf=(2*c(rl)-(g-1)*xi)/(g+1); rf=(cf**2/(g*K))**(1/(g-1))
    return np.where(xi<-c(rl),rl,np.where(xi<u-c(r),rf,np.where(xi<S,r,rr)))
def riemann_gas(g,rl,pl,rr,pr,xi):
    cl,cr=np.sqrt(g*pl/rl),np.sqrt(g*pr/rr)
    fl=lambda p:2*cl/(g-1)*(1-(p/pl)**((g-1)/2/g)); fr=lambda p:(p-pr)*np.sqrt(2/(g+1)/rr/(p+(g-1)/(g+1)*pr))
    p=brentq(lambda q:fl(q)-fr(q),pr,pl); u=fl(p); r3=rl*(p/pl)**(1/g); c3=np.sqrt(g*p/r3); b=(g-1)/(g+1); r4=rr*(p/pr+b)/(b*p/pr+1); S=cr*np.sqrt((g+1)/2/g*p/pr+(g-1)/2/g)
    rf=rl*(2/(g+1)-(g-1)/(g+1)/cl*xi)**(2/(g-1))
    return np.where(xi<-cl,rl,np.where(xi<u-c3,rf,np.where(xi<u,r3,np.where(xi<S,r4,rr))))
def tube(sp):
    L,w=240,16; ga,gb=glass(16,1),glass(8,2)
    a=np.concatenate([ga+[16*i,0,0] for i in range(L//16)]); b=np.concatenate([2*gb+[L+16*i,0,0] for i in range(L//16)])
    X=np.concatenate([a,b]); rho=np.where(X[:,0]<L,1,.125); Pr=np.where(X[:,0]<L,6000.,600.); A=np.full(len(X),5000.) if sp==0 else Pr/rho**(5/3)
    P=np.column_stack([X,0*X,np.ones(len(X)),A,2.3/rho**(1/3)]); e=np.zeros((0,9)); f=f'{BIG}/tube{sp}'; write(f+'.ic',[(P,e) if sp==0 else (e,P)],np.zeros((2,7)))
    t=.6; run(f+'.ic',f+'.txt',tend=t,noself=1,hmin=.01,boxx=2*L,boxy=w,boxz=w,dump=f+'.bin')
    d=np.fromfile(f+'.bin').reshape(-1,10); x=d[:,2]; m=(x>L/2)&(x<3*L/2); bins=np.arange(L/2,3*L/2+.1,4); n,_=np.histogram(x[m],bins); ex=.5*(bins[1:]+bins[:-1])
    # density from the count of particles per slab (independent of the kernel) and from the kernel itself
    xx=np.linspace(L/2,3*L/2,24001)[:-1]+L/48000; F=(lambda q:riemann_poly(5000.,2.,1.,.125,q)) if sp==0 else (lambda q:riemann_gas(5/3,1.,6000.,.125,600.,q))
    E=F((xx-L)/t).reshape(len(ex),-1).mean(1); q=n/(4*w*w); k=np.histogram(x[m],bins,weights=d[m,8])[0]/np.maximum(n,1)
    return np.abs(q-E).sum()/E.sum(),np.abs(k-E).sum()/E.sum()
def alone(R,bodies=False):
    H=halo(R,25500.,150.); f=f'{BIG}/alone{R}{"b" if bodies else ""}'; write(f+'.ic',[pts(H,40000,20000,np.random.default_rng(3),bodies)],[[0,0,0,0,0,0,300.],[1e5,0,0,0,0,0,0]])
    res=[]
    for t in(1e-6,.25,.5,.75,1/.9778):
        run(f+'.ic',f+'.txt',tend=t,bodies=int(bodies),dump=f+'.bin',tlook=9,**KW); d=np.fromfile(f+'.bin').reshape(-1,10)
        g=[]
        for s in(0,1):
            q=d[d[:,0]==s]; r=np.linalg.norm(q[:,2:5],axis=1); V=.2*R if s==0 else 100.; g.append((r<V).sum())
        res.append(g)
    res=np.array(res,float); return res/res[0]
def rigid():
    """free galaxies in the well of two halos kept rigid: energy kept (stands in for (c), which asks for stored cases of another lane)"""
    H=halo(300,25500.,150.); P=pts(H,40000,20000,np.random.default_rng(3)); Q=pts(H,40000,20000,np.random.default_rng(4)); worst=0
    for q in P: q[:,0]-=400
    for q in Q: q[:,0]+=400
    for k,(a,b) in enumerate([((-1500,150),(1200,300)),((-1000,30),(700,200))]):
        f=f'{BIG}/rigid{k}'; write(f+'.ic',[P,Q],[[*a,0,900,0,0,1e-6],[*b,0,-300,200,0,1e-6]]); run(f+'.ic',f+'.txt',rigid=1,tend=2,tlook=.02,dtmax=.003,theta=.75)
        V=np.array([[float(x) for x in l.split()[1:]] for l in open(f+'.txt') if l[0]=='V'])
        for g in(0,1): E=V[:,1+3*g]+V[:,2+3*g]; worst=max(worst,np.abs(E-E[0]).max()/V[:,1+3*g].max())
    return worst
if __name__=='__main__':
    ok=True
    with ThreadPoolExecutor(5) as ex:
        T=[ex.submit(tube,0)]; T[0].result(); T.append(ex.submit(tube,1)); A=[ex.submit(alone,R) for R in(300,500,1000)]; Rg=ex.submit(rigid); Bd=[ex.submit(alone,R,True) for R in(300,500)]
        for s,t in enumerate(T):
            e=t.result(); g=max(e)<.03; ok&=g; say('(a)',['dam break, n = 1','Sod tube, gas'][s],'mean error of density: counted %.4f, kernel %.4f'%e,'PASS' if g else 'FAIL')
        for R,t in zip((300,500,1000),A):
            e=t.result(); g=np.abs(e[:,0]-1).max()<.1; ok&=g; say(f'(b) halo R {R} alone 1 Gyr: mass inside R/5 against start (0, .25, .5, .75, 1 Gyr)',np.round(e[:,0],3),'gas inside 100 kpc',np.round(e[:,1],3),'PASS' if g else 'FAIL')
        for R,t in zip((300,500),Bd): e=t.result(); say(f'(b, printed) bodies R {R} alone:',np.round(e[:,0],3),'gas',np.round(e[:,1],3))
        e=Rg.result(); g=e<.01; ok&=g; say('(c, replaced) free galaxies in two rigid wells, 2 Gyr: largest change of energy over largest energy of motion %.5f'%e,'PASS' if g else 'FAIL')
    say('checks a, b, c:','PASS' if ok else 'FAIL'); open('cxc3b_checks_abc.out','w').write('\n'.join(out)+'\n')
