import numpy as np, mpmath as mp
mp.mp.dps=30
def f(w): return -w-np.log1p(-w)
def Eref(X):
    rt=mp.sqrt(X*(1+X))
    fi=lambda r: (lambda w: -w-mp.log(1-w))(2/(mp.sqrt(1+4*r*r)+1))*r*r
    fo=lambda r: (lambda w: -w-mp.log(1-w))(X/r**2)*r*r
    return mp.quad(fi,[0,mp.mpf('1e-3'),1,rt])+mp.quad(fo,[rt,2*rt,10*rt,mp.inf])
for X in ['5.41','59.5']:
    X=mp.mpf(X); print('X',X,'r_t',mp.nstr(mp.sqrt(X*(1+X)),10),'E[P_G]',mp.nstr(Eref(X),12))
def PG(x,X):
    rt=np.sqrt(X*(1+X)); r=np.linalg.norm(x,axis=-1)
    M=np.where(r<=rt,(np.sqrt(1+4*r*r)-1)/2,X)
    return (M/r**3)[...,None]*x, M/r**2
def bump(x,x0,R,p=6):
    d=x-x0; s=(d**2).sum(-1)/R**2; m=s<1
    g=np.where(m,(1-s)**p,0.); dg=np.where(m,-p*(1-s)**(p-1),0.)[...,None]*2*d/R**2
    return g,dg,d
def T_field(kind,x,x0,R,c):
    g,dg,d=bump(x,x0,R)
    if kind=='curl_gc': return np.cross(dg,c)              # curl(g c)
    if kind=='curl_g_cxd': return np.cross(dg,np.cross(c,d))+2*g[...,None]*c  # curl(g c x d)
    if kind=='swirl_r': # curl(g * xhat0 x d) with axis along radial dir -> toroidal-ish
        return np.cross(dg,np.cross(x0/np.linalg.norm(x0),d))+2*g[...,None]*x0/np.linalg.norm(x0)
def grid(x0,R,n=72):
    t,w=np.polynomial.legendre.leggauss(n); t=t*R; w=w*R
    X,Y,Z=np.meshgrid(t,t,t,indexing='ij'); W=w[:,None,None]*w[None,:,None]*w[None,None,:]
    return np.stack([X,Y,Z],-1)+x0, W
def run(X,x0,R,kind,c,amps):
    x,W=grid(np.array(x0,float),R)
    P,wG=PG(x,X); T=T_field(kind,x,np.array(x0,float),R,np.array(c,float))
    # normalise: amplitude = max|T| / |P_G| at x0
    T=T/np.abs(np.linalg.norm(T,axis=-1)).max()*np.linalg.norm(PG(np.array(x0,float)[None],X)[0][0])
    # divergence check by FD
    h=1e-5; 
    lin=(W*(wG/(1-wG))/wG*(P*T).sum(-1)).sum()/(4*np.pi)
    out=[]
    for a in amps:
        for sg in (1,-1):
            Q=P+sg*a*T; wq=np.linalg.norm(Q,axis=-1)
            assert wq.max()<1
            out.append((sg*a,(W*(f(wq)-f(wG))).sum()/(4*np.pi)))
    return lin,out
def divcheck(kind,x0,R,c):
    x0=np.array(x0,float); pts=x0+R*0.4*np.random.default_rng(1).normal(size=(5,3)); h=1e-5; ds=[]
    for p in pts:
        dv=0
        for i in range(3):
            e=np.zeros(3);e[i]=h
            dv+=(T_field(kind,(p+e)[None],x0,R,np.array(c,float))[0,i]-T_field(kind,(p-e)[None],x0,R,np.array(c,float))[0,i])/(2*h)
        ds.append(dv)
    return max(abs(d) for d in ds)
amps=[0.01,0.03,0.1,0.3]
for X in [5.41,59.5]:
    rt=np.sqrt(X*(1+X))
    cases=[('a inside',[0.45*rt,0.1*rt,0.05*rt],0.3*rt),('a inside2',[0,0.5*rt,0.2*rt],0.35*rt),
           ('b straddle',[rt,0,0],0.4*rt),('b straddle2',[0.6*rt,0.7*rt,0.3*rt],0.5*rt),
           ('c outside',[2.5*rt,0,0],1.0*rt),('c outside2',[0,1.5*rt,3*rt],1.5*rt)]
    for name,x0,R in cases:
        for kind,c in [('curl_gc',[0.3,1,0.2]),('curl_g_cxd',[0,0.4,1]),('swirl_r',[0,0,0])]:
            dc=divcheck(kind,x0,R,c)
            lin,out=run(X,x0,R,kind,c,amps)
            s=' '.join(f'{a:+.2f}:{d:+.3e}' for a,d in out)
            odd=max(abs(d1-d2)/max(abs(d1+d2),1e-300) for (a1,d1),(a2,d2) in zip(out[0::2],out[1::2]))
            print(f'X={X} {name:12s} {kind:11s} div={dc:.1e} lin={lin:+.2e} max|odd/even|={odd:.1e} min dE={min(d for a,d in out):+.3e} | {s}')
