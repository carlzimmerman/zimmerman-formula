"""Projected flattening of red galaxies: local model (Holden+12 two-part fits) and the lensing survey."""
import numpy as np
rng=np.random.default_rng(1)
def project(b,c,n):
    """axis ratio of a triaxial body 1:b:c seen from a random direction (Binney 1985)"""
    ct=rng.uniform(-1,1,n); ph=rng.uniform(0,2*np.pi,n); st2=1-ct**2
    cp2=np.cos(ph)**2; sp2=1-cp2
    A=ct**2/c**2*(sp2+cp2/b**2)+st2/b**2
    B=ct*np.sin(2*ph)*(1-1/b**2)/c**2
    C=(sp2/b**2+cp2)/c**2
    r=np.sqrt((A-C)**2+B**2); return np.sqrt((A+C-r)/(A+C+r))
HOLD={'10.0-10.5':(.70,.27),'10.5-11.0':(.54,.29),'11.0-11.5':(.13,.29)}  # oblate share, mean thickness of that part
def local(col,n=200000,fobl=None):
    f,c0=HOLD[col]; f=f if fobl is None else fobl
    o=rng.random(n)<f
    c=np.where(o,rng.normal(c0,.08,n),rng.normal(.65,.12,n)).clip(.12,.98)
    b=np.where(o,.999,np.maximum(rng.normal(.9,.04,n).clip(.6,.999),c+.001))
    return 1-project(b,c,n)
def survey(col,sig):
    a=np.load("../inputs/red_galaxies.npy",allow_pickle=False); lo=float(col[:4])
    m=(a['logM']>=lo)&(a['logM']<lo+.5)&(a['z']>.2)&(a['z']<.8)
    g=np.hypot(a['e1'],a['e2'])[m].astype(float); r=a['rmag'][m]
    # |e|<0.05 is missing from the list: put back with p(g) ~ g, level taken from 0.06-0.10
    k=(g>.06)&(g<.10); add=k.sum()*(.05**2)/(.10**2-.06**2)
    g=np.r_[g,.05*np.sqrt(rng.random(int(add)))]; r=np.r_[r,rng.choice(r,int(add))]
    s=sig*10**(.3*(r-22))          # noise per component, assumed sig at r=22
    g2=g**2-2*s**2                 # noise off the mean square
    # shrink so that the mean square is right
    gs=g*np.sqrt(max(g2.mean(),0)/(g**2).mean()); e=2*gs/(1+gs)
    return e,a['logM'][m].mean(),add/len(g)
if __name__=='__main__':
    for c in HOLD:
        e=local(c); k=e<.7
        print(c,'local model <e> %.3f <e2> %.4f ; with b/a>0.3: <e> %.3f <e2> %.4f cut share %.3f'%(e.mean(),(e**2).mean(),e[k].mean(),(e[k]**2).mean(),1-k.mean()))
        for s in (0,.05,.08,.10):
            e,lm,ad=survey(c,s); k=e<.7
            print('   survey noise %.2f <e> %.3f <e2> %.4f ; b/a>0.3 <e> %.3f ; mean logM %.2f added %.3f'%(s,e.mean(),(e**2).mean(),e[k].mean(),lm,ad))
