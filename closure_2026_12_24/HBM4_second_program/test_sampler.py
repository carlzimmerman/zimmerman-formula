"""Known answer for both samplers: a made-up two-hump density in 6 numbers; middle and limits of the first against direct draws."""
import numpy as np,model as md
class T:
    names=list('Dbcdef'); lo=np.full(6,-9.); hi=np.full(6,9.); fast=[0,1,2]
    def lnp(m,p):
        if (p<m.lo).any() or (p>m.hi).any(): return -np.inf
        return np.logaddexp(np.log(.7)-.5*((p[1]+2)/.5)**2-.5*((p[0]-.3*p[1])/.4)**2,np.log(.3)-.5*((p[1]-2)/.5)**2-.5*((p[0]-.3*p[1])/.4)**2)-.5*(p[2:]**2).sum()
    def start(m,r): return r.uniform(-3,3,6)
r=np.random.default_rng(0); b=np.where(r.random(10**6)<.7,-2,2)+.5*r.normal(size=10**6); print('direct   ',np.percentile(.3*b+.4*r.normal(size=10**6),[2.5,16,50,84,97.5]).round(3))
for n,f in (('first',md.fit),('long',md.fit_long)):
    o,_=f(T(),3); print(n.ljust(9),np.round(o['q'],3),'rhat %.3f ess %.0f'%(o['rhat'],o['ess']))
