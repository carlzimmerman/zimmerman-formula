"""heat step against the exact kernel: a Gaussian exp(-r^2/s^2) becomes (s^2/(s^2+l^2))^1.5 exp(-r^2/(s^2+l^2)); and an l=2 shape stays l=2"""
import numpy as np, r6_make as K
S=K.S; g=S.Grid(.01,500,160,48); o=K.Ops(g); r=g.rc[:,None]; c=np.cos(g.tc)[None]; P2=(3*c*c-1)/2
for s,l in ((1.,1.),(1.,4.),(3.,2.)):
    a=o.heat(np.exp(-r*r/s**2)*np.ones_like(c),l); q=s*s+l*l; e=(s*s/q)**1.5*np.exp(-r*r/q); b=o.heat(r*r*np.exp(-r*r/s**2)*P2,l); f=(s*s/q)**3.5*r*r*np.exp(-r*r/q)*P2
    print(f"s {s} l {l}: worst error l=0 {abs(a-e).max()/e.max():.4f}, l=2 {abs(b-f).max()/abs(f).max():.4f}")
