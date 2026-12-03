"""Test-tracer normal forms and independent number/stress moment checks."""
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import brentq


def step(t):
    z=np.zeros_like(t); inside=(0<t)&(t<1);x=t[inside]
    z[inside]=1/(1+np.exp(np.clip(1/x-1/(1-x),-700,700))); z[t>=1]=1
    return z


def bump(t):
    ans=np.zeros_like(t);inside=np.abs(t)<1;x=t[inside];ans[inside]=np.exp(-x*x/(1-x*x));return ans


def radius(q,n):
    q=np.asarray(q);r=11*step(q)+bump(q-2)+2*step(q-4)
    for j in range(n):r-=2*bump(q-7-3*j)
    # Outside all bumps smoothly join X=q plus a constant. Only q>15 changes.
    s=q-15;r+=np.where(s>0,s*step(s),0.)
    return r


def geometry():
    q=np.linspace(0,30,30001);g={}
    for n in (0,1,2):
        r=radius(q,n); assert np.max(abs(r-q))<15
        out={}
        for delta in (.1,.01,.001):
            sides=[]
            for test in (12+delta,12-delta):
                d=r-test;ix=np.flatnonzero((d[:-1]<0)!=(d[1:]<0)); roots=[brentq(lambda x:float(radius(np.array([x]),n)[0])-test,q[j],q[j+1]) for j in ix]
                assert np.min(np.diff(roots),initial=1.)>1e-5
                sides.append(len(roots))
            assert sides==[1+2*n,3+2*n];out[str(delta)]=sides
        g[str(n)]=out
    region=(q>1)&(q<3);assert np.array_equal(radius(q,0)[region],radius(q,2)[region]);assert np.array_equal(radius(q,1)[region],radius(q,2)[region]);return g


def moments():
    rows={}
    for a in [Fraction(1,10**7),Fraction(1,60),Fraction(1,4)]:
        y=[1-j*a for j in range(4)]; w3=[2,0,3,0];w5=[1,3,0,1];mom=lambda w,v:sum(x*g for x,g in zip(w,v));
        for f in (lambda x:1,lambda x:x,lambda x:1-x*x):
            assert mom(w3,list(map(f,y)))==mom(w5,list(map(f,y)))
        p=[v**3 for v in y]; gap=mom(w5,p)-mom(w3,p);assert gap==-6*a**3
        rows[str(a)]=dict(energy=5,radial_pressure=str(mom(w3,[1-v*v for v in y])),number_density=str(mom(w3,y)),cubic_difference=str(gap))
    return rows


if __name__=='__main__':print(json.dumps(dict(geometry=geometry(),moments=moments()),indent=2))
