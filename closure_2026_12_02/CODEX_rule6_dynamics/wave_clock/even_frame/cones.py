"""Check the fixed-frame principal symbol and the orientation-even tilt potential."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GROWTH = HERE.parent/'growth/results.json'
EPS = 1e-4


def bump(z):
    t = 1-4*(z-1)**2
    if t<=0: return 0.,0.,0.
    dt = -8*(z-1)
    return t**4, 4*t**3*dt, 12*t*t*dt*dt-32*t**3


def profile(s):
    return s/(1+s),1/(1+s)**2,-2/(1+s)**3


def derivatives(z,s,alpha):
    v=math.hypot(1.,z-1)
    p,p1,p2=(z-1)**2/(v+1),(z-1)/v,1/v**3
    g,g1,g2=bump(z);l,l1,l2=profile(s)
    return (z+alpha*(p-EPS*g*l),1+alpha*(p1-EPS*g1*l),-alpha*EPS*g*l1,
            alpha*(p2-EPS*g2*l), -alpha*EPS*g1*l1, -alpha*EPS*g*l2)


def null_ratio(z,s,n):
    # u rest, metric-null k=(1,n_hat); n is cosine relative to spatial current.
    x,p=math.sqrt(z+s),math.sqrt(s)
    # Rationalize the nearly collinear case at large boost.
    dz=2*(z+s*(1-n*n))/(x+p*n) if n>=0 else 2*(x-p*n)
    ds=2*p*n;g,g1,g2=bump(z);l,l1,l2=profile(s)
    return g2*l+2*g1*l1*(ds/dz)+g*l2*(ds/dz)**2+2*g*l1/dz**2


def quadratic(z,s,k0,ks,mu,alpha,jrest):
    # Hessian evaluated on a real covector in either rest frame. q2 is its norm in +---.
    _,a,b,c,d,e=derivatives(z,s,alpha)
    q2=k0*k0-ks*ks
    if jrest:
        dot=math.sqrt(z)*k0
        uk=math.sqrt(1+s/z)*k0-math.sqrt(s/z)*ks*mu
    else:
        dot=math.sqrt(z+s)*k0-math.sqrt(s)*ks*mu
        uk=k0
    dz=2*dot; ds=2*math.sqrt(z+s)*uk-dz
    return 2*a*q2+2*b*(uk**2-q2)+c*dz**2+2*d*dz*ds+e*ds**2


def controls():
    worst=0.; low_T=math.inf;upper_C=-math.inf;minimum_energy=math.inf
    for z in np.linspace(.5,1.5,51):
        for s in [0.,*np.geomspace(1e-6,1e8,44)]:
            angles=np.linspace(-1,1,31)
            for n in angles:
                worst=max(worst,abs(null_ratio(z,s,n)))
                upper_C=max(upper_C,quadratic(z,s,0,1,n,.05,True))
            low_T=min(low_T,quadratic(z,s,1,0,0,.05,True))
            L,A,*_=derivatives(z,s,.05)
            energy=(2*(z+s)*A-L+1/1.00018**2)/(z+2*s+1)
            minimum_energy=min(minimum_energy,energy)
    assert worst<500 and low_T>1.8 and upper_C< -1.8 and minimum_energy>.83
    # Control: a spatial cutoff with a strict internal maximum has a tilted tachyon.
    old_l=lambda s:s*max(0.,1-s)**4
    k=1e-4
    old_curv=(old_l(.2+k)-2*old_l(.2)+old_l(.2-k))/k**2
    assert abs(old_curv+64/25)<1e-6
    # The non-saturating quartic has negative spatial stiffness at large spacelike current.
    assert 1+.05*(1-3*20)<0
    return dict(max_abs_null_ratio=worst,least_time_coefficient=low_T,largest_spatial_coefficient=upper_C,
                least_frame_energy_fraction=minimum_energy,previous_cutoff_tilt_second_derivative=old_curv)


def finite_difference():
    # Directional second derivatives of the Lagrangian in u-rest coordinates.
    err=0.;count=0
    rng=np.random.default_rng(717)
    for _ in range(150):
        z=rng.uniform(.53,1.47); p=rng.uniform(.01,3);x=math.sqrt(z+p*p)
        kt,ks,mu=rng.uniform(-1,1,3)
        exact=quadratic(z,p*p,kt,ks,mu,.05,False)
        def f(t):
            s=p*p+2*p*ks*mu*t+ks*ks*t*t
            return derivatives((x+kt*t)**2-s,s,.05)[0]
        h=.001
        fd=(-f(-2*h)+16*f(-h)-30*f(0)+16*f(h)-f(2*h))/(12*h*h)
        err=max(err,abs(fd-exact));count+=1
    assert err<1e-6
    return dict(cases=count,max_absolute_Hessian_error=err)


def gap(inp):
    data=inp['inputs'];i,mu,lam=data['I0'],data['mu'],data['lambda_D']
    z=i/(2*mu*mu);q=1+z/math.hypot(1,math.sqrt(lam)*z);Y=i/q
    alpha=.05*math.exp(-(2*mu*mu/math.sqrt(lam))/Y)
    H=data['fit']['h']*100/299792.458
    return dict(alpha=alpha,lock_frequency_over_H0=math.sqrt(alpha*EPS*Y*q*q/2)/H)


def main():
    inp=json.loads(GROWTH.read_text())['footings']
    data=dict(numerical=controls(),finite_difference=finite_difference(),cosmology={k:gap(v) for k,v in inp.items()},
              conservative_bounds=dict(compact_null_ratio=500,rest_time_perturbation=1750,rest_spatial_perturbation=64),
              source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),growth_sha=hashlib.sha256(GROWTH.read_bytes()).hexdigest())
    (HERE/'cones.json').write_text(json.dumps(data,indent=2)+'\n');print(data['numerical'],data['cosmology'])


if __name__=='__main__':
    main()
