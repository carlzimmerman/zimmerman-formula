"""Exact flat and de Sitter geodesic folds. Lengths in launch-slice units; c=1."""
import json
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

mp.mp.dps=48
M=mp.mpf
a,b,t=M('.01'),M('.0075'),M(100)


def analyze(ht=0, reflect=False):
    ht=M(str(ht))
    scale=mp.exp(ht)
    L=M(1)
    def launch(q,z):
        x=L-q if reflect else q
        p=-a*x*x-b*z*z
        return (-p if reflect else p),-2*b*x*z
    def radius_map(q,z):
        p,w=launch(q,z)
        ps=p*p+w*w
        if ht:
            H=ht/t
            D=-mp.expm1(-2*ht)/(H*(mp.sqrt(1+ps)+mp.sqrt(1+ps*mp.exp(-2*ht))))
        else:
            D=t/mp.sqrt(1+ps)
        return scale*(q+D*p),scale*(z+D*w)
    def radial(q,z):
        return mp.hypot(*radius_map(q,z))
    zero=M(0)
    q=mp.findroot(lambda x:mp.diff(lambda v:radius_map(v,zero)[0],x),(.48,.52))
    r=radial(q,zero)
    Zz=mp.diff(lambda z:radius_map(q,z)[1],zero)
    qr,zz=mp.diff(lambda x:radial(x,zero),q,2),mp.diff(lambda z:radial(q,z),zero,2)
    qz=mp.diff(lambda x:mp.diff(lambda z:radial(x,z),zero),q)
    assert abs(qz)<M('1e-33') and abs(Zz)>M('.2')
    sign=1 if reflect else -1
    assert sign*qr>0 and sign*zz>0
    e=M('1e-5')
    # Distinct neighboring oriented meridional Jacobians; Y is equatorial.
    def jac(v):
        return mp.diff(lambda x:radius_map(x,zero)[0],v)*mp.diff(lambda z:radius_map(v,z)[1],zero)
    assert jac(q-e)*jac(q+e)<0
    if not ht and not reflect:
        s=(a*q*q)**2
        y=b/a
        for actual,wanted in ((2*a*t*q,(1+s)**M('1.5')),(r,q*(1-s)/2),
                 (Zz,1-y*(1+s)),(qr,-(1-5*s)/(q*(1+s))),
                 (zz,(2*y-1)*(y*(1+3*s)-2)/(q*(1-s)))):
            assert mp.almosteq(actual,wanted,rel_eps=M('1e-40'))
    if ht:
        ps=sum(p*p for p in launch(q,zero))
        H=ht/t
        integral=mp.quad(lambda x:mp.exp(-2*H*x)/mp.sqrt(1+ps*mp.exp(-2*H*x)),[0,t])
        p=launch(q,zero)[0]
        assert mp.almosteq(radius_map(q,zero)[0]/scale,q+p*integral,rel_eps=M('1e-39'))
    # Independent finite differences in ordinary double precision; direct gridded band
    # integration uses a scalar root in each transverse direction and the q weight.
    aa,bb,tt,ss=map(float,(a,b,t,scale))
    hh=float(ht)
    def rad(v,z):
        x=1-v if reflect else v
        p=(-1 if reflect else 1)*(-aa*x*x-bb*z*z)
        w=-2*bb*x*z
        P=p*p+w*w
        D=tt/np.sqrt(1+P) if hh==0 else -tt*np.expm1(-2*hh)/(hh*(np.sqrt(1+P)+np.sqrt(1+P*np.exp(-2*hh))))
        return ss*np.hypot(v+D*p,z+D*w)
    qw,rw=float(q),float(r)
    step=2e-5
    def fd(fn):
        return (fn(step)+fn(-step)-2*fn(0.))/step**2
    assert abs(fd(lambda d:rad(qw+d,0.))/float(qr)-1)<1e-5
    assert abs(fd(lambda d:rad(qw,d))/float(zz)-1)<1e-5
    lead=4*np.pi**2*qw/float(mp.sqrt(qr*zz)) # unit smooth launch-slice mass per 3-volume
    nodes,weights=leggauss(128)
    tests={}
    for band in (1e-4,1e-5,1e-6):
        summed=0.
        for node,weight in zip(nodes,weights):
            angle=np.pi*(node+1)
            c,s=np.cos(angle),np.sin(angle)
            def gap(d):
                return sign*(rad(qw+c*d,s*d)-rw)-band
            bound=brentq(gap,0.,.055,xtol=3e-15)
            # Integral of (q_*+r cos phi) r dr dphi over ring-normal label disk.
            summed+=weight*(qw*bound**2/2+c*bound**3/3)
        mass=2*np.pi**2*summed
        tests[str(band)]=float(mass/(band*lead))
    assert abs(tests['1e-06']-1)<2e-5 and abs(tests['1e-06']-1)<abs(tests['0.0001']-1)
    speed=abs(launch(q,zero)[0])/mp.sqrt(1+launch(q,zero)[0]**2)
    return dict(q=float(q),areal_radius=float(r),launch_speed=float(speed),Z_z=float(Zz),
                areal_hessian=[float(qr),float(qz),float(zz)],band_mass_slope=lead,
                inside_or_outside_mean_density=lead/(4*np.pi*rw**2),band_over_asymptotic=tests)


if __name__=='__main__':
    print(json.dumps(dict(flat_max=analyze(),flat_min=analyze(reflect=True),
                          deSitter_max=analyze('.01'),deSitter_min=analyze('.01',True)),indent=2))
