"""Airy ridge density and the derivative frames of a nonvanishing KG wave."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ai_zeros, airy

HERE = Path(__file__).resolve().parent


def airy_tail(s):
    return quad(lambda t: airy(t)[0], 2**(2/3)*s,32,epsabs=1e-13)[0]


def ridge():
    result=[]
    for s in [-12,-6,-3,-1,0,0.5,1,2,3,4]:
        # Classical plateau normalized to unity. The second factor of two is
        # the even integral over the two sides of the equatorial plane.
        direct=4*quad(lambda y: airy(s+y*y)[0]**2,0,12,epsabs=3e-14)[0]
        assert abs(direct-airy_tail(s))<2e-12
        result.append([s,direct])
    xpeak=ai_zeros(1)[0][0]/2**(2/3)
    points={str(p):brentq(lambda s:airy_tail(s)-p,xpeak,4) for p in [.1,.5,.9]}
    return dict(samples=result,first_inner_max_s=xpeak,first_inner_max=airy_tail(xpeak),
                plateau_at_geometric_edge=airy_tail(0),width_10_90=points["0.1"]-points["0.9"],
                outermost_crossings=points)


def field(x,y,t):
    a, b, gamma, k = .05,.05,1.25,.75
    cs=np.exp(-1j*gamma*t)
    u=-np.cos(k*x)/gamma+a*np.sin(k*x)+1j*b*np.sin(k*y)
    psi=np.exp(-1j*t)+cs*u
    tx=-1j*np.exp(-1j*t)-1j*gamma*cs*u
    dx=cs*k*(np.sin(k*x)/gamma+a*np.cos(k*x))
    dy=cs*(1j*b*k*np.cos(k*y))
    return psi,tx,dx,dy


def frame():
    axis=np.linspace(0,2*np.pi/.75,201)
    x,y=np.meshgrid(axis,axis)
    psi,tx,dx,dy=field(x,y,-2*np.pi)
    j0=-np.imag(np.conj(psi)*tx)
    jx,jy=[np.imag(np.conj(psi)*der) for der in (dx,dy)]
    margin=j0-np.hypot(jx,jy)
    assert margin.min()>.2 and j0.min()>.887
    fin,tx,dx,dy=field(0,0,0)
    gram=np.array([[d.real for d in (tx,dx,dy)],[d.imag for d in (tx,dx,dy)]])
    eta=np.diag([-1.,1.,1.])
    g=gram@eta@gram.T
    assert np.linalg.eigvalsh(g).min()>0 and abs(tx)<1e-15
    assert abs(fin-.2)<1e-15
    # The boost fixes each scalar gradient covector and their stress tensor.
    boost=np.array([[1.25,0,0,.75],[0,1,0,0],[0,0,1,0],[.75,0,0,1.25]])
    grads=np.c_[gram,np.zeros(2)]
    assert np.allclose(grads@boost,grads)
    return dict(initial_grid_minimum_current_margin=float(margin.min()),
                global_amplitude_lower_bound=1-np.sqrt(.8**2+.05**2+.05**2),
                gradient_gram=g.tolist(),final_amplitude=float(abs(fin)),
                final_four_current=[-float(np.imag(np.conj(fin)*tx)),0.,float(np.imag(np.conj(fin)*dy)),0.])


if __name__=="__main__":
    (HERE/"edges.json").write_text(json.dumps(dict(airy=ridge(),frame=frame()),indent=2)+"\n")
