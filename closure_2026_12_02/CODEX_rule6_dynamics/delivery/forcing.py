"""Compare the continuous early baryon assembly's initial acceleration with gravity."""
import inspect
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

import compensated as model


def main():
    cos,mb,stock,xs,bary=model.prepare(256,True)
    layout=inspect.getclosurevars(bary).nonlocals
    x=layout["radii"]
    aa=np.linspace(model.AI,1.,len(x))
    a=.5*(aa[1:]+aa[:-1])
    h=np.array([cos.H_of_a(s) for s in a])
    v=np.diff(x,axis=0)/np.diff(aa)[:,None]*(a*a*h)[:,None]
    finish=1/5.4
    ai=model.AI
    # The target comoving shape is fixed before z=4.4. Recover it independently
    # from two early map rows, prior to differentiation of the underlying cubic.
    def target(j):
        s=(aa[j]-ai)/(finish-ai)
        w=s*s*(3-2*s)
        return x[0]+(x[j]-x[0])/w
    assert np.max(np.abs(target(1)-target(2)))<1e-8
    needed=ai**3*cos.H_of_a(ai)**2*6/(finish-ai)**2*(target(1)-x[0])
    mask=a<finish
    k=np.flatnonzero(mask)[np.argmin(np.min(v[mask],axis=1))]
    rows=[]
    for fraction in (.1,.5,.9):
        i=int(fraction*(x.shape[1]-1))
        com=x[0,i]
        r=ai*com
        bg=4*pi*cos.nbar0*com**3/3
        def rank_gap(q):
            return (3*q*mb/(4*pi*cos.nbar0))**(1/3)*(1-model.contrast(q,"point_tail")/3)-com
        q=brentq(rank_gap,1e-6,200.)
        grav=-model.L.G*(mb*(1-(com/xs)**3)+q*mb-bg)/r**2
        rows.append(dict(gas_quantile=layout["frac"][i],r_initial_kpc=r,
                         required_peculiar_accel_kms2_per_kpc=needed[i],
                         gravitational_peculiar_accel_kms2_per_kpc=grav,ratio=needed[i]/grav))
    return dict(initial_comoving_stock_radius_kpc=xs,stock_over_Mb=stock,
                peak_early_inward_gas_peculiar_speed_km_s=-np.min(v[k]),z_of_peak=1/a[k]-1,initial=rows)


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
