"""Manufacture smooth full-gradient and nonlinear-cap fields to verify the radial constraint."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid

import evolve as ev


def check(n,Rp,cap_fraction):
    model=ev.Flow(198.25,n)
    mu=model.mu
    a=ev.AI
    r=np.linspace(0,Rp,n+1)
    grid=np.linspace(0,Rp,32769)
    freq=np.pi/Rp
    amp=(ev.L.K*model.b*Rp if cap_fraction is None else cap_fraction*model.a0)
    def funcs(r):
        y=amp*np.sin(freq*r)
        ratio=amp*freq*np.sinc(freq*r/np.pi)
        Pi=(amp*freq*np.cos(freq*r)+2*ratio)/ev.L.K
        U=y/(1-abs(y)/model.a0)
        f,fp=ev.blend(Pi,model.b)
        return y,Pi,U,f,fp
    y,Pi,U,f,_=funcs(grid)
    bg=model.cos.nbar0/a**3
    floor=max(bg,2*np.max(abs(Pi)))*ev.L.K/mu**2
    primitive=cumulative_trapezoid(U,grid,initial=0.)
    h=floor+primitive[-1]-primitive+model.gamma*f
    # Integrate only the dust perturbation; the constant term is integrated
    # analytically and the flux is the exact other contribution to the mass.
    perturb_mass=4*np.pi*mu**2/ev.L.K*cumulative_trapezoid((h-floor)*grid**2,grid,initial=0.)
    yp,pip,up,_,fp=funcs(r)
    exact_q=r*r*yp/ev.L.G
    enclosed=(4*np.pi/3)*(mu**2/ev.L.K)*floor*r**3+np.interp(r,grid,perturb_mass)+exact_q
    model.X=np.cbrt(3*enclosed/(4*np.pi*model.cos.nbar0))
    model.M=enclosed
    model.m=np.diff(enclosed)
    assert np.all(model.m>0)
    force,_,_=model.field(a,r/a)
    j=slice(1,-1)
    g=ev.L.G*(enclosed[j]-(4*np.pi/3)*bg*r[j]**3)/r[j]**2
    numerical=force+g
    rr=r[j]
    dpi=amp/ev.L.K*(-freq**2*np.sin(freq*rr)+2*(freq*np.cos(freq*rr)/rr-np.sin(freq*rr)/rr**2))
    grad=model.gamma*fp[j]*dpi
    exact=up[j]-grad
    frac=lambda u,v:float(np.max(abs(u))/np.max(abs(v)))
    return dict(cells=n,physical_radius_kpc=Rp,prescribed_peak_y_over_a0=amp/model.a0,
                subdivision_flux_error=frac(model.q-exact_q,exact_q),
                force_error=frac(numerical-exact,exact),
                omitted_stiffness_relative_error=frac(grad,exact),
                linearized_constitutive_relative_error=frac(up[j]-yp[j],exact))


if __name__=="__main__":
    rows=[check(n,r,s) for r,s in ((.10,None),(20.,.4)) for n in (128,256,512)]
    for i in (0,3):
        assert rows[i+2]["force_error"]<rows[i]["force_error"]
        assert rows[i+2]["subdivision_flux_error"]<rows[i]["subdivision_flux_error"]
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
