"""Bound negative enclosed-excess forces for paths with a bounded comoving excursion."""
import json
from math import pi
from pathlib import Path
import sys

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from arrival import AI, HERE, KD, L, contrast


def gap(cos,a0,mb,q,cap,limit,method="DOP853"):
    X = (3*q*mb/(4*pi*cos.nbar0))**(1/3)
    d = contrast(q,"point_tail")/3
    beta = (4*pi/3)*L.G*cos.nbar0*limit
    assert beta/(AI**2*a0)<1
    if method == "DOP853":
        initial = [1-d,-AI**2*cos.H_of_a(AI)*d*(1-d)]
        def rhs(a,state):
            u,p = state
            h = cos.H_of_a(a)
            b = beta/a**2
            neg = b*b/(a0-b)
            return [p/(a**3*h),-L.G*mb/(a*a*X**3*h*u*u)-neg/(X*h)]
        def stop(a,state):
            return X*state[0]-cap/2
        scale = X
    else:
        r0 = AI*X*(1-d)
        initial = [r0,cos.H_of_a(AI)*r0*(1-d)]
        def rhs(a,state):
            r,v = state
            h = cos.H_of_a(a)
            b = beta/a**2
            grav = cos.H0**2*(cos.OL-.5*cos.Om/a**3)*r-L.G*mb/r**2
            # Independent evaluation U(-b)-(-b).
            force = grav+b-a0*b/(a0-b)
            return [v/(a*h),force/(a*h)]
        def stop(a,state):
            return state[0]/a-cap/2
        scale = 1.
    stop.terminal = True
    stop.direction = -1
    if stop(AI,initial)<=0: return -cap/2
    out=solve_ivp(rhs,(AI,1.),initial,rtol=2e-10,atol=2e-13,events=stop,method=method)
    assert out.success
    return -cap/2 if out.t_events[0].size else scale*out.y[0,-1]-cap


def main():
    rows=[]
    settings=json.loads(KD.read_text())["footings"]
    for previous in json.loads((HERE/"run/result.json").read_text()):
        foot=previous["footing"]
        s=settings[foot]["setting"]
        cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
        a0=L.a0_of(foot)
        mb=10**previous["log10_Mb"]
        demand=previous["exact_target_Msun"]/mb
        cap=previous["comoving_aperture_upper_kpc"]
        xm=(3*mb/(4*pi*cos.nbar0))**(1/3)
        stock=previous["native_turnaround_baryons_over_Mb"]*0.1200/0.02237
        xstock=xm*stock**(1/3)
        singular=a0*AI**2/((4*pi/3)*L.G*cos.nbar0)
        result=dict(footing=foot,log10_Mb=previous["log10_Mb"],stock_comoving_kpc=xstock,
                    original_grid_comoving_kpc=15*xm)
        disagreement=0.
        for name,radius in (("nonnegative_control",0.),("stock_radius",xstock),("whole_grid",15*xm)):
            by_method=[]
            for method in ("DOP853","RK45"):
                def test(q): return gap(cos,a0,mb,q,cap,radius,method)
                by_method.append(brentq(test,.01,1500.,xtol=1e-10)/demand)
            disagreement=max(disagreement,abs(by_method[0]/by_method[1]-1))
            result[name+"_upper_fraction"]=by_method[0]
        critical=[]
        for method in ("DOP853","RK45"):
            def test(radius): return gap(cos,a0,mb,demand,cap,radius,method)
            critical.append(brentq(test,0.,0.95*singular,xtol=1e-7))
        disagreement=max(disagreement,abs(critical[0]/critical[1]-1))
        assert disagreement<2e-7
        assert abs(result["nonnegative_control_upper_fraction"]-previous["rows"][1]["upper_bound_fraction"])<1e-8
        result.update(critical_comoving_kpc=critical[0],critical_radius_over_stock_radius=critical[0]/xstock,
                      critical_radius_over_full_grid=critical[0]/(15*xm),
                      max_two_ode_relative_disagreement=disagreement)
        rows.append(result)
    return rows


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
