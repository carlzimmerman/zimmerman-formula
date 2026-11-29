"""Cross-check the native mass-time calculation using independent time-domain orbits."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from check import CLA, GYR, evaluate, intervals, xj


def direct_orbits(acceleration,radii,radial_speeds,angular2,edge,bound,peri,period,actual,exterior):
    rows = []
    # Sample interior/exterior, bound/unbound, in/out. Skip nearly radial orbits
    # here to keep the ODE affordable. The production quadrature includes all.
    for b, outside, toward in ((True,False,True),(True,False,False),(True,True,True),
                               (True,True,False),(False,False,True),(False,False,False),
                               (False,True,True),(False,True,False)):
        ix = np.flatnonzero((bound==b)&(exterior==outside)&((radial_speeds<0)==toward)&(peri>0.12*edge))
        if not len(ix):
            continue
        # Prefer appreciable interior residence when present in this stratum.
        idx = ix[np.argsort(actual[ix])[int(0.8*len(ix))]]
        j2 = angular2[idx]
        def rhs(t,y):
            r,v = y
            return (v/GYR,(acceleration(r)+j2/r**3)/GYR)
        def event(t,y):
            return y[0]-edge
        sol = solve_ivp(rhs,(0.,8.),(radii[idx],radial_speeds[idx]),method="DOP853",
                        rtol=5e-10,atol=2e-10,events=event,max_step=min(0.04,period[idx]/48))
        events = sol.t_events[0]
        assert sol.success and sol.t[-1] == 8.
        spans = np.diff(np.r_[0.,events,8.])
        integral = spans[(0 if radii[idx]<=edge else 1)::2].sum()/8
        difference = abs(integral-actual[idx])
        assert difference < 3e-6
        rows.append(dict(bound=b,initially_exterior=outside,inward=toward,
                         crossings=len(events),ode=float(integral),quadrature=float(actual[idx]),
                         abs_difference=float(difference)))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("coarse",type=Path)
    parser.add_argument("fine",type=Path)
    args = parser.parse_args()
    a,b = [json.loads(p.read_bytes()) for p in (args.coarse,args.fine)]
    assert a['sources']==b['sources'] and (a['order'],b['order'])==(40,64)
    def numbers(obj):
        if isinstance(obj,list):
            for v in obj:
                yield from numbers(v)
        elif isinstance(obj,dict):
            for v in obj.values():
                yield from numbers(v)
        elif isinstance(obj,float):
            yield obj
    deviations=[]
    for x,y in zip(a["cells"],b["cells"]):
        assert [x[k] for k in ("group","seed","z","footing")]==[y[k] for k in ("group","seed","z","footing")]
        for i,j in zip(x["apertures"],y["apertures"]):
            for key in ("mixed","Gyr"):
                deviations.extend(abs(m-n) for m,n in zip(numbers(i[key]),numbers(j[key])))
    assert len(a["cells"])==len(b["cells"])==28 and max(deviations)<2e-6
    path=CLA/"runs"/next(iter(a['sources']))
    rho=json.loads((CLA/"cla2_setup.json").read_bytes())['rho_ta']['0.3']
    rec=xj.X.rec()
    xj.install()
    rec['set_z'](.3)
    x,w=np.polynomial.legendre.leggauss(40)
    orbit_checks=[]
    def audit(*args):
        orbit_checks.extend(direct_orbits(*args))
    with np.load(path,allow_pickle=True) as source:
        evaluate(rec,source["snaps"].item()["z0.3"],source["meta"].item()["mass"],
                 .3,"canonical",rho,((x+1)*np.pi/4,w*np.pi/4),audit)
    assert len(orbit_checks)>=6 and sum(row['crossings'] for row in orbit_checks)>0
    # Independently enumerate explicit visit intervals over full and partial periods.
    rng=np.random.default_rng(55401)
    bound=rng.random(240)>0.25
    period=np.where(bound,rng.uniform(.15,12.,240),np.inf)
    dwell=rng.uniform(.001,1.,240)*np.minimum(period,5.)
    start=rng.uniform(-20,20,240)
    actual,upper=intervals(start,period,dwell,bound,8.)
    def overlapping(s,p,d,bo):
        centres=np.arange(-230,231)*p if bo else np.array([0.])
        return np.maximum(0,np.minimum(s+8,centres+d/2)-np.maximum(s,centres-d/2)).sum()/8
    for s,p,d,bo,aa,uu in zip(start,period,dwell,bound,actual,upper):
        # Starting at entry realizes the stated upper bound when phase is unrestricted.
        np.testing.assert_allclose([aa,uu],[overlapping(s,p,d,bo),overlapping(-d/2,p,d,bo)],atol=5e-13)
    print(json.dumps(dict(max_40_to_64_absolute_mass_ratio_difference=max(deviations),
          aggregate_entries_checked=len(deviations),random_interval_controls=len(bound),
          source=path.name,z=.3,footing="canonical",ODE_orbits=orbit_checks),indent=2))


if __name__=="__main__":
    main()
