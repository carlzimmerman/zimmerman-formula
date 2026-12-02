"""Optimistic bounds from the native spherical fully polarized force. Run from repo root."""
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CSD = ROOT / "closure_2026_11_14"
SHELLS = CSD / "XJ1_exact_junction_zero_velocity_surface/shells"
MATCHED = ROOT / "reviews/claude_closure_review_2026_11_29/streams/trajectories/matched_run/result.json"
KD = ROOT / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"
sys.path.insert(0, str(ROOT / "fable52_push/COL1_clock_collapse"))
import col1_lib as L


AI = 1 / 11


def comoving_envelope(record):
    data = np.array(record["series"])
    z = np.maximum(data[:, 1], 0.)[::-1]
    r = data[::-1, record["series_cols"].index("R_3_kpc")]
    assert z[0] == 0 and r[-1] == 0 and np.all(np.diff(z) > 0)
    probes = list(z)
    for left, right, r1, r2 in zip(z[:-1], z[1:], r[:-1], r[1:]):
        slope = (r2-r1)/(right-left)
        if slope:
            vertex = (left-1-r1/slope)/2
            if left < vertex < right:
                probes.append(vertex)
    probes = np.array(probes)
    com = (1+probes)*np.interp(probes,z,r)
    best = int(np.argmax(com))
    dense = np.linspace(0,10,100001)
    assert np.max((1+dense)*np.interp(dense,z,r)) <= com[best]*(1+1e-12)
    return float(com[best]), float(probes[best]), float(r[0])


def contrast(q, seed):
    if seed == "homogeneous":
        return 0.
    if seed == "point_tail":
        return min(11.3/q, 0.3)
    return 0.3


def shoot(cos, mb, q, b, seed, cap, physical=False):
    # q is homogeneous initial enclosed rank in units of Mb; b is point mass / Mb.
    X = (3*q*mb/(4*pi*cos.nbar0))**(1/3)
    d = contrast(q,seed)/3
    H = cos.H_of_a
    if physical:
        r0 = AI*X*(1-d)
        initial = [r0,H(AI)*r0*(1-d)]
        def rhs(a,state):
            r,v = state
            bg = cos.H0**2*(cos.OL-.5*cos.Om/a**3)
            return [v/(a*H(a)),(bg*r-L.G*b*mb/r**2)/(a*H(a))]
        def stop(a,state):
            return state[0]/a-cap/2
        method = "RK45"
    else:
        initial = [1-d, -d*(1-d)*AI**2*H(AI)]
        def rhs(a,state):
            u,p = state
            return [p/(a**3*H(a)), -L.G*b*mb/(X**3*a*a*H(a)*u*u)]
        def stop(a,state):
            return state[0]*X-cap/2
        method = "DOP853"
    if stop(AI,initial)<=0:
        return -cap/2
    stop.terminal = True
    stop.direction = -1
    out = solve_ivp(rhs,(AI,1.),initial,method=method,rtol=2e-10,atol=2e-13,events=stop)
    assert out.success
    if out.t_events[0].size:
        return -cap/2
    return out.y[0,-1]*(1 if physical else X)-cap


def calculate(cos, mb, demand, cap, full_b, seed):
    def rank(b, physical=False):
        return brentq(lambda q:shoot(cos,mb,q,b,seed,cap,physical), 0.01,1000.,xtol=1e-10)
    def required(physical=False):
        return brentq(lambda b:shoot(cos,mb,demand/mb,b,seed,cap,physical), 0.,100.,xtol=1e-10)
    rb = rank(1.)
    rf = rank(full_b)
    bm = required()
    check = max(abs(rank(1.,True)/rb-1),abs(rank(full_b,True)/rf-1),abs(required(True)/bm-1))
    assert check<2e-7
    q = demand/mb
    X = (3*q*mb/(4*pi*cos.nbar0))**(1/3)
    d = contrast(q,seed)/3
    drift = quad(lambda a:1/(a**3*cos.H_of_a(a)),AI,1.)[0]
    xball = X*(1-d)*(1-d*AI**2*cos.H_of_a(AI)*drift)
    assert abs((shoot(cos,mb,q,0.,seed,cap)+cap)/xball-1)<1e-8
    return dict(initialization=seed,upper_bound_arrivable_Msun=rb*mb,
                upper_bound_fraction=rb*mb/demand,upper_bound_fraction_all_baryons_concentrated=rf*mb/demand,
                required_point_mass_over_Mb=bm,required_point_mass_over_all_native_baryons=bm/full_b,
                two_integrator_relative_disagreement=check)


def main():
    matched=json.loads(MATCHED.read_text())
    settings=json.loads(KD.read_text())["footings"]
    results=[]
    for foot in ("canonical","alt"):
        s = settings[foot]["setting"]
        cos = L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
        for lm in (10.,10.45):
            mb = 10**lm
            src = SHELLS / f"xj1_shells_{foot}_M{lm:g}.json"
            cap,zcap,r0 = comoving_envelope(json.loads(src.read_text()))
            native = matched[f"{foot}_M{lm:g}"]["z0"]
            demand = native["q"]/native["ratio_compact"]
            assert native["slow"] and native["linear_share"] == 0 and abs(native["R_kpc"]/r0-1)<1e-12
            # The matched native layout uses CFG556's distinct background baryon ratio.
            full_b = (0.02237 / 0.1200)*demand/native["share"]/mb
            am = L.a0_of(foot)*r0*r0/L.G
            pointlaw = 2*am/(1+sqrt(1+4*am/mb))
            assert abs(pointlaw/demand-1)<3e-5
            rows = [calculate(cos,mb,demand,cap,full_b,seed)
                    for seed in ("homogeneous","point_tail","max_everywhere")]
            assert all(rows[i]["upper_bound_fraction"] <= rows[i+1]["upper_bound_fraction"]+1e-10
                       for i in (0,1))
            results.append(dict(footing=foot,log10_Mb=lm,exact_target_Msun=demand,
                                z0_R3_kpc=r0,comoving_aperture_upper_kpc=cap,z_at_aperture_max=zcap,
                                native_turnaround_baryons_over_Mb=full_b,
                                direct_compact_law_over_target=pointlaw/demand,rows=rows))
    return results


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
