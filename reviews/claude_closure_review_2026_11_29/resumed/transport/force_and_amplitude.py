"""Actual polarized recoil in a specified point source and a PM-normalized RMS comparison.

Run python3 -B force_and_amplitude.py OUTPUT.json after running check.py.
"""
import ast
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp

from check import ROOT, HERE, ARRIVAL, G, ZI

PM = ROOT / "campaign_fresh_gravity/CFG592_cosmic_shear_likelihood/cfg592_native.py"
FIRST = HERE / "run_001/result.json"


def load_pm():
    # Execute only the frozen PM constants, public EH transfer implementation and
    # original normalization; the full survey module reads data at import.
    code = ast.parse(PM.read_text())
    nodes = [item for item in code.body if 31 <= item.lineno <= 43]
    ctx = dict(np=np, math=math)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(PM), 'exec'), ctx)
    assert (ctx["h"], ctx["SIG8"], ctx["NS"]) == (.6736, .811, .965)
    return ctx


def spectrum(ctx, kmax):
    k0 = ctx["_KG"]; pk0 = ctx["_PK"]; h = ctx["h"]; n = ctx["NS"]; transfer = ctx["T_eh"]
    norm = pk0[-1] / (k0[-1]**n * transfer(k0[-1]*h)**2)
    k = np.geomspace(k0[0], kmax, 40000)
    weights = k**(n+2) * norm * transfer(k*h)**2 / (2*math.pi**2)
    def sigma(radius_mpc_h):
        x = k*radius_mpc_h
        window = np.ones_like(x); small = x < .005
        window[small] = 1-x[small]**2/10+x[small]**4/280
        window[~small] = 3*(np.sin(x[~small])-x[~small]*np.cos(x[~small]))/x[~small]**3
        return math.sqrt(np.trapz(weights*window**2, k))
    assert abs(sigma(8.)-.811)<2e-6
    return sigma


def polarized(row, foot, c, delta, deriv, strict=False):
    """Pre-crossing comoving first descent to R3/X or first outward turning point."""
    om, ol, fb = c["Omega_m"], c["Omega_Lambda"], c["fb"]
    q, X = row["Q_target_Msun"], row["X_initial_comoving_kpc"]
    goal = row["goal_R3_over_X"]; ratio = row["turnaround_baryon_cap_Msun"]/q
    a0 = {"canonical":9.3603e-11,"alt":1.1312e-10}[foot]*3.0857e19/1e6
    n0 = -math.log1p(ZI); u = (1+delta)**(-1/3); v = -u*deriv/(3*(1+delta))
    def polar_ratio(n, w):
        return G*q/(X*X*a0)*math.exp(-2*n)*(1/(w*w)-w)
    def ode(n,s):
        w, vel = s; matter = om/(om+ol*math.exp(3*n))
        y = polar_ratio(n,w)
        # The events stop the regular solution before the pole. A bounded trial
        # stage lets the solver bracket the event without continuing through it.
        residual = (1/w**2-w)*y/max(1e-8, 1-abs(y))
        return (vel, -(2-1.5*matter)*vel+.5*(1-fb)*matter*(residual-ratio/w**2))
    def arrived(n,s):return s[0]-goal
    def turned(n,s):return s[1]
    def pole(n,s):return .9999-polar_ratio(n,s[0])
    for fn, dr in [(arrived,-1),(turned,1),(pole,-1)]:
        fn.terminal=True;fn.direction=dr
    if polar_ratio(n0,u)>=.9999:
        return dict(status="initial_outside_regular_branch")
    sol=solve_ivp(ode,(n0,0.),[u,v],method="RK45" if strict else "DOP853",
                  rtol=3e-10 if strict else 2e-9,atol=1e-12 if strict else 3e-11,
                  events=(arrived,turned,pole),max_step=.07 if strict else .15)
    assert sol.success, sol.message
    indices=[i for i,e in enumerate(sol.t_events) if len(e)]
    w, v=sol.y[:,-1]
    status=["arrived", "turned", "pole_guard"][indices[0]] if indices else "time_limit"
    return dict(status=status,a_stop=math.exp(sol.t[-1]),u_stop=float(w),
                max_y_over_a0_at_steps=max(polar_ratio(n, r) for n,r in zip(sol.t,sol.y[0])))


def main():
    primary=json.loads(FIRST.read_text())["footings"]; targets=json.loads(ARRIVAL.read_text())["footings"]
    pm=load_pm(); sig100=spectrum(pm,100);sig400=spectrum(pm,400)
    output=dict(scope="Pre-crossing law-on point-excess trajectories at maximum adopted linear seed; separate reference Gaussian top-hat RMS for the dust-limit common-bang initial conditions.",
                spectrum=dict(h=pm["h"],omega_m=pm["Om"],n_s=pm["NS"],sigma8=pm["SIG8"],sigma8_control=sig100(8.)),footings={})
    for name,entry in primary.items():
        c=entry["cosmology"];om=c["Omega_m"]; ol=c["Omega_Lambda"]
        # Dust growing D/a ->1 at early times, with the background used for the orbit.
        e=lambda a:math.sqrt(om/a**3+ol)
        grow=2.5*om*e(1)*quad(lambda a:1/(a*e(a))**3,0,1,epsabs=1e-12)[0]
        rows=next(g["rows"] for g in targets[name]["cells"] if g["target"]=="all_baryon_minimum_relocation")
        params=entry["first_descent"]["common_seed_z49_polarized"]
        d=params["cold_contrast_z10"]; dv=params["cold_logscale_derivative_z10"]
        cells=[]
        for a,b in zip(rows,entry["cells"]):
            assert a["Q_target_Msun"]==b["target_Q_Msun"]
            r=a["X_initial_comoving_kpc"]*.001*pm["h"]
            sig=sig100(r);sig_ext=sig400(r)
            extrap=b["dust_control"]["linear_seed_per_a"]*grow
            main=polarized(a,name,c,d,dv);ind=polarized(a,name,c,d,dv,strict=True)
            assert main["status"]==ind["status"]
            deviation=abs(main.get("u_stop",0.)-ind.get("u_stop",0.))
            assert deviation<2e-7
            cells.append(dict(log10_compact_Msun=a["log10_compact_Msun"],old_excluded=a["unreachable_entire_baryon_cap"],
                              favorable_pass=b["minimum_common_seed_z49_favorable_polarized"] is not None,
                              point_source=main,independent_final_u_difference=deviation,
                              linear_seed_at_z0_dust=extrap,sigma_X_pm=sig,nu_pm=extrap/sig,
                              relative_sigma_tail=abs(sig/sig_ext-1)))
        from collections import Counter
        key=lambda x:[min(v[x] for v in cells),max(v[x] for v in cells)]
        output["footings"][name]=dict(footing_dust_growth_z0_over_early_a=grow,
            actual_first_descent=dict(Counter(v["point_source"]["status"] for v in cells)),
            originally_excluded_but_arrived=sum(v["old_excluded"] and v["point_source"]["status"]=="arrived" for v in cells),
            first_descent_of_favorable_pass=dict(Counter(v["point_source"]["status"] for v in cells if v["favorable_pass"])),
            dust_seed_z0=key("linear_seed_at_z0_dust"),reference_rms=key("sigma_X_pm"),nu_reference=key("nu_pm"),
            upper_tail_relative_change=key("relative_sigma_tail"),max_independent_final_u_difference=key("independent_final_u_difference")[1],cells=cells)
    return output


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
