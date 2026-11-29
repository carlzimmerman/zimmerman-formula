"""Reduced post-arrival energy ledger; run python3 -B retention.py output.json."""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from check import ARRIVAL, G, HERE
DUST=HERE/'run_001/result.json'
BUDGET=HERE.parents[1]/'rule6/diffuse_budget.json'


def solve(row, target, budget, cosmo, a0, ramp):
    # x=r/R3, specific energy in GQ/R3. h is the repulsive potential, zero at infinity.
    q=row["target_Q_Msun"]; R=row["target_R3_kpc"]; X=row["X_kpc"]
    b0=cosmo["fb"]/(1-cosmo["fb"]); cap=target["turnaround_baryon_cap_Msun"]/q
    assert cap>=b0
    T=budget["Rta_kpc"]/R; w=math.sqrt(G*q/a0)/R
    h=lambda x: math.atanh(w/x)/w
    V=lambda x,b: -(1+b)/x+h(x)
    gf=lambda x,b:(1+b)/x**2-1/(x*x-w*w)
    sc=cosmo["H0_km_s_Mpc"]/1000; om=cosmo["Omega_m"];ol=cosmo["Omega_Lambda"]
    turn=row["dust_control"]["turnaround_radius_over_X"]; goal=R/X
    kappa=om/turn+ol*turn**2
    K=.5*(sc*X)**2*(om/goal+ol*goal**2-kappa)/(G*q/R)
    xs=1-ramp
    assert w<xs
    if ramp:
        # Smoothstep regulator on first descent only. After x reaches xs it stays on.
        growth=lambda x:((1-x)/ramp)**2*(3-2*(1-x)/ramp)
        gain=quad(lambda t:6*t*(1-t)*h(1-ramp*t),0,1,epsabs=1e-13)[0]
        kinetic=K+quad(lambda x:(1+b0)/x**2-growth(x)/(x*x-w*w),xs,1,epsabs=1e-13)[0]
        # Lower bound on speed to every intermediate radius with attraction omitted and full recoil.
        kin_lower=K-(h(xs)-h(1))
        assert kin_lower>0
    else:
        gain=h(1);kinetic=K;kin_lower=K
    E=kinetic+V(xs,b0)
    assert abs(E-(K-(1+b0)+gain))<5e-12
    def inner_turn(b):
        e=kinetic+V(xs,b)
        return brentq(lambda x:V(x,b)-e,w*(1+1e-13),xs,xtol=1e-14)
    try:
        lower=inner_turn(cap); actual=inner_turn(b0)
    except ValueError:
        # A logarithmic wall can sit closer than float resolution; at w the
        # repulsive potential diverges. Use z=atanh(w/x), solve in z, and map back.
        def stable(b):
            en=kinetic+V(xs,b)
            fun=lambda z:(z-(1+b)*math.tanh(z))/w-en
            z=brentq(fun,math.atanh(w/xs),1000.,xtol=1e-13)
            return w/math.tanh(z)
        lower=stable(cap); actual=stable(b0)
    assert lower<=actual+2e-12 and w<=lower<xs and gf(xs,cap)==gf(xs,cap)
    # Relative potential vs a finite aperture Y makes the work gauge independent.
    def aperture(Y):
        initial=E-V(Y,b0)
        max_drop=(cap-b0)*(1/lower-1/Y)
        achieved=(cap-b0)*(1/actual-1/Y)
        floor=initial-max_drop
        witness=initial-achieved
        scale=max(1.,abs(initial),max_drop)
        eps=1e-9*scale
        if floor>eps:
            cert="necessarily recrosses"
        elif witness < -eps:
            cert="pericentre assembly confines"
        else:
            cert="bounds bracket threshold"
        return dict(initial_excess=initial,maximum_removal=max_drop,pericentre_removal=achieved,
                    lower_bound_excess=floor,constructed_excess=witness,status=cert)
    # Independently integrate the exact radial force instead of using the potential.
    val=quad(lambda x:gf(x,b0),xs,T,epsabs=1e-12)[0]
    assert abs(val-(V(T,b0)-V(xs,b0)))<3e-10
    return dict(log10_compact_Msun=row["log10_compact_Msun"],R_kpc=R,T_over_R=T,
                initial_baryon_over_Q=b0,baryon_cap_over_Q=cap,wall_over_R=w,
                initial_kinetic=K,recoil_energy_gain=gain,lower_kinetic_during_turn_on=kin_lower,
                first_pericentre_over_R=actual,deepest_allowed_over_R=lower,
                at_R3=aperture(1.),at_T=aperture(T))


def main():
    prim=json.loads(DUST.read_text())["footings"]; target=json.loads(ARRIVAL.read_text())["footings"]
    budget=json.loads(BUDGET.read_text())["groups"]
    out=dict(scope="Post-arrival isolated conserved-rank force, baryon cap, no exchange at crossing; sudden / finite monotone prescribed force turn-on. No predicted stiffness history.",results={})
    for name,info in prim.items():
        b=next(x["rows"] for x in budget if x["z"]==0 and x["footing"]==name)
        tt=next(x["rows"] for x in target[name]["cells"] if x["target"]=="all_baryon_minimum_relocation")
        out["results"][name]={}
        a0={"canonical":9.3603e-11,"alt":1.1312e-10}[name]*3.0857e19/1e6
        for ramp in (0.,.1):
            rows=[]
            for row,t,bar in zip(info["cells"],tt,b):
                assert bar['R3_kpc']==t['R3_kpc']==row['target_R3_kpc']
                rows.append(solve(row,t,bar,info["cosmology"],a0,ramp))
            assert len(rows)==len(info['cells'])==len(b)==len(tt)
            from collections import Counter
            out["results"][name][str(ramp)]=dict(counts={k:dict(Counter(x[k]["status"] for x in rows)) for k in ("at_R3","at_T")},
                without_further_assembly={k:sum(x[k]["initial_excess"]<0 for x in rows) for k in ("at_R3","at_T")},
                recoil_gain_over_initial_KE=[c(x["recoil_energy_gain"]/x["initial_kinetic"] for x in rows) for c in (min,max)],
                minimum_signed_margin=min(min(abs(x[k]["lower_bound_excess"]),abs(x[k]["constructed_excess"])) for x in rows for k in ("at_R3","at_T")),rows=rows)
    return out

if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
