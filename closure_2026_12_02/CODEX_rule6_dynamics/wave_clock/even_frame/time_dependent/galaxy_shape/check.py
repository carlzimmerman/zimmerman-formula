"""One-frequency two-annulus comparison. Run with python3 -B check.py."""
import contextlib
from hashlib import sha256
import importlib.util
import io
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ST = load("standing_curve", HERE.parents[1] / "standing_wave/check.py")
MX = load("mixed_rotation", HERE.parents[3] / "mixed_rotation/check.py")
C, CLOW, B0, B1 = ST.C, ST.CLOW, ST.BMIN, ST.BMAX
M = ST.MASS * ST.KG  # inverse physical kpc


def clocks(foot):
    fit, kr = [json.loads(p.read_text()) for p in (ST.FIT, ST.KR)]
    oc = fit[foot]["best_B2"]["oc"]
    mu, lam = (kr["footings"][foot]["D0"][s] for s in ("mu", "lam"))
    x = 3*(100/C)**2*oc / (2*mu**2)
    return 1+x/math.hypot(1, math.sqrt(lam)*x), 1+1/math.sqrt(lam), oc


def comparison(inner, outer, works, q0, qs, flank_distance):
    a, b = inner
    c, d = outer
    wab, wbc, wcd = works
    delta = wbc/C**2 - math.log1p((qs-q0)/q0)
    out = dict(gap_work_km2_s2=wbc, excess_gap_km2_s2=delta*C**2)
    if delta <= 0:
        return out
    pos = CLOW*qs**2*math.expm1(delta)
    neg = CLOW*q0**2*(-math.expm1(-delta))
    wave_number = M*math.sqrt(pos)*B0*math.exp(-wab/C**2)*(a/b)**2
    exponent = M*math.sqrt(neg)*B0*math.exp(-wcd/C**2)*(c/d)**2*flank_distance
    return out | dict(max_high_width_pc=1000*math.pi/wave_number,
                      inner_phase_over_pi=wave_number*(b-a)/math.pi,
                      outer_cosh_argument=exponent)


def curve_check(curve, q0, qs):
    intervals = [(8,10), (10,16), (16,20)]
    values = []
    for a,b in intervals:
        r, v = curve["r"], np.asarray(curve["v"])
        w, weights = ST.work(r, v, a, b)
        if "sd" in curve:
            gradient = 2*weights*v
            sd = math.hypot(np.linalg.norm(gradient*curve["sd"]), gradient@(v*curve["norm"]))
            values.append((w,w-2*sd,w+2*sd))
        else:
            values.append((w, ST.work(r,curve["low"],a,b)[0],ST.work(r,curve["high"],a,b)[0]))
    def check(i,j):
        return comparison((8,10),(16,20),[values[0][i],values[1][j],values[2][i]],q0,qs,1.2)
    return dict(central=check(0,0), weaker=check(2,1), stronger=check(1,2))


def native(row, halo, rec, foot, q0, qs, oc):
    R, rm, mb = [row[s] for s in ("R3_kpc", "rM_kpc", "M_solar")]
    F = rec["F"]
    G, h, a0 = F["G"]*1000,F["h"],F["A0MPC"][foot]/1000
    rs, rt = [halo[s]*1000/h for s in ("rs","rta")]
    diffuse = (F["FB"]*halo["Mta"]/h-mb)/MX.nfw(rt/rs)
    assert diffuse>=0 and math.isclose(rm**2,G*mb/a0,rel_tol=2e-13)
    def cold(r):
        return mb*(math.hypot(.5,r/rm)-.5)
    def vc2(r):
        cmass = rec["Bar"](halo,foot,r*h/1000)+F["phantom"](mb*h,r*h/1000,F["a0c"](foot))
        return G*cmass/(r*h)
    def work(l,u):
        def compact_primitive(r):
            x=r/rm
            return math.asinh(2*x)-(.5+math.hypot(.5,x))/x
        wc=a0*rm*(compact_primitive(u)-compact_primitive(l))
        wd=G*diffuse*(math.log1p(l/rs)/l-math.log1p(u/rs)/u)
        check=quad(lambda r: vc2(r)/r,l,u)[0]
        assert math.isclose(wc+wd,check,rel_tol=3e-12)
        return wc+wd
    a,b,c,d=(k*R for k in (.35,.55,.75,.95))
    w=(work(a,b),work(b,c),work(c,d))
    out=dict(logMb=row["logMb"],R3_kpc=R)|comparison((a,b),(c,d),w,q0,qs,.06*R)
    if "max_high_width_pc" not in out:
        return out
    def vol(i,j):
        return 4*math.pi/3*R**3*(j**3-i**3)
    rho=3*.1**2*oc/(8*math.pi*G)
    mid=cold(.87*R)-cold(.83*R)
    tot=cold(R)
    assert math.isclose(tot/mb,row["edge_cold_Mb"],rel_tol=4e-13)
    vflank=min(vol(.75,.77),vol(.93,.95))
    ratio=math.exp(-w[2]/C**2)
    pref=mid/tot*B0/B1*vflank/vol(.83,.87)*(.95/1.05)*ratio
    # In the low-frequency case Q < q0 throughout the central outer shell.
    yfloor=mid/(B1*vol(.83,.87)*rho*1.05)
    crit=math.acosh(1/math.sqrt(pref))
    high_mass=ST.MASS/out["inner_phase_over_pi"]
    low_mass=ST.MASS*crit/out["outer_cosh_argument"]
    inner_rho_floor=mb/(4*math.pi*B1*rm**2*b*math.hypot(.5,b/rm))
    return out | dict(outer_seed_Y_over_Ycos=yfloor,
                      log10_flank_over_total_floor=(math.log(pref)+2*(out["outer_cosh_argument"]-math.log(2)))/math.log(10),
                      min_Q_at_a_to_hide_pointwise_inner_target=q0*inner_rho_floor/(1.05*rho),
                      necessary_mass_eV=max(high_mass,low_mass))


def go():
    result = {}
    rows = json.loads(ST.TFD.read_text())["static"]
    with contextlib.redirect_stdout(io.StringIO()):
        MX.xj.install()
        rec=MX.xj.X.rec()
        rec["set_z"](0)
    for foot in ("canonical","alt"):
        q0,qs,oc=clocks(foot)
        by_mass={round(r["logMb"],9):r for r in rows[f"{foot}_z0"]["uncapped_cells"]}
        cells=[]
        for halo in rec["L"]["HB"]:
            if rec["F"]["v_vir"](halo)>MX.xj.X.vstar(foot,0) or rec["regime"](halo,foot)!="galaxy":
                continue
            key=round(math.log10(rec["Mb_fold"](halo,foot)/rec["F"]["h"]),9)
            if key in by_mass:
                cells.append(native(by_mass[key],halo,rec,foot,q0,qs,oc))
        assert len(cells)==len(by_mass)
        passed=[r for r in cells if r.get("inner_phase_over_pi",0)>1 and
                r["outer_seed_Y_over_Ycos"]>1 and r["log10_flank_over_total_floor"]>0]
        assert len(passed)>0
        result[foot]=dict(qcos=q0, qs=qs, headroom_km2_s2=C**2*math.log1p((qs-q0)/q0),
                          present_day_cells=len(cells), positive_gap=sum(bool(r["excess_gap_km2_s2"]>0) for r in cells),
                          both_comparisons=len(passed),
                          lowest_passing_logMb=min(r["logMb"] for r in passed),
                          min_Q_to_hide_exact_profile=min(r["min_Q_at_a_to_hide_pointwise_inner_target"] for r in passed),
                          near_10=min(cells,key=lambda r:abs(r["logMb"]-10)),
                          near_10_45=min(cells,key=lambda r:abs(r["logMb"]-10.45)),
                          curves={name:curve_check(curve,q0,qs) for name,curve in ST.curves().items()},
                          cells=cells)
    # Constants signs and threshold direction. An exact zero-gap gives no lower comparison.
    q=1.
    no_work=comparison((1.,2.),(3.,4.),(1.,0.,1.),q,q,.3)
    assert "max_high_width_pc" not in no_work
    # Coarse data alone cannot imply a pointwise amplitude floor, even for a positive,
    # smooth profile whose mean is arbitrarily high. One period of 1001+1000.5 cos.
    avg=quad(lambda z:1001+1000.5*math.cos(z),0,2*math.pi)[0]/(2*math.pi)
    assert math.isclose(avg,1001) and 1001-1000.5<1
    inputs=[ST.TFD, ST.KR, ST.FIT, ST.DR4, *ST.TABLES.values(), Path(ST.__file__),
            Path(MX.__file__), Path(MX.xj.__file__),Path(__file__)]
    # For s=0 an arbitrarily steep smooth local q rise can violate the
    # excursion lemma's density monotonicity. The amplitude sector must be stated.
    mixed_derivative = 1-2*.049*40
    assert mixed_derivative<0 and 1-.05-.1*math.sqrt(2)*6>0
    for slope in (-3.,0.,3.):
        k,z=2.,.7
        side=1 if slope>=0 else -1
        exact=math.cosh(k*z)+side*slope*math.sinh(k*z)/k
        assert exact>=math.cosh(k*z)
    return dict(mass_eV=ST.MASS,m_per_kpc=M,B_bounds=[B0,B1],
                inputs_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in inputs},
                controls=dict(zero_gap_gives_no_constraint=True,coarse_mean=avg,coarse_trough=.5, unrestricted_mixed_derivative_example=mixed_derivative),
                results=result)


if __name__=="__main__":
    print(json.dumps(go(),indent=2,allow_nan=False))
