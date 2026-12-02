"""Boundary tests for one stationary harmonic of the orientation-even action."""
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
TFD = ROOT/"closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"
FIT = ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR = ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json"
DR4 = ROOT/"dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json"
TABLES = {s:ROOT/f"real_research/data/mw_rc_{n}_table1.tsv"
          for s,n in (("Eilers","eilers2019"),("Ou","ou2024"))}
C = 299792.458
KG = 3.085677581491367e19 / 1.973269804593025e-7  # inverse kpc per eV
MASS = 1e-20
NMIN = math.sqrt(1-(1000/C)**2)
BMIN, BMAX = .99, 1.01
CLOW = .9499


def force_check(lam):
    # Differentiate the original local wave Lagrangian at fixed proper rate,
    # parameterizing the known potential by its native charge coordinate X.
    mp.mp.dps = 60
    mu = mp.mpf('.001')
    la = mp.mpf(lam)
    def state(X):
        h = mp.sqrt(1+la*X**2)
        i = 2*mu**2*X
        q = 1+X/h
        Y = i/q
        V = i+2*mu**2*X**2/(h+1)-i*q/2
        eta = 2*mu**2/(mp.sqrt(la)*Y)
        return q,Y,V,eta
    lo,hi,err = 2.,0.,0.
    for i in (-8,-4,-2,0,4):
        X = mp.power(10,i)
        q,Y,V,eta = state(X)
        e = X/((1+la*X**2)**mp.mpf('1.5')+la*X**3)
        for delta in ('-.99','-.1','-.000001','.000001','.1','10','10000'):
            D = mp.mpf(delta)
            Q = q*mp.sqrt(1+D)
            def local(Z):
                z,y,v,t = state(Z)
                s = Q**2/z**2-1
                return y*Q**2/2-v+mp.mpf('.05')*mp.exp(-t)*y*z*z*s*s/(2*(mp.sqrt(1+s*s)+1))
            auto = 2*mp.diff(local,X)/mp.diff(lambda Z:state(Z)[1],X)
            H = mp.sqrt(1+D*D)
            factor = 1+mp.mpf('.05')*mp.exp(-eta)*((1+eta+2*e)*D/(1+H)-2*e*(1+D)/H)
            err = max(err,float(abs(auto/(q*q*D)-factor)))
            lo,hi = min(lo,float(factor)),max(hi,float(factor))
    assert err<1e-45 and CLOW<lo<=hi<1.0501
    return dict(cases=35,range=[lo,hi],max_derivative_difference=err)


def curves():
    tab = json.loads(DR4.read_text())["curve"]
    out = {"DR4":dict(r=tab["R"],v=tab["V"],sd=tab["sigma_stat"],norm=tab["norm_frac"])}
    for label,path in TABLES.items():
        reader = csv.DictReader((l for l in path.read_text().splitlines() if not l.startswith("#")),
                                delimiter="\t")
        rr,vv,sm,sp = zip(*[(float(row["R_kpc"]),float(row["vc_kms"]),
                              float(row["sig_minus"]),float(row["sig_plus"])) for row in reader])
        out[label]=dict(r=rr,v=vv,low=.95*np.array(vv)-sm,high=1.05*np.array(vv)+sp)
    return out


def work(rr,vv,l,u):
    rr,vv = map(np.asarray,(rr,vv))
    assert rr[0]<=l<u<=rr[-1] and np.all(np.diff(rr)>0) and np.all(vv>0)
    grid = np.log(np.r_[l,rr[(rr>l)&(rr<u)],u])
    weights = np.array([np.trapz(np.interp(grid,np.log(rr),basis),grid) for basis in np.eye(len(rr))])
    W = float(weights@vv**2)
    assert math.isclose(W,np.trapz(np.interp(grid,np.log(rr),vv**2),grid),rel_tol=2e-15)
    return W,weights


def nodes(curve,qs,q0):
    r,v = curve["r"],np.asarray(curve["v"])
    def interval(l,u):
        W,weights = work(r,v,l,u)
        if "sd" in curve:
            grad = 2*weights*v
            sd = math.sqrt(np.sum((grad*np.asarray(curve["sd"]))**2)
                           +(grad@(curve["norm"]*v))**2)
            return W,W-2*sd,W+2*sd
        return W,work(r,curve["low"],l,u)[0],work(r,curve["high"],l,u)[0]
    wl,wl_lo,wl_hi = interval(8,12)
    wu,wu_lo,wu_hi = interval(12,20)
    room = C*C*math.log1p((qs-q0)/q0)
    def phase(w_in,w_out):
        d = CLOW*qs**2*math.expm1(2*(w_out-room)/C**2)
        assert d>0
        shell = 4*(8/12)**2*BMIN*math.exp(-w_in/C**2)
        return KG*MASS*math.sqrt(d)*shell
    ph = phase(wl,wu)
    return dict(work_8_12=wl,work_12_20=wu,Killing_headroom_km2_s2=room,
                work_8_12_stress_window=[wl_lo,wl_hi],work_12_20_stress_window=[wu_lo,wu_hi],
                phase_over_pi=ph/math.pi,interior_nodes_at_least=math.ceil(ph/math.pi)-1,
                node_lower_bound_under_stress=[math.ceil(phase(wl_hi,wu_lo)/math.pi)-1,
                                               math.ceil(phase(wl_lo,wu_hi)/math.pi)-1],
                nodeless_necessary_mass_eV=MASS*math.pi/ph)


def cell(row,oc,q0):
    R,rm,mb,a0 = [row[s] for s in ("R3_kpc","rM_kpc","M_solar","a0_km2_s2_kpc")]
    G = a0*rm**2/mb
    rho0 = 3*.1**2*oc/(8*math.pi*G) # solar masses per cubic kpc
    def cold(frac):
        return mb*(math.hypot(.5,frac*R/rm)-.5)
    total = cold(1)
    assert math.isclose(total/mb,row["edge_cold_Mb"],rel_tol=3e-13)
    outer = total-cold(.95)
    Vi = 4*math.pi/3*R**3*(.85**3-.8**3)
    Vo = 4*math.pi/3*R**3*(1-.95**3)
    Y_over_Ycos = outer/(rho0*BMAX*Vo)*NMIN*q0/1.05
    assert Y_over_Ycos>1
    d = CLOW*(q0-1/NMIN)*(q0+1/NMIN)
    assert d>0
    xi = KG*MASS*math.sqrt(d)*.8**2*NMIN*BMIN*.10*R
    pref = outer/total*(Vi/Vo)*(BMIN/BMAX)*(.95/1.05)*NMIN
    assert 0<pref<1
    # log(cosh xi) >= xi - log(2); solve the non-weakened bound for m.
    log10_ratio = (math.log(pref)+2*(xi-math.log(2)))/math.log(10)
    crit = MASS*math.acosh(1/math.sqrt(pref))/xi
    return dict(logMb=row["logMb"],R3_kpc=R,Y_outer_over_cos_floor=Y_over_Ycos,
                cosh_argument=xi,log10_inner_over_total_floor=log10_ratio,
                maximum_permitted_mass_eV=crit)


def comparison_controls():
    # Independent direct integration of the spherical massive linear limits.
    # Positive D gives sin(kr)/r. Negative D and outer Neumann data give a
    # combination of growing and decaying exponentials. Test both signs.
    k, x0, x1 = 11., .6, 3.4
    def traj(sign, span, initial):
        def rhs(r,y):
            return [y[1],-2*y[1]/r-sign*k*k*y[0]]
        def zero(r,y):
            return y[0]
        sol = solve_ivp(rhs,span,initial,method="DOP853",events=zero,
                        max_step=.013,rtol=2e-12,atol=1e-13)
        assert sol.success
        return sol
    f0 = math.sin(k*x0)/x0
    fp0 = (k*math.cos(k*x0)-f0)/x0
    osc = traj(1,(x0,x1),[f0,fp0])
    exact = [j*math.pi/k for j in range(1,13) if x0<j*math.pi/k<x1]
    assert len(osc.t_events[0])==len(exact)
    node_error = float(max(abs(osc.t_events[0]-exact)))
    assert node_error<3e-12
    ell = x1-x0
    hyp = traj(-1,(x1,x0),[1.,0.])
    exact_growth = (x1*math.cosh(k*ell)-math.sinh(k*ell)/k)/x0
    relerr = abs(hyp.y[0,-1]/exact_growth-1)
    assert relerr<1e-11 and hyp.y[0,-1]>=math.cosh(k*(x0/x1)**2*ell)
    return dict(exact_flat_nodes=len(exact),max_root_error=node_error,
                hyperbolic_relative_error=relerr)


def run():
    data,fit,kr = [json.loads(p.read_text()) for p in (TFD,FIT,KR)]
    allcurves = curves()
    out = {}
    for foot in ("canonical","alt"):
        mu,lam = (kr["footings"][foot]["D0"][k] for k in ("mu","lam"))
        oc = fit[foot]["best_B2"]["oc"]
        I0 = 3*(100/C)**2*oc
        X = I0/(2*mu**2)
        pole = 1/math.sqrt(lam)
        q0 = 1+X/math.hypot(1,X/pole)
        rows = [cell(row,oc,q0) for row in data["static"][foot+"_z0"]["uncapped_cells"]]
        rejected = sum(row["log10_inner_over_total_floor"]>0 for row in rows)
        assert rejected==len(rows)==(191 if foot=="canonical" else 196)
        diluted = sum(.001*r["Y_outer_over_cos_floor"]>1 and r["log10_inner_over_total_floor"]-3>0
                      for r in rows)
        assert diluted==len(rows)
        q_ceiling = 1/NMIN
        X_ceiling = (q_ceiling-1)/math.sqrt(1-((q_ceiling-1)/pole)**2)
        out[foot] = dict(count=len(rows),rejected=rejected,
                         rejected_if_outer_charge_only_one_per_mille=diluted,
                         min_outer_amplitude_squared_over_cos=min(r["Y_outer_over_cos_floor"] for r in rows),
                         least_obstructed=min(rows,key=lambda r:r["log10_inner_over_total_floor"]),
                         largest_allowed_mass_eV=max(r["maximum_permitted_mass_eV"] for r in rows),
                         near_logMb10=min(rows,key=lambda r:abs(r["logMb"]-10)),
                         cosmic_threshold_escape_km_s=C*math.sqrt(1-1/q0**2),
                         max_well_bound_charge_over_cos=1.05*X_ceiling/X,
                         cosmological_trace={k:nodes(v,1+pole,q0) for k,v in allcurves.items()},
                         derivative_check=force_check(lam))
    sources = [TFD,FIT,KR,DR4,*TABLES.values(),HERE.parent/"RESULT.md",
               HERE.parents[1]/"cosmology/even/even.py",Path(__file__)]
    return dict(mass_eV=MASS,m_per_kpc=KG*MASS,exterior_escape_ceiling_km_s=1000,
                differential_equation_controls=comparison_controls(),
                B_interval=[BMIN,BMAX],footings=out,
                inputs_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources})


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
