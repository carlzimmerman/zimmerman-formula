#!/usr/bin/env python3
"""XKP1 step 5, G14 (FROZEN_CRITERIA.md section 6): CSA1's CMB likelihood (F1A's, imported unchanged through csa1_cmb's
functions) with the cold share FIXED by the tie, refit over the remaining parameters with CSA1's optimiser settings.
Fits:  T4c / T4a   X = 16/3, h tied to a0 (canonical / alt), free ob, lnA, ns, tau
       T4cT / T4aT same with CSA1's tau prior (A5)
       T4cC        H-crit reading on canonical: X = (16/3)/Omega_L, solved self-consistently with the tied background
       T5P         X = 16/3, H0 free (free ob, h, lnA, ns, tau), against B6P
       MUT_c       MUTATE kappa = 1/3: X = 12, canonical tied (must fail the lane's G14 line)
Usage: xkp1_cmb.py [fit ...]. Writes parts/cmb_<fit>.json in this folder only. kappa = 1/2 and 5.41 FITTED; adopts nothing."""
import os, sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
CSA = os.path.join(REPO, "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/csa1_cmb.py")
spec = importlib.util.spec_from_file_location("csa1_cmb_lib", CSA); C = importlib.util.module_from_spec(spec)
_argv = sys.argv; sys.argv = [CSA]; spec.loader.exec_module(C); sys.argv = _argv
import numpy as np
from scipy.optimize import minimize
f1a = C.f1a
PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
X16 = 16.0 / 3.0

def h_tied(foot, ob, oc): return f1a.footing_h(foot, ob, oc)

def x_crit_canonical(ob):
    """H-crit on canonical: X = (16/3) h^2 / w, h^2 = w + ob (1 + X) + omr  ->  linear in X."""
    w = 4 * f1a.FOOT["canonical"] ** 2 / (f1a.G * f1a.CL ** 2) / f1a.RHO_C100; k = X16 / w
    return k * (w + ob + f1a.OMR) / (1 - k * ob)

FITS = {
    "T4c": dict(names=["ob", "lnA", "ns", "tau"], foot="canonical", X=lambda ob: X16, tau=False, ref="B5c"),
    "T4a": dict(names=["ob", "lnA", "ns", "tau"], foot="alt", X=lambda ob: X16, tau=False, ref="B5a"),
    "T4cT": dict(names=["ob", "lnA", "ns", "tau"], foot="canonical", X=lambda ob: X16, tau=True, ref="B5cT"),
    "T4aT": dict(names=["ob", "lnA", "ns", "tau"], foot="alt", X=lambda ob: X16, tau=True, ref="B5aT"),
    "T4cC": dict(names=["ob", "lnA", "ns", "tau"], foot="canonical", X=x_crit_canonical, tau=False, ref="B5c"),
    "T5P": dict(names=["ob", "h", "lnA", "ns", "tau"], foot=None, X=lambda ob: X16, tau=False, ref="B6P"),
    "MUT_c": dict(names=["ob", "lnA", "ns", "tau"], foot="canonical", X=lambda ob: 12.0, tau=False, ref="B5c"),
}

def to_pars(spec, x):
    d = dict(zip(spec["names"], x)); X = spec["X"](d["ob"]); oc = X * d["ob"]
    h = d["h"] if "h" in d else h_tied(spec["foot"], d["ob"], oc)
    return dict(ob=d["ob"], oc=oc, h=h, lnA=d["lnA"], ns=d["ns"], tau=d["tau"]), X

def start(fit, spec):
    ref = spec["ref"]; src = {"B5c": "fit_B5c.json", "B5a": "fit_B5a.json", "B5cT": "fit_B5cT_L6T.json", "B5aT": "fit_B5aT_L6T.json",
                              "B6P": "fit_B6P.json"}[ref]
    p = os.path.join(C.PARTS, src)
    if not os.path.exists(p): p = os.path.join(C.PARTS, src.replace("_L6T", ""))
    b = json.load(open(p))["pars"]; base = dict(ob=b["ob"], h=b["h"], lnA=b["lnA"], ns=b["ns"], tau=b["tau"])
    return np.array([base[n] for n in spec["names"]]), p

def do_fit(fit):
    spec = FITS[fit]; names = spec["names"]; t0 = time.time()
    lo = np.array([C.BND[n][0] for n in names]); hi = np.array([C.BND[n][1] for n in names])
    st = dict(best=None, x0={k: np.array(v) for k, v in C.F1A["chi2"]["nuis"].items()}, n=0)
    def tp(tau): return ((tau - 0.0532) / 0.0066) ** 2 if spec["tau"] else 0.0
    def f(x):
        x = np.asarray(x); pen = float(np.sum(np.clip(lo - x, 0, None) ** 2 + np.clip(x - hi, 0, None) ** 2)) * 1e6
        xc = np.clip(x, lo, hi)
        try:
            pr, X = to_pars(spec, xc); g = f1a.PA(C.theory(**pr), st["x0"]); v = g["PA"] + pen + tp(xc[names.index("tau")])
        except Exception as e:
            print("eval error", e, flush=True); v = 1e9; g = None
        st["n"] += 1
        if g is not None and (st["best"] is None or v < st["best"][0]): st["best"] = (v, xc.tolist(), g)
        return v
    s, sp = start(fit, spec); step = np.array([C.STEP[n] for n in names])
    simplex = [s] + [s + np.eye(len(s))[i] * step[i] for i in range(len(s))]
    minimize(f, s, method="Nelder-Mead", options=dict(initial_simplex=np.array(simplex), maxfev=350, xatol=1e-5, fatol=0.02))
    v, x, g = st["best"]; pr, X = to_pars(spec, np.array(x)); R = C.results(**pr)
    out = dict(fit=fit, names=names, x=x, pars=pr, X=X, H0=100 * pr["h"], objective=v, chi2_PA=g["PA"],
               tau_prior=v - g["PA"], nfev=st["n"], Omega_L=R.get_Omega("de"), ref=spec["ref"], start_from=os.path.relpath(sp, REPO),
               wall_s=time.time() - t0, peak_rss_GB=C.rss(), note="kappa = 1/2 and 5.41 FITTED; adopts nothing")
    json.dump(out, open(os.path.join(PARTS, f"cmb_{fit}.json"), "w"), indent=1, default=float)
    print(fit, json.dumps(dict(X=X, H0=out["H0"], objective=v, chi2=g["PA"], nfev=st["n"]), default=float), f"{time.time() - t0:.0f} s",
          f"rss {C.rss():.2f} GB", flush=True)

if __name__ == "__main__":
    for fit in (sys.argv[1:] or list(FITS)):
        if os.path.exists(os.path.join(PARTS, f"cmb_{fit}.json")): print(fit, "cached"); continue
        do_fit(fit)
    print("exit 0")
