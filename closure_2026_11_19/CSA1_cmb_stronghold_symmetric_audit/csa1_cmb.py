#!/usr/bin/env python3
"""CSA1 (FROZEN_CRITERIA.md sha256 c4187a93...): CMB stage. Same likelihood (F1A's, imported unchanged), same optimiser,
same start for LCDM (L6) and form B (B6). Usage: csa1_cmb.py ka | fit <L6|B6|L7A|L7K|N1> | hess | mut1 | predict | hmcode
kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed. Cold component = cold dark energy (no particle)."""
import os, sys, json, math, time, resource
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "4")
SAVE = {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit"))
import f1a                                            # F1A likelihood, imported unchanged
for k, v in SAVE.items():
    if v is None: os.environ.pop(k, None)
    else: os.environ[k] = v
os.environ["OMP_NUM_THREADS"] = "4"
import camb
camb.set_feedback_level(0)
PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
NOTE = "kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed"
F1A = json.load(open(os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json")))
F1Aalt = json.load(open(os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_alt_cold.json")))
def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
def dump(name, obj): json.dump(obj, open(os.path.join(PARTS, name), "w"), indent=1, default=float)
def load(name): return json.load(open(os.path.join(PARTS, name)))

def results(h, ob, oc, lnA, ns, tau, Alens=1.0, omk=0.0, nonlin=False, cls=True):
    p = camb.CAMBparams(); p.set_cosmology(H0=100 * h, ombh2=ob, omch2=max(oc, 1e-7), omk=omk, tau=tau, mnu=0.0,
                                           num_massive_neutrinos=0, nnu=3.046, TCMB=f1a.TCMB, Alens=Alens)
    p.InitPower.set_params(As=math.exp(lnA) * 1e-10, ns=ns)
    if cls: p.set_for_lmax(f1a.LTH, lens_potential_accuracy=1)
    else: p.WantCls = False
    p.NonLinear = camb.model.NonLinear_lens if nonlin else camb.model.NonLinear_none
    return camb.get_results(p) if cls else camb.get_background(p)
def theory(**pr):
    cl = results(**pr).get_total_cls(f1a.LTH, CMB_unit="muK"); return {"tt": cl[:, 0], "ee": cl[:, 1], "te": cl[:, 3]}

NAMES = {"L6": ["ob", "oc", "h", "lnA", "ns", "tau"], "B6": ["ob", "X", "h", "lnA", "ns", "tau"],
         "L7A": ["ob", "oc", "h", "lnA", "ns", "tau", "Alens"], "L7K": ["ob", "oc", "h", "lnA", "ns", "tau", "omk"]}
NAMES["N1"] = NAMES["B6"]; NAMES["L6P"] = NAMES["L6"]; NAMES["B6P"] = NAMES["B6"]
NAMES["B5c"] = NAMES["B5a"] = ["ob", "X", "lnA", "ns", "tau"]
FOOTOF = {"B5c": "canonical", "B5a": "alt", "B5cT": "canonical", "B5aT": "alt"}
NAMES["B5cT"] = NAMES["B5aT"] = NAMES["B5c"]
REF = os.environ.get("CSA1_REF", "L6P")   # amendment A2: graded LCDM reference = the polished fit; A5: L6T (tau prior) post hoc
NAMES["L6T"] = NAMES["L6"]; SUF = "" if REF == "L6P" else "_" + REF
def tau_prior(fit, tau): return ((tau - 0.0532) / 0.0066) ** 2 if fit in ("L6T", "B5cT", "B5aT") else 0.0   # A5, post hoc
BND = {"ob": (0.020, 0.025), "oc": (0.08, 0.16), "X": (3.5, 7.5), "h": (0.55, 0.85), "lnA": (2.8, 3.4), "ns": (0.90, 1.05),
       "tau": (0.01, 0.15), "Alens": (0.5, 1.8), "omk": (-0.15, 0.05)}
STEP = {"ob": 3e-4, "oc": 0.01, "X": 0.3, "h": 0.01, "lnA": 0.05, "ns": 0.02, "tau": 0.02, "Alens": 0.1, "omk": 0.01}
def to_pars(names, x, foot=None):
    d = dict(zip(names, x)); pr = dict(ob=d["ob"], lnA=d["lnA"], ns=d["ns"], tau=d["tau"])
    pr["oc"] = d["X"] * d["ob"] if "X" in d else d["oc"]
    pr["h"] = d["h"] if "h" in d else f1a.footing_h(foot, d["ob"], pr["oc"])   # A3: footing-tied h (a0, kappa = 1/2)
    if "Alens" in d: pr["Alens"] = d["Alens"]
    if "omk" in d: pr["omk"] = d["omk"]
    return pr

def start(fit):
    t = F1A["pars"]; base = dict(ob=t["ob"], oc=t["oc"], X=t["oc"] / t["ob"], h=t["h"], lnA=t["lnA"], ns=t["ns"], tau=t["tau"], Alens=1.0, omk=0.0)
    if fit == "N1":
        a = F1Aalt["pars"]; base.update(ob=a["ob"], lnA=a["lnA"], ns=a["ns"], tau=a["tau"], h=0.69, X=5.0)
    if fit in ("L6P", "B6P"):    # A2: both polished from the better stage-1 point
        c = [json.load(open(os.path.join(PARTS, "stage1", f"fit_{k}.json"))) for k in ("L6", "B6")]
        b = min(c, key=lambda r: r["chi2"]["PA"])["pars"]; base.update(ob=b["ob"], oc=b["oc"], X=b["oc"] / b["ob"], h=b["h"], lnA=b["lnA"], ns=b["ns"], tau=b["tau"])
    if fit in FOOTOF:            # A3: footing-tied form B refit from F1A's own best fit of that footing
        b = (F1A if fit.startswith("B5c") else F1Aalt)["pars"]; base.update(ob=b["ob"], X=b["oc"] / b["ob"], lnA=b["lnA"], ns=b["ns"], tau=b["tau"])
    if fit in ("L7A", "L7K", "L6T"):    # A2: extensions start from the polished LCDM best fit
        b = load("fit_L6P.json")["pars"]; base.update(ob=b["ob"], oc=b["oc"], h=b["h"], lnA=b["lnA"], ns=b["ns"], tau=b["tau"])
    return np.array([base[n] for n in NAMES[fit]])

def do_fit(fit):
    t0 = time.time(); names = NAMES[fit]; lo = np.array([BND[n][0] for n in names]); hi = np.array([BND[n][1] for n in names])
    st = dict(best=None, x0={k: np.array(v) for k, v in F1A["chi2"]["nuis"].items()}, n=0)
    def f(x):
        x = np.asarray(x); pen = float(np.sum(np.clip(lo - x, 0, None) ** 2 + np.clip(x - hi, 0, None) ** 2)) * 1e6
        xc = np.clip(x, lo, hi)
        try:
            g = f1a.PA(theory(**to_pars(names, xc, FOOTOF.get(fit))), st["x0"]); v = g["PA"] + pen + tau_prior(fit, xc[names.index("tau")])
        except Exception as e:
            print("eval error", e, flush=True); v = 1e9; g = None
        st["n"] += 1
        if g is not None and (st["best"] is None or v < st["best"][0]): st["best"] = (v, xc.tolist(), g)
        return v
    s = start(fit); step = np.array([STEP[n] for n in names])
    simplex = [s] + [s + np.eye(len(s))[i] * step[i] for i in range(len(s))]
    minimize(f, s, method="Nelder-Mead", options=dict(initial_simplex=np.array(simplex), maxfev=350, xatol=1e-5, fatol=0.02))
    v, x, g = st["best"]; pr = to_pars(names, np.array(x), FOOTOF.get(fit)); R = results(**pr); der = R.get_derived_params()
    res = dict(fit=fit, names=names, x=x, pars=pr, chi2=g, nfev=st["n"], X=pr["oc"] / pr["ob"], H0=100 * pr["h"],
               thetastar100=der["thetastar"], rdrag=der["rdrag"], zstar=der["zstar"], rstar=der["rstar"],
               Omega_L=R.get_Omega("de"), wall_s=time.time() - t0, peak_rss_GB=rss(), start=s.tolist(), note=NOTE)
    dump(f"fit_{fit}.json", res)
    print(fit, json.dumps(dict(x=x, chi2=g["PA"], Pcut=g["Pcut"], A=g["A"], X=res["X"], H0=res["H0"], nfev=st["n"]), default=float),
          f"{time.time() - t0:.0f} s", flush=True)

def do_ka():
    t = F1A["pars"]; g = f1a.PA(theory(**t)); d = g["PA"] - F1A["chi2"]["PA"]
    L6eq = None
    out = dict(KA1=dict(chi2=g["PA"], ref=F1A["chi2"]["PA"], diff=d, pass_=abs(d) <= 0.05), note=NOTE)
    dump("ka.json", out); print("KA1", json.dumps(out["KA1"]), flush=True)

def do_equiv():
    """E1: B6 code path at X = oc/ob of L6's best fit equals L6's chi2."""
    L = load(f"fit_{REF}.json"); x = L["x"]; xb = [x[0], x[1] / x[0]] + x[2:]
    x0 = {k: np.array(v) for k, v in L["chi2"]["nuis"].items()}
    gL = f1a.PA(theory(**to_pars(NAMES["L6"], x)), x0); gB = f1a.PA(theory(**to_pars(NAMES["B6"], xb)), x0)
    out = dict(chi2_L6_path=gL["PA"], chi2_B6_path=gB["PA"], diff=gB["PA"] - gL["PA"], pass_=abs(gB["PA"] - gL["PA"]) <= 1e-6, note=NOTE)
    dump("equiv_E1.json", out); print("E1", json.dumps(out), flush=True)

def do_hess():
    t0 = time.time(); L = load(f"fit_{REF}.json"); x = np.array(L["x"]); names = NAMES["L6"]
    stp = np.array([1.5e-4, 1.3e-3, 0.006, 0.015, 0.005, 0.008]); x0 = {k: np.array(v) for k, v in L["chi2"]["nuis"].items()}
    cache = {}
    def f(dx):
        key = tuple(np.round(dx, 12))
        if key not in cache: cache[key] = f1a.PA(theory(**to_pars(names, x + dx)), x0)["PA"] + tau_prior(REF, (x + dx)[5])
        return cache[key]
    n = len(x); H = np.zeros((n, n)); f0 = f(np.zeros(n))
    for i in range(n):
        e = np.zeros(n); e[i] = stp[i]; H[i, i] = (f(e) - 2 * f0 + f(-e)) / stp[i] ** 2
    for i in range(n):
        for j in range(i + 1, n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = stp[i]; ej[j] = stp[j]
            H[i, j] = H[j, i] = (f(ei + ej) - f(ei - ej) - f(-ei + ej) + f(-ei - ej)) / (4 * stp[i] * stp[j])
    w, V = np.linalg.eigh(H); posdef = bool(np.all(w > 0))
    Hp = V @ np.diag(np.where(w > 0, w, np.abs(w))) @ V.T
    C = 2 * np.linalg.inv(Hp)
    # Jacobian of derived quantities (H0, 100 theta*, r_d, z*, r_s*) wrt the 6 parameters (background only)
    def der(xx):
        pr = to_pars(names, xx); R = results(**pr, cls=False); d = R.get_derived_params()
        return np.array([100 * pr["h"], d["thetastar"], d["rdrag"], d["zstar"], d["rstar"]])
    J = np.zeros((5, n))
    for i in range(n):
        e = np.zeros(n); e[i] = stp[i] * 0.5; J[:, i] = (der(x + e) - der(x - e)) / stp[i]
    Cd = J @ C @ J.T
    out = dict(x=x.tolist(), steps=stp.tolist(), f0=f0, H=H.tolist(), eig=w.tolist(), posdef=posdef, cov=C.tolist(),
               sig=np.sqrt(np.diag(C)).tolist(), names=names, derived_names=["H0", "thetastar100", "rdrag", "zstar", "rstar"],
               J_derived=J.tolist(), cov_derived=Cd.tolist(), sig_derived=np.sqrt(np.diag(Cd)).tolist(), nevals=len(cache),
               wall_s=time.time() - t0, note=NOTE)
    dump(f"hess_H1{SUF}.json", out); print("H1 posdef", posdef, "sig", np.round(out["sig"], 5).tolist(), "sig_derived", np.round(out["sig_derived"], 5).tolist(),
                                    f"{time.time() - t0:.0f} s", flush=True)

def do_mut1():
    L = load(f"fit_{REF}.json"); pr = dict(L["pars"]); x0 = {k: np.array(v) for k, v in L["chi2"]["nuis"].items()}
    c0 = L["chi2"]["PA"]; pr2 = dict(pr); pr2["oc"] = pr["oc"] / 2; c2 = f1a.PA(theory(**pr2), x0)["PA"]
    out = dict(M1=dict(chi2_best=c0, chi2_X_halved=c2, dchi2=c2 - c0, pass_=c2 - c0 > 100), note=NOTE)
    dump("mut_M1.json", out); print("M1", json.dumps(out["M1"]), flush=True)

def do_hmcode():
    out = {}
    for fit in ("L6P", "B6P"):
        L = load(f"fit_{fit}.json"); out[fit] = dict(linear=L["chi2"]["PA"], hmcode=f1a.PA(theory(**L["pars"], nonlin=True))["PA"])
    out["note"] = "HMcode is LCDM-calibrated: bracket only, not in a verdict. " + NOTE
    dump("hmcode_bracket.json", out); print("HMcode", json.dumps(out), flush=True)

if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time()
    {"ka": do_ka, "hess": do_hess, "mut1": do_mut1, "hmcode": do_hmcode, "equiv": do_equiv}.get(a[0], lambda: do_fit(a[1]))()
    print(f"done {a} {time.time() - t0:.0f} s, peak RSS {rss():.2f} GB", flush=True)
