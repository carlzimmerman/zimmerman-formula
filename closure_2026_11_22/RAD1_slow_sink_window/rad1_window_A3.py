"""RAD1 POST HOC A3 (AMENDMENTS.md A3, A4): coupling (i) re-graded on clip-free sources. Same radiation machinery as
rad1_window.py (copied functions). Sources: rad1_pl_A3 runs (SCRATCH/plA3): linear arms f_osc0 = 1e-4, 1e-3 (no clip)
and the frozen amplitudes 0.1, 0.3 with u evaluated at s <= CAP (0.999999 as frozen, 0.99, 0.95, 0.85).
Also: the time-mean source of each run against the static law (if the oscillating state's mean source is larger, the
static-distortion bound on beta is tighter by that factor: reported as margin_dyn).
Usage: nice -n 19 python3 -I -B rad1_window_A3.py SCRATCH OUT.json > rad1_window_A3.out
Cold dark energy is a gravitating field component, never a particle; psi is a field, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = sys.argv[1]; OUT = sys.argv[2]
C_KMS = 299792.458; GRID = np.geomspace(0.3, C_KMS, 61); TLINE = 2.0
ST = {(c["footing"], c["logMb"], c["k"]): c for c in json.load(open(os.path.join(HERE, "rad1_static.json")))["cells"]}
PA = json.load(open(os.path.join(HERE, "rad1_pl_A3.json")))

def Jbin(k, edges):
    rlo = edges[:-1]; rhi = edges[1:]
    xh = np.outer(k, rhi); xl = np.outer(k, rlo)
    def g(x): return np.where(x < 2e-2, x**3 / 3 - x**5 / 30 + x**7 / 840, np.sin(x) - x * np.cos(x))
    den = (xh**3 - xl**3) / 3
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 1e-30, (g(xh) - g(xl)) / den, 1.0)
def spectrum(Q, ts):
    dt = ts[1] - ts[0]; D = np.diff(Q, axis=0) / dt
    Npad = 1 << int(math.ceil(math.log2(2 * D.shape[0])))
    X = dt * np.fft.rfft(D, n=Npad, axis=0); om = 2 * np.pi * np.fft.rfftfreq(Npad, dt)
    cw = np.ones(om.size); cw[0] = 0.5; cw[-1] = 0.5
    return X, om, cw, om[1] - om[0]
def Iof(spec, edges, cpd, retard=True, coarse=False):
    X, om, cw, dom = spec
    if coarse:
        X = X[:, 0::2] + X[:, 1::2]; edges = edges[::2]
    F = np.sum(X * Jbin(om / cpd, edges), axis=1) if retard else np.sum(X, axis=1)
    return float(np.sum(cw * np.abs(F)**2) * dom / np.pi)
def Phimax(q, edges):
    rc = np.sqrt(edges[:-1] * edges[1:]); return float(np.max(np.abs([np.sum(q / np.maximum(r, rc)) for r in rc])))

rows = []
for r in PA["rows"]:
    st = ST[(r["footing"], r["logMb"], r["k"])]; cd = st["cd"]; vf = st["v_f_kms"]; tu = st["t_unit_Gyr"]
    z = np.load(os.path.join(SCR, "plA3", r["tag"] + ".npz")); H = z["hist"].astype(np.float64); caps = z["caps"]; edges = z["edges"]; ts = z["ts"]
    Eosc = r["E_osc"]; lin = r["f_osc0"] < 0.01
    for ic, cap in enumerate(caps):
        hist = H[ic]; spec = spectrum(hist, ts)
        phi_static = Phimax(hist[0], edges); phi_mean = Phimax(hist.mean(axis=0), edges)
        dyn = min(1.0, phi_static / phi_mean)                        # beta^2 scales down if the mean source is larger
        o = dict(footing=r["footing"], logMb=r["logMb"], k=r["k"], f_osc0=r["f_osc0"], cap=float(cap), E_osc=Eosc, linear=bool(lin),
                 S0=float(hist[0].sum()), S_mean=float(hist.sum(axis=1).mean()), Phi_static=phi_static, Phi_mean=phi_mean, dyn_factor=dyn, rows=[])
        for ck in GRID:
            cpd = ck / vf; Ir = Iof(spec, edges, cpd); Ic = Iof(spec, edges, cpd, coarse=True)
            bcos = st["beta_cos_c"] * cd / cpd; b = min(st["beta_loc"], bcos, st["beta_H"]); bs = min(st["beta_strict"], bcos)
            fac = 2 / (cd**4 * cpd) / Eosc; m = b * b * fac * Ir
            esc = st["x_k"] * tu / cpd <= TLINE; res_ = Ir > 0 and 0.5 <= Ic / Ir <= 2.0
            o["rows"].append(dict(c_kms=float(ck), margin=m, margin_strict=bs * bs * fac * Ir, margin_dyn=m * dyn, escape=bool(esc), resolved=bool(res_),
                                  passes=bool(m >= 1 and esc and res_), passes_dyn=bool(m * dyn >= 1 and esc and res_),
                                  eta_loc=st["beta_loc"]**2 * fac * Ir))
        Ic_ = Iof(spec, edges, cd); o["MT1_margin_at_c"] = min(st["beta_cos_c"], st["beta_loc"])**2 * 2 / cd**5 / Eosc * Ic_
        allowed = [x for x in o["rows"] if x["escape"] and x["resolved"]]
        o["best"] = max(x["margin"] for x in o["rows"]); o["best_c_kms"] = o["rows"][int(np.argmax([x["margin"] for x in o["rows"]]))]["c_kms"]
        o["best_allowed"] = max(x["margin"] for x in allowed) if allowed else 0.0
        o["best_allowed_c_kms"] = allowed[int(np.argmax([x["margin"] for x in allowed]))]["c_kms"] if allowed else float("nan")
        o["best_allowed_strict"] = max(x["margin_strict"] for x in allowed) if allowed else 0.0
        o["best_allowed_dyn"] = max(x["margin_dyn"] for x in allowed) if allowed else 0.0
        eta = np.array([x["eta_loc"] for x in o["rows"]]); o["eta_peak_c_kms"] = float(GRID[int(np.argmax(eta))])
        Mach = vf / GRID
        o["eta_M4_over_M1"] = float(np.exp(np.interp(math.log(4), np.log(Mach[::-1]), np.log(eta[::-1])) - np.interp(0.0, np.log(Mach[::-1]), np.log(eta[::-1]))))
        o["passes_any"] = bool(any(x["passes"] for x in o["rows"]))
        rows.append(o)
        P(f"[{o['footing']}] log M_b {o['logMb']} k {o['k']} f_osc0 {o['f_osc0']:g} cap {cap:g}: S0 {o['S0']:+.3f} S_mean {o['S_mean']:+.3f} (Phi_mean/Phi_static {phi_mean/phi_static:.2f}) | "
          f"best margin {o['best']:.2e} at {o['best_c_kms']:.1f} km/s; best escape-allowed+resolved {o['best_allowed']:.2e} at {o['best_allowed_c_kms']:.1f} km/s "
          f"(strict {o['best_allowed_strict']:.2e}, with the mean-source bound {o['best_allowed_dyn']:.2e}) | MT1 at c {o['MT1_margin_at_c']:.2e} | eta peak {o['eta_peak_c_kms']:.0f} km/s, eta(M=4)/eta(M=1) {o['eta_M4_over_M1']:.2f}")

def word(sel):
    out = {}
    for fo in ("canonical", "alt"):
        cs = [o for o in rows if o["footing"] == fo and sel(o)]
        if not cs: continue
        cp = np.array([[x["passes"] for x in o["rows"]] for o in cs]); allp = cp.all(axis=0)
        if allp.any(): w = "WINDOW OPENS"; rg = [float(GRID[np.where(allp)[0][0]]), float(GRID[np.where(allp)[0][-1]])]
        else:
            w = "NO WINDOW"; rg = None
            for m in (9.4, 10.45):
                mp = np.array([[x["passes"] for x in o["rows"]] for o in cs if o["logMb"] == m]).all(axis=0)
                if mp.any(): w = f"WINDOW AT ONE MASS (log M_b {m})"; rg = [float(GRID[np.where(mp)[0][0]]), float(GRID[np.where(mp)[0][-1]])]; break
            if w == "NO WINDOW" and cp.any(): w = "PARTIAL"
        out[fo] = dict(word=w, range_kms=rg, best_allowed=max(o["best_allowed"] for o in cs), cells=len(cs),
                       MT1_max_at_c=max(o["MT1_margin_at_c"] for o in cs))
    return out
res = dict(lane="RAD1", part="P1 POST HOC A3", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], rows=rows)
res["words"] = {"A3_graded_linear_f1e-4": word(lambda o: o["f_osc0"] == 1e-4 and o["cap"] == 0.999999)}
for f0 in (1e-3, 0.1, 0.3):
    for cap in (0.999999, 0.99, 0.95, 0.85):
        res["words"][f"f{f0:g}_cap{cap:g}"] = word(lambda o, cap=cap, f0=f0: o["f_osc0"] == f0 and abs(o["cap"] - cap) < 1e-12)
for k, v in res["words"].items():
    for fo, x in v.items():
        P(f"A3 reading {k} [{fo}]: {x['word']}{'' if x['range_kms'] is None else ' ' + str([round(q, 1) for q in x['range_kms']]) + ' km/s'} "
          f"(best escape-allowed margin {x['best_allowed']:.2e}; MT1 at c max {x['MT1_max_at_c']:.2e})")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUT, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
