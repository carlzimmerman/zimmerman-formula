#!/usr/bin/env python3
"""NFS1 task 3: the data's neighbour field (SLS1 excess, W 230), deprojected, Monte Carlo bodies, joint solves of the
adopted static equation, stacked; criteria FROZEN_CRITERIA.md + AMENDMENT_A1-A3.
Run from this folder:  OMP_NUM_THREADS=4 python3 nfs1_task3.py [N] [K] [only]  -> parts3/*.json, nfs1_task3_N*.out/.json
(reads ../SLS1_second_law_lensing_search/sls1_nb.npz). kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json, time, math, signal, hashlib
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import nfs1_core as C
from nfs1_run import rgrid, Rgrid, law_ds_point

NG_ = int(sys.argv[1]) if len(sys.argv) > 1 else 128
K = int(sys.argv[2]) if len(sys.argv) > 2 else 8
ONLY = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "all" else None          # e.g. "early_all_canonical"
RMAX = float(os.environ.get("NFS1_RMAX", "99"))     # POST HOC sensitivity: drop shells whose outer edge exceeds RMAX (Mpc)
RT = "" if RMAX > 50 else f"_rmax{RMAX:g}"
L = 8.0
PARTS = os.path.join(HERE, "parts3"); os.makedirs(PARTS, exist_ok=True)
OUT = []; T0 = time.time(); STOP = [False]
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
signal.signal(signal.SIGTERM, lambda s, f: STOP.__setitem__(0, True))
for f in ("FROZEN_CRITERIA.md", "AMENDMENT_A1.md", "AMENDMENT_A2.md", "AMENDMENT_A3.md", "AMENDMENT_A4.md"):
    P(f"{f} sha256 " + hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest())

NB = np.load(os.path.join(HERE, "..", "SLS1_second_law_lensing_search", "sls1_nb.npz"))
ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]; RHO = NB["RHO"] / 1e3; ME = NB["ME"]   # RHO -> Mpc
SE = np.concatenate([[0.0], RHO]); MC = 10 ** (ME[:-1] + 0.05)
gidx = np.arange(len(Ng)); g_typ = gidx // 240; g_env = gidx % 2
LENS_LM = {"early": 10.907, "late": 10.832}
EDGES = np.exp(np.linspace(math.log(0.020), math.log(3.0), 13))
OBS = dict(early=dict(canonical=1.766, alt=1.611), late=dict(canonical=1.270, alt=1.161))

def excess(tname, env):
    t = 1 if tname == "early" else 0
    sel = (g_typ == t) if env == "all" else (g_typ == t) & (g_env == (1 if env == "rich" else 0))
    H = ex[sel].sum(0) / Ng[sel].sum()                    # per lens (NR, NM) excess counts
    ann = np.zeros((12, len(MC)))
    for b in range(len(RHO)):
        sc = math.sqrt(max(SE[b], RHO[0] / 4) * SE[b + 1])
        j = np.searchsorted(EDGES, sc) - 1
        if 0 <= j < 12: ann[j] += H[b]
    return ann                                            # counts per annulus per mass bin

def shell_proj_matrix():
    """P[i, j]: fraction of shell j (uniform in volume) projected (isotropic) into annulus i."""
    def Fin(s, r): return np.where(r <= s, 1.0, 1 - np.sqrt(np.maximum(0, 1 - (s / r) ** 2)))
    Pm = np.zeros((12, 12))
    for j in range(12):
        rr = np.linspace(EDGES[j], EDGES[j + 1], 400); w = rr ** 2 / np.trapz(rr ** 2, rr)
        for i in range(12):
            Pm[i, j] = np.trapz(w * (Fin(EDGES[i + 1], rr) - Fin(EDGES[i], rr)), rr)
    return Pm
PM = shell_proj_matrix()

def deproject(ann):
    Mann = ann @ MC                                         # projected excess mass per annulus
    dM = np.linalg.solve(PM, Mann)                          # 3D shell excess mass
    pmf = np.abs(ann) / np.maximum(np.abs(ann).sum(1, keepdims=True), 1e-30)
    return Mann, dM, pmf

def draw(dM, pmf, rng):
    pos, mass = [], []
    for j in range(12):
        if EDGES[j + 1] > RMAX * 1.0001: continue
        mbar = float((pmf[j] * MC).sum())
        if mbar <= 0: continue
        n = rng.poisson(abs(dM[j]) / mbar)
        if n == 0: continue
        mb = rng.choice(len(MC), size=n, p=pmf[j])
        u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        r = (EDGES[j] ** 3 + rng.random(n) * (EDGES[j + 1] ** 3 - EDGES[j] ** 3)) ** (1 / 3)
        for k in range(n):
            pos.append(tuple(u[k] * r[k])); mass.append((int(mb[k]), float(np.sign(dM[j]))))
    return pos, mass

def run_group(tname, env, foot, lone_cache):
    key = f"{tname}_{env}_{foot}_N{NG_}_K{K}{RT}"; fn = os.path.join(PARTS, key + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    if STOP[0]: sys.exit(0)
    t = time.time(); a0 = C.a0_mpc(foot); box = C.Box(L, NG_, a0); r = rgrid(box); R = Rgrid(box)
    ML = 10 ** LENS_LM[tname]
    ann = excess(tname, env); Mann, dM, pmf = deproject(ann)
    rng = np.random.default_rng(hash((tname, env)) % 2 ** 32 if False else {"early": 1, "late": 2}[tname] * 100 + {"all": 0, "rich": 1, "poor": 2}[env])
    real = [draw(dM, pmf, rng) for _ in range(K)]
    lk = ("lone", foot, ML)
    if lk not in lone_cache: lone_cache[lk] = box.solve([(0.0, 0.0, 0.0)], [ML])["rho_eff_k"]
    Ml = box.flux_mass(box.shell_sums(lone_cache[lk]), r)
    Ma = [np.zeros_like(r) for _ in range(K)]
    used = sorted({mb for _, ms in real for mb, _ in ms})
    for mb in used:
        ck = ("m", foot, mb)
        if ck not in lone_cache: lone_cache[ck] = box.solve([(0.0, 0.0, 0.0)], [MC[mb]])["rho_eff_k"]
        for k, (ps, ms) in enumerate(real):
            pp = [p for p, (b_, s_) in zip(ps, ms) if b_ == mb]; ww = [s_ for p, (b_, s_) in zip(ps, ms) if b_ == mb]
            if pp: Ma[k] += box.flux_mass(box.shell_sums(lone_cache[ck], pp, ww), r)
        if NG_ > 128: del lone_cache[ck]                    # memory: do not hold 256^3 lone fields
    if NG_ > 128: lone_cache.pop(lk, None)
    ds =lambda M: C.delta_sigma(r, M, R)
    lawR = law_ds_point(R, ML, a0); DSl = ds(Ml)
    rows = []
    for k, (ps, ms) in enumerate(real):
        if STOP[0]: sys.exit(0)
        masses = [s_ * MC[b_] for b_, s_ in ms]
        sol = box.solve([(0.0, 0.0, 0.0)] + ps, [ML] + masses)
        Ms = box.flux_mass(box.shell_sums(sol["rho_eff_k"]), r); it, res = sol["it"], sol["res"]; del sol
        Mbt, Mbl = C.bracket_b_M(r, ML, [float(np.linalg.norm(p)) for p in ps], masses, a0, box.sigma)
        si = ds(Ms) - DSl; ai = ds(Ma[k]); bi = ds(Mbt) - ds(Mbl)
        rows.append(dict(n=len(ps), msum=float(sum(masses)), it=it, res=res,
                         d_sol=float(np.mean(si / lawR)), d_a=float(np.mean(ai / lawR)), d_b=float(np.mean(bi / lawR)),
                         sol=(si / lawR).tolist(), a=(ai / lawR).tolist(), b=(bi / lawR).tolist()))
    dsol = np.array([x["d_sol"] for x in rows]); da = np.array([x["d_a"] for x in rows]); db = np.array([x["d_b"] for x in rows])
    out = dict(key=key, R=R.tolist(), Mann=Mann.tolist(), dM3=dM.tolist(), edges=EDGES.tolist(), rows=rows,
               d_sol=float(dsol.mean()), d_a=float(da.mean()), d_b=float(db.mean()),
               e_sol=float(dsol.std(ddof=1) / math.sqrt(K)), e_a=float(da.std(ddof=1) / math.sqrt(K)), e_b=float(db.std(ddof=1) / math.sqrt(K)),
               s_stack=float((dsol.mean() - db.mean()) / (da.mean() - db.mean())), wall=time.time() - t,
               max_res=float(max(x["res"] for x in rows)))
    json.dump(out, open(fn, "w")); return out

if __name__ == "__main__":
    RES = {}; cache = {}
    groups = [(t, e) for t in ("early", "late") for e in ("all", "rich", "poor")]
    for foot in ("canonical", "alt"):
        cache.clear()
        for t, e in groups:
            if ONLY and ONLY != f"{t}_{e}_{foot}": continue
            o = run_group(t, e, foot, cache); RES[o["key"]] = {k: v for k, v in o.items() if k != "rows"}
            P(f"  {foot:9s} {t:5s} {e:4s}: d_sol {o['d_sol']:+.4f}+-{o['e_sol']:.4f}  d_a {o['d_a']:+.4f}+-{o['e_a']:.4f}  "
              f"d_b {o['d_b']:+.4f}+-{o['e_b']:.4f}  s_stack {o['s_stack']:+.3f}  max res {o['max_res']:.1e}  "
              f"[{o['wall']:.0f} s]")
            P("      3D shell excess (1e10 Msun), edges 0.02-3 Mpc: " + " ".join(f"{x / 1e10:+.2f}" for x in o["dM3"]))
        for t in ("early", "late"):
            g = lambda e: RES.get(f"{t}_{e}_{foot}_N{NG_}_K{K}{RT}")
            if not (g("all") and g("rich") and g("poor")): continue
            for br in ("sol", "a", "b"):
                ratio = (1 + g("rich")[f"d_{br}"]) / (1 + g("poor")[f"d_{br}"])
                P(f"    {foot} {t} predicted rich/poor ({br}) {ratio:.3f}" + (f"; residual 1.665/pred {1.665 / ratio:.3f} +- {0.1375 / ratio:.3f}" if t == "early" else ""))
                RES[f"ratio_{t}_{br}_{foot}"] = ratio
            Aobs = OBS[t][foot]
            for br in ("sol", "a", "b"):
                P(f"    {foot} {t} A after neighbours ({br}): {Aobs / (1 + g('all')[f'd_{br}']):.3f}")
    # T3 magnitude (ungraded): law on lens + cosmic mean baryons inside 3 Mpc, spherical summed field
    rhob = 0.049 * 2.775e11 * 0.7 ** 2
    for foot in ("canonical", "alt"):
        a0 = C.a0_mpc(foot); ML = 10 ** LENS_LM["early"]
        r = np.exp(np.linspace(math.log(0.005), math.log(3.36), 400)); R = np.exp(np.linspace(math.log(0.094), math.log(3.0), 24))
        Mb = ML + rhob * 4 / 3 * np.pi * np.minimum(r, 3.0) ** 3
        dT3 = (C.delta_sigma(r, C.law_Mdyn(r, Mb, a0), R) - C.delta_sigma(r, C.law_Mdyn(r, np.full_like(r, ML), a0), R)) / law_ds_point(R, ML, a0)
        P(f"  T3 (ungraded) {foot}: law on lens + cosmic mean baryons (rho_b {rhob:.2e} Msun/Mpc^3) inside 3 Mpc: d {np.mean(dT3):+.3f}; "
          f"at R 0.1/1/3 Mpc {dT3[0]:+.3f}/{dT3[13]:+.3f}/{dT3[-1]:+.3f}")
        RES[f"T3_{foot}"] = float(np.mean(dT3))
    P(f"total wall {time.time() - T0:.0f} s")
    tag = f"N{NG_}_K{K}{RT}" + (f"_{ONLY}" if ONLY else "")
    open(os.path.join(HERE, f"nfs1_task3_{tag}.out"), "w").write("\n".join(OUT) + "\n")
    json.dump(RES, open(os.path.join(HERE, f"nfs1_task3_{tag}.json"), "w"), indent=1)
