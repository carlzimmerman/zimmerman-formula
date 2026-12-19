#!/usr/bin/env python3
"""CONE1: is there a healthy, causal, subluminal region of the record's Khronon + P realisation (A33-covariant)?

Charter FROZEN_CRITERIA.md, details ADDENDUM_A1.md. Reuses C5's machinery (covariant_push_2026_10_22/C5_health/c5_health.py,
executed unedited up to its H4 block, outputs redirected). Information only; frozen v3s kappa = 1/2 FITTED; footings never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B cone1_window.py [--mutate M1|M2|M3]
"""
import json, os, sys, time, resource
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"cone1_window{TAG}.out")
JSONF = os.path.join(HERE, f"cone1_results{TAG}.json")
CKPT = os.path.join(HERE, f"cone1_grid{TAG}.jsonl")

src = open(C5).read()
cut = src.index("# ------------------------------------------------------------------ H4")
src = src[:cut]
src = src.replace('OUT = os.path.join(HERE, f"c5_health{TAG}.out")', 'OUT = os.devnull')
src = src.replace('JSON = os.path.join(HERE, f"c5_health_results{TAG}.json")', 'JSON = os.devnull')
g = {"__name__": "c5lib", "__file__": C5}
os.environ.pop("C5_MUTATE", None)
_saved = sys.stdout
sys.stdout = open(os.devnull, "w")
exec(compile(src, C5, "exec"), g)
sys.stdout = _saved
mp, sp = g["mp"], g["sp"]
modes, summarize, bg, PC, c_SI = g["modes"], g["summarize"], g["bg"], g["PC"], g["c_SI"]
Mloc, w, k = g["Mloc"], g["w"], g["k"]
FOOT = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LPC = 24

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

BETA, ETAF = mp.mpf("1e-3"), mp.mpf("1.25")
if MUT == "M1": ETAF = -ETAF
if MUT == "M2": ETAF = mp.mpf("0.5")
if MUT == "M3": BETA = mp.mpf(0)
KG = [mp.mpf("2.4e-9")] + [mp.mpf(10) ** e for e in (-7, -5, -3, -1, 1, 3, 5, 6, 9, 12)]
VS = [mp.mpf(i) / 100 for i in range(100)] + [mp.mpf("0.999")]
THS = [mp.pi / 2 * j / 18 for j in range(19)]
if MUT:
    VS = [VS[i] for i in range(0, 101, 10)]; THS = [THS[j] for j in (0, 6, 12, 18)]

def a0L(foot):
    return mp.mpf(FOOT[foot]) * LPC * PC / c_SI ** 2

def point(task):
    foot, vi, ti = task
    v, th = VS[vi], THS[ti]
    y = v / (1 - v)
    par = bg(a0L(foot), y=y, beta_v=BETA, etaf=ETAF, gFf=1, mu=0, theta=th)
    out = {"foot": foot, "vi": vi, "ti": ti, "k": []}
    r = {}
    for kk in KG:
        sm = summarize(modes(par, kk), kk)
        out["k"].append({"k": mp.nstr(kk, 3), "n_modes": sm["n_modes"], "zero_roots": sm["zero_roots"],
                         "n_unstable": sm["n_unstable"], "n_ghost": sm["n_ghost"]})
        r[str(kk)] = sorted(sm["w2_over_k2"])
    k1, k2 = mp.mpf(10) ** 5, mp.mpf(10) ** 6
    a, b = r[str(k1)], r[str(k2)]
    out["front_v2"] = [mp.nstr((y2 * k2 ** 2 - y1 * k1 ** 2) / (k2 ** 2 - k1 ** 2), 25) for y1, y2 in zip(a, b)] if len(a) == len(b) else None
    gl, et, gf = par["gamma_L"], par["eta"], par["gamma_F"]
    Delta = 1 + 4 * et * par["P0"] ** 2
    out["expected_v2"] = [mp.nstr(q, 25) for q in sorted([gl * Delta / et, gf / et, gf / et, mp.mpf(1), mp.mpf(1)])]
    return out

def run_grid():
    done = {}
    if os.path.exists(CKPT):
        for ln in open(CKPT):
            d = json.loads(ln); done[(d["foot"], d["vi"], d["ti"])] = d
    tasks = [(f, vi, ti) for f in FOOT for vi in range(len(VS)) for ti in range(len(THS)) if (f, vi, ti) not in done]
    log(f"  grid: {len(FOOT) * len(VS) * len(THS)} (footing, u, theta) points x {len(KG)} k; {len(done)} resumed, {len(tasks)} to do")
    with mpr.get_context("fork").Pool(6) as pool, open(CKPT, "a") as fh:
        for i, d in enumerate(pool.imap_unordered(point, tasks, chunksize=4)):
            fh.write(json.dumps(d) + "\n"); fh.flush(); done[(d["foot"], d["vi"], d["ti"])] = d
            if (i + 1) % 200 == 0: log(f"    {i + 1}/{len(tasks)} points, {time.time() - T0:.0f} s")
    return list(done.values())

T0 = time.time()
log(f"CONE1  mutate={MUT}  beta={mp.nstr(BETA, 4)}  eta/gamma_L={mp.nstr(ETAF, 4)}  gamma_F=gamma_L  mu_K=0  L*={LPC} pc")

# ---------------------------------------------------------------- C1 (symbolic part = C5's H1; numeric part below)
H1_ok = bool(g["herm"] and g["r_free"] == 0 and g["ratio"] != 0)
res["C1_H1_symbolic"] = {"det_over_expected": str(g["ratio"]), "omega_free": str(g["r_free"]), "pass": H1_ok}

# ---------------------------------------------------------------- C6 symbolic: static block independent of beta, eta
M0 = Mloc.applyfunc(lambda e: sp.expand(e).coeff(w, 0))
beta_s, eta_s = g["beta"], g["eta"]
SHIFT = [1, 2, 3]
dep = []
for i in range(10):
    for j in range(10):
        if i in SHIFT and j in SHIFT: continue
        for s_ in (beta_s, eta_s):
            if sp.simplify(sp.diff(M0[i, j], s_)) != 0: dep.append((g["NAMES"][i], g["NAMES"][j], str(s_)))
res["C6_static_dependence"] = dep

# ---------------------------------------------------------------- grid
grid = run_grid()
nm = [(d, kd) for d in grid for kd in d["k"]]
bad_modes = [(d["foot"], d["vi"], d["ti"], kd["k"]) for d, kd in nm if kd["n_modes"] != 5 or kd["zero_roots"] != 0]
ghosts = [(d["foot"], d["vi"], d["ti"], kd["k"]) for d, kd in nm if kd["n_ghost"] > 0]
unstab = [(d["foot"], d["vi"], d["ti"], kd["k"]) for d, kd in nm if kd["n_unstable"] > 0]
fv = [mp.mpf(x) for d in grid if d["front_v2"] for x in d["front_v2"]]
vmax = max(fv) if fv else mp.mpf("nan")
c1dev = max((abs(mp.mpf(a) / mp.mpf(b) - 1) for d in grid if d["front_v2"] for a, b in zip(d["front_v2"], d["expected_v2"])),
            default=mp.mpf("inf"))
tens = [min(abs(mp.sqrt(mp.mpf(x)) - 1) for x in d["front_v2"]) for d in grid if d["front_v2"]]
tens_ok = all(t_ < mp.mpf("1e-15") for t_ in tens) and all(sum(1 for x in d["front_v2"] if abs(mp.sqrt(mp.mpf(x)) - 1) < mp.mpf("1e-15")) >= 2
                                                            for d in grid if d["front_v2"])
res["grid"] = {"points": len(grid), "k_per_point": len(KG), "bad_mode_count": len(bad_modes), "ghost_points": len(ghosts),
               "unstable_points": len(unstab), "max_front_v2": mp.nstr(vmax, 20), "C1_numeric_max_rel_dev": mp.nstr(c1dev, 5),
               "examples": {"modes": bad_modes[:5], "ghost": ghosts[:5], "unstable": unstab[:5]}}
log(f"  grid done: {len(grid)} points; bad mode count {len(bad_modes)}, ghost {len(ghosts)}, unstable {len(unstab)}; "
    f"max front v^2 {mp.nstr(vmax, 12)}; C1 numeric dev {mp.nstr(c1dev, 4)}; {time.time() - T0:.0f} s")

# ---------------------------------------------------------------- de Sitter (C5 H2 closed form)
ds = {}
for foot in FOOT:
    # a0 = c H sqrt(3/(32 pi))  (kappa = 1/2 chain)  =>  H = a0 / (c sqrt(3/(32 pi)))
    H_SI = mp.mpf(FOOT[foot]) / (c_SI * mp.sqrt(mp.mpf(3) / (32 * mp.pi)))
    HL = H_SI * LPC * PC / c_SI
    gam, et = mp.mpf(1) / 2, ETAF / 2
    B = (2 + 3 * BETA) / BETA if BETA != 0 else mp.inf
    rows = []
    for p in [HL * 10 ** e for e in range(0, 13)]:
        kin = B + et * p ** 2
        w2 = (gam * p ** 4 + 2 * B * HL ** 2) / kin if B != mp.inf else 2 * HL ** 2
        rows.append((kin > 0, w2 >= 0))
    ds[foot] = {"H_Lstar": mp.nstr(HL, 6), "ghost_free": all(a for a, _ in rows), "stable": all(b for _, b in rows),
                "front_v2": mp.nstr(gam / et, 10) if et != 0 else "inf"}
res["deSitter"] = ds
ds_ok = all(v["ghost_free"] and v["stable"] for v in ds.values())

# ---------------------------------------------------------------- C4 boundary (C5 H7 method), canonical, aligned, kL*=1e6
def minw2(par, kk):
    return summarize(modes(par, kk), kk)["min_w2"]
p0 = bg(a0L("canonical"), 1, 0, 1, theta=0)
line = 2 * p0["eta"] * p0["P0"] ** 2
lo, hi = line / 100, line * 100
for _ in range(60):
    mid = mp.sqrt(lo * hi)
    if minw2(bg(a0L("canonical"), 1, mid, 1, theta=0), mp.mpf(10) ** 6) < 0: lo = mid
    else: hi = mid
bstar = mp.sqrt(lo * hi); brel = abs(bstar / line - 1)
res["C4_boundary"] = {"beta_star": mp.nstr(bstar, 10), "2_eta_u0^2": mp.nstr(line, 10), "rel": mp.nstr(brel, 3)}

# ---------------------------------------------------------------- region (both footings, separately)
region = {}
for foot in FOOT:
    a = a0L(foot); gam = mp.mpf(1) / 2
    eta_min = max(gam, gam / (1 - 4 * gam * a ** 2))
    region[foot] = {"a0_Lstar": mp.nstr(a, 8), "eta_min_over_gamma_L": mp.nstr(eta_min / gam, 25),
                    "beta_min_at_candidate_eta": mp.nstr(2 * (ETAF * gam) * a ** 2, 8),
                    "candidate_inside": bool(ETAF * gam >= eta_min and BETA > 2 * ETAF * gam * a ** 2)}
res["region"] = region

# ---------------------------------------------------------------- information only
gs = max((s * (2 + s) ** 2 / (1 + s) ** 3, s) for s in [mp.mpf(i) / 1000 for i in range(1, 20000)])
res["info_group_velocity"] = {"max_vg2_over_frontv2": mp.nstr(gs[0], 10), "at_s=eta k^2/B": mp.nstr(gs[1], 6),
                              "eta_over_gamma_L_for_all_group_v<=1": mp.nstr(gs[0], 10)}
muk = {}
MU_BS = (24 * PC) / (100 * 1e3 * PC)
for kk in (mp.mpf("1e-6"), mp.mpf("1e-4"), mp.mpf("1e-2")):
    muk[mp.nstr(kk, 2)] = mp.nstr(minw2(bg(a0L("canonical"), 0, BETA if BETA else mp.mpf("1e-3"), ETAF, mu=MU_BS), kk), 6)
res["info_muK_row_min_w2"] = muk

# ---------------------------------------------------------------- checks
check("C1", H1_ok and c1dev < mp.mpf("1e-9"), f"H1 symbolic {H1_ok}; numeric front-speed dev {mp.nstr(c1dev, 4)}",
      "H1 exact AND front speeds = {gL Delta/eta, gF/eta x2, 1 x2} to rel 1e-9")
check("C2", len(bad_modes) == 0, f"{len(bad_modes)} (point,k) with modes != 5 or omega=0 roots", "none (no instantaneous direction)")
check("C3", len(ghosts) == 0 and ds_ok, f"ghost points {len(ghosts)}; dS ghost-free {ds_ok}", "none")
check("C4", len(unstab) == 0 and ds_ok and brel < mp.mpf("1e-6"), f"unstable points {len(unstab)}; boundary rel {mp.nstr(brel, 3)}",
      "none AND beta*=2 eta u0^2/K to rel 1e-6")
check("C5", vmax <= 1 and all(v["front_v2"] != "inf" and mp.mpf(v["front_v2"]) <= 1 for v in ds.values()),
      f"max front v^2 {mp.nstr(vmax, 12)}; dS {[v['front_v2'] for v in ds.values()]}", "<= 1")
check("C6", len(dep) == 0 and tens_ok, f"static-block beta/eta dependences {len(dep)}; tensor |v-1|<1e-15 {tens_ok}", "0 AND tensor luminal")
c7 = all(region[f]["candidate_inside"] for f in FOOT) and all(c["pass"] for c in checks if c["id"] in ("C2", "C3", "C4", "C5", "C6"))
check("C7", c7, f"candidate (beta 1e-3, eta 1.25 gamma_L) passes C2-C6 on both footings: {c7}; region {region}", "non-empty on both footings")
c8 = all(c["pass"] for c in checks if c["id"] in ("C2", "C3", "C4", "C5"))
check("C8", c8, "all cones inside the light cone" if c8 else "not all cones inside the light cone", "BEF criterion")

npass = sum(c["pass"] for c in checks)
if not checks[0]["pass"]: word = "CONE1-NOT-EVALUABLE"
elif npass == 8: word = "CONE1-SUBLUMINAL-HEALTHY-WINDOW"
elif checks[2]["pass"] and checks[3]["pass"]: word = "CONE1-HEALTHY-CAUSAL-NOT-SUBLUMINAL"
else: word = "CONE1-NO-WINDOW"
res.update(checks=checks, n_pass=npass, word=word, runtime_s=time.time() - T0,
           max_rss_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
log(f"CONE1 {npass}/8 checks PASS   VERDICT {word}")
open(OUTF, "w").write("\n".join(lines) + "\n")
json.dump(res, open(JSONF, "w"), indent=1, default=str)
BITE = {"M1": "C3", "M2": "C5", "M3": "C4"}
if MUT:
    bit = not next(c["pass"] for c in checks if c["id"] == BITE[MUT])
    log(f"mutation {MUT}: registered bite {BITE[MUT]} {'FAILS as registered' if bit else 'DID NOT FAIL'}")
    res["mutation_bites"] = bit
    open(OUTF, "w").write("\n".join(lines) + "\n"); json.dump(res, open(JSONF, "w"), indent=1, default=str)
sys.exit(0 if npass == 8 else 1)
