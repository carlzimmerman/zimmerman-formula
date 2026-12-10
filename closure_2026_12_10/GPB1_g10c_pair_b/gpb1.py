#!/usr/bin/env python3
"""GPB1 stage 1 (FROZEN_CRITERIA.md): forward model SEL of the SELECTED, MEASURED 91 raw HUDs (RAW10 rows).
Tests the untested data assumptions 1b (per-galaxy q estimator under face-on-enriched selection: ellipticity noise,
disc ovalness), 10b (width-dependent detection acting on the intrinsic speed residual), 7c (flux Eddington bias).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word. No network.

  nice -n 15 python3 -I -B gpb1.py            -> gpb1.out, gpb1.json
  MUTATE=1 nice -n 15 python3 -I -B gpb1.py   -> gpb1_MUTATE.out, gpb1_MUTATE.json (generator plants Newton; must exit 1)
"""
import os, sys, json, math, csv, itertools, io, contextlib, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
R10 = os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi")
MUT = os.environ.get("MUTATE", "0") == "1"
TAG = "gpb1_MUTATE" if MUT else "gpb1"
FOOTS = dict(canonical=9.3603e-11, alt=1.1312e-10)
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------ RAW10's estimator, copied verbatim
def nu(y): y = np.maximum(y, 1e-30); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def incl(q, q0):
    q = np.asarray(q, float); c2 = (q ** 2 - q0 ** 2) / (1 - q0 ** 2)
    i = np.degrees(np.arccos(np.sqrt(np.clip(c2, 0, 1))))
    return np.maximum(i, 10.0)
def delta(W50, q, Mb, Rkpc, a0, q0=0.30, K=1.0, law=True):
    i = incl(q, q0); V = K * np.asarray(W50) / (2 * np.sin(np.radians(i))) * 1e3
    R = np.asarray(Rkpc) * KPC; go = V * V / R; gN = G * np.asarray(Mb) * MSUN / R ** 2
    return np.log10(go / (gN * (nu(gN / a0) if law else 1.0)))

# ------------------------------------------------------------ inputs
R10J = json.load(open(os.path.join(R10, "raw10.json")))
MEAS = json.load(open(os.path.join(R10, "raw10_meas.json")))
K = float(R10J["K1"]["K_central"])
rows = [r for r in csv.DictReader(open(os.path.join(R10, "raw10_table.csv"))) if r["kind"] == "hud"]
NAMES = [r["name"] for r in rows]
f = lambda k: np.array([float(r[k]) for r in rows])
W, S, q, sq, Mb, R = f("W50"), f("S"), f("q"), f("sq"), f("Mb"), f("R_kpc")
DST = {"canonical": f("Delta_can"), "alt": f("Delta_alt")}
sp = [MEAS[n.replace(" ", "_")]["spec"] for n in NAMES]
snr = np.array([s["snr"] for s in sp]); rms = np.array([s["rms"] for s in sp]); dv = np.array([s["dv"] for s in sp])
SN = 1000 * S / W * np.sqrt(W / 20.0) / (rms * np.sqrt(dv / 10.0))           # ALFALFA integrated S/N (Haynes+2011)
# gas mass as RAW10 builds it: Mgas = 1.33 * 2.356e5 D^2 S ; Mst = Mb - Mgas
Mgas = 1.33 * 2.356e5 * f("D") ** 2 * S; Mst = Mb - Mgas
FEDD = np.maximum(1 - 2.5 / SN ** 2, 0.5)
n = len(rows)
RES = dict(lane="GPB1", mutate=MUT, n=n, K=K, SN_pct=np.percentile(SN, [0, 25, 50, 75, 100]).round(2).tolist(),
           snr_pct=np.percentile(snr, [0, 25, 50, 75, 100]).round(2).tolist())
P(f"GPB1 {'MUTATE (generator plants Newton) ' if MUT else ''}- forward model SEL on RAW10's {n} HUD rows. K = {K:.3f}. "
  "kappa = 1/2 and 5.41 FITTED; footings never pooled.")
P(f"peak snr percentiles 0/25/50/75/100: {RES['snr_pct']}; ALFALFA SN: {RES['SN_pct']}; "
  f"Eddington gas factor median {np.median(FEDD):.3f} (min {FEDD.min():.3f})")

# ------------------------------------------------------------ K0
ok_all = True
K0 = {}
for ft, a0 in FOOTS.items():
    d = delta(W, q, Mb, R, a0, K=K); med = float(np.median(d)); ref = R10J["hud"][ft]["median"]
    K0[ft] = dict(median=med, stored=ref, max_row=float(np.max(np.abs(d - DST[ft]))), ok=abs(med - ref) <= 0.002)   # D1
    P(f"K0 [{ft}] RAW10 estimator on RAW10 table: median {med:+.4f} (stored {ref:+.4f}); max |row - table| "
      f"{np.max(np.abs(d - DST[ft])):.1e} (table rounding; information, D1) -> {'PASS' if K0[ft]['ok'] else 'FAIL'}")
    ok_all &= K0[ft]["ok"]

# LCDM references (LCU1 machinery read-only, through LAW2's builder on the same RAW10 rows)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
_cwd = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as C
os.chdir(_cwd)
LC = C.LC
O = [o for o in C.build() if o["group"] == "HUD"]
assert [o["name"] for o in O] == NAMES, "LAW2 HUD order differs from RAW10 table"
HS = {o["name"]: o["s"] for o in LC["HOBJ"]}
def lobj(o):
    s = HS.get(o["name"], 0.20); lMHI = math.log10(max(o["Mgas"] / 1.33, 1e3))
    return dict(name=o["name"], R=np.array([o["R_kpc"]]), gbar=np.array([o["gbar"]]), gobs=np.array([o["gobs"]]),
                lMs=math.log10(max(o["Ms"], 1e3)), lMHI=lMHI, lMb=math.log10(o["Mb"]), rh=max(o["rh"], 0.05), s=s)
LO = [lobj(o) for o in O]
k0l = LC["run_lcdm"](LC["HOBJ"], "R1", "NFW", {}, 11)[0]["median"]
COMBOS = [(r, p) for r in ("R1", "R2", "R3", "R4") for p in ("NFW", "DC14")]
LREF = {}
for rel, prof in COMBOS:
    gr, dr, ref = LC["run_lcdm"](LO, rel, prof, {}, 11)
    LREF[f"{rel}+{prof}"] = dict(logg=np.array(ref, float), median=float(gr["median"]))
k0r = LREF["R1+NFW"]["median"]
K0["lcdm"] = dict(lcu1_table=k0l, raw_R1NFW=k0r, ok=abs(k0l + 0.6616) <= 0.002 and abs(k0r + 0.5542) <= 0.002)
P(f"K0 LCDM: LCU1 table R1+NFW {k0l:+.4f} (record -0.6616); raw HUD R1+NFW {k0r:+.4f} (LAW2 -0.5542) -> "
  f"{'PASS' if K0['lcdm']['ok'] else 'FAIL'}")
ok_all &= K0["lcdm"]["ok"]
RES["K0"] = K0
logobs = np.log10(np.array([o["gobs"] for o in O]))                                # = RAW10's observed g
gN0 = G * Mb * MSUN / (R * KPC) ** 2; gNgas = G * Mgas * MSUN / (R * KPC) ** 2

# ------------------------------------------------------------ the forward model
NREP, NCAND = 300, 6000
def ref_logg(model, edd):
    """per-object model log g at R_j (and the Eddington-corrected version)."""
    if model in FOOTS:
        Mb_ = Mst + Mgas * (FEDD if edd else 1.0); gN = G * Mb_ * MSUN / (R * KPC) ** 2
        return np.log10(gN * nu(gN / FOOTS[model]))
    g = 10 ** LREF[model]["logg"]
    if edd: g = g - (1 - FEDD) * gNgas
    return np.log10(g)

def gen_logg(model, edd, mut=False):
    if mut and model in FOOTS:                                                     # MUTATE: generator plants Newton
        Mb_ = Mst + Mgas * (FEDD if edd else 1.0); return np.log10(G * Mb_ * MSUN / (R * KPC) ** 2)
    return ref_logg(model, edd)

class Draws:
    """common random numbers per corner (so E[median](delta) is smooth)."""
    def __init__(self, seed):
        rg = np.random.default_rng(seed)
        self.e1 = rg.standard_normal((n, NCAND)); self.ci = rg.uniform(0, 1, (n, NCAND))
        self.ph = rg.uniform(0, np.pi, (n, NCAND)); self.e2 = rg.standard_normal((n, NCAND)); self.e3 = rg.standard_normal((n, NCAND))
        self.e4 = rg.standard_normal((n, NCAND)); self.e5 = rg.standard_normal((n, NCAND)); self.u = rg.uniform(0, 1, (n, NCAND))

def simulate(dl, cor, model_gen, model_ref, D, nrep=NREP, single=False, mut=False):
    """returns (E[median], n_short, per-replica medians) for planted offset dl."""
    s, epsd, sm, sW, det, beta, edd = cor
    lg_gen = gen_logg(model_gen, edd, mut); lg_ref = ref_logg(model_ref, edd)
    V = np.sqrt(10 ** lg_gen * R * KPC)[:, None] * 10 ** (dl / 2 + s * D.e1)
    sini = np.sqrt(1 - D.ci ** 2); qt = np.sqrt(D.ci ** 2 + 0.09 * sini ** 2)
    smv = (sq[:, None] if sm == "sq" else sm)
    ex = (1 - qt) + epsd * np.cos(2 * D.ph) + smv * D.e2; ey = epsd * np.sin(2 * D.ph) + smv * D.e3
    qo = np.clip(1 - np.hypot(ex, ey), 0.05, 1.0)
    sWv = (1.0 / snr[:, None]) if sW == "snr" else 0.0
    Wm = 2 * V * sini / K / 1e3 * (1 + sWv * D.e4)
    Wm = np.maximum(Wm, 1.0)
    acc = np.ones_like(Wm, bool)
    if det == "peak": acc &= snr[:, None] * (W[:, None] / Wm) + D.e5 >= 4.0
    elif det == "alfalfa": acc &= SN[:, None] * np.sqrt(W[:, None] / Wm) + D.e5 >= np.minimum(6.5, SN)[:, None]
    if beta > 0: acc &= D.u <= qt ** beta
    i_hat = incl(qo, 0.30); Vh = K * Wm / (2 * np.sin(np.radians(i_hat))) * 1e3
    res = np.log10(Vh * Vh / (R[:, None] * KPC)) - lg_ref[:, None]
    cnt = acc.sum(1); short = int((cnt < nrep).sum())
    order = np.argsort(~acc, axis=1, kind="stable")[:, :nrep]
    pick = np.take_along_axis(res, order, 1)                                       # (n, nrep): first nrep accepted
    if single: return pick[:, 0], short
    meds = np.median(pick, axis=0)
    return float(meds.mean()), short, meds

def solve(target, cor, model_gen, model_ref, D):
    lo, hi = -1.5, 0.6
    flo, sh = simulate(lo, cor, model_gen, model_ref, D)[:2]; fhi = simulate(hi, cor, model_gen, model_ref, D)[0]
    if not (flo <= target <= fhi): return float("nan"), sh
    while hi - lo > 0.002:
        mid = 0.5 * (lo + hi)
        if simulate(mid, cor, model_gen, model_ref, D)[0] < target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi), sh

def obs_median(model, edd):
    r = logobs - ref_logg(model, edd)
    if edd:   # the observed g is unchanged; only the reference moves (gas read high)
        pass
    return float(np.median(r))

# ------------------------------------------------------------ K-ident
IDENT = (0.0, 0.0, 0.0, 0, "none", 0.0, False)
D0 = Draws(1)
RES["K_ident"] = {}
for ft in FOOTS:
    t = obs_median(ft, False); ds, _ = solve(t, IDENT, ft, ft, D0)
    ok = abs(ds - t) <= 0.02; ok_all &= ok
    RES["K_ident"][ft] = dict(obs=t, dstar=ds, ok=ok)
    P(f"K-ident [{ft}]: observed {t:+.4f} -> delta* {ds:+.4f} -> {'PASS' if ok else 'FAIL'}")

# ------------------------------------------------------------ K-plant (and the MUTATE bite)
SELMAX = (0.10, 0.10, "sq", "snr", "alfalfa", 1.12, True)
RES["K_plant"] = {}
kp_ok = True
for dtrue in (0.0, -0.50):
    rec = []
    for k in range(20):
        Dp = Draws(1000 + k)
        sample, _ = simulate(dtrue, SELMAX, "canonical", "canonical", Dp, nrep=1, single=True, mut=MUT)   # D2: only the pseudo-sample is mutated
        ds, _ = solve(float(np.median(sample)), SELMAX, "canonical", "canonical", Draws(5000 + k))
        rec.append(ds - dtrue)
    rec = np.array(rec); ok = abs(np.nanmean(rec)) <= 0.03 and np.isfinite(rec).all()
    kp_ok &= ok
    RES["K_plant"][f"{dtrue:+.2f}"] = dict(mean_bias=float(np.nanmean(rec)), sd=float(np.nanstd(rec)), ok=bool(ok))
    P(f"K-plant canonical, most selective corner, delta_true {dtrue:+.2f}: mean (delta* - true) {np.nanmean(rec):+.4f} "
      f"(sd {np.nanstd(rec):.3f}, 20 samples) -> {'PASS' if ok else 'FAIL'}")
RES["K_plant_ok"] = bool(kp_ok)
if MUT:
    P(f"MUTATE: generator planted Newton, recovery keeps the law -> K-plant {'PASS (mutant NOT caught)' if kp_ok else 'FAIL (mutant caught)'}")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if not kp_ok else 0)
ok_all &= kp_ok

# ------------------------------------------------------------ the corner grid, per footing
GRID = dict(s=(0.025, 0.05, 0.10), epsd=(0.0, 0.05, 0.10), sm=(0.02, "sq"), sW=(0, "snr"),
            det=("none", "peak", "alfalfa"), beta=(0.0, 0.70, 1.12), edd=(False, True))
CENTRAL = (0.05, 0.05, 0.02, "snr", "peak", 0.0, True)
corners = list(itertools.product(*GRID.values()))
def cname(c): return f"s{c[0]} eps{c[1]} sm{c[2]} sW{c[3]} det={c[4]} beta{c[5]} edd={'on' if c[6] else 'off'}"
RES["foot"] = {}
for ft in FOOTS:
    t0 = time.time(); rows_out = []
    obs_base = obs_median(ft, False); ci = R10J["hud"][ft]["ci"]
    for ci_, c in enumerate(corners):
        D = Draws(20261210 + ci_)
        t = obs_median(ft, c[6]); ds, sh = solve(t, c, ft, ft, D)
        rows_out.append(dict(corner=list(c), obs=t, dstar=ds, short=sh))
    good = [r for r in rows_out if r["short"] == 0 and np.isfinite(r["dstar"])]
    best = max(good, key=lambda r: r["dstar"]); worst = min(good, key=lambda r: r["dstar"])
    cen = [r for r in rows_out if tuple(r["corner"]) == CENTRAL][0]
    # mapped interval at the best corner and at the central corner
    def mapped(r):
        c = tuple(r["corner"]); sh_ = r["obs"] - obs_base; D = Draws(20261210 + corners.index(c))
        return [solve(ci[0] + sh_, c, ft, ft, D)[0], solve(ci[1] + sh_, c, ft, ft, D)[0]]
    best["ci"] = mapped(best); cen["ci"] = mapped(cen)
    lift = best["dstar"] - obs_base
    word = ("NOT EVALUABLE" if not ok_all else "CLOSES" if best["dstar"] >= -0.10 else
            "PARTIAL" if lift >= 0.05 else "DOES NOT MOVE")
    # one-factor effects from central (information)
    onef = {}
    for k_i, (key, vals) in enumerate(GRID.items()):
        for v in vals:
            c = list(CENTRAL); c[k_i] = v; c = tuple(c)
            r = [x for x in rows_out if tuple(x["corner"]) == c][0]
            onef[f"{key}={v}"] = r["dstar"] - cen["dstar"]
    RES["foot"][ft] = dict(observed=obs_base, central=cen, best=best, worst=worst, lift=lift, word=word,
                           n_corners=len(corners), n_good=len(good), one_factor=onef, all=rows_out,
                           info_plus_raw10_posthoc=(-0.358 if ft == "canonical" else -0.396) + lift)
    P(f"\n[{ft}] observed {obs_base:+.4f} [{ci[0]:+.3f}, {ci[1]:+.3f}] ({len(good)}/{len(corners)} corners usable; {time.time()-t0:.0f} s)")
    P(f"  central  {cname(CENTRAL)}: delta* {cen['dstar']:+.4f} [{cen['ci'][0]:+.3f}, {cen['ci'][1]:+.3f}]")
    P(f"  best     {cname(best['corner'])}: delta* {best['dstar']:+.4f} [{best['ci'][0]:+.3f}, {best['ci'][1]:+.3f}]  lift {lift:+.4f}")
    P(f"  worst    {cname(worst['corner'])}: delta* {worst['dstar']:+.4f}")
    P("  one-factor shifts from central: " + ", ".join(f"{k} {v:+.3f}" for k, v in onef.items()))
    P(f"  information: best lift on RAW10's post hoc all-favourable corner -> {RES['foot'][ft]['info_plus_raw10_posthoc']:+.3f}")
    P(f"  WORD G10c-DATA [{ft}]: {word}")

# ------------------------------------------------------------ LCDM like for like
RES["lcdm"] = {}
P("\nLCDM like for like (same forward model, LCDM reference; same corners):")
for ft in FOOTS:
    for lab in ("central", "best", "worst"):
        c = tuple(RES["foot"][ft][lab]["corner"]); D = Draws(777)
        for m in LREF:
            t = obs_median(m, c[6]); ds, sh = solve(t, c, m, m, D)
            RES["lcdm"].setdefault(ft, {}).setdefault(lab, {})[m] = dict(obs=t, dstar=ds, short=sh,
                word=("FITS" if ds >= -0.10 else "FAILS LOW"))
        v = RES["lcdm"][ft][lab]
        P(f"  [{ft} {lab:7s}] " + "; ".join(f"{m} {v[m]['obs']:+.3f}->{v[m]['dstar']:+.3f} {v[m]['word']}" for m in v))

RES["controls_all_pass"] = bool(ok_all)
P(f"\nControls (K0, K-ident, K-plant): {'ALL PASS' if ok_all else 'FAIL'}. MUTATE run separately (MUTATE=1).")
P("Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED; footings never pooled.")
for ft in FOOTS: RES["foot"][ft].pop("all_short", None)
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
