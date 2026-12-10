"""AGE1: a finite response time of the medium. KMS1's relaxation tau dQ/dt + Q = Q_law in each galaxy's own clock; the
built fraction f of the phantom follows the galaxy's assembly history. Criteria: FROZEN_CRITERIA.md (origin d17aff87fb).
Rows: LAW2's build() (raw HUDs, FRIDA, AGC 114905, SPARC R5) cached in age1_rows.json; G10a / G10b: SRF2's PD1 capture
(faithful PD1 grade, per-galaxy Upsilon refit) with each galaxy's phantom times f.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B age1.py [--mutate]
Information only; adopts nothing; changes no gate word (Carl's decision). kappa = 1/2 and 5.41 FITTED. Footings never
pooled. No network."""
import os, sys, json, math, signal, time, io, contextlib
import numpy as np
from scipy.stats import spearmanr

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
LOG = []
def P(s=""): print(s, flush=True); LOG.append(str(s))
RES = dict(mutate=MUT, checks={}, lines="information only; adopts nothing; changes no gate word (Carl's decision); "
           "kappa = 1/2 and 5.41 FITTED; footings never pooled")
CKPT = os.path.join(HERE, f"age1{TAG}_ckpt.json")
def dump(fn):
    json.dump(RES, open(fn, "w"), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else
              (bool(o) if isinstance(o, np.bool_) else (o.tolist() if isinstance(o, np.ndarray) else str(o))))
def on_term(sig, frm):
    RES["interrupted"] = time.time() - T0; dump(CKPT); open(CKPT[:-5] + ".out", "w").write("\n".join(LOG) + "\n"); sys.exit(3)
signal.signal(signal.SIGTERM, on_term)
def check(name, ok, msg):
    RES["checks"][name] = dict(ok=bool(ok), msg=msg); P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")

# ------------------------------------------------------------------ constants (SI)
G = 6.674e-11; MSUN = 1.98892e30; KPC = 3.0857e19; C = 2.99792458e8; YR = 3.15576e7; GYR = 1e9 * YR
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0MUL = 10.0 if MUT else 1.0
CK = {"TK0": {"canonical": 0.834e3, "alt": 0.895e3}, "TK9": {"canonical": 4.9e-2, "alt": 5.3e-2}}   # m/s
TAUS = ["TH", "TC", "TA", "TG", "TD", "TO", "TL", "TK0", "TK9"]
OM = 0.315
def nu(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)

def H0_of(a0, c=C): return 5.79 * a0 / c
def t_U(a0, c=C):
    OL = 1 - OM; return 2.0 / (3.0 * H0_of(a0, c) * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM))
def tau_of(tid, Mb_msun, R_kpc, a0, foot, U=(1.0, 1.0, 1.0)):
    """tau in seconds-equivalent of the unit system U = (L, T, M) factors; returned divided by T so the caller compares
    with t_a in the same unit. Unit-free check: f must not change with U."""
    Lu, Tu, Mu = U
    Gs = G * Mu * Tu ** 2 / Lu ** 3; cs = C * Tu / Lu; a = a0 * Tu ** 2 / Lu
    M = np.asarray(Mb_msun, float) * MSUN / Mu; R = np.asarray(R_kpc, float) * KPC / Lu
    H0 = H0_of(a, cs); one = np.ones(np.broadcast(M, R).shape)
    if tid == "TH": return one / H0
    if tid == "TC": return one * cs / a
    if tid == "TA": return one * a / (cs * H0 ** 2)
    if tid == "TG": return one * math.sqrt(8 * math.pi / 3) / H0
    if tid == "TD": return (Gs * M / a ** 3) ** 0.25 * one
    if tid == "TO": return 2 * math.pi * (Gs * M / a ** 3) ** 0.25 * one
    if tid == "TL": return np.sqrt(Gs * M / a) / cs * one
    if tid in ("TK0", "TK9"): return R / (CK[tid][foot] * Tu / Lu) * one
    raise ValueError(tid)
def tU_units(a0, U):
    Lu, Tu, Mu = U; return t_U(a0 * Tu ** 2 / Lu, C * Tu / Lu)

def f_shape(x, shape):
    x = np.asarray(x, float)
    if shape == "step": return -np.expm1(-x)
    if shape == "ramp":
        with np.errstate(all="ignore"):
            big = 1.0 - (-np.expm1(-x)) / np.maximum(x, 1e-300)
        small = x / 2 - x * x / 6 + x ** 3 / 24
        return np.where(x < 1e-4, small, big)
    raise ValueError(shape)
def f_bath(tau, tg): return 1.0 / (1.0 + tau / (2.0 * tg))

# ------------------------------------------------------------------ rows (LAW2's build, cached)
ROWF = os.path.join(HERE, "age1_rows.json")
if not os.path.exists(ROWF):
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
    with contextlib.redirect_stdout(io.StringIO()):
        import law2_core as L2
        rows = L2.build()
    keep = [dict(group=r["group"], name=r["name"], R_kpc=float(r["R_kpc"]), Mb=float(r["Mb"]), Ms=float(r["Ms"]),
                 Mgas=float(r["Mgas"]), rh=float(r["rh"]), gbar=float(r["gbar"]), gobs=float(r["gobs"]) if r["gobs"] is not None else None,
                 D={k: float(v) for k, v in r["D"].items()}) for r in rows if r["group"] != "COMA"]
    json.dump(keep, open(ROWF, "w"), indent=0)
ROWS = json.load(open(ROWF))
GR = {}
for g in ("HUD", "FRIDA", "AGC114905", "SPARC"):
    GR[g] = [r for r in ROWS if r["group"] == g]
P(f"AGE1{TAG}: finite response medium. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")
P("rows: " + ", ".join(f"{g} {len(v)}" for g, v in GR.items()))

# colours on RAW10's one DR10 chain
MEAS = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_meas.json")))
def gr_of(m):
    im = m.get("img") or {}
    if not im.get("ok") or im.get("fg", 0) <= 0 or im.get("fr", 0) <= 0: return None
    E = m["ebv"]; return -2.5 * math.log10(im["fg"] / im["fr"]) - (3.214 - 2.165) * E
COL = {}
for k, m in MEAS.items():
    v = gr_of(m)
    if v is not None: COL[m["name"].replace("_", " ") if m["kind"] != "sparc" else m["name"]] = (m["kind"], v)
P(f"DR10 g-r on one chain: HUD {sum(1 for v in COL.values() if v[0]=='hud')}, SPARC {sum(1 for v in COL.values() if v[0]=='sparc')}, "
  f"AGC 114905 {sum(1 for v in COL.values() if v[0]=='agc114905')}")

# SRF2's PD1 capture (175 SPARC)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "SRF2_speed_free_symbolic_regression"))
with contextlib.redirect_stdout(io.StringIO()):
    import srf2_core as SC
    DD = SC.Data(mut=MUT)
CAT = SC.K.load_sparc_cat()
SP175 = []
for nm in DD.names_sp:
    r = DD.sraw[nm]; Ms = 0.5 * r["L36"] * 1e9; Mg = 1.33 * r["MHI"] * 1e9
    SP175.append(dict(name=nm, Ms=Ms, Mgas=Mg, Mb=Ms + Mg, rh=r["Reff"], Rpts=np.asarray(DD.CAPS["canonical"][nm][0]["R"], float)))

# ------------------------------------------------------------------ proxies
def sig_star(Ms, rh): return Ms / (2 * math.pi * rh * rh)
spx = np.log10([r["Mb"] for r in GR["SPARC"]]); spy = np.log10([sig_star(r["Ms"], r["rh"]) for r in GR["SPARC"]])
RIDGE = np.polyfit(spx, spy, 1)
def ss_of(Ms, Mb, rh): return sig_star(Ms, rh) / 10 ** np.polyval(RIDGE, math.log10(Mb))
def proxies(r):
    p = dict(fs=r["Ms"] / r["Mb"], ss=ss_of(r["Ms"], r["Mb"], r["rh"]))
    c = COL.get(r["name"]); p["gr"] = c[1] if c else None
    return p
MED = dict(fs=float(np.median([r["Ms"] / r["Mb"] for r in GR["SPARC"]])),
           ss=float(np.median([ss_of(r["Ms"], r["Mb"], r["rh"]) for r in GR["SPARC"]])))
P(f"ridge log Sigma_star = {RIDGE[0]:.3f} log M_b + {RIDGE[1]:.3f} (SPARC R5); SPARC medians fs {MED['fs']:.3f}, ss {MED['ss']:.3f}")
RES["ridge"] = RIDGE.tolist(); RES["proxy_medians"] = MED

MAPS = {"M1": ("fs", 1.0), "M2a": ("ss", 0.5), "M2b": ("ss", 1.0), "M2c": ("ss", 2.0)}
def t_assembly(mp, p, tU, med=MED, tmax_mult=1.0):
    """t_a in the unit of tU; None if the proxy is missing"""
    tm = tU * tmax_mult
    if mp in MAPS:
        k, pw = MAPS[mp]; return tm * min(1.0, (p[k] / med[k]) ** pw)
    if mp == "M3":
        if p["gr"] is None: return None
        age_gyr = 10 ** (math.log10(0.3) + p["gr"] * (math.log10(10 / 0.3) / 0.6))
        return min(tm, age_gyr * GYR * (tU / t_U_SI_ref))
    raise ValueError(mp)

def member_f(mp, shape, tid, r, foot, a0, U=(1.0, 1.0, 1.0), p=None, med=MED, R_kpc=None):
    p = p or proxies(r); tU = tU_units(a0, U)
    tau = tau_of(tid, r["Mb"], r["R_kpc"] if R_kpc is None else R_kpc, a0, foot, U)
    if mp == "M4":
        tg = tU * r["Mb"] / max(r["Ms"], 1e-30); return f_bath(tau, tg)
    ta = t_assembly(mp, p, tU, med)
    if ta is None: return None
    return f_shape(ta / tau, shape)

def members():
    out = []
    for mp in ("M1", "M2a", "M2b", "M2c"):
        for sh in ("step", "ramp"):
            for tid in TAUS: out.append((mp, sh, tid))
    for tid in TAUS: out.append(("M4", "bath", tid))
    return out
MEMB = members(); MEMB3 = [("M3", sh, tid) for sh in ("step", "ramp") for tid in TAUS]

# ------------------------------------------------------------------ graders
def dprime(r, foot, f, a0):
    gN = r["gbar"]; n = float(nu(gN / a0))
    if MUT or a0 != A0[foot]:
        D = math.log10(r["gobs"] / (gN * n))
    else:
        D = r["D"][foot]
    return D + math.log10(n / (1.0 + f * (n - 1.0)))

def boot_med(x, nb=2000, seed=7):
    x = np.asarray(x, float); rng = np.random.default_rng(seed)
    b = np.median(x[rng.integers(0, x.size, (nb, x.size))], axis=1); return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))

LO_HI = None
def g10ab(foot, fgal):
    """faithful PD1 grade with each galaxy's phantom times f (array per galaxy, or per point); returns rms, median Upsilon,
    per-galaxy Upsilon"""
    new, wn, ups = [], [], []
    for i, g in enumerate(DD.P[foot]):
        fx = fgal[i]
        fx = np.asarray(fx, float).reshape(-1, 1) if np.ndim(fx) else float(fx)
        up = g["lt"] - np.log10(np.maximum(g["n"] + fx * g["ph"], 1e-300))
        sh = np.where(g["OK"], up, 0)
        s2 = (g["W"] * sh ** 2).sum(0); cr = (2 * g["W"] * g["r0"] * sh).sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            kn = int(np.argmin((g["E0"] + s2 + cr) / np.maximum(g["EN"], 1e-300)))
        new.append(g["E0"][kn] + s2[kn] + cr[kn]); wn.append(g["EN"][kn]); ups.append(DD.UPS[kn])
    return float(np.sqrt(sum(new) / sum(wn))), float(np.median(ups)), np.array(ups, float)
vfl = np.array([CAT[n]["Vflat"] for n in DD.names_sp]); good = np.array([CAT[n]["Q"] <= 2 and CAT[n]["inc"] >= 30 for n in DD.names_sp])
LO, HI = good & (vfl > 0) & (vfl < 100), good & (vfl > 150)
QX11_T = {"canonical": 0.170, "alt": 0.090}
BASE = {}
for foot in FOOT:
    rms0, um0, u0 = g10ab(foot, np.ones(len(DD.names_sp)))
    BASE[foot] = dict(rms=rms0, um=um0, t0=float(np.median(u0[LO]) - np.median(u0[HI])))
def g10b_word(t, foot):
    fb = abs(QX11_T[foot]) <= 0.15
    ok = abs(t) <= 0.15
    if fb: return "PASSES" if ok else "FAILS (worse than form B)"
    return "PASSES" if ok else ("FAILS (as form B)" if abs(t) <= abs(QX11_T[foot]) + 1e-12 else "FAILS (worse than form B)")

def sp175_f(mp, sh, tid, foot, a0, U=(1.0, 1.0, 1.0), med=MED, jit=None):
    out = []
    for k, s in enumerate(SP175):
        r = dict(s, name=s["name"])
        if jit is not None: r = jit(r, k + 10000)
        r["Mb"] = r["Ms"] + r["Mgas"]
        if tid in ("TK0", "TK9"):
            out.append(np.array([member_f(mp, sh, tid, dict(r, R_kpc=R), foot, a0, U, med=med, R_kpc=R) for R in s["Rpts"]], float))
        else:
            out.append(member_f(mp, sh, tid, dict(r, R_kpc=float(np.mean(s["Rpts"][-3:]))), foot, a0, U, med=med))
    return out

def grade_member(mb, foot, a0=None, U=(1.0, 1.0, 1.0), med=MED, jit=None, rows=None, full=True, pd1=True):
    a0 = A0[foot] * A0MUL if a0 is None else a0
    mp, sh, tid = mb; rows = rows or GR; res = {}
    for g in ("HUD", "FRIDA", "AGC114905", "SPARC"):
        d, fs = [], []
        for k, r in enumerate(rows[g]):
            rr = jit(r, k) if jit else r
            if jit: rr = dict(rr, Mb=rr["Ms"] + rr["Mgas"])
            f = member_f(mp, sh, tid, rr, foot, a0, U, med=med)
            if f is None: continue
            f = float(np.clip(f, 0.0, 1.0)); fs.append(f); d.append(dprime(r, foot, f, a0))
        res[g] = dict(n=len(d), med=float(np.median(d)) if d else None, fmed=float(np.median(fs)) if fs else None, d=d)
    hud = res["HUD"]["med"]
    res["lift"] = None if hud is None else hud - float(np.median([dprime(r, foot, 1.0, a0) for r in rows["HUD"]]))
    reach = lambda g: res[g]["med"] is not None and res[g]["med"] >= -0.10
    res["G10c_HUD"] = reach("HUD"); res["G10c_FRIDA"] = reach("FRIDA"); res["G10c_AGC"] = reach("AGC114905")
    res["G10c_CLOSES"] = res["G10c_HUD"] and res["G10c_FRIDA"] and res["G10c_AGC"]
    if pd1 and mp != "M3":
        fg = sp175_f(mp, sh, tid, foot, a0, U, med, jit)
        rms, um, ups = g10ab(foot, fg)
        t = QX11_T[foot] + (float(np.median(ups[LO]) - np.median(ups[HI])) - BASE[foot]["t0"])
        res.update(pd1_rms=rms, ups_med=um, G10a="PASSES" if (rms <= 0.066 and 0.5 <= um <= 0.8) else "FAILS", G10b_t=t,
                   G10b=g10b_word(t, foot), sp175_fmin=float(min(np.min(x) for x in fg)),
                   sp175_frac_below_099=float(np.mean([np.min(x) < 0.99 for x in fg])))
    else:
        res.update(G10a="NOT GRADABLE (M3: no colour for 139 of 175 SPARC)" if mp == "M3" else None)
    if mp == "M3":
        # 36 colour SPARC rows' shift (information)
        sh_ = []
        for r in rows["SPARC"]:
            if r["name"] in COL:
                f = member_f(mp, sh, tid, r, foot, a0, U, med=med); sh_.append(dprime(r, foot, f, a0) - dprime(r, foot, 1.0, a0))
        res["M3_sparc_colour_rows"] = dict(n=len(sh_), med_shift=float(np.median(sh_)) if sh_ else None, max_shift=float(np.max(sh_)) if sh_ else None)
    # A6 fixed: f from 0.1 to 0.9 must span >= 0.20 dex of the proxy
    if mp in MAPS:
        x1, x9 = {"step": (-math.log(0.9), -math.log(0.1)), "ramp": (0.2035, 9.9999)}[sh]
        res["A6_width_dex"] = math.log10(x9 / x1) / MAPS[mp][1]
    elif mp == "M4":
        res["A6_width_dex"] = math.log10(81.0)          # tau/(2 t_g) from 1/9 to 9, t_g linear in 1/fs
    else:
        res["A6_width_dex"] = math.log10(-math.log(0.1) / -math.log(0.9)) / (math.log10(10 / 0.3) / 0.6)   # in mag
    res["A6"] = res["A6_width_dex"] >= 0.20
    if not full:
        for g in ("HUD", "FRIDA", "AGC114905", "SPARC"): res[g].pop("d", None)
    return res

def word_of(res):
    if res.get("G10a") != "PASSES" or not res.get("A6") or "worse" in str(res.get("G10b")): return "NONE"
    if res["G10c_CLOSES"]: return "CLOSES"
    if res["lift"] is not None and res["lift"] >= 0.10: return "MOVES"
    return "NONE"

t_U_SI_ref = None
def set_tref(foot): global t_U_SI_ref; t_U_SI_ref = t_U(A0[foot] * A0MUL)

# ================================================================== run
for foot in FOOT:
    a0 = A0[foot] * A0MUL; set_tref(foot)
    P(f"\n[{foot}] a0 {a0:.4e}; H0 {H0_of(a0) * KPC * 1e3 / 1e3:.2f} km/s/Mpc; t_U {t_U(a0) / GYR:.2f} Gyr; "
      f"TH {1 / H0_of(a0) / GYR:.2f} TC {C / a0 / GYR:.1f} TA {a0 / (C * H0_of(a0) ** 2) / GYR:.3f} TG {math.sqrt(8 * math.pi / 3) / H0_of(a0) / GYR:.2f} Gyr; "
      f"TD(1e9) {float(tau_of('TD', 1e9, 1, a0, foot)) / GYR * 1e3:.1f} Myr; TO(1e9) {float(tau_of('TO', 1e9, 1, a0, foot)) / GYR * 1e3:.0f} Myr; "
      f"TK0(R 8 kpc) {float(tau_of('TK0', 1e9, 8, a0, foot)) / GYR:.1f} Gyr")
    P(f"  PD1 baseline rms {BASE[foot]['rms']:.5f} (record {0.05627 if foot == 'canonical' else 0.05583}), median Upsilon {BASE[foot]['um']:.3f}, "
      f"PD1 tilt {BASE[foot]['t0']:+.3f}")
RES["base"] = BASE

# ------------------------------------------------------------------ pre-checks
P("\n== PRE-CHECKS (information; decide nothing alone)")
PC = {}
hud = GR["HUD"]
lmb = np.log10([r["Mb"] for r in hud])
for foot in FOOT:
    d = np.array([r["D"][foot] for r in hud]); pc = {}
    for k in ("fs", "ss", "gr"):
        vals = [proxies(r)[k] for r in hud]; m = np.array([v is not None for v in vals])
        x = np.array([v if v is not None else np.nan for v in vals], float)
        if k != "gr": x = np.log10(x)
        rho, p = spearmanr(x[m], d[m])
        # partial on log Mb: residuals of rank regressions
        def rres(a, b):
            from scipy.stats import rankdata
            ra, rb = rankdata(a), rankdata(b); c = np.polyfit(rb, ra, 1); return ra - np.polyval(c, rb)
        pr, pp = spearmanr(rres(x[m], lmb[m]), rres(d[m], lmb[m]))
        pc[k] = dict(n=int(m.sum()), rho=float(rho), p=float(p), partial_rho=float(pr), partial_p=float(pp))
        P(f"  P1 [{foot}] HUD Delta vs {k}: n {m.sum()}, rho {rho:+.3f} (p {p:.3f}); partial on log M_b {pr:+.3f} (p {pp:.3f})")
    PC.setdefault("P1", {})[foot] = pc
# P2 requirement inversion
for foot in FOOT:
    a0 = A0[foot]; out = {}
    for g in ("HUD", "FRIDA", "SPARC"):
        fr, xr = [], []
        for r in GR[g]:
            n = float(nu(r["gbar"] / a0)); fq = (10 ** r["D"][foot] * n - 1) / (n - 1); fq = min(max(fq, 0.0), 1.0)
            fr.append(fq); xr.append(-math.log(max(1 - fq, 1e-12)))
        out[g] = dict(f_req_med=float(np.median(fr)), x_req_med=float(np.median(xr)), frac_f_req_below_05=float(np.mean(np.array(fr) < 0.5)))
    # SPARC: the x at which a uniform f shifts the SPARC R5 median by 0.02 dex
    for xs in np.geomspace(0.1, 20, 400):
        f = -math.expm1(-xs); sh = np.median([dprime(r, foot, f, a0) - r["D"][foot] for r in GR["SPARC"]])
        if sh <= 0.02: out["SPARC_x_for_002"] = float(xs); break
    out["needed_logta_contrast_dex"] = math.log10(out.get("SPARC_x_for_002", float("nan")) / max(out["HUD"]["x_req_med"], 1e-12))
    PC.setdefault("P2", {})[foot] = out
    P(f"  P2 [{foot}] required built fraction: HUD median f_req {out['HUD']['f_req_med']:.3f} (x_req {out['HUD']['x_req_med']:.3f}; "
      f"{out['HUD']['frac_f_req_below_05']:.0%} need f < 0.5); FRIDA {out['FRIDA']['f_req_med']:.3f}; SPARC needs x >= "
      f"{out.get('SPARC_x_for_002', float('nan')):.2f} for <= 0.02 dex; needed t_a contrast HUD vs SPARC >= {out['needed_logta_contrast_dex']:.2f} dex")
# P3 cosmic-age bound for global taus
for foot in FOOT:
    a0 = A0[foot]; tu = t_U(a0); o = {}
    for tid in ("TH", "TC", "TA", "TG"):
        x = tu / float(tau_of(tid, 1e9, 1, a0, foot)); f = -math.expm1(-x)
        sh = float(np.median([dprime(r, foot, f, a0) - r["D"][foot] for r in GR["SPARC"]]))
        o[tid] = dict(x_max=x, f_max=f, sparc_min_shift=sh)
        P(f"  P3 [{foot}] {tid}: x_max = t_U / tau = {x:.3f}, f_max {f:.3f}: even the oldest SPARC galaxy shifts the R5 median by >= {sh:+.3f} dex")
    PC.setdefault("P3", {})[foot] = o
# P4 AUC
def auc(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); return float(((a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()) / (a.size * b.size))
o = {}
for k in ("fs", "ss", "gr"):
    h = [proxies(r)[k] for r in GR["HUD"]]; s = [proxies(r)[k] for r in GR["SPARC"]]
    h = [v for v in h if v is not None]; s = [v for v in s if v is not None]
    a = auc(s, h); o[k] = dict(auc_sparc_above_hud=a, n_hud=len(h), n_sparc=len(s), med_hud=float(np.median(h)), med_sparc=float(np.median(s)))
    P(f"  P4 {k}: AUC(SPARC > HUD) {a:.3f} (n {len(s)} / {len(h)}); medians SPARC {np.median(s):.3f}, HUD {np.median(h):.3f}  [HISTKEY's bar ~0.83]")
PC["P4"] = o
# P5 physical consistency: colour ages of the HUDs vs the t_a a closing member needs
tu = t_U(A0["canonical"])
ages = [10 ** (math.log10(0.3) + proxies(r)["gr"] * (math.log10(10 / 0.3) / 0.6)) for r in GR["HUD"] if proxies(r)["gr"] is not None]
ss_t = [t_assembly("M2c", proxies(r), tu) / GYR for r in GR["HUD"]]
fs_t = [t_assembly("M1", proxies(r), tu) / GYR for r in GR["HUD"]]
PC["P5"] = dict(hud_colour_age_med_gyr=float(np.median(ages)), hud_colour_age_p16_p84=[float(np.percentile(ages, 16)), float(np.percentile(ages, 84))],
                hud_M2c_ta_med_gyr=float(np.median(ss_t)), hud_M1_ta_med_gyr=float(np.median(fs_t)))
P(f"  P5 HUD colour ages (M3 map) median {np.median(ages):.2f} Gyr [16-84 %: {np.percentile(ages, 16):.2f}-{np.percentile(ages, 84):.2f}]; "
  f"M2c t_a median {np.median(ss_t):.2f} Gyr; M1 t_a median {np.median(fs_t):.2f} Gyr (canonical t_U {tu / GYR:.2f})")
# sSFR re-check (file search on disk, names only)
hits = []
for base in ("real_research/data", "closure_2026_12_09/RAW10_g10c_raw_hi"):
    for dp, dn, fn in os.walk(os.path.join(REPO, base)):
        for x in fn:
            if any(s in x.lower() for s in ("sfr", "halpha", "galex", "nuv")): hits.append(os.path.relpath(os.path.join(dp, x), REPO))
PC["sSFR_files"] = hits[:20]
P(f"  sSFR re-check: files named sfr / halpha / galex / nuv under real_research/data and RAW10: {hits[:8] or 'none'}")
RES["prechecks"] = PC; dump(CKPT)

# ------------------------------------------------------------------ controls K0, unit-free, MUTATE m2
P("\n== CONTROLS")
for foot in FOOT:
    a0 = A0[foot] * A0MUL
    d0 = float(np.median([dprime(r, foot, 1.0, a0) for r in GR["HUD"]]))
    rms, um, ups = g10ab(foot, np.ones(len(DD.names_sp)))
    t = QX11_T[foot] + (float(np.median(ups[LO]) - np.median(ups[HI])) - BASE[foot]["t0"])
    ref = {"canonical": (-0.507, 0.05627), "alt": (-0.545, 0.05583)}[foot]
    if not MUT:
        check(f"K0_{foot}", abs(d0 - ref[0]) <= 0.0015 and abs(rms - ref[1]) <= 3e-5 and t == QX11_T[foot],
              f"f = 1 (tau -> 0): HUD median {d0:+.4f} (record {ref[0]}), PD1 rms {rms:.5f} (record {ref[1]}), G10b t {t:+.3f} = QX11 {QX11_T[foot]:+.3f}")
    # tau -> 0 limit through member_f itself
    r = GR["HUD"][0]; fz = f_shape(t_assembly("M2b", proxies(r), t_U(a0)) / 1e-30, "step")
    check(f"K0b_{foot}", abs(float(fz) - 1.0) <= 1e-12, f"tau = 1e-30 s gives f = {float(fz):.15f}")
# unit shifts (r2)
U2 = (KPC, YR, MSUN)
mx = 0.0
for mb in MEMB[::3]:
    for r in GR["HUD"][:30] + GR["SPARC"][:30]:
        for foot in FOOT:
            set_tref(foot)
            a = member_f(*mb, r, foot, A0[foot] * A0MUL); b = member_f(*mb, r, foot, A0[foot] * A0MUL, U=U2)
            mx = max(mx, abs(float(a) - float(b)) / max(abs(float(a)), 1e-300))
check("R2_units", mx <= 1e-9, f"max relative change of f under (L, T, M) = (kpc, yr, Msun): {mx:.1e}")

# ------------------------------------------------------------------ members
P("\n== MEMBERS (81 graded + 18 M3 information per footing)")
GRADES = {}
for foot in FOOT:
    set_tref(foot); GRADES[foot] = {}
    for mb in MEMB + MEMB3:
        r = grade_member(mb, foot, full=False); r["word"] = word_of(r) if mb[0] != "M3" else ("MOVES (information: cannot CLOSE)" if (r["lift"] or 0) >= 0.10 else "NONE")
        GRADES[foot]["/".join(mb)] = r
        P(f"  [{foot}] {'/'.join(mb):18s} HUD {r['HUD']['med']:+.3f} (lift {r['lift']:+.3f}, f {r['HUD']['fmed']:.3f}) FRIDA "
          f"{(r['FRIDA']['med'] if r['FRIDA']['med'] is not None else float('nan')):+.3f} AGC {(r['AGC114905']['med'] if r['AGC114905']['med'] is not None else float('nan')):+.3f} "
          f"SPARC R5 {r['SPARC']['med']:+.3f} (f {r['SPARC']['fmed']:.3f}) | G10a {r.get('G10a')} "
          + (f"rms {r['pd1_rms']:.4f} Ups {r['ups_med']:.2f} G10b t {r['G10b_t']:+.3f} " if 'pd1_rms' in r else "")
          + f"A6 {r['A6']} -> {r['word']}")
    dump(CKPT)
RES["grades"] = GRADES

def foot_word(foot):
    ws = [g["word"] for k, g in GRADES[foot].items() if not k.startswith("M3")]
    return "CLOSES" if "CLOSES" in ws else ("MOVES" if "MOVES" in ws else "NO")
PRE = {f: foot_word(f) for f in FOOT}
P(f"\n  pre-null word: {PRE}")
best = {}
for foot in FOOT:
    ok = [(k, g) for k, g in GRADES[foot].items() if not k.startswith("M3") and g.get("G10a") == "PASSES"]
    k, g = max(ok, key=lambda kg: kg[1]["HUD"]["med"]) if ok else (None, None)
    best[foot] = dict(member=k, HUD=g["HUD"]["med"] if g else None, lift=g["lift"] if g else None, word=g["word"] if g else None)
    kk, gg = max(GRADES[foot].items(), key=lambda kg: kg[1]["HUD"]["med"])
    best[foot]["max_HUD_any"] = dict(member=kk, HUD=gg["HUD"]["med"], G10a=gg.get("G10a"), rms=gg.get("pd1_rms"))
    P(f"  [{foot}] best G10a-passing member {k}: HUD {best[foot]['HUD']:+.3f} (lift {best[foot]['lift']:+.3f}); highest HUD of any member {kk} {gg['HUD']['med']:+.3f} "
      f"(G10a {gg.get('G10a')}, rms {gg.get('pd1_rms')})")
RES["best"] = best

# ------------------------------------------------------------------ look-elsewhere: tau scan
P("\n== LOOK-ELSEWHERE (tau): global tau grid 1e5-1e13 yr, 0.02 dex; window where a member would MOVE or CLOSE")
TG_GRID = 10 ** np.arange(5, 13.0001, 0.02) * YR
SCAN = {}
for foot in FOOT:
    a0 = A0[foot] * A0MUL; set_tref(foot); SCAN[foot] = {}
    for mp, sh in [(m, s) for m in ("M1", "M2a", "M2b", "M2c") for s in ("step", "ramp")] + [("M4", "bath")]:
        win_m, win_c, hudmax = 0, 0, -9
        for tv in TG_GRID:
            CK_TMP = tv
            def fx(r, ta_only=False):
                p = proxies(r); tU = t_U(a0)
                if mp == "M4": return f_bath(tv, tU * r["Mb"] / max(r["Ms"], 1e-30))
                return float(f_shape(t_assembly(mp, p, tU) / tv, sh))
            dh = np.median([dprime(r, foot, fx(r), a0) for r in GR["HUD"]])
            lift = dh - np.median([dprime(r, foot, 1.0, a0) for r in GR["HUD"]]); hudmax = max(hudmax, dh)
            if lift < 0.10: continue
            fg = []
            for s in SP175:
                rr = dict(s, R_kpc=0.0); fg.append(fx(rr))
            rms, um, ups = g10ab(foot, fg)
            if rms <= 0.066 and 0.5 <= um <= 0.8:
                win_m += 1
                df = np.median([dprime(r, foot, fx(r), a0) for r in GR["FRIDA"]]); da = dprime(GR["AGC114905"][0], foot, fx(GR["AGC114905"][0]), a0)
                if dh >= -0.10 and df >= -0.10 and da >= -0.10: win_c += 1
        w = win_m * 0.02 / 8.0
        SCAN[foot][f"{mp}/{sh}"] = dict(moves_window_dex=win_m * 0.02, closes_window_dex=win_c * 0.02, p_one=w, p_any9=1 - (1 - w) ** 9, hud_max=float(hudmax))
        P(f"  [{foot}] {mp}/{sh}: MOVES window {win_m * 0.02:.2f} dex of 8 (chance one random tau {w:.3f}; any of 9 {1 - (1 - w) ** 9:.3f}); "
          f"CLOSES window {win_c * 0.02:.2f} dex; best HUD median over the grid {hudmax:+.3f}")
    dump(CKPT)
RES["tau_scan"] = SCAN

# ------------------------------------------------------------------ look-elsewhere: proxy permutations (only if a word is MOVES or CLOSES)
PERM = {}
for foot in FOOT:
    if PRE[foot] == "NO":
        PERM[foot] = "not run (no member moves)"; continue
    a0 = A0[foot] * A0MUL; set_tref(foot)
    movers = [tuple(k.split("/")) for k, g in GRADES[foot].items() if g["word"] in ("MOVES", "CLOSES")]
    pool = GR["HUD"] + SP175
    fsv = np.array([r["Ms"] / r["Mb"] for r in pool]); ssv = np.array([ss_of(r["Ms"], r["Mb"], r["rh"]) for r in pool])
    rng = np.random.default_rng(20261209); nhit = 0; NP = 200
    for it in range(NP):
        pf, ps = rng.permutation(fsv), rng.permutation(ssv); hit = False
        for mp, sh, tid in movers:
            def fx(i, r, R):
                p = dict(fs=pf[i], ss=ps[i], gr=None); tU = t_U(a0); tau = tau_of(tid, r["Mb"], R, a0, foot)
                if mp == "M4": return float(f_bath(tau, tU / pf[i]))
                return float(f_shape(t_assembly(mp, p, tU) / tau, sh))
            dh = np.median([dprime(r, foot, fx(i, r, r["R_kpc"]), a0) for i, r in enumerate(GR["HUD"])])
            lift = dh - np.median([dprime(r, foot, 1.0, a0) for r in GR["HUD"]])
            if lift < 0.10: continue
            n0 = len(GR["HUD"])
            fg = [fx(n0 + j, s, float(np.mean(s["Rpts"][-3:]))) for j, s in enumerate(SP175)]
            rms, um, _ = g10ab(foot, fg)
            if rms <= 0.066 and 0.5 <= um <= 0.8: hit = True; break
        nhit += hit
    PERM[foot] = dict(n=NP, movers=len(movers), rate=nhit / NP)
    P(f"  PERMUTATION [{foot}]: {nhit} of {NP} proxy shuffles give a MOVES member (rate {nhit / NP:.3f})")
RES["perm"] = PERM; dump(CKPT)

# ------------------------------------------------------------------ red team r1: jitter (movers only)
RT = {}
for foot in FOOT:
    if PRE[foot] == "NO": RT[foot] = "not run (no member moves)"; continue
    set_tref(foot); movers = [tuple(k.split("/")) for k, g in GRADES[foot].items() if g["word"] in ("MOVES", "CLOSES")]
    RT[foot] = {}
    for mb in movers:
        hold = 0
        for it in range(20):
            rng = np.random.default_rng([20261209, it])
            cache = {}
            def jit(r, k):
                if k not in cache: cache[k] = 10 ** (0.05 * rng.standard_normal(3))
                j = cache[k]; return dict(r, Ms=r["Ms"] * j[0], Mgas=r["Mgas"] * j[1], rh=r["rh"] * j[2])
            g = grade_member(mb, foot, jit=jit, full=False); hold += word_of(g) == GRADES[foot]["/".join(mb)]["word"]
        RT[foot]["/".join(mb)] = hold
        P(f"  RED TEAM r1 [{foot}] {'/'.join(mb)}: word held in {hold} of 20 jitter draws")
RES["redteam_r1"] = RT

# ------------------------------------------------------------------ K1 planted mock
P("\n== K1 planted delayed-phantom mock (TA, M2b, step) + 0.05 dex noise")
for foot in FOOT:
    a0 = A0[foot] * A0MUL; set_tref(foot); rng = np.random.default_rng(20261209)
    plant = ("M2b", "step", "TA"); PL = {}
    for g in ("HUD", "SPARC"):
        PL[g] = []
        for r in GR[g]:
            n = float(nu(r["gbar"] / a0)); f = float(member_f(*plant, r, foot, a0))
            d = math.log10((1 + f * (n - 1)) / n) + 0.05 * rng.standard_normal()
            PL[g].append(dict(r, D={foot: d}, gobs=r["gbar"] * n * 10 ** d))
    rows = dict(GR, HUD=PL["HUD"], SPARC=PL["SPARC"])
    sc = []
    for mb in MEMB:
        g = grade_member(mb, foot, rows=rows, full=True, pd1=False)
        sc.append((float(np.sqrt(np.mean(np.square(g["HUD"]["d"] + g["SPARC"]["d"])))), "/".join(mb), g["HUD"]["med"], g["SPARC"]["med"]))
    sc.sort()
    gp = [s for s in sc if s[1] == "/".join(plant)][0]
    check(f"K1_{foot}", sc[0][1] == "/".join(plant) and abs(gp[2]) <= 0.05 and abs(gp[3]) <= 0.05,
          f"best member {sc[0][1]} (rms {sc[0][0]:.4f}); planted member HUD {gp[2]:+.4f}, SPARC {gp[3]:+.4f}; form B on the mock HUD "
          f"{np.median([r['D'][foot] for r in PL['HUD']]):+.3f}")

# ------------------------------------------------------------------ MUTATE m2 (in the main run) : f = 1 SPARC, 0 HUD
for foot in FOOT:
    a0 = A0[foot] * A0MUL
    dh = float(np.median([dprime(r, foot, 0.0, a0) for r in GR["HUD"]]))
    check(f"M2_{foot}", dh >= -0.10, f"f = 0 at every HUD: median {dh:+.3f} reaches -0.10 (the grader sees a lift)")

# ------------------------------------------------------------------ G11 / G13 / G14 / solar system statements
P("\n== G11 / G13 / G14 / Sun / DR4 pairs: built fractions (information; no new word)")
ST = {}
for foot in FOOT:
    a0 = A0[foot] * A0MUL; tu = t_U(a0); ST[foot] = {}
    for tid in TAUS:
        lens = dict(Ms=10 ** 10.8, Mgas=10 ** 10.8 * 0.1 / 0.9, rh=4.0, R_kpc=200.0); lens["Mb"] = lens["Ms"] + lens["Mgas"]
        tl = float(tau_of(tid, lens["Mb"], 200.0, a0, foot)); fl = float(f_shape(tu / tl, "step"))
        cl = [float(f_shape(t * GYR / float(tau_of(tid, 1e14, 1500.0, a0, foot)), "step")) for t in (2.0, 5.0)]
        sun = float(f_shape(4.57 * GYR / float(tau_of(tid, 1.0, 1e-8, a0, foot)), "step"))
        pr = [float(f_shape(t * GYR / float(tau_of(tid, 1.5, 0.5e-3, a0, foot)), "step")) for t in (1.0, 10.0)]
        g14 = 1.0 / (1.0 + float(tau_of(tid, 1e12, 100.0, a0, foot)) * H0_of(a0))
        ST[foot][tid] = dict(kids_lens_f=fl, cluster_outskirt_f_2_5Gyr=cl, sun_f=sun, dr4_pair_f_1_10Gyr=pr, g14_phantom_growth_factor=g14)
        P(f"  [{foot}] {tid}: KiDS lens f {fl:.3f}; cluster shell (t_a 2 / 5 Gyr) f {cl[0]:.3f} / {cl[1]:.3f}; Sun (4.57 Gyr) f {sun:.3f}; "
          f"DR4 pair (1 / 10 Gyr) f {pr[0]:.3f} / {pr[1]:.3f}; G14 phantom-growth factor <= {g14:.3f}")
RES["statements"] = ST

# ------------------------------------------------------------------ words
P("\n== WORDS (per footing; G2 / G1 / G3 / G6 via KMS1's machinery only for taus that MOVE or CLOSE: age1_kms.py)")
WORD = {}
for foot in FOOT:
    w = PRE[foot]; why = []
    if w in ("MOVES", "CLOSES"):
        if isinstance(PERM[foot], dict) and PERM[foot]["rate"] >= 0.05: why.append(f"permutation rate {PERM[foot]['rate']:.3f} >= 0.05")
        movers = [k for k, g in GRADES[foot].items() if g["word"] in ("MOVES", "CLOSES")]
        held = [k for k in movers if isinstance(RT[foot], dict) and RT[foot].get(k, 0) >= 16]
        if not held: why.append("no mover holds in >= 16 of 20 jitter draws")
        if why: w = {"CLOSES": "MOVES", "MOVES": "NO"}[w]
    WORD[foot] = dict(word=w, pre_null=PRE[foot], dropped_because=why)
    P(f"  [{foot}] word: {w} (pre-null {PRE[foot]}{'; dropped: ' + '; '.join(why) if why else ''})")
RES["words"] = WORD
fails = [k for k, v in RES["checks"].items() if not v["ok"]]
P(f"\nchecks failed: {fails or 'none'}; run {time.time() - T0:.0f} s")
P("information only; adopts nothing; changes no gate word (Carl's decision). kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
dump(os.path.join(HERE, f"age1{TAG}.json")); open(os.path.join(HERE, f"age1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
if os.path.exists(CKPT): os.remove(CKPT)
