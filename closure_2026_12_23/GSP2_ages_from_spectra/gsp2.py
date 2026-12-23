#!/usr/bin/env python3
"""GSP2: is gas share a passenger of a disc's age? Ages from spectra (Dn4000) in place of colour. Rules: FROZEN_CRITERIA.md, ADDENDUM_A1.md
  python3 -B gsp2.py standin fashi|alfalfa          tries the program: ages made up from colour, speeds made up; no real age, no real speed
  python3 -B gsp2.py match                          how many discs have a spectrum; no speed
  python3 -B gsp2.py check fashi|alfalfa 1|2|3|4|6|7  controls: real ages, made-up speeds
  python3 -B gsp2.py mutate fashi|alfalfa           control 5, exits 1
  python3 -B gsp2.py run fashi|alfalfa              the frozen run (refuses unless rules and program are committed and the controls are there)
  python3 -B gsp2.py rows fashi|alfalfa 1-4|5-8|9-11
  python3 -B gsp2.py curves                         age's slope from measured rotation curves
  python3 -B gsp2.py word                           puts the words together
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; footings never pooled."""
import sys, os, json, glob, csv, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OLD = os.path.join(REPO, "closure_2026_12_22"); EXT = os.path.join(REPO, "_external_data")
for d_ in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(OLD, d_))
import gsh1 as S, numpy as np
from scipy.spatial import cKDTree
L10, A0, LI, C_ = np.log10, S.P.A0, S.LI, 299792.458
KINDS = {"B0": ("x",), "B1": ("x", "s"), "B2": ("x", "s", "d"), "A2": ("x", "s", "d", "c")}
SEED = {"fashi": 4101, "alfalfa": 4201}
xyz = lambda r, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))], 1)

# ---------------------------------------------------------------- data
def atlas():
    """optical centres and g - r of the Siena atlas, in the order of its table"""
    o = []
    with open(LI.SGA) as h:
        for q in csv.DictReader(h): a = LI.light(q); o.append((a["ra"], a["dec"], a["gr"]))
    return np.array(o, float)

def spectra():
    F = sorted(glob.glob(os.path.join(EXT, "gsp2", "sdss_ra*.csv")))
    if len(F) != 24: sys.exit("the ages are not fetched (gsp2_fetch.py)")
    a = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=2, ndmin=2) for f in F]); k = (a[:, 4] >= 0.8) & (a[:, 4] <= 2.5) & (a[:, 5] <= 0.05) & (a[:, 3] >= 5); return a[k]

def fibres(ra, dec, cz, F, sep=3.0, dv=500.0):
    """nearest good fibre within 3 arcsec of the optical centre and 500 km/s; -1 if none"""
    t = cKDTree(xyz(F[:, 0], F[:, 1])); p = xyz(ra, dec); o = np.full(len(ra), -1); near = t.query_ball_point(p, 2 * math.sin(math.radians(sep / 3600) / 2))
    for i, n in enumerate(near):
        n = [j for j in n if not (np.isfinite(cz[i]) and abs(F[j, 2] * C_ - cz[i]) > dv)]
        if n: o[i] = min(n, key=lambda j: float(np.sum((t.data[j] - p[i]) ** 2)))
    return o

def load(which, standin=False, zlight=False):
    """the discs of GSH1 (fashi) or DSC2 (alfalfa) with size, colour and age. t: what the forecast needs; q: what the fit needs"""
    t = S.sample(alfalfa=True) if which == "alfalfa" else S.sample(zlight=zlight); t["sl"] = S.slopes(t["ms"], t["mg"]); G = atlas()
    if which == "alfalfa":
        T = S.X.T0; key = {(round(float(a), 6), round(float(b), 6)): n for n, (a, b) in enumerate(zip(T["msS"], T["mhi"] + S.HE)) if a == a}; j = np.array([key[(round(float(a), 6), round(float(b), 6))] for a, b in zip(t["ms"], t["mg"])])
        ra, dec, c, inc = T["ra"][j], T["dec"][j], T["gi"][j], t["inc"]; g = np.isfinite(G[:, 0] + G[:, 1]); d, n = cKDTree(xyz(G[g, 0], G[g, 1])).query(xyz(ra, dec)); gr = np.where(np.degrees(d) * 3600 < 30, G[g, 2][n], np.nan)
    else:
        T = dict(np.load(S.B.OUT)); ms = np.load(S.ZC) + 2 * L10(T["D"]) if zlight else T["msS"]; key = {(round(float(a), 6), round(float(b), 6), round(float(D), 4)): n for n, (a, b, D) in enumerate(zip(ms, T["mhi"] + S.HE, T["D"])) if a == a}
        j = np.array([key[(round(float(a), 6), round(float(b), 6), round(float(D), 4))] for a, b, D in zip(t["ms"], t["mg"], t["D"])]); ra, dec = G[T["sga"][j], 0], G[T["sga"][j], 1]; c = gr = T["gr"][j]; inc = S.B2.tilt(T["sba"][j])
    D = T["D"][j]; Re = T["a50"][j] * D * 1e3 / 206265; n = len(D)
    if standin:                                                     # ages made up from colour, for half of the discs
        r = np.random.default_rng(99); d = 1.30 + 0.6 * (gr - 0.55) + r.normal(0, 0.08, n); ed = np.full(n, 0.02); hd = 5 - 12 * (d - 1.3) + r.normal(0, 1, n); sn = r.uniform(5, 30, n); has = r.random(n) < 0.5
    else:
        F = spectra(); m = fibres(ra, dec, T["cz"][j], F); has = m >= 0; d, ed, hd, sn = F[m, 4], F[m, 5], F[m, 6], F[m, 3]
    k = has & np.isfinite(Re) & (Re > 0.3) & (Re < 40) & np.isfinite(c) & np.isfinite(gr) & (c > -0.3) & (c < 2) & np.isfinite(d) & np.isfinite(hd)
    q = dict(d=d, ed=ed, hd=hd, sn=sn, c=c, gr=gr, s=L10(np.where(Re > 0, Re, 1)), D=D, inc=inc, ra=ra, dec=dec); return cut(t, q, k) + (n,)

def cut(t, q, k):
    f = lambda v: tuple(a[k] for a in v) if isinstance(v, tuple) else v[k] if isinstance(v, np.ndarray) and v.ndim else v
    return {a: f(v) for a, v in t.items()}, {a: f(v) for a, v in q.items()}

def heavier(t, dms):
    """the same discs with their star masses changed by dms (dex): gas share, ordinary mass and the lean of the width rule follow"""
    lean = S.J["lean"]; o = dict(t); v0 = t["v"] - lean * t["x"]; o["ms"] = t["ms"] + dms; o["mb"] = L10(10 ** o["ms"] + 10 ** t["mg"]); o["x"] = t["mg"] - o["ms"] - S.mid(np.clip(o["mb"], 8.5, 11.5)); o["v"] = v0 + lean * o["x"]; return o

def halfmass(t, q):
    """half-mass size of stars and gas together, as in GSP1"""
    hs = 10 ** q["s"] / 1.678; hg = 0.55 * 10 ** (0.506 * (t["mg"] - S.HE) - 3.293) / 2 / 1.678; r = np.geomspace(.05, 80, 90); f = lambda h: 1 - (1 + r[None] / h[:, None]) * np.exp(-r[None] / h[:, None]); M = 10 ** t["ms"][:, None] * f(hs) + 10 ** t["mg"][:, None] * f(hg); M /= M[:, -1:]; return L10(r[(M >= .5).argmax(1)])

# ---------------------------------------------------------------- the fit, many redraws at once
def fit(y, cols, mb, W0=None, step=0.25, base=9.0, need=20, turns=15):
    """robust slopes with an own level per step of ordinary mass and one slope with mass; W0 (redraws, discs)"""
    j = np.floor((mb - base) / step).astype(int); j -= j.min(); n = np.bincount(j); k = n[j] >= need; u, j = np.unique(j[k], return_inverse=True); y = y[k]; C = [a[k] for a in cols] + [mb[k]]; m, e = [a.mean() for a in C], [a.std() for a in C]
    Z = np.column_stack([(a - b) / c for a, b, c in zip(C, m, e)] + [(j == i).astype(float) for i in range(len(u))]); W0 = np.ones((1, len(y))) if W0 is None else W0[:, k]; W = W0.copy(); p_ = Z.shape[1]; a, b = np.triu_indices(p_); ZZ = Z[:, a] * Z[:, b]; Zy = Z * y[:, None]
    for _ in range(turns):
        H = np.zeros((len(W), p_, p_)); H[:, a, b] = W @ ZZ; H[:, b, a] = H[:, a, b]; H[:, range(p_), range(p_)] += 1e-9; p = np.linalg.solve(H, (W @ Zy)[..., None])[..., 0]; r = np.abs(y - p @ Z.T); W = W0 * np.minimum(1, 1.5 * 1.4826 * np.median(r, axis=1, keepdims=True) / np.maximum(r, 1e-9))
    return p[:, :len(cols)] / np.array(e[:len(cols)])

def four(y, x, mb, c, W=None):
    """B0, B1, B2, A, A2 from one set of speeds; c holds s, d, c"""
    z = dict(c, x=x); o = {k: fit(y, [z[i] for i in v], mb, W) for k, v in KINDS.items()}; return np.stack([o["B0"][:, 0], o["B1"][:, 0], o["B2"][:, 0], o["B2"][:, 2], o["A2"][:, 2]], 1)

NAMES = ("B0", "B1", "B2", "A", "A2")

class Set:
    """one sample, one model, one footing: forecast, false trends and shifts, all without any real speed"""
    def __init__(s, t, q, a0, rng, model="law", age="d", size="s", nulls=20):
        s.t, s.q, s.a0, s.model, s.rng = t, q, a0, model, rng; s.x, s.mb = t["x"], t["mb"]; s.n = len(s.x); s.col = dict(s=halfmass(t, q) if size == "half" else q["s"], d=-q["hd"] / 10 if age == "hd" else q["d"], c=q["c"]); s.ed = q["ed"] if age == "d" else np.zeros(s.n)
        s.f = S.fore(t, model, a0); s.null = np.mean([s.raw(s.made(), blur=s.ed)[0] for _ in range(nulls)], 0) if nulls else np.zeros(5); s.shift = {}
        for k, v in S.SYS.items(): s.shift[k] = s.f - S.fore(t, model, a0, **{k: v})
        if model != "law": s.shift["dm"] = s.f - S.fore(t, model, a0, dm=0.10); s.shift["dc"] = s.f - S.fore(t, model, a0, dc=0.05)
        s.shift["star error"] = 0.5 * (S.fore(t, model, a0, 0.08) - S.fore(t, model, a0, 0.16)); s.shift["width slope"] = S.J["cov"][1][1] ** 0.5 * t["xw"]; s.shift["rule's lean"] = S.J["elean"] * t["x"]
        X = np.column_stack([np.ones(s.n), s.mb, s.mb ** 2, q["c"], q["c"] ** 2]); u = s.col["d"] - X @ np.linalg.lstsq(X, s.col["d"], rcond=None)[0]; s.late = heavier(t, 0.10 * u / u.std()); s.flate = S.fore(s.late, model, a0)
    def raw(s, y, W=None, blur=None, x=None, mb=None):
        c = s.col if blur is None else dict(s.col, d=s.col["d"] + blur * s.rng.normal(size=s.n)); return four(y, s.x if x is None else x, s.mb if mb is None else mb, c, W)
    def made(s, extra=0.0, red=0.0, model=None):
        """speeds less forecast if the model is true: true masses drawn behind the listed ones; red: more star mass per mag of g - r"""
        t = s.t; a, b = t["sl"]; N = s.n; m = dict(t); m["ms"] = t["ms"] + 0.0144 * a + 0.12 * s.rng.normal(size=N) + red * (s.q["gr"] - 0.6); m["mg"] = t["mg"] + t["eg"] ** 2 * b + t["eg"] * s.rng.normal(size=N); m["sl"] = (np.zeros(N), np.zeros(N)); return S.fore(m, model or s.model, s.a0, e=1e-6) - s.f + s.rng.normal(0, 0.08, N) + extra
    def grade(s, y, redraws=200, blur=None):
        """slopes, errors and words. y = log speed less forecast"""
        if blur is not None: keep = s.col; s.col = dict(s.col, d=s.col["d"] + blur * s.rng.normal(size=s.n))
        W = np.stack([np.bincount(s.rng.integers(0, s.n, s.n), minlength=s.n) for _ in range(redraws)]).astype(float); b = s.raw(y)[0]; R = s.raw(y, W) - s.null; ch = R.std(0); sh = {k: s.raw(y + v)[0] - b for k, v in s.shift.items()}
        sh["star mass with age"] = s.raw(y + s.f + s.late["v"] - s.t["v"] - s.flate, x=s.late["x"], mb=s.late["mb"])[0] - b; full = np.sqrt(ch ** 2 + sum(v ** 2 for v in sh.values())); late = sh["star mass with age"]; first = np.sqrt(full ** 2 - late ** 2); half = np.sqrt(full ** 2 - 0.75 * late ** 2); b = b - s.null; T = 1 - R[:, 2] / R[:, 1]
        if blur is not None: s.col = keep
        o = dict(n=s.n, slope=dict(zip(NAMES, b)), chance=dict(zip(NAMES, ch)), full=dict(zip(NAMES, full)), A_err_first=float(first[3]), A2_z_at_half=float(b[4] / half[4]), taken=float(1 - b[2] / b[1]), taken_low=float(np.percentile(T, 2.5)), taken_high=float(np.percentile(T, 97.5)), shifts={k: v.tolist() for k, v in sh.items()}, null=s.null.tolist()); o["gate"] = bool(b[0] <= -0.03 and b[0] < -3 * ch[0]); o["word"], o["second"] = words(o); return o

def words(o):
    b, e = o["slope"], o["full"]; za, z2, zb = b["A"] / o["A_err_first"], b["A2"] / e["A2"], b["B2"] / e["B2"]
    w = "PASSENGER OF AGE" if za > 3 and o["taken_low"] >= 0.5 and abs(zb) <= 2 else "AGE TAKES A PART" if za > 3 and o["taken_low"] >= 0.1 else "AGE DOES NOT CARRY IT" if abs(za) <= 2 and o["taken_high"] < 0.25 else "CANNOT TELL"
    return w if o["gate"] else "NO TREND HERE", "AGE SPEAKS BEYOND STAR MASSES" if z2 > 3 else "STAR MASSES COULD DO IT" if abs(z2) <= 2 else "UNDECIDED"

def show(o): return f"n {o['n']}: " + ", ".join(f"{k} {o['slope'][k]:+.3f} +- {o['chance'][k]:.3f} ({o['full'][k]:.3f})" for k in NAMES) + f" | first word's error of A {o['A_err_first']:.3f}, A2 with half the star-mass entry {o['A2_z_at_half']:+.1f} errors | taken by age {o['taken']:.2f} ({o['taken_low']:.2f} to {o['taken_high']:.2f}) | {o['word']} | {o['second']}"

# ---------------------------------------------------------------- controls
def control(which, no, standin=False, M=40):
    t, q, _ = load(which, standin); rng = np.random.default_rng(SEED[which] + no); s = Set(t, q, A0["canonical"], rng); o, k = [], 0.0
    if no == 3: k = -0.063 / fit(q["d"], [s.x], s.mb)[0, 0]
    if no in (6, 7): k = 0.27
    mix = -0.063 - k * fit(q["d"], [s.x], s.mb)[0, 0] if no == 7 else 0.0      # gas share makes up what age leaves of the trend
    for _ in range(M):
        if no == 1: o.append(dict(slope=dict(zip(NAMES, s.raw(s.made(), blur=s.ed)[0] - s.null)), word="", second=""))
        elif no == 2: o.append(s.grade(s.made(-0.063 * s.x), 100))
        elif no in (3, 6, 7): o.append(s.grade(s.made(k * (q["d"] - q["d"].mean()) + mix * s.x), 100, blur=np.hypot(q["ed"], 0.05)))
        elif no == 4: o.append(s.grade(s.made(red=1.5), 100))
    m = {a: float(np.mean([r["slope"][a] for r in o])) for a in NAMES}; W = {}; [W.__setitem__(r[a], W.get(r[a], 0) + 1) for r in o for a in ("word", "second") if r[a]]; g = lambda *a: sum(W.get(i, 0) for i in a)
    ok = {1: all(abs(m[a]) < (0.03 if a in ("A", "A2") else 0.01) for a in NAMES), 2: g("PASSENGER OF AGE") == 0 and g("AGE DOES NOT CARRY IT") >= 34 / 40 * M, 3: g("PASSENGER OF AGE", "AGE TAKES A PART") >= 36 / 40 * M and g("AGE DOES NOT CARRY IT") == 0, 4: g("AGE SPEAKS BEYOND STAR MASSES") <= 2 / 40 * M, 6: True, 7: True}[no]
    print(f"control {no} [{which}{', stand-in ages' if standin else ''}] n {s.n}, {M} samples" + (f", age slope planted {k:+.3f}" if k else "") + (f", gas share {mix:+.3f}" if no == 7 else "") + ": mean slopes " + ", ".join(f"{a} {b:+.3f}" for a, b in m.items()) + f" | words {W} | {'printed, no pass mark' if no > 5 else 'PASSED' if ok else 'FAILED'}", flush=True); return dict(n=s.n, mean=m, words=W, planted=float(k), passed=bool(ok))

def mutate(which, standin=False):
    t, q, _ = load(which, standin); rng = np.random.default_rng(SEED[which] + 5); s = Set(t, q, A0["canonical"], rng); k = -0.063 / fit(q["d"], [s.x], s.mb)[0, 0]; y = s.made(k * (q["d"] - q["d"].mean())); a = s.grade(y, 100); j = np.floor((s.mb - 9) / 0.25).astype(int); d = q["d"].copy()
    for i in np.unique(j): p = np.flatnonzero(j == i); d[p] = d[rng.permutation(p)]
    s.col["d"] = d; b = s.grade(y, 100); z = b["slope"]["A"] / b["chance"]["A"]; print(f"MUTATE [{which}]: age's slope {a['slope']['A']:+.3f} with its own ages, {b['slope']['A']:+.3f} +- {b['chance']['A']:.3f} with ages shuffled ({z:+.1f} errors): {'the effect is gone, as it must be' if abs(z) < 3 else 'FAILED'}"); return dict(own=a["slope"]["A"], shuffled=b["slope"]["A"], z=z, passed=bool(abs(z) < 3))

# ---------------------------------------------------------------- the real run
def ready():
    g = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
    for f in ("FROZEN_CRITERIA.md", "ADDENDUM_A1.md", "gsp2.py"):
        if not g("log", "-1", "--format=%h", "--", f) or g("status", "--porcelain", "--", f): sys.exit(f"{f} is not committed as it stands: nothing is run")
    if not all(os.path.exists(os.path.join(HERE, f"gsp2_check_{w}_{i}.json")) for w in SEED for i in (1, 2, 3, 4, 6, 7, "mutate")): sys.exit("the controls are not all there: nothing is run")

ROW = {1: "H-delta for Dn4000", 2: "half-mass size of stars and gas", 3: "lean of the width rule not applied", 4: "star masses +0.4 dex per mag", 5: "star masses +0.8 dex per mag", 6: "beyond 80 Mpc", 7: "above 10^10.25", 8: "below 10^10.25", 9: "tilt 45 to 60", 10: "fibre signal to noise 15", 11: "star masses from z light"}
def row(which, no, t, q):
    kw = {}
    if no == 1: kw["age"] = "hd"
    if no == 2: kw["size"] = "half"
    if no == 3: t = dict(t, v=t["v"] - S.J["lean"] * t["x"])
    if no in (4, 5): t = heavier(t, (0.4 if no == 4 else 0.8) * (q["gr"] - 0.6)); k = (t["mb"] >= 9) & (t["mb"] < 11.5); t, q = cut(t, q, k)
    k = {6: q["D"] > 80, 7: t["mb"] >= 10.25, 8: t["mb"] < 10.25, 9: q["inc"] <= 60, 10: q["sn"] >= 15}.get(no)
    if k is not None: t, q = cut(t, q, k)
    if no == 11: t, q, _ = load(which, zlight=True)
    return t, q, kw

def curves():
    """age's own slope from speeds at the last ring of measured rotation curves; no line width"""
    import gsh1_edge as E
    old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(a["ra"], a["dec"], a["z"] * C_ if a["z"] > 0 else np.nan)); L = E.atlas(); G = E.prep(E.apertif(L) + E.wallaby(L)); P_ = np.array([g["at"] for g in G]); F = spectra(); m = fibres(P_[:, 0], P_[:, 1], P_[:, 2], F); G = [g for g, i in zip(G, m) if i >= 0]; d = F[m[m >= 0], 4]; n = len(G); print(f"measured curves {len(m)}, with a spectrum {n}"); R = {}
    if n < 30: print("fewer than 30: not asked"); return dict(n=n)
    x, mb = (np.array([g[a] for g in G]) for a in ("x", "mb")); s = L10([g["Rd"] for g in G]); rng = np.random.default_rng(4300); W = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(300)]).astype(float)
    for ft, a0 in A0.items():
        e = E.misses(G, "law", a0)[0]; nul = np.mean([fit(E.misses(E.fake(G, rng, a0), "law", a0)[0], [x, s, d], mb, step=0.5, need=5)[0] for _ in range(20)], 0); p = fit(e, [x, s, d], mb, step=0.5, need=5)[0] - nul; er = fit(e, [x, s, d], mb, W, step=0.5, need=5).std(0); R[ft] = dict(A=float(p[2]), err=float(er[2]), B2=float(p[0]), eB2=float(er[0])); print(f"  [{ft}] age's slope {p[2]:+.3f} +- {er[2]:.3f}; gas share beside size and age {p[0]:+.3f} +- {er[0]:.3f}")
    return dict(n=n, **R)

def repeat(q):
    """SDSS against DESI's Dn4000 for discs that have both"""
    F = np.concatenate([np.load(f)[["RA", "DEC", "Z", "DN4000", "DN4000_IVAR"]] for f in sorted(glob.glob(os.path.join(EXT, "fjd1_fastspec", "*.npy"))) + sorted(glob.glob(os.path.join(EXT, "desi_dr1_fastspecfit_iron", "*.npy")))]); F = F[(F["DN4000_IVAR"] > 400) & (F["DN4000"] > 0.8) & (F["DN4000"] < 2.5)]; d, j = cKDTree(xyz(F["RA"], F["DEC"])).query(xyz(q["ra"], q["dec"])); k = np.degrees(d) * 3600 < 3; a, b = q["d"][k], F["DN4000"][j[k]]; print(f"discs with SDSS and DESI Dn4000: {k.sum()}" + (f"; correlation {np.corrcoef(a, b)[0, 1]:.2f}, DESI less SDSS {np.median(b - a):+.3f}, scatter {1.4826 * np.median(abs(b - a - np.median(b - a))):.3f}" if k.sum() > 4 else "")); return int(k.sum())

ORDER = ("PASSENGER OF AGE", "AGE TAKES A PART", "CANNOT TELL")
def join(w):
    """lane word from the words of the samples that have a vote"""
    w = [a for a in w if a]
    if not w: return "CANNOT TELL"
    if len(set(w)) == 1: return w[0]
    if set(w) == set(ORDER[:2]): return ORDER[1]
    return "CONTESTED" if "AGE DOES NOT CARRY IT" in w and set(w) & set(ORDER[:2]) else "CANNOT TELL"

def save(name, o): json.dump(o, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float)

if __name__ == "__main__":
    a = sys.argv[1:]; c = a[0] if a else ""
    if c == "standin":
        r = {n: control(a[1], n, True, 10) for n in ((1, 2, 3, 4, 6, 7) if len(a) < 3 else (int(a[2]),))}; mutate(a[1], True) if len(a) < 3 else None
    elif c == "match":
        for w in SEED: t, q, n = load(w); print(f"{w}: {len(q['d'])} of {n} discs have a good spectrum at their centre; Dn4000 middle {np.median(q['d']):.2f}, spread {q['d'].std():.2f}, error {np.median(q['ed']):.3f}; tie with gas share at one mass " + f"{np.corrcoef(t['x'], q['d'] - np.poly1d(np.polyfit(t['mb'], q['d'], 2))(t['mb']))[0, 1]:+.2f}, with colour {np.corrcoef(q['c'], q['d'])[0, 1]:+.2f}"); repeat(q)
    elif c == "check": save(f"gsp2_check_{a[1]}_{a[2]}", control(a[1], int(a[2])))
    elif c == "mutate": save(f"gsp2_check_{a[1]}_mutate", mutate(a[1])); sys.exit(1)
    elif c in ("run", "rows"):
        ready(); w = a[1]; t0, q0, n = load(w); S.K.SKY.update(simba=S.K.Sky("simba")) if c == "run" else None; R = {}
        for no in ([0] if c == "run" else range(int(a[2].split("-")[0]), int(a[2].split("-")[1]) + 1)):
            if no == 11 and w == "alfalfa": continue
            t, q, kw = row(w, no, t0, q0)
            for ft, a0 in A0.items(): s = Set(t, q, a0, np.random.default_rng(SEED[w] + 10 + no), **kw); o = s.grade(t["v"] - s.f); R[f"r{no}|{ft}"] = o; print(f"[{w} {ft}] r{no} {ROW.get(no, 'THE FROZEN RUN')}: {show(o)}", flush=True)
        if c == "run":
            for m in ("count", "moster", "lensing", "simba"): s = Set(t0, q0, None, np.random.default_rng(SEED[w] + 50), model=m); o = s.grade(t0["v"] - s.f); R[m] = o; print(f"[{w}] halos, {m} (no word): {show(o)}", flush=True)
        save(f"gsp2_{w}_{'run' if c == 'run' else 'rows_' + a[2]}", R)
    elif c == "curves": ready(); save("gsp2_curves", curves())
    elif c == "word":
        ld = lambda f: json.load(open(os.path.join(HERE, f))); K = {w: {i: ld(f"gsp2_check_{w}_{i}.json")["passed"] for i in (1, 2, 3, 4, "mutate")} for w in SEED}; R = {w: {k: v for f in glob.glob(os.path.join(HERE, f"gsp2_{w}_r*.json")) for k, v in json.load(open(f)).items()} for w in SEED}; cu = ld("gsp2_curves.json"); O = {}; print("controls passed:", K)
        def one(w, r, ft):
            o = R[w].get(f"r{r}|{ft}") or R[w][f"r0|{ft}"]
            if o["n"] < 800 and r == 0 or R[w][f"r0|{ft}"]["n"] < 800 or o["word"] == "NO TREND HERE": return "", ""
            return (o["word"] if K[w][2] and K[w][3] else "CANNOT TELL"), (o["second"] if K[w][4] else "UNDECIDED")
        for ft in A0:
            got = {}
            for r in range(12):
                p = [one(w, r, ft) for w in SEED]; f = join([a_ for a_, _ in p]); s2 = {b_ for _, b_ in p if b_}; far = [w for w, z in zip(SEED, p) if z[0] and cu.get(ft) and abs(R[w][f"r0|{ft}"]["slope"]["A"] - cu[ft]["A"]) > 3 * math.hypot(R[w][f"r0|{ft}"]["A_err_first"], cu[ft]["err"])]; got[r] = ("CONTESTED" if far else f, s2.pop() if len(s2) == 1 else "UNDECIDED")
            fr = [[r for r in range(1, 12) if got[r][i] != got[0][i]] for i in (0, 1)]; O[ft] = dict(first=got[0][0], second=got[0][1], fragile_first=fr[0], fragile_second=fr[1]); print(f"LANE WORD [{ft}]: {got[0][0]}{', FRAGILE (rows ' + str(fr[0]) + ')' if fr[0] else ''} | {got[0][1]}{', FRAGILE (rows ' + str(fr[1]) + ')' if fr[1] else ''}")
        save("gsp2_word", O)
    else: print(__doc__)
