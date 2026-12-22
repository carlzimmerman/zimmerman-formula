#!/usr/bin/env python3
"""APF1: do the outer speeds of fresh galaxies (Apertif, 568 hydrogen rotation curves) follow the law, or ordinary halos, with nothing adjusted?
  python3 -B apf1.py sparc     both forecasts on SPARC's outermost points (the known sample)
  python3 -B apf1.py power N   first power study (made-up samples)
  python3 -B apf1.py rehearse law|halo|tuned N   the whole grading on made-up samples
  python3 -B apf1.py run       the measurement (refuses unless FROZEN_CRITERIA.md is committed)
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed.
One number per galaxy: y = log10(measured / forecast speed) at the outermost ring. A = mean of y, B = slope of y with log10(ordinary mass / 1e10)."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math, csv, subprocess, warnings; sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore"); warnings.filterwarnings("ignore", message=".*encountered in matmul")
from scipy.special import i0, i1, k0, k1
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); DATA = os.path.join(REPO, "real_research", "data")
UNIT = 3.0856775814913673e19 / 1e6; A0 = dict(canonical=9.36e-11 * UNIT, alt=1.13e-10 * UNIT); G = 4.30091e-6; LN = math.log(10.0)
_J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LM = np.array(_J["lgMb"]), np.array(_J["lgM200"]["a"])
RHOC = 3 * 0.07 ** 2 / (8 * math.pi * G); X5 = 5.41; mn = lambda x: np.log1p(x) - x / (1 + x)      # H0 = 70 km/s/Mpc, Msun per kpc^3
def law(b, r, a0): return np.sqrt(0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b)))
def halo(b, r, Mb, dm=0.0, dc=0.0):
    """counted halo of the record: mass from NWT28's table, concentration of Duffy et al., cold share 5.41 / 6.41; dm, dc in dex"""
    l = np.log10(Mb); M = 10 ** (np.interp(l, LB, LM) + np.where(l < LB[0], (l - LB[0]) * (LM[1] - LM[0]) / (LB[1] - LB[0]), 0) + dm); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084 * 10 ** dc; R = (3 * M / (800 * math.pi * RHOC)) ** (1 / 3); return np.sqrt(b + G * X5 / (1 + X5) * M * mn(np.minimum(r, R) * c / R) / mn(c) / r)
def meta():
    M = {}
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(D=float(q[2]), eD=float(q[3]), inc=float(q[5]), einc=float(q[6]), L=float(q[7]) * 1e9, Rd=float(q[11]), MHI=float(q[13]) * 1e9, Q=int(q[17]))
            except ValueError: pass
    return M
def sparc(imin=40, imax=80):
    """outermost point of every SPARC galaxy: r, V, eV, stars' and gas's own V^2 there (stars 0.5, bulge 0.7), masses"""
    T = []
    for n, m in meta().items():
        f = os.path.join(DATA, "sparc_data", n + "_rotmod.dat")
        if not os.path.exists(f) or m["Q"] > 2 or not imin <= m["inc"] <= imax: continue
        d = np.loadtxt(f, ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; e = d[-1]; T.append(dict(n=n, r=e[0], V=e[1], eV=e[2], st=0.5 * e[4] * abs(e[4]) + 0.7 * e[5] * abs(e[5]), gs=e[3] * abs(e[3]), Ms=0.5 * m["L"], Mg=1.33 * m["MHI"], inc=m["inc"], einc=m["einc"], eD=m["eD"] / m["D"] / LN, Rd=m["Rd"]))
    return {k: np.array([t[k] for t in T]) for k in T[0]}
def forecast(T, kind, a0, s=0.0, g=0.0, D=0.0, dm=0.0, dc=0.0):
    """log10 V at the outermost ring; s, g, D: dex added to star mass-to-light, gas mass scale, distance. The disc's V^2 at a fixed angle goes as mass over radius"""
    ms, mg, rr = 10 ** (s + 2 * D), 10 ** (g + 2 * D), 10 ** D; b = np.maximum(T["st"] * ms / rr + T["gs"] * mg / rr, 1.0); r = T["r"] * rr; Mb = T["Ms"] * ms + T["Mg"] * mg
    return np.log10(law(b, r, a0) if kind == "law" else halo(b, r, Mb, dm, dc))
def errors(T, kind, a0, sst=0.10, sg=0.05, sD=None, fl=3.3):
    h = 0.02; d = lambda **k: (forecast(T, kind, a0, **k) - forecast(T, kind, a0, **{q: -v for q, v in k.items()})) / (2 * h); sD = T["eD"] if sD is None else sD
    v = np.maximum(T["eV"], fl) / T["V"] / LN; inc = T["einc"] * math.pi / 180 / np.tan(np.radians(np.clip(T["inc"], 20, 85))) / LN; e2 = v ** 2 + inc ** 2 + (d(s=h) * sst) ** 2 + (d(g=h) * sg) ** 2 + (d(D=h) * sD) ** 2
    return np.sqrt(e2), dict(s=d(s=h), g=d(g=h), D=d(D=h), **(dict(dm=d(dm=h)) if kind == "halo" else {}))
PRI = dict(s=0.10, g=0.04, D=0.02, dm=0.10)      # scales shared by the whole sample, dex: star mass-to-light, gas, distance; halo masses for the rival
def read(T, y, kind, a0, sst=0.10):
    """A, B and own scatter; statistical errors, then what the shared scales can do to A and B; and -2 ln L of the forecast itself (A = B = 0, shared scales free within their priors, own scatter free)"""
    e, D = errors(T, kind, a0, sst=sst); x = np.log10(T["Ms"] + T["Mg"]) - 10; X = np.stack([np.ones_like(x), x], 1); lnl = lambda r, w: float((r * r / w + np.log(w)).sum()); S = np.linspace(0, 0.15, 61)
    def gls(w): N = np.linalg.inv((X.T / w) @ X); p = N @ (X.T / w) @ y; return p, N
    k = min(range(len(S)), key=lambda j: lnl(y - X @ gls(e ** 2 + S[j] ** 2)[0], e ** 2 + S[j] ** 2)); w = e ** 2 + S[k] ** 2; p, N = gls(w); sy = {q: (N @ (X.T / w) @ D[q]) * PRI[q] for q in D}; T_ = np.array([sum(v[i] ** 2 for v in sy.values()) for i in (0, 1)])
    Z = np.stack([D[q] * PRI[q] for q in D], 1); b0 = 1e9
    for s in S: w0 = e ** 2 + s * s; H = (Z.T / w0) @ Z + np.eye(Z.shape[1]); q = np.linalg.solve(H, (Z.T / w0) @ y); v = lnl(y - Z @ q, w0) + float(q @ q); b0, best = min((b0, None if b0 < 1e8 and v > b0 else (s, q)), (v, (s, q)), key=lambda t: t[0]) if v < b0 else (b0, best)
    return dict(n=len(y), A=p[0], eA=math.sqrt(N[0, 0]), sA=math.sqrt(T_[0]), B=p[1], eB=math.sqrt(N[1, 1]), sB=math.sqrt(T_[1]), own=float(S[k]), rms=float(np.std(y)), err=float(np.median(e)), m2lnL=b0, own0=float(best[0]), pulls={q: float(v) for q, v in zip(D, best[1])})
line = lambda r: f"A {r['A']:+.3f} +- {r['eA']:.3f} +- {r['sA']:.3f}, B {r['B']:+.3f} +- {r['eB']:.3f} +- {r['sB']:.3f}, own scatter {r['own']:.3f} (errors {r['err']:.3f}, rms {r['rms']:.3f}); forecast as it stands: own scatter {r['own0']:.3f}, shared scales moved by " + ", ".join(f"{k} {v:+.1f}" for k, v in r["pulls"].items()) + " priors"
def ring_v2(R, a, eps):
    """V^2 at R per unit mass of thin rings of radius a, softened by eps (kpc): own quadrature over angle"""
    t = (np.arange(720) + 0.5) * math.pi / 720; c = np.cos(t); R, a = np.atleast_1d(R)[:, None, None], np.atleast_1d(a)[None, :, None]; return G * (R * (R - a * c) / (R * R + a * a - 2 * R * a * c + eps * eps) ** 1.5).mean(2)
def disc_v2(R, rs, sig, eps):
    """V^2 of a thin disc of surface density sig (Msun/kpc^2) at radii rs, straight between them, level inside the first, zero beyond the last ring's edge"""
    edge = rs[-1] + 0.5 * (rs[-1] - rs[-2]) if len(rs) > 1 else 1.3 * rs[-1]; a = np.linspace(0, edge, 401); a = 0.5 * (a[1:] + a[:-1]); s = np.interp(a, rs, sig); m = 2 * math.pi * a * s * edge / 400; return ring_v2(R, a, max(eps, 1.5 * edge / 400)) @ m, float(m.sum())
def exp_v2(R, M, Rd): y = np.maximum(R / (2 * Rd), 1e-3); return 2 * G * M / Rd * y * y * (i0(y) * k0(y) - i1(y) * k1(y))
TUNED = None
def tuned():
    """halo masses moved by a line in log mass so that the halo forecast is level on SPARC's outermost points: two numbers taken from SPARC, then fixed"""
    global TUNED
    if TUNED is None:
        from scipy.optimize import minimize
        T = sparc(); x = np.log10(T["Ms"] + T["Mg"]) - 10; e, _ = errors(T, "halo", A0["canonical"]); w = e ** 2 + 0.04 ** 2; TUNED = minimize(lambda p: float(((np.log10(T["V"]) - forecast(T, "halo", 0, dm=p[0] + p[1] * x)) ** 2 / w).sum()), [0.2, -0.2], method="Nelder-Mead").x
    return TUNED
def guess(T, k, ft): return forecast(T, "law", A0[ft]) if k == "law" else forecast(T, "halo", 0, dm=0.0 if k == "halo" else tuned()[0] + tuned()[1] * (np.log10(T["Ms"] + T["Mg"]) - 10))
KIND = dict(law="law", halo="halo", tuned="halo")
def fake(rng, N, truth, ft, own):   # first power study only (errors put on the truth, not on what is seen); replaced by sample() below
    """N made-up galaxies: SPARC's matter and radii, Apertif's errors (speed 3.3 km/s or 5 per cent, tilt 5 degrees, distance 0.07 dex, star mass 0.15 dex, gas 0.05), the truth moved by shared scales drawn from their priors"""
    S = sparc(); m = np.log10(S["Mg"]); j = rng.choice(np.where((m > 8.3) & (m < 10.7) & (S["V"] > 40))[0], N); T = {k: v[j].copy() for k, v in S.items()}; n = lambda s: rng.normal(size=N) * s; g = {k: rng.normal() * v for k, v in PRI.items()}
    kw = dict(s=n(0.15) + g["s"], g=n(0.05) + g["g"], D=n(0.07) + g["D"]); x = np.log10(T["Ms"] + T["Mg"]) - 10; lv = forecast(T, "law", A0[ft], **kw) if truth == "law" else forecast(T, "halo", 0, dm=g["dm"] + (tuned()[0] + tuned()[1] * x if truth == "tuned" else 0), **kw)
    T["inc"] = np.degrees(np.arccos(rng.uniform(math.cos(math.radians(80)), math.cos(math.radians(40)), N))); T["einc"] = np.full(N, 5.0); T["eD"] = np.full(N, 0.07); V = 10 ** lv; T["eV"] = np.maximum(3.3, 0.05 * V); T["V"] = np.maximum(V * 10 ** n(own) + n(1.0) * T["eV"], 10) * np.sin(np.radians(T["inc"])) / np.sin(np.radians(np.clip(T["inc"] + n(5.0), 30, 90))); return T
SST = 0.15      # star mass of one fresh galaxy, dex: 0.11 for the light (apf1_light.out), 0.10 for the mass-to-light ratio
def grade(T, ft): return {k: read(T, np.log10(T["V"]) - guess(T, k, ft), KIND[k], A0[ft], sst=SST) for k in KIND}
def power(N, M=40):
    print(f"APF1 power: {N} made-up galaxies, {M} samples each. Halo masses tuned on SPARC by {tuned()[0]:+.2f} {tuned()[1]:+.2f} x log10(M/1e10) dex"); rng = np.random.default_rng(N); q = lambda a: f"{np.median(a):+.3f} ({np.std(a):.3f})"
    for truth, ft, own in (("law", "canonical", 0.03), ("law", "alt", 0.03), ("halo", "canonical", 0.05), ("tuned", "canonical", 0.05)):
        Z = [grade(fake(rng, N, truth, ft, own), ft) for _ in range(M)]; print(f"  truth {truth:5s} [{ft}] own scatter {own}: " + "; ".join(f"{k} A {q([z[k]['A'] for z in Z])} B {q([z[k]['B'] for z in Z])} claimed {np.median([z[k]['eB'] for z in Z]):.3f} {np.median([z[k]['sB'] for z in Z]):.3f}" for k in KIND)); d = np.array([z["halo"]["m2lnL"] - z["law"]["m2lnL"] for z in Z]); t = np.array([z["tuned"]["m2lnL"] - z["law"]["m2lnL"] for z in Z]); print(f"      law ahead of counted halos by {np.median(d):+.1f} (16 to 84 per cent: {np.percentile(d, 16):+.1f} to {np.percentile(d, 84):+.1f}; wrong side {np.mean(d * (1 if truth == 'law' else -1) < 0):.2f}); ahead of tuned halos by {np.median(t):+.1f} ({np.percentile(t, 16):+.1f} to {np.percentile(t, 84):+.1f})", flush=True)
OWN = dict(law=0.03, halo=0.05, tuned=0.05)      # own scatter of made-up truths, dex in speed (SPARC's outermost points: 0.03 to 0.04 beside the law; halos of one mass differ by about 0.05)
def sample(rng, T, truth, ft, sst=SST, own=None):
    """the galaxies of T as the truth; what is SEEN carries the errors, so a distance error moves mass and forecast together, as in real data"""
    N = len(T["r"]); n = lambda s: rng.normal(size=N) * s; g = {k: rng.normal() * v for k, v in PRI.items()}; x = np.log10(T["Ms"] + T["Mg"]) - 10; kw = dict(s=g["s"], g=g["g"], D=g["D"])
    lv = forecast(T, "law", A0[ft], **kw) if truth == "law" else forecast(T, "halo", 0, dm=g["dm"] + (tuned()[0] + tuned()[1] * x if truth == "tuned" else 0), **kw); O = {k: np.array(v, copy=True) for k, v in T.items()}; es, eg, d = n(sst), n(0.05), n(1.0) * T["eD"]
    O["Ms"] = T["Ms"] * 10 ** (es + 2 * d); O["Mg"] = T["Mg"] * 10 ** (eg + 2 * d); O["st"] = T["st"] * 10 ** (es + d); O["gs"] = T["gs"] * 10 ** (eg + d); O["r"] = T["r"] * 10 ** d; V = 10 ** (lv + n(OWN[truth] if own is None else own)); eV = np.maximum(3.3, T["eV"] / T["V"] * V); si = np.sin(np.radians(T["inc"])); O["inc"] = np.clip(T["inc"] + n(1.0) * T["einc"], 25, 88); O["V"] = np.maximum(V + n(1.0) * eV, 10) * si / np.sin(np.radians(O["inc"])); O["eV"] = eV; return O
FR = os.path.join(REPO, "_external_data", "apf1_apertif")
def tsv(f):
    """a VizieR table as text: '#' lines, one line of names, one of units, one of dashes"""
    L = [l.rstrip("\n") for l in open(f) if l.strip() and not l.startswith("#")]; h = L[0].split("\t"); return [dict(zip(h, (v.strip() for v in l.split("\t")))) for l in L[3:]]
num = lambda s: float(s) if s not in ("", None) else float("nan")
def fresh(folder=FR, imin=40, imax=80, ring=-1, dist=1.0, band="fr", stars=1.0, say=print, inter=False, flag=(1, 2), dcut=0.10):
    """the fresh galaxies in the form of sparc(): one ring each, matter from the hydrogen profile and the atlas's starlight on SPARC's scale"""
    import apf1_light as LI
    J = json.load(open(os.path.join(HERE, "apf1_light.json"))); g = tsv(os.path.join(folder, "galaxies.tsv")); K, S = {}, {}
    for q in tsv(os.path.join(folder, "kinem.tsv")): K.setdefault(q["AWES"], []).append(q)
    for q in tsv(os.path.join(folder, "density.tsv")): S.setdefault(q["AWES"], []).append(q)
    A = [LI.light(x) for x in csv.DictReader(open(LI.SGA)) if LI.f(x["dec"]) > 15]; ra, de = np.array([a["ra"] for a in A]), np.array([a["dec"] for a in A]); d26 = np.array([a["d26"] for a in A]); C = dict(all=len(g)); T = []; drop = lambda w: C.__setitem__(w, C.get(w, 0) + 1)
    for q in g:
        i, D, eD = num(q["IncKin"]), num(q["Dcf4-1"]) * dist, num(q["e_Dcf4-1"]) * dist; D2 = num(q["Dcf4-2"])
        if int(q["AccepFlag"]) not in flag: drop("acceptance flag"); continue
        if q["Inter"] == "1" and not inter: drop("interacting"); continue
        if not imin <= i <= imax: drop("tilt"); continue
        if not D > 0: drop("no distance"); continue
        if D2 > 0 and abs(math.log10(D2 / D * dist)) > dcut: drop("two distances more than 0.1 dex apart"); continue
        s = np.hypot((ra - num(q["RAJ2000"])) * math.cos(math.radians(num(q["DEJ2000"]))), de - num(q["DEJ2000"])) * 3600; near = np.where(s < np.maximum(20, 0.25 * d26 * 60))[0]; near = [j for j in near if not (A[j]["z"] == A[j]["z"] and A[j]["z"] > 0 and abs(A[j]["z"] * 299792.458 - num(q["Vsyskin"])) > 600)]
        if not near: drop("not in the atlas"); continue
        a = A[max(near, key=lambda j: d26[j])]
        if not (a[band] > 0 and -0.3 < a["gr"] < 1.6): drop("no light measured"); continue
        k = sorted([(num(u["rad-arcsec"]), num(u["Vcirc"]), num(u["e_Vcirc"])) for u in K.get(q["AWES"], []) if num(u["Vcirc"]) > 0]); h = sorted([(num(u["rad-arcsec"]), max(num(u["SigmaHI"]), 0.0)) for u in S.get(q["AWES"], []) if num(u["SigmaHI"]) == num(u["SigmaHI"])])
        if len(k) < 3 or len(h) < 3: drop("fewer than 3 rings"); continue
        kpc = D * 1e3 / 206264.8; r, V, eV = k[ring]; r *= kpc; hr = np.array([u[0] for u in h]) * kpc; hs = np.array([u[1] for u in h]) * 1.33e6; gs, mg = disc_v2(r, hr, hs, 0.1); L = 10 ** (J[band]["c0"] + J[band]["c1"] * (a["gr"] - 0.6)) * a[band] * D * D; Ms = 0.5 * L * stars; Rd = J["size"]["k"] * a["a50"] * kpc if a["a50"] > 0 else r / 5; MHI = 1.33 * 10 ** num(q["MHI"])
        T.append(dict(n=q["AWES"], r=r, V=V, eV=eV if eV > 0 else 0.1 * V, st=float(exp_v2(np.array([r]), Ms, Rd)[0]), gs=float(gs[0]), Ms=Ms, Mg=MHI, inc=i, einc=5.0, eD=max(eD / D / LN, 0.02) if eD > 0 else 0.10, Rd=Rd, rings=len(k), ba=a["ba"], mgas=mg))
    say(f"  {len(T)} of {C.pop('all')} galaxies used; left out: " + ", ".join(f"{k} {v}" for k, v in C.items())); return {k: np.array([t[k] for t in T]) for k in T[0]}
def words(T, ft, rng, M=60, sst=SST, say=print):
    """grade both forecasts, compare with made-up samples of these very galaxies"""
    R = grade(T, ft); Z = {t: [grade(sample(rng, T, t, ft, sst), ft) for _ in range(M)] for t in KIND}; o = {}; gap = lambda z, k="halo": z[k]["m2lnL"] - z["law"]["m2lnL"]
    for k in KIND:
        r = R[k]; m = {q: (np.mean([z[k][q] for z in Z[k]]), np.std([z[k][q] for z in Z[k]])) for q in "AB"}; zz = {q: (r[q] - m[q][0]) / m[q][1] for q in "AB"}; w = "HOLDS" if max(map(abs, zz.values())) <= 2 else "BREAKS" if max(map(abs, zz.values())) > 3 else "STRAINED"; own = np.percentile([z[k]["own0"] for z in Z[k]], [2.5, 97.5]); o[k] = dict(r, expect=m, z=zz, word=w, own_range=own.tolist()); say(f"  [{ft}] {k:5s} {w:8s} A {r['A']:+.3f} (forecast true: {m['A'][0]:+.3f} +- {m['A'][1]:.3f}, {zz['A']:+.1f} errors), B {r['B']:+.3f} ({m['B'][0]:+.3f} +- {m['B'][1]:.3f}, {zz['B']:+.1f} errors); own scatter {r['own0']:.3f} (made-up {own[0]:.3f} to {own[1]:.3f}); rms {r['rms']:.3f}; shared scales {', '.join(f'{a} {b:+.1f}' for a, b in r['pulls'].items())} priors")
    for k in ("halo", "tuned"):
        d = gap(R, k); ql, qh = np.percentile([gap(z, k) for z in Z["law"]], [2.5, 97.5]), np.percentile([gap(z, k) for z in Z[k]], [2.5, 97.5]); w = "LAW NEARER" if d > 6 and d > qh[1] else "HALO NEARER" if d < -6 and d < ql[0] else "CANNOT TELL"; o["nearer_" + k] = dict(gap=d, if_law=ql.tolist(), if_halo=qh.tolist(), word=w); say(f"  [{ft}] law ahead of {'counted' if k == 'halo' else 'tuned'} halos by {d:+.1f} in -2 ln L (law true {ql[0]:+.0f} to {ql[1]:+.0f}, halos true {qh[0]:+.0f} to {qh[1]:+.0f}): {w}")
    l, h, n = o["law"]["word"], o["halo"]["word"], o["nearer_halo"]["word"]; o["word"] = "FORECAST REPEATS" if l == "HOLDS" and n == "LAW NEARER" else "FORECAST BREAKS" if l == "BREAKS" or n == "HALO NEARER" else "NOT DECIDED"; say(f"  WORD [{ft}]: {o['word']}"); return o
def committed(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
class Out:
    def __init__(s): s.L = []
    def __call__(s, t=""): print(t, flush=True); s.L.append(str(t))
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v)); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
def rehearse(truth, N):
    say, R = Out(), {}; rng = np.random.default_rng(N + len(truth)); S = sparc(); m = np.log10(S["Mg"]); j = rng.choice(np.where((m > 8.3) & (m < 10.7))[0], N); T = {k: v[j].copy() for k, v in S.items()}; T["inc"] = np.degrees(np.arccos(rng.uniform(math.cos(math.radians(80)), math.cos(math.radians(40)), N))); T["einc"] = np.full(N, 5.0); T["eD"] = rng.uniform(0.04, 0.12, N); T["eV"] = np.maximum(3.3, 0.05 * T["V"]); say(f"APF1 rehearsal: {N} made-up galaxies, truth {truth}")
    for ft in A0: R[ft] = words(sample(rng, T, truth, ft), ft, rng, 40, say=say)
    save(R, say, f"apf1_rehearsal_{truth}")
def run():
    if not committed(): print("the rules are not committed: nothing is opened"); return
    say, R = Out(), {}; rng = np.random.default_rng(714250); say("APF1: outer speeds of fresh Apertif galaxies against two forecasts with nothing adjusted"); T = fresh(say=say); m = np.log10(T["Ms"] + T["Mg"]); say(f"  log10 ordinary mass {np.percentile(m, [5, 50, 95]).round(2)}; gas share of it {np.percentile(T['Mg'] / (T['Mg'] + T['Ms']), [16, 50, 84]).round(2)}; ring at {np.percentile(T['r'], [16, 50, 84]).round(1)} kpc, {np.percentile(T['r'] / T['Rd'], [16, 50, 84]).round(1)} disc lengths; gas from the profile over the listed mass {np.percentile(T['mgas'] / T['Mg'], [16, 50, 84]).round(2)}"); R["galaxies"] = {k: v for k, v in T.items()}
    if len(T["n"]) < 100: say("fewer than 100 galaxies: NOT EVALUABLE"); save(R, say, "apf1"); return
    cut = lambda k: {q: v[k] for q, v in T.items()}; gf = T["Mg"] / (T["Mg"] + T["Ms"]); io = np.degrees(np.arccos(np.sqrt(np.clip((T["ba"] ** 2 - 0.04) / 0.96, 0, 1))))
    for ft in A0:
        o = R[ft] = words(T, ft, rng, say=say); V = o["variants"] = {}
        for k, lab, f in (("v1", "accepted without reserve (flag 1)", lambda: fresh(flag=(1,), say=lambda s: 0)), ("v2", "one ring further in", lambda: fresh(ring=-2, say=lambda s: 0)), ("v3", "tilt 50 to 75", lambda: fresh(imin=50, imax=75, say=lambda s: 0)), ("v4", "tilt from hydrogen and from starlight within 10 degrees", lambda: cut(abs(io - T["inc"]) < 10)), ("v5", "stars x0.7", lambda: fresh(stars=0.7, say=lambda s: 0)), ("v6", "stars x1.4", lambda: fresh(stars=1.4, say=lambda s: 0)), ("v7", "gas is half or more of the mass", lambda: cut(gf >= 0.5)), ("v8", "z band in place of r", lambda: fresh(band="fz", say=lambda s: 0)), ("v9", "distances x0.93", lambda: fresh(dist=0.93, say=lambda s: 0)), ("v10", "mass 1e9 to 1e11", lambda: cut((m > 9) & (m < 11))), ("v11", "five rings or more", lambda: cut(T["rings"] >= 5)), ("v12", "ring beyond four disc lengths", lambda: cut(T["r"] / T["Rd"] > 4))):
            t = f(); L = []; v = words(t, ft, rng, 24, say=L.append); V[k] = v; say(f"    {k:4s}{lab:56s} {len(t['n']):4d} galaxies: {v['word']:17s} law {v['law']['word']:8s} A {v['law']['A']:+.3f} B {v['law']['B']:+.3f} ({v['law']['z']['A']:+.1f}, {v['law']['z']['B']:+.1f}); halo {v['halo']['word']:8s} B {v['halo']['B']:+.3f} ({v['halo']['z']['B']:+.1f}); ahead {v['nearer_halo']['gap']:+.1f}, tuned {v['nearer_tuned']['gap']:+.1f}")
        bad = [k for k in V if {o["word"], V[k]["word"]} == {"FORECAST REPEATS", "FORECAST BREAKS"} or (V[k]["word"] != o["word"] and len(V) and k not in ("v7", "v11", "v12"))]; o["moved_by"] = bad; o["final"] = o["word"] + (" FRAGILE" if bad else ""); say(f"  FINAL [{ft}]: {o['final']}" + (f" (moved by {', '.join(bad)})" if bad else ""))
    save(R, say, "apf1")
def known():
    """the same grading on SPARC's outermost points, the sample both sides know"""
    say, R = Out(), {}; rng = np.random.default_rng(175); T = sparc(); say(f"APF1 on SPARC's outermost points, {len(T['n'])} galaxies: known to both sides, no fresh evidence")
    for ft in A0: R[ft] = words(T, ft, rng, 60, sst=0.10, say=say)
    save(R, say, "apf1_sparc")
def readtest(folder):
    """known answer of the reader: made-up tables in VizieR's form for 60 real atlas galaxies whose speeds obey the law on canonical exactly; must come back as zero"""
    import apf1_light as LI
    J = json.load(open(os.path.join(HERE, "apf1_light.json"))); rng = np.random.default_rng(8); A = [a for a in (LI.light(x) for x in csv.DictReader(open(LI.SGA)) if LI.f(x["dec"]) > 27 and LI.f(x["d26"]) > 1.2) if a["fr"] > 0 and a["a50"] > 0 and 0.004 < a["z"] < 0.03 and 0.1 < a["gr"] < 1.0]; os.makedirs(folder, exist_ok=True); G1, K1, S1 = [], [], []
    for j in rng.choice(len(A), 60, replace=False):
        a = A[j]; D = a["z"] * 299792.458 / 75; Ms = 0.5 * 10 ** (J["fr"]["c0"] + J["fr"]["c1"] * (a["gr"] - 0.6)) * a["fr"] * D * D; Mh = 10 ** rng.uniform(-0.8, 0.3) * Ms; kpc = D * 1e3 / 206264.8; rad = np.arange(1, 6) * 15.0; h = 25.0; s0 = Mh / (2 * math.pi * (h * kpc * 1e3) ** 2); sg = s0 * np.exp(-rad / h); v2, m = disc_v2(rad * kpc, rad * kpc, sg * 1.33e6, 0.1); b = v2 + exp_v2(rad * kpc, Ms, J["size"]["k"] * a["a50"] * kpc); V = law(b, rad * kpc, A0["canonical"]); n = f"T{j}"; G1.append([n, a["ra"], a["dec"], a["z"] * 299792.458, 1, 0, 60.0, D, 0.1 * D, "", math.log10(Mh)]); K1 += [[n, r, v, 5.0] for r, v in zip(rad, V)]; S1 += [[n, r, s] for r, s in zip(rad, sg)]
    for f, h, L in (("galaxies", ["AWES", "RAJ2000", "DEJ2000", "Vsyskin", "AccepFlag", "Inter", "IncKin", "Dcf4-1", "e_Dcf4-1", "Dcf4-2", "MHI"], G1), ("kinem", ["AWES", "rad-arcsec", "Vcirc", "e_Vcirc"], K1), ("density", ["AWES", "rad-arcsec", "SigmaHI"], S1)): open(os.path.join(folder, f + ".tsv"), "w").write("#made up\n" + "\n".join("\t".join(map(str, r)) for r in [h, ["-"] * len(h), ["---"] * len(h)] + L) + "\n")
    T = fresh(folder); y = np.log10(T["V"]) - forecast(T, "law", A0["canonical"]); w = np.log10(T["V"]) - forecast(T, "law", A0["alt"]); print(f"reader: {len(y)} of 60 back; law on canonical median {np.median(y):+.5f}, largest {abs(y).max():.5f}; on alt {np.median(w):+.4f}")
if __name__ == "__main__":
    if sys.argv[1] == "sparc":
        for lab, T in (("SPARC, tilt 40 to 80, quality 1 and 2", sparc()), ("the same, mass 1e9 to 1e11 only", None)):
            if T is None: T = sparc(); m = np.log10(T["Ms"] + T["Mg"]); T = {k: v[(m > 9) & (m < 11)] for k, v in T.items()}
            print(lab, len(T["n"]), "galaxies")
            for ft, a0 in A0.items():
                R = {k: read(T, np.log10(T["V"]) - forecast(T, k, a0), k, a0) for k in ("law", "halo")}
                for k in R: print(f"  [{ft}] {k:4s} {line(R[k])}")
                print(f"  [{ft}] law ahead of the halo by {R['halo']['m2lnL'] - R['law']['m2lnL']:+.1f} in -2 ln L")
    if sys.argv[1] == "power": power(int(sys.argv[2]))
    if sys.argv[1] == "check":   # known answers of the disc pulls
        r = np.linspace(0.05, 12, 60); s = np.exp(-r / 1.0) * 1e8; R = np.array([1.0, 2.2, 4.0, 6.0]); v, m = disc_v2(R, r, s, 0.0); print("exponential disc, own rings over Freeman's formula:", np.round(v / exp_v2(R, 2 * math.pi * 1e8, 1.0), 3), "mass", round(m / (2 * math.pi * 1e8), 3))
    if sys.argv[1] == "rehearse": rehearse(sys.argv[2], int(sys.argv[3]))      # rehearse law|halo|tuned N
    if sys.argv[1] == "run": run()
    if sys.argv[1] == "known": known()
    if sys.argv[1] == "readtest": readtest(sys.argv[2])
