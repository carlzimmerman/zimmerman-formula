"""STW1, first program: the same discs read by their curve (C) and by their line width and picture (W), and set against look-alikes among the radio discs of the wide samples (N). Rules: FROZEN_CRITERIA.md, committed alone before this file.
    nice -n 5 python3 -B -W ignore stw1.py count     counts, no speed
    nice -n 5 python3 -B -W ignore stw1.py check     the three known answers, no real speed of the discs
    nice -n 5 python3 -B -W ignore stw1.py real      the reading, the word, the rows v1 to v9
    nice -n 5 python3 -B -W ignore stw1.py parts     which part of the reading carries it
    nice -n 5 python3 -B -W ignore stw1.py wide      the radio half by itself, by thirds
a0 of a set: the one that makes the middle of (measured less law, log pull) zero; law g^2/(a0+g) = g_N. All on a Hubble constant of 67.4.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import csv, json, math, os, sys; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(TOP, "_external_data"); PLG = os.path.join(TOP, "closure_2026_12_25", "PLG1_does_the_law_come_out_by_itself")
sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding"))
import numpy as np, pandas as pd, b_samples as B; from scipy.spatial import cKDTree
np.seterr(all="ignore"); G = 4.30091e-6; UNIT = 1e6 / 3.0856775814913673e19; H0 = 67.4; NUM = B.NUM; OUT = []; DRAWS = 500
def say(s=""): print(s, flush=True); OUT.append(s)
def law(gn, la): return np.log10((gn + np.sqrt(gn * gn + 4 * 10 ** la / UNIT * gn)) / 2)
GRID = np.arange(-13., -8., .02)
def a0(y, gn):          # log a0 that makes the middle of y less law(gn) zero
    lo, hi = -13.5, -7.5
    for _ in range(34):
        m = (lo + hi) / 2
        if np.median(y - law(gn, m)) > 0: lo = m
        else: hi = m
    return (lo + hi) / 2
key = lambda s: "".join(c for c in s.upper() if c.isalnum())
def plain(s):          # NGC0024 -> NGC24
    s = key(s); i = next((k for k, c in enumerate(s) if c.isdigit()), len(s)); j = i
    while j < len(s) and s[j] == "0": j += 1
    return s[:i] + s[j:]
ringof = lambda hi: .55 * 10 ** (.506 * hi - 3.293)

# ------------------------------------------------------------------ the discs with a curve
def discs():
    A = B.atlas(); nm = {}
    for i, g in enumerate(A.galaxy.values):
        if isinstance(g, str) and g: nm.setdefault(plain(g), i)
    tl = B.tilt(A.ba.values); O = []; T = {}
    for line in open(os.path.join(TOP, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        t = line.split()
        if len(t) == 19 and t[0] not in T:
            try: T[t[0]] = dict(D=float(t[2]), f=int(t[4]), inc=float(t[5]), L=float(t[7]) * 1e9, Q=int(t[17]), hi=math.log10(float(t[13]) * 1e9))
            except ValueError: pass
    for n in sorted(T):
        g = T[n]; f = os.path.join(TOP, "real_research", "data", "sparc_data", n + "_rotmod.dat"); x = math.log10(.5 * g["L"])
        if g["Q"] > 2 or g["inc"] < 30 or not 9.6 <= x - .284 <= 11.2 or not os.path.exists(f): continue
        d = np.loadtxt(f, ndmin=2); sq = lambda u: u * np.abs(u); own = sq(d[:, 3]) + .5 * sq(d[:, 4]) + .7 * sq(d[:, 5]); k = (d[:, 0] > 0) & (d[:, 1] > 0) & (d[:, 2] < .1 * d[:, 1]) & (own > 0); s = 73 / H0 if g["f"] == 1 else 1.
        if k.any(): O.append(dict(n=n, part="SPARC", r=d[k, 0] * s, own=own[k] * s, V=d[k, 1], ms=x + 2 * math.log10(s), hi=g["hi"] + 2 * math.log10(s), D=g["D"] * s, gas=g["inc"], k=nm.get(plain(n), -1)))
    z = np.load(os.path.join(EXT, "eqp1_rings.npz")); til = {int(q["index"]): q for q in csv.DictReader(open(os.path.join(PLG, "plg1_after_tilts.csv")))}; dis = {int(q["index"]): float(q["distance_mpc"]) for q in csv.DictReader(open(os.path.join(HERE, "stw1_distances.csv")))}
    for j in np.flatnonzero(z["kind"] == 1):
        k = (z["id"] == j) & (z["V"] > 0) & (z["st"] + z["gs"] > 1)
        if k.sum() < 3 or not 9.884 <= z["ms"][j] <= 11.484 or float(til[int(j)]["tilt_image"]) < 40: continue
        q = til[int(j)]; s = {"Apertif": 75., "WALLABY": 70.}[q["survey"]] / H0; o = np.argsort(z["r"][k])
        O.append(dict(n=q["name"], part=q["survey"], r=z["r"][k][o] * s, own=(z["st"] + z["gs"])[k][o] * s, V=z["V"][k][o], ms=float(z["ms"][j]) + 2 * math.log10(s), hi=float(z["mg"][j]) - math.log10(1.33) + 2 * math.log10(s), D=dis[int(j)] * s, gas=float(q["tilt_used"]), k=nm.get(plain(q["atlas_name"]), -1)))
    n0 = {p: sum(q["part"] == p for q in O) for p in ("SPARC", "Apertif", "WALLABY")}
    f = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv")); f = f[(f.snr >= 8) & (f.W_50_err < .10 * f.W_50) & (f.mass > 7)].reset_index(drop=True); FT = cKDTree(B.unit(f.ra, f.dec))
    h = B.tsv("alfalfa_a100_haynes2018.tsv").merge(B.tsv("alfalfa_sdss_durbala2020_t1.tsv")[["AGC", "RAJ2000", "DEJ2000", "b/a"]], on="AGC"); h = h[(h.HI == 1) & (h.e_W50 < .2 * h.W50) & (h.logMHI > 7) & h.RAJ2000.notna()].reset_index(drop=True); AT = cKDTree(B.unit(h.RAJ2000, h.DEJ2000)); KEEP = []; why = dict(no_atlas=0, low_tilt=0, no_light=0, no_line=0)
    for q in O:
        i = q["k"]
        if i < 0: why["no_atlas"] += 1; continue
        q["tilt"] = float(tl[i])
        if not q["tilt"] >= 45: why["low_tilt"] += 1; continue
        if not A.good.values[i]: why["no_light"] += 1; continue
        u = B.unit(A.ra.values[i], A.dec.values[i]).ravel(); cz = A.cz.values[i]; hit = None
        for tel, tree, t, rad, vel in (("F", FT, f, 90., "v_opt"), ("A", AT, h, 30., "Vhel")):
            c = [m for m in tree.query_ball_point(u, B.chord(rad)) if not abs(t[vel].values[m] - cz) > 500]
            if c:
                m = min(c, key=lambda m: float(np.linalg.norm(tree.data[m] - u))); hit = (tel, t.iloc[m]); break
        if hit is None: why["no_line"] += 1; continue
        tel, t = hit; q.update(tel=tel, W50=float(t.W_50 if tel == "F" else t.W50), snr=float(t.snr if tel == "F" else t.SNR), Dcat=float(t.distance if tel == "F" else t.Dist) * 70 / H0, hicat=float(t.mass if tel == "F" else t.logMHI) + 2 * math.log10(70 / H0), r0=float(A.r0.values[i]), gr=float(A.gr.values[i])); KEEP.append(q)
    return O, KEEP, n0, why

# ------------------------------------------------------------------ the wide samples' radio half
def wide():
    S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); S = S[S.kind == "radio"].reset_index(drop=True); s = 70 / H0; l = 2 * math.log10(s)
    r = ringof(S.lmhi.values) * s; own = G * (1.12 * 10 ** S.lms.values + 1.28 * 1.33 * 10 ** S.lmhi.values) / ringof(S.lmhi.values) * s
    return dict(ms=S.lms.values + l, hi=S.lmhi.values + l, r=r, own=own, lv=S.lv.values.astype(float), tilt=S.inc.values.astype(float), snr=S.snr.values.astype(float), D=S.D.values * s, gr=S.gr.values.astype(float), size=np.log10(S.r26.values.astype(float) / 206.265 * S.D.values * s), tel=S.tel.values, set=S.set.values)

def width_way(q, D=None, **swap):
    """ring, matter, log speed, star mass, hydrogen of one disc read as the radio half is"""
    D = q["D"] if D is None else D; ms = B.logms(q["r0"], q["gr"], D); hi = q["hicat"] + 2 * math.log10(D / q["Dcat"]); ms, hi = swap.get("ms", ms), swap.get("hi", hi); r = swap.get("r", ringof(hi)); _, x = B.mbx(ms, hi); p = NUM["width_fashi" if q["tel"] == "F" else "width_alfalfa"]
    lv = math.log10(150.) + p["p0"] + p["p1"] * math.log10(q["W50"] / (2 * math.sin(math.radians(swap.get("tilt", q["tilt"])))) / 150.) + NUM["lean"] * x
    return r, G * (1.12 * 10 ** ms + 1.28 * 1.33 * 10 ** hi) / r, swap.get("lv", lv), ms, hi
def curve_way(q, s=1., last=False):
    """ring, matter, log speed by the curve at the ring of its own hydrogen; s scales the distance"""
    r, own = q["r"] * s, q["own"] * s; ring = r[-1] if last else ringof(q["hi"] + 2 * math.log10(s))
    if not r[0] * .8 <= ring <= r[-1] * 1.25: return None
    ring = min(max(ring, r[0]), r[-1]); return ring, float(np.interp(ring, r, own)), math.log10(np.interp(ring, r, q["V"])), q["ms"] + 2 * math.log10(s), q["hi"] + 2 * math.log10(s)
def near(W, ms, hi, n=60, far=.4, ok=None):
    d = np.hypot(W["ms"] - ms, W["hi"] - hi)
    if ok is not None: d = np.where(ok, d, 9.)
    j = np.argsort(d)[:n]; return j if d[j].max() <= far else None
def table(Q, W, n=60, by="W", own_D=True, ok=None):
    """rows of C, of W and the look-alikes for every disc that has all three"""
    C, L, N, K = [], [], [], []
    for q in Q:
        s = 1.
        if not own_D and q["Dcat"] > 15: s = q["Dcat"] / q["D"]
        c = curve_way(q, s); w = width_way(q, q["D"] * s)
        if c is None: continue
        j = near(W, *(w if by == "W" else c)[3:5], n=n, ok=ok)
        if j is None: continue
        C.append(c[:3]); L.append(w[:3]); N.append(j); K.append(q)
    return np.array(C), np.array(L), np.array(N), K
def three(C, L, N, W, rng, draws=DRAWS):
    y = lambda t: (2 * t[:, 2] - np.log10(t[:, 0]), t[:, 1] / t[:, 0]); yc, gc = y(C); yw, gw = y(L); yn, gn = 2 * W["lv"] - np.log10(W["r"]), W["own"] / W["r"]; f = lambda i: np.array([a0(yc[i], gc[i]), a0(yw[i], gw[i]), a0(yn[N[i].ravel()], gn[N[i].ravel()])]); m = f(np.arange(len(C))); e = np.array([f(rng.integers(0, len(C), len(C))) for _ in range(draws)]); d = lambda a: np.array([a[..., 0] - a[..., 2], a[..., 0] - a[..., 1], a[..., 1] - a[..., 2]])
    return m, e.std(0, ddof=1), d(m), d(e).std(1, ddof=1)
def word(d, e):
    whole, read, disc = d; ew, er, ed = e
    if whole < 2 * ew: return "GONE"
    if read >= 2 * er and read >= 2 / 3 * whole: return "THE READING"
    if disc >= 2 * ed and disc >= 2 / 3 * whole: return "THE DISCS"
    if read >= 2 * er and disc >= 2 * ed: return "SOME OF BOTH"
    return "CANNOT TELL"
def line(t, C, L, N, W, seed=1, draws=DRAWS):
    if len(C) < 5: say(f"   {t:52s} {len(C):3d} discs: too few"); return None
    m, em, d, e = three(C, L, N, W, np.random.default_rng(seed), draws); w = word(d, e); u = 10 ** (m + 10)
    say(f"   {t:52s} {len(C):3d} discs: a0 C {u[0]:.3f} ({em[0]:.3f}) W {u[1]:.3f} ({em[1]:.3f}) N {u[2]:.3f} ({em[2]:.3f}) | whole {d[0]:+.3f} +- {e[0]:.3f}  reading {d[1]:+.3f} +- {e[1]:.3f}  discs {d[2]:+.3f} +- {e[2]:.3f} | {w}"); return dict(n=len(C), a0=u.tolist(), whole=d.tolist(), err=e.tolist(), word=w)
def save(tag, J=None):
    open(os.path.join(HERE, f"stw1_{tag}.out"), "w").write("\n".join(OUT) + "\n\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
    if J is not None: json.dump(J, open(os.path.join(HERE, f"stw1_{tag}.json"), "w"), indent=0)

def count():
    O, Q, n0, why = discs(); W = wide(); say(f"discs with a curve {len(O)} {n0}; left out {why}; with picture, tilt of 45 or more and line {len(Q)}: " + ", ".join(f"{p} {sum(q['part'] == p for q in Q)}" for p in ("SPARC", "Apertif", "WALLABY")) + f"; line from FASHI {sum(q['tel'] == 'F' for q in Q)}, ALFALFA {sum(q['tel'] == 'A' for q in Q)}")
    C, L, N, K = table(Q, W); say(f"with a ring inside the curve and 60 look-alikes: {len(K)}: " + ", ".join(f"{p} {sum(q['part'] == p for q in K)}" for p in ("SPARC", "Apertif", "WALLABY"))); say(f"radio half {len(W['ms'])}; tilts of the two ways apart by more than 10 degrees: {sum(abs(q['tilt'] - q['gas']) > 10 for q in K)} of {len(K)}; signal to noise, middle {np.median([q['snr'] for q in K]):.0f}; distance, middle {np.median([q['D'] for q in K]):.0f} Mpc"); save("count")

def planted(kind, seed):
    """made-up world: every speed from the law with 0.9e-10; scatter 0.09 dex in log pull for curves (0.045 in speed), 0.05 dex in line speeds"""
    O, Q, *_ = discs(); W = dict(wide()); g = np.random.default_rng(seed); a = math.log10(.9e-10); sh = .05; true = lambda r, own: .5 * (float(law(own / r, a)) + math.log10(r))
    W["lv"] = .5 * (law(W["own"] / W["r"], a) + np.log10(W["r"])) + g.normal(0, .05, len(W["ms"])) - (sh if kind == "reading" else 0.)
    P = []
    for q in Q:
        q = dict(q); up = sh if kind == "discs" else 0.; q["V"] = 10 ** (np.array([true(r, o) for r, o in zip(q["r"], q["own"])]) + g.normal(0, .045) + up); r, own, _, ms, hi = width_way(q); q["_lv"] = true(r, own) + g.normal(0, .05) + up - (sh if kind == "reading" else 0.); P.append(q)
    global width_way_; C, L, N, K = table(P, W); L[:, 2] = [q["_lv"] for q in K]; m, em, d, e = three(C, L, N, W, g, 60)
    yc = lambda t, dv: a0(2 * (np.array([true(r, o) for r, o in t[:, :2]]) + dv) - np.log10(t[:, 0]), t[:, 1] / t[:, 0]); base = math.log10(.9e-10)
    want = dict(nothing=(0., 0.), reading=(base - yc(L, -sh), 0.), discs=(yc(C, sh) - yc(L, sh), yc(L, sh) - base))[kind]
    return d, want
def check():
    ok = True
    for kind in ("nothing", "reading", "discs"):
        R = [planted(kind, s) for s in range(6)]; d = np.mean([r[0] for r in R], 0); one = np.std([r[0] for r in R], 0, ddof=1); w = R[0][1]; lim = .06 if kind == "nothing" else .08; good = abs(d[1] - w[0]) <= lim and abs(d[2] - w[1]) <= lim; ok &= good
        say(f"{'PASS' if good else 'FAIL'} planted {kind}: middle of 6 made-up skies whole {d[0]:+.3f}, reading {d[1]:+.3f} (asked {w[0]:+.3f}), discs {d[2]:+.3f} (asked {w[1]:+.3f}); one sky scatters by {one[1]:.3f} and {one[2]:.3f}")
    say("KNOWN ANSWERS: " + ("ALL PASS" if ok else "NOT PASSED")); save("check"); return ok

def real():
    O, Q, *_ = discs(); W = wide(); J = {}; T = lambda **k: table(k.pop("Q", Q), k.pop("W", W), **k)[:3]
    say("STW1, first program, the reading. a0 in 1e-10 (error in dex); parts in dex"); J["all"] = line("ALL, the word", *T(), W); base = J["all"]["word"]; say(f"\n   THE WORD: {base}\n")
    pick = lambda f: [q for q in Q if f(q)]; hi_t = W["tilt"] >= 60
    rows = [("v1 SPARC alone", dict(Q=pick(lambda q: q["part"] == "SPARC"))), ("v2 the others alone", dict(Q=pick(lambda q: q["part"] != "SPARC"))), ("v3 the line catalogue's distance beyond 15 Mpc", dict(own_D=False)), ("v4 signal to noise 15 or more", dict(Q=pick(lambda q: q["snr"] >= 15))), ("v5 tilt 60 or more, look-alikes too", dict(Q=pick(lambda q: q["tilt"] >= 60), ok=hi_t)), ("v6 30 look-alikes", dict(n=30)), ("v7 120 look-alikes", dict(n=120)), ("v8 look-alikes by the curve way's masses", dict(by="C")), ("v9 two tilts within 10 degrees", dict(Q=pick(lambda q: abs(q["tilt"] - q["gas"]) <= 10)))]
    for t, k in rows: J[t[:2]] = line(t, *T(**k), W)
    say("   beside, no vote:")
    for p in ("Apertif", "WALLABY"): J[p] = line(p + " alone", *T(Q=pick(lambda q: q["part"] == p)), W)
    ch = [t[:2] for t, _ in rows if J[t[:2]] and J[t[:2]]["word"] != base]; J["word"], J["changed_by"] = base, ch; say(f"\nWORD: {base}, " + (f"FRAGILE: another word in {', '.join(ch)}" if ch else "not fragile")); save("real", J)

def parts():
    O, Q, *_ = discs(); W = wide(); C, L, N, K = table(Q, W); y = lambda t: a0(2 * t[:, 2] - np.log10(t[:, 0]), t[:, 1] / t[:, 0]); g = np.random.default_rng(3); idx = [g.integers(0, len(K), len(K)) for _ in range(DRAWS)]; steps = []
    say("STW1, no vote: from the curve to the width way, one thing changed at a time, each kept in the next line. log a0 of the same discs"); cur = [curve_way(q) for q in K]
    A = C.copy(); steps.append(("curve, its own mass model", A.copy()))
    A = np.array([[c[0], G * (1.12 * 10 ** c[3] + 1.28 * 1.33 * 10 ** c[4]) / c[0], c[2]] for c in cur]); steps.append(("matter laid out by the formula", A.copy()))
    ms = [width_way(q)[3] for q in K]; A = np.array([[c[0], G * (1.12 * 10 ** m + 1.28 * 1.33 * 10 ** c[4]) / c[0], c[2]] for c, m in zip(cur, ms)]); steps.append(("star mass from atlas light", A.copy()))
    hi = [width_way(q)[4] for q in K]; A = np.array([[ringof(h), G * (1.12 * 10 ** m + 1.28 * 1.33 * 10 ** h) / ringof(h), math.log10(np.interp(ringof(h), q["r"], q["V"]))] for q, m, h in zip(K, ms, hi)]); steps.append(("hydrogen from the line, and the ring with it", A.copy()))
    A = np.array([[a[0], a[1], width_way(q, tilt=min(max(q["gas"], 25.), 90.))[2]] for q, a in zip(K, A)]); steps.append(("line for curve, tilt of the gas model", A.copy())); A = np.array([[a[0], a[1], width_way(q)[2]] for q, a in zip(K, A)]); steps.append(("tilt of the picture: now the width way", A.copy())); assert np.allclose(A, L)
    J = []; p0 = None
    for t, a in steps:
        v = y(a); e = np.array([y(a[i]) for i in idx]); s = "" if p0 is None else f"; step {v - p0[0]:+.3f} +- {(e - p0[1]).std(ddof=1):.3f}"; say(f"   {t:48s} a0 {10 ** (v + 10):.3f}{s}"); J.append((t, v)); p0 = v, e
    dv = np.array([l[2] - c[2] for c, l in zip(C, L)]); dm = np.array(ms) - np.array([c[3] for c in cur]); dh = np.array(hi) - np.array([c[4] for c in cur]); s = lambda x: f"middle {np.median(x):+.3f}, spread {1.483 * np.median(abs(x - np.median(x))):.3f}"; say(f"   per disc, width way less curve: log speed {s(dv)}; star mass {s(dm)}; hydrogen {s(dh)}; tilt {s(np.array([q['tilt'] - q['gas'] for q in K]))} degrees"); save("parts", J)

def matched(W, up, lo, rng, n=20, far=.15, draws=300):
    """a0 of the discs `up` against, for each, its n nearest look-alikes among `lo` in star mass and hydrogen mass"""
    y, gn = 2 * W["lv"] - np.log10(W["r"]), W["own"] / W["r"]; I = np.flatnonzero(up); J = np.flatnonzero(lo); d = np.hypot(W["ms"][I][:, None] - W["ms"][J][None], W["hi"][I][:, None] - W["hi"][J][None]); o = np.argsort(d, 1)[:, :n]; k = np.take_along_axis(d, o, 1).max(1) <= far; I, M = I[k], J[o[k]]
    f = lambda i: (a0(y[I[i]], gn[I[i]]), a0(y[M[i].ravel()], gn[M[i].ravel()])); u, v = f(np.arange(len(I))); e = np.array([np.subtract(*f(rng.integers(0, len(I), len(I)))) for _ in range(draws)]); return len(I), u, v, e.std(ddof=1)
def wide_only():
    W = wide(); g = np.random.default_rng(5); J = {}; y = lambda k: a0(2 * W["lv"][k] - np.log10(W["r"][k]), (W["own"] / W["r"])[k]); say(f"STW1, no vote: the radio half by itself, {len(W['ms'])} discs, a0 {10 ** (y(np.arange(len(W['ms']))) + 10):.3f}. The upper third against its look-alikes (star mass and hydrogen mass within 0.15 dex, 20 each) in the lower third; and the middle third against the lower")
    for t, x in (("tilt", W["tilt"]), ("signal to noise", W["snr"]), ("distance", W["D"]), ("size of the picture", W["size"]), ("colour g-r", W["gr"])):
        a, b = np.nanquantile(x, [1 / 3, 2 / 3]); r = [matched(W, k, x <= a, g) for k in (x > b, (x > a) & (x <= b))]; J[t] = [(q[1] - q[2], q[3]) for q in r]; say(f"   {t:22s} thirds end at {a:.3g} and {b:.3g}: upper {10 ** (r[0][1] + 10):.3f} against {10 ** (r[0][2] + 10):.3f}, {r[0][1] - r[0][2]:+.3f} +- {r[0][3]:.3f} dex ({r[0][0]} discs); middle {r[1][1] - r[1][2]:+.3f} +- {r[1][3]:.3f}")
    r = matched(W, W["tel"] == "A", W["tel"] == "F", g); J["ALFALFA less FASHI"] = (r[1] - r[2], r[3]); say(f"   ALFALFA less FASHI: {r[1] - r[2]:+.3f} +- {r[3]:.3f} ({r[0]} discs)")
    k = (W["tilt"] >= 60) & (W["tilt"] <= 80) & (W["snr"] >= 20); r = matched(W, k, ~k, g); d = r[1] - r[2]; J["asked beforehand"] = (d, r[3]); say(f"   ASKED BEFOREHAND, tilt 60 to 80 and signal to noise 20 or more: {10 ** (r[1] + 10):.3f} against {10 ** (r[2] + 10):.3f} for look-alikes among the rest, {d:+.3f} +- {r[3]:.3f} dex ({r[0]} discs). " + ("A CAUSE of the gap" if d >= .15 and d >= 2 * r[3] else "not a cause by the rule (0.15 dex at 2 errors)")); save("wide", J)
if __name__ == "__main__": dict(count=count, check=check, real=real, parts=parts, wide=wide_only)[sys.argv[1]]()
