"""STW1, blind second program, written from FROZEN_CRITERIA.md alone. The same discs read by their curve (C) and by line width plus picture (W), against look-alikes among radio discs (N).
    nice -n 5 python3 -B -W ignore b_stw1.py          inputs, known answers, reading; writes b_stw1.out
    nice -n 5 python3 -B -W ignore b_stw1.py inputs   counts and checks of the inputs only, no a0
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, csv, json, re
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, pandas as pd
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.normpath(os.path.join(HERE, "..", "..", "..")); EXT = os.path.join(TOP, "_external_data"); RR = os.path.join(TOP, "real_research", "data")
G = 4.30091e-6; UNIT = 1e6 / 3.0856775814913673e19; CL = 299792.458; H = 67.4; DRAWS = 500; NEAR, FAR = 60, .4
J = json.load(open(os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding", "given", "numbers.json")))
RULE = {t: (J["width_" + n]["p0"], J["width_" + n]["p1"]) for t, n in (("F", "fashi"), ("A", "alfalfa"))}
L = np.log10; OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
END = "Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."

# ---------------------------------------------------------------- formulas
def law(gn, la): return L((gn + np.sqrt(gn * gn + 4 * 10. ** la / UNIT * gn)) / 2)              # log pull, (km/s)^2 per kpc
def ring(lmhi): return .55 * 10 ** (.506 * lmhi - 3.293)
def tilt(ba): return np.degrees(np.arccos(np.sqrt(np.clip((np.asarray(ba, float) ** 2 - .04) / .96, 0, 1))))
def share(lms, lmhi): g = lmhi + math.log10(1.33); mb = np.clip(L(10 ** lms + 10 ** g), 8.5, 11.5); return g - lms - np.polyval(J["usual_gas_share"], mb)
def speed(w50, inc, tel, x): p = RULE[tel]; return L(150) + p[0] + p[1] * L(w50 / (2 * np.sin(np.radians(inc))) / 150) + J["lean"] * x
def width(lv, inc, tel, x): p = RULE[tel]; return 150 * 10 ** ((lv - L(150) - p[0] - J["lean"] * x) / p[1]) * 2 * np.sin(np.radians(inc))
def simple(lms, lmhi, r): return G * (1.12 * 10 ** lms + 1.28 * 1.33 * 10 ** lmhi) / r            # speed squared of ordinary matter, the wide samples' form
def stars(r26, g26, ebv, D): r0 = r26 - 2.165 * ebv; gr = g26 - 3.214 * ebv - r0; return L(.5 * 10 ** (.4 * (22.5 - r0)) * D * D) + J["star_light"]["c0"] + J["star_light"]["c1"] * (gr - .6)

# ---------------------------------------------------------------- the discs with curves
def key(n):
    m = re.match(r"^([A-Z]+)[ -]?0*(\d+)(.*)$", n.upper().replace(" ", "").replace("_", "")); return m.group(1) + m.group(2) + m.group(3) if m else n.upper()
def sparc():
    o, seen = [], set()
    for line in open(os.path.join(RR, "SPARC_Lelli2016c.mrt")):
        t = line.split()
        if len(t) != 19 or t[0] in seen: continue
        try: D, fD, inc, Lk, MHI, Q = float(t[2]), int(t[4]), float(t[5]), float(t[7]), float(t[13]), int(t[17])
        except ValueError: continue
        seen.add(t[0]); p = os.path.join(RR, "sparc_data", t[0] + "_rotmod.dat"); ms = math.log10(.5 * Lk * 1e9)
        if Q > 2 or inc < 30 or not 9.6 <= ms - .284 <= 11.2 or not os.path.exists(p): continue
        d = np.loadtxt(p, ndmin=2); sq = lambda x: x * np.abs(x); b = sq(d[:, 3]) + .5 * sq(d[:, 4]) + .7 * sq(d[:, 5]); k = (d[:, 0] > 0) & (d[:, 1] > 0) & (d[:, 2] < .1 * d[:, 1]) & (b > 0)
        if not k.any(): continue
        f = 73 / H if fD == 1 else 1.; o.append(dict(name=t[0], part="SPARC", r=d[k, 0] * f, V=d[k, 1], own=b[k] * f, ms=ms + 2 * L(f), hi=math.log10(MHI * 1e9) + 2 * L(f), D=D * f, inc=inc, atlas=key(t[0])))
    return o
def tsv(p):
    l = [x.rstrip("\n") for x in open(p) if x.strip() and x[0] != "#"]; h = l[0].split("\t"); return pd.DataFrame([[c.strip() for c in x.split("\t")] for x in l[3:]], columns=[c.strip() for c in h])
def others():
    z = np.load(os.path.join(EXT, "eqp1_rings.npz")); T = {int(q["index"]): q for q in csv.DictReader(open(os.path.join(TOP, "closure_2026_12_25", "PLG1_does_the_law_come_out_by_itself", "plg1_after_tilts.csv")))}
    DD = {int(q["index"]): (q["name"], float(q["distance_mpc"])) for q in csv.DictReader(open(os.path.join(HERE, "..", "stw1_distances.csv")))}          # the surveys' own distances, handed over with the brief
    o = []
    for j in np.flatnonzero(z["kind"] == 1):
        k = (z["id"] == j) & (z["V"] > 0) & (z["st"] + z["gs"] > 1)
        if k.sum() < 3 or not 9.884 <= z["ms"][j] <= 11.484 or int(j) not in T: continue
        t = T[int(j)]
        if float(t["tilt_image"]) < 40: continue
        ap = t["survey"] == "Apertif"; f = (75. if ap else 70.) / H; n, D = DD[int(j)]; assert n == t["name"]
        o.append(dict(name=t["name"], part=t["survey"], r=z["r"][k] * f, V=z["V"][k], own=(z["st"] + z["gs"])[k] * f, ms=float(z["ms"][j]) + 2 * L(f), hi=float(z["mg"][j]) - L(1.33) + 2 * L(f), D=D * f, inc=float(t["tilt_used"]), atlas=t["atlas_name"], ti=float(t["tilt_image"])))
    return o

# ---------------------------------------------------------------- picture and line
OTHER = {"UGC2487": "NGC1169", "UGC2953": "IC356", "UGC3546": "NGC2273", "UGC5253": "NGC2985", "UGC6786": "NGC3900", "UGC6787": "NGC3898", "UGC8699": "NGC5289", "UGC9133": "NGC5533", "UGC11914": "NGC7217"}          # the same galaxies under their other catalogue names, for one extra row
def pictures(D, other=False):
    """sb26 light where the atlas has it; where it has none (-1) the atlas's total light in g and r"""
    S = pd.read_csv(os.path.join(EXT, "dtf1_desi_tf", "sga.csv"), usecols=["galaxy", "ra", "dec", "ba", "z_leda", "g_mag_sb26", "r_mag_sb26", "ebv", "d26", "flux_g", "flux_r"]); S["galaxy"] = S.galaxy.astype(str).str.strip()
    S["key"] = [key(n) for n in S.galaxy]; byname = S.drop_duplicates("galaxy").set_index("galaxy"); bykey = S.sort_values("d26", ascending=False).drop_duplicates("key").set_index("key")
    for q in D:
        T, n = (bykey, q["atlas"]) if q["part"] == "SPARC" else (byname, q["atlas"]); q["pic"] = None
        if other and n not in T.index: n = OTHER.get(n, n)
        if n in T.index:
            t = q["pic"] = T.loc[n].to_dict(); t["total"] = not (t["r_mag_sb26"] > 0 and t["g_mag_sb26"] > 0)
            if t["total"]: t["r_mag_sb26"], t["g_mag_sb26"] = 22.5 - 2.5 * L(t["flux_r"]), 22.5 - 2.5 * L(t["flux_g"])
def apart(ra, de, r0, d0): return np.hypot((ra - r0 + 180) % 360 - 180, 0) * np.cos(np.radians(d0)) * 3600, (de - d0) * 3600
def lines(D, first="near"):
    """first = near: the nearest line, then the cuts in quality; good: the nearest among lines that pass the cuts"""
    F = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv"), usecols=["ra", "dec", "v_opt", "W_50", "W_50_err", "snr", "distance", "mass"])
    A = tsv(os.path.join(RR, "alfalfa_a100_haynes2018.tsv")).merge(tsv(os.path.join(RR, "alfalfa_sdss_durbala2020_t1.tsv"))[["AGC", "RAJ2000", "DEJ2000"]], on="AGC")
    A = pd.DataFrame(dict(ra=A.RAJ2000, dec=A.DEJ2000, v_opt=A.Vhel, W_50=A.W50, W_50_err=A.e_W50, snr=A.SNR, distance=A.Dist, mass=A.logMHI, code=A.HI)).apply(pd.to_numeric, errors="coerce")
    F["good"] = (F.snr >= 8) & (F.W_50_err < .1 * F.W_50) & (F.W_50 > 0); A["good"] = (A.code == 1) & (A.W_50_err < .2 * A.W_50) & (A.W_50 > 0)
    for q in D:
        q["line"] = None; p = q["pic"]
        if p is None: continue
        for tel, T, lim in (("F", F, 90.), ("A", A, 30.)):
            s = np.hypot(*apart(T.ra.values, T.dec.values, p["ra"], p["dec"])); k = (s < lim) & (np.abs(T.v_opt.values - p["z_leda"] * CL) < 500)
            if first == "good": k = k & T.good.values
            if not k.any(): continue
            j = np.flatnonzero(k)[np.argmin(s[k])]; t = T.iloc[j]
            if t.good: q["line"] = dict(tel=tel, w=float(t.W_50), snr=float(t.snr), D=float(t.distance), m=float(t["mass"]), sep=float(s[j])); break

# ---------------------------------------------------------------- the wide samples' radio half, on 67.4
def wide():
    S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); S = S[S.kind == "radio"].reset_index(drop=True); f = 70 / H
    W = dict(ms=S.lms.values + 2 * L(f), hi=S.lmhi.values + 2 * L(f), lv=S.lv.values, r=ring(S.lmhi.values) * f, own=simple(S.lms.values, S.lmhi.values, ring(S.lmhi.values)) * f, ra=S.ra.values, dec=S.dec.values)
    for k in ("D", "inc", "snr", "gr", "r26", "rr", "tel", "set", "W", "r0"): W[k] = S[k].values
    W["gn"] = W["own"] / W["r"]; W["y"] = 2 * W["lv"] - L(W["r"]); W["x70"] = S.x.values; W["raw"] = S; return W

def two_ways(D, own_line_distance=False, clamp_w=False, image_min=45., stars_own=False):
    """keeps the discs the page asks for and gives each its C and W numbers"""
    o = []; why = dict(picture=0, tilt=0, line=0, ring=0)
    for q in D:
        p, l = q["pic"], q["line"]
        if p is None: why["picture"] += 1; continue
        i = float(tilt(p["ba"]))
        if i < image_min: why["tilt"] += 1; continue
        if l is None: why["line"] += 1; continue
        dc = l["D"] * 70 / H; f = dc / q["D"] if own_line_distance and l["D"] > 15 else 1.; Dd = q["D"] * f; r, own, ms, hi = q["r"] * f, q["own"] * f, q["ms"] + 2 * L(f), q["hi"] + 2 * L(f); k = np.argsort(r); r, own, V = r[k], own[k], q["V"][k]
        rc = ring(hi)
        if r[-1] < .8 * rc or r[0] > 1.25 * rc: why["ring"] += 1; continue
        rk = min(max(rc, r[0]), r[-1]); at = lambda x: float(np.interp(x, r, V)); bt = lambda x: float(np.interp(x, r, own))
        sm = float(stars(p["r_mag_sb26"], p["g_mag_sb26"], p["ebv"], Dd)) if not (stars_own and p["total"]) else ms; hm = l["m"] + 2 * L(Dd / l["D"]); rw = ring(hm); rw = min(max(rw, r[0]), r[-1]) if clamp_w else rw; x = float(share(sm, hm)); lv = float(speed(l["w"], i, l["tel"], x))
        o.append(dict(name=q["name"], part=q["part"], total=p["total"], tel=l["tel"], snr=l["snr"], w=l["w"], i=i, ic=q["inc"], D=Dd, ra=p["ra"], dec=p["dec"], x=x, msC=ms, hiC=hi, msW=sm, hiW=hm, rC=rk, rW=rw, vC=at(rk), ownC=bt(rk), vCw=at(rw), rin=r[0], rout=r[-1], lvW=lv, free=rc))
    return pd.DataFrame(o), why
def steps(T):
    """from C to W, one thing changed at a time: (log pull, ordinary pull) at each stage"""
    s1 = simple(T.msC, T.hiC, T.rC); s2 = simple(T.msW, T.hiC, T.rC); s3 = simple(T.msW, T.hiW, T.rW); lt = L(np.sin(np.radians(T.ic)) / np.sin(np.radians(T.i))); c = lambda lv, r: 2 * lv - L(r)
    return [("C", c(L(T.vC), T.rC), T.ownC / T.rC), ("matter's layout", c(L(T.vC), T.rC), s1 / T.rC), ("star mass", c(L(T.vC), T.rC), s2 / T.rC), ("hydrogen, and with it the ring", c(L(T.vCw), T.rW), s3 / T.rW), ("tilt", c(L(T.vCw) + lt, T.rW), s3 / T.rW), ("line for curve", c(T.lvW, T.rW), s3 / T.rW)]

# ---------------------------------------------------------------- reading a0
def root(y, gn): g = 10. ** y; return L(np.maximum(g * g / gn - g, 1e-9) * UNIT)          # the log a0 at which the law gives exactly this pull
def a0(y, gn):
    y, gn = np.ravel(y), np.ravel(gn); lo, hi = -14., -7.
    for _ in range(45):
        m = (lo + hi) / 2; lo, hi = (m, hi) if np.median(y - law(gn, m)) > 0 else (lo, m)
    return (lo + hi) / 2
def alike(ms, hi, W, near=NEAR, far=FAR, pool=None, ra=None, dec=None):
    """the nearest radio discs in star mass and hydrogen mass; far discs are marked; a disc is not its own look-alike if its place is given"""
    J = np.arange(len(W["ms"])) if pool is None else np.flatnonzero(pool); d = np.hypot(np.asarray(ms)[:, None] - W["ms"][J], np.asarray(hi)[:, None] - W["hi"][J])
    if ra is not None: d = np.where(np.hypot(*apart(W["ra"][J][None], W["dec"][J][None], np.asarray(ra)[:, None], np.asarray(dec)[:, None])) < 90, 99., d)
    o = np.argsort(d, 1)[:, :near]; return J[o], np.take_along_axis(d, o, 1)[:, -1] <= far
def three(yC, gC, yW, gW, yN, gN, draws=DRAWS, seed=1):
    """yN, gN: discs x look-alikes. Returns a0 of C, W, N, the three numbers and their errors"""
    c, w, n = a0(yC, gC), a0(yW, gW), a0(yN, gN); o = dict(C=c, W=w, N=n, whole=c - n, reading=c - w, discs=w - n, num=len(yC))
    if draws:
        rng = np.random.default_rng(seed); rC, rW, rN = root(yC, gC), root(yW, gW), root(yN, gN); e = []
        for _ in range(draws): i = rng.integers(0, len(rC), len(rC)); a, b, d = np.median(rC[i]), np.median(rW[i]), np.median(rN[i]); e.append((a - d, a - b, b - d, a, b, d))
        o.update(zip(("ewhole", "ereading", "ediscs", "eC", "eW", "eN"), np.std(e, 0, ddof=1)))
    return o
def word(o):
    w, r, d = (o[k] for k in ("whole", "reading", "discs")); R, D_ = r >= 2 * o["ereading"], d >= 2 * o["ediscs"]
    if abs(w) < 2 * o["ewhole"]: return "GONE"
    if R and r >= 2 / 3 * w and w > 0: return "THE READING"
    if D_ and d >= 2 / 3 * w and w > 0: return "THE DISCS"
    return "SOME OF BOTH" if R and D_ else "CANNOT TELL"
def cw(T): return 2 * L(T.vC.values) - L(T.rC.values), (T.ownC / T.rC).values, 2 * T.lvW.values - L(T.rW.values), simple(T.msW.values, T.hiW.values, T.rW.values) / T.rW.values
def read(T, W, near=NEAR, by="W", pool=None, own=False, **k):
    J, ok = alike(T["ms" + by].values, T["hi" + by].values, W, near, pool=pool, **({} if own else dict(ra=T.ra.values, dec=T.dec.values))); return three(*(q[ok] for q in cw(T)), W["y"][J[ok]], W["gn"][J[ok]], **k), ok, J
u = lambda x: 10 ** (x + 10)
def row(t, o): say(f"   {t:66s} {o['num']:3d}  C {u(o['C']):.3f}  W {u(o['W']):.3f}  N {u(o['N']):.3f} | whole {o['whole']:+.3f} +- {o['ewhole']:.3f}  reading {o['reading']:+.3f} +- {o['ereading']:.3f}  discs {o['discs']:+.3f} +- {o['ediscs']:.3f} | {word(o)}")

# ---------------------------------------------------------------- known answers
def known(T, W, skies=40):
    J, ok = alike(T.msW.values, T.hiW.values, W, ra=T.ra.values, dec=T.dec.values); T = T[ok].reset_index(drop=True); J = J[ok]; _, gC, _, gW = cw(T); rng = np.random.default_rng(11); la = math.log10(.9e-10); good = True
    p1 = np.where(W["tel"] == "A", RULE["A"][1], RULE["F"][1]); tel = T.tel.values
    def sky(narrow, faster, noise):
        yC = law(gC, la) + 2 * faster + noise * rng.normal(0, .09, len(T)); lv = (law(gW, la) + L(T.rW.values)) / 2 + faster + noise * rng.normal(0, .05, len(T)); w = np.array([width(*q) for q in zip(lv, T.i, tel, T.x)]) * 10 ** -narrow; lv = np.array([speed(*q) for q in zip(w, T.i, tel, T.x)])
        n = (law(W["gn"], la) + L(W["r"])) / 2 + noise * rng.normal(0, .05, len(W["r"])) - p1 * narrow; return three(yC, gC, 2 * lv - L(T.rW.values), gW, (2 * n - L(W["r"]))[J], W["gn"][J], draws=0)
    say(f"KNOWN ANSWERS, {len(T)} discs, the mean of {skies} made-up skies each (in brackets the spread of one sky)")
    for t, nar, fas, lim in (("1 nothing planted", 0, 0, .06), ("2 reading planted, lines narrower by 0.05 dex", .05, 0, .08), ("3 discs planted, curve and line faster by 0.05 dex", 0, .05, .08)):
        want = sky(nar, fas, 0); S = [sky(nar, fas, 1) for _ in range(skies)]; v = {k: np.array([q[k] for q in S]) for k in ("whole", "reading", "discs")}; law_ = dict(whole=want["whole"], reading=want["reading"] if nar else 0., discs=want["discs"] if fas else 0.); p = all(abs(v[k].mean() - law_[k]) < lim for k in v); good &= p
        say(f"   {'PASS' if p else 'FAIL'} {t:52s} " + "  ".join(f"{k} {v[k].mean():+.3f} ({v[k].std(ddof=1):.3f}), asked {law_[k]:+.3f}" for k in v) + f"; single skies inside {lim}: " + " ".join(f"{np.mean(abs(v[k] - law_[k]) < lim):.0%}" for k in v))
    return good

# ---------------------------------------------------------------- the radio half by itself
def wmed(x, w): k = np.argsort(x); c = np.cumsum(w[k]); return x[k][np.searchsorted(c, c[-1] / 2)]
def against(W, A, seed=5, near=NEAR):
    """discs A (mask) against their look-alikes among the radio discs outside A"""
    i = np.flatnonzero(A); J, ok = alike(W["ms"][i], W["hi"][i], W, near, pool=~A); i, J = i[ok], J[ok]; a, b = a0(W["y"][i], W["gn"][i]), a0(W["y"][J], W["gn"][J]); R = root(W["y"], W["gn"]); rng = np.random.default_rng(seed); e, e2 = [], []
    for _ in range(DRAWS):
        k = rng.integers(0, len(i), len(i)); e.append(np.median(R[i[k]]) - np.median(R[J[k]])); m = np.bincount(rng.integers(0, len(R), len(R)), minlength=len(R)); c = np.bincount(J[k].ravel(), minlength=len(R)) * m; e2.append(np.median(R[i[k]]) - wmed(R[c > 0], c[c > 0]))
    return dict(n=len(i), of=int(A.sum()), a=a, b=b, d=a - b, e=np.std(e, ddof=1), e2=np.std(e2, ddof=1))
def show(t, o): say(f"   {t:52s} {o['n']:4d} of {o['of']:4d}: a0 {u(o['a']):.3f}, look-alikes among the rest {u(o['b']):.3f}, step {o['d']:+.3f} +- {o['e']:.3f} ({o['e2']:.3f} with the look-alikes drawn anew too)")
def radio(W):
    say(); say("THE RADIO HALF BY ITSELF: each group against its 60 look-alikes in star mass and hydrogen mass among the radio discs outside the group (no vote)")
    for t, k in (("tilt", "inc"), ("signal to noise", "snr"), ("distance, Mpc", "D"), ("size r26, kpc", "r26"), ("colour g-r", "gr")):
        q = np.quantile(W[k], [0, 1 / 3, 2 / 3, 1]); g = np.digitize(W[k], q[1:3])
        for j in range(3): show(f"{t}, {q[j]:.2f} to {q[j + 1]:.2f}", against(W, g == j))
    for t, n in (("F", "FASHI"), ("A", "ALFALFA"), ("C", "marked C in the table")): show("telescope " + n, against(W, W["tel"] == t))
    say("   ASKED BEFOREHAND"); A = (W["inc"] >= 60) & (W["inc"] <= 80) & (W["snr"] >= 20); o = against(W, A); show("tilt 60 to 80 and signal to noise 20 or more", o); say(f"   -> {'YES' if o['d'] >= .15 and o['d'] >= 2 * o['e'] else 'NO'}, against the line of 0.15 dex at 2 errors")
    show("   the same, signal to noise 30 or more", against(W, (W["inc"] >= 60) & (W["inc"] <= 80) & (W["snr"] >= 30))); show("   the same, 30 look-alikes", against(W, A, near=30))

# ---------------------------------------------------------------- the run
def main():
    W = wide(); D = sparc() + others(); say(f"PLG1's discs: {sum(q['part'] == 'SPARC' for q in D)} SPARC, {sum(q['part'] != 'SPARC' for q in D)} others; radio discs {len(W['y'])}")
    S = W["raw"]; k = np.isin(W["tel"], ["F", "A"]); dv = max(abs(speed(S.W[k & (W["tel"] == t)].values, S.inc[k & (W["tel"] == t)].values, t, S.x[k & (W["tel"] == t)].values) - S.lv[k & (W["tel"] == t)].values).max() for t in "FA"); say(f"the width rule gives back the stored speeds of the radio discs to {dv:.1e} dex"); assert dv < 1e-6
    pictures(D); lines(D); T, why = two_ways(D); n = lambda T: ", ".join(f"{k} {v}" for k, v in T.groupby("part").size().items()); q = [d for d in D if d["part"] == "SPARC" and d["pic"] and d["line"]]
    say(f"left out: no picture {why['picture']}, tilt below 45 {why['tilt']}, no line {why['line']}, ring outside the curve {why['ring']}; left {len(T)} ({n(T)}); lines from FASHI {(T.tel == 'F').sum()}, ALFALFA {(T.tel == 'A').sum()}; SPARC discs with picture and line {len(q)}"); t = T[T.total]
    say(f"no sb26 light in the atlas, total light used: {', '.join(t.name)}"); say("their star mass by light less by curve, dex: " + " ".join(f"{a:+.2f}" for a in t.msW - t.msC) + f"; other SPARC discs, middle {np.median((T.msW - T.msC)[(T.part == 'SPARC') & ~T.total]):+.3f}")
    say(f"middle of line less curve in log hydrogen {np.median(T.hiW - T.hiC):+.3f}; middle of picture's less curve's tilt {np.median(T.i - T.ic):+.1f} degrees"); say()
    if "inputs" in sys.argv[1:]: return
    if not known(T, W): say("a known answer failed: no reading"); return
    o, ok, J = read(T, W); U = T[ok].reset_index(drop=True); s = (T.part == "SPARC").values
    say(); say(f"THE READING, discs with look-alikes within {FAR} dex: {ok.sum()} ({n(U)}); a0 in 1e-10, steps in dex"); row("all", o); main_ = word(o); res = {}
    a1 = read(T[s], W)[0]; a2 = read(T[~s], W)[0]; row("SPARC", a1); row("the others", a2); say(f"   errors of a0 (dex): all C {o['eC']:.3f} W {o['eW']:.3f} N {o['eN']:.3f}; the radio half as a whole {u(a0(W['y'], W['gn'])):.3f}")
    say(); say("ROWS WITH A VOTE ON FRAGILE"); T3, _ = two_ways(D, own_line_distance=True); rows = (("v1 SPARC alone", a1), ("v2 the others alone", a2), ("v3 the line catalogue's distance beyond 15 Mpc", read(T3, W)[0]), ("v4 signal to noise 15 or more", read(T[T.snr >= 15], W)[0]), ("v5 tilt 60 or more, look-alikes too", read(T[T.i >= 60], W, pool=W["inc"] >= 60)[0]), ("v6 30 look-alikes", read(T, W, 30)[0]), ("v7 120 look-alikes", read(T, W, 120)[0]), ("v8 look-alikes by the curve way's masses", read(T, W, by="C")[0]), ("v9 two tilts within 10 degrees", read(T[abs(T.i - T.ic) <= 10], W)[0]))
    for t, r in rows: row(t, r); res[t] = word(r)
    ch = [t.split()[0] for t in res if res[t] != main_]; say(f"   LANE WORD OF THIS PROGRAM: {main_}{', FRAGILE (' + ', '.join(ch) + ')' if ch else ', not fragile'}")
    say(); say("ROWS WITHOUT A VOTE: the other choices where the page leaves one open")
    row("discs without sb26 light left out", read(T[~T.total], W)[0]); row("  their star mass from the curve's own model", read(two_ways(D, stars_own=True)[0], W)[0]); row("a disc may be its own look-alike", read(T, W, own=True)[0]); row("ring of W kept inside the curve too", read(two_ways(D, clamp_w=True)[0], W)[0]); row("v4 with look-alikes of 15 or more too", read(T[T.snr >= 15], W, pool=W["snr"] >= 15)[0])
    row("discs whose free ring lies inside the curve", read(T[(T.free <= T.rout) & (T.free >= T.rin)], W)[0]); row("look-alikes with signal to noise 20 or more", read(T, W, pool=W["snr"] >= 20)[0])
    lines(D, "good"); row("nearest line among the good ones", read(two_ways(D)[0], W)[0]); D2 = sparc() + others(); pictures(D2, True); lines(D2); T2, _ = two_ways(D2); row("SPARC galaxies under their other names too", read(T2, W)[0])
    say(); say("WHICH PART OF THE READING (no vote): from C to W, one thing changed at a time; a0 and the step in log a0")
    for t, X in (("all", U), ("SPARC", U[U.part == "SPARC"]), ("the others", U[U.part != "SPARC"])):
        X = X.reset_index(drop=True); st = steps(X); R = [root(y.values, g.values) for _, y, g in st]; v = [a0(y.values, g.values) for _, y, g in st]; rng = np.random.default_rng(3); I = [rng.integers(0, len(X), len(X)) for _ in range(DRAWS)]; say(f"   {t}, {len(X)} discs: C {u(v[0]):.3f}")
        for j in range(1, len(st)): say(f"      {st[j][0]:32s} a0 {u(v[j]):.3f}, step {v[j] - v[j - 1]:+.3f} +- {np.std([np.median(R[j][i]) - np.median(R[j - 1][i]) for i in I], ddof=1):.3f}")
    say(f"   disc by disc: middle of log speed by line less by curve at the same ring and tilt, all {np.median(U.lvW - L(U.vCw) - L(np.sin(np.radians(U.ic)) / np.sin(np.radians(U.i)))):+.4f} dex; middle of the turn of tilt {np.median(L(np.sin(np.radians(U.ic)) / np.sin(np.radians(U.i)))):+.4f} dex")
    radio(W); say(); say(END); open(os.path.join(HERE, "b_stw1.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
