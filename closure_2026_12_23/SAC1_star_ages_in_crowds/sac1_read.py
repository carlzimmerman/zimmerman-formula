"""SAC1 checks and reading. python3 -B -W ignore sac1_read.py check|main|rows|side canonical|alt -> sac1_<what>_<footing>.out"""
import json; from sac1_lib import *
what, ft = sys.argv[1], sys.argv[2]; OUT = []; SL = json.load(open(os.path.join(HERE, "sac1_slopes.json"))); C1 = .7547362; LIBS = ("main", "nocut", "littledust", "muchdust", "poor", "rich", "bursts"); Q, R = discs(ft)
def say(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
A = pd.concat([q.m for q in Q], ignore_index=True); N = np.cumsum([0] + [len(q.m) for q in Q]); split = lambda v: [np.asarray(v)[a:b] for a, b in zip(N[:-1], N[1:])]; cat = lambda f: np.concatenate([np.asarray(f(q)) for q in Q]); Y, GAM, SP, POS, LONE = cat(lambda q: q.y), cat(lambda q: q.gam), cat(lambda q: q.sp), np.concatenate([q.pos for q in Q]), cat(lambda q: q.lone); LD = np.log10(A.D.values); SET = np.repeat(np.arange(len(Q)), np.diff(N)); G = np.unique(SET * 100000 + cat(lambda q: q.g), return_inverse=True)[1]
FULL = (A.spec & A.phot & A.wise).values
def engine(use, y=None):
    """crowding with every set's own terms and levels out; returns the disc numbers, that column, and a cleaner that takes the same terms out of a miss"""
    y = Y if y is None else y; I, C, ZZ = [], [], []
    for i, q in enumerate(Q):
        k = np.flatnonzero(use[N[i]:N[i + 1]])
        if len(k) < 30: continue
        t = (q.S / q.sp)[k]; Z = np.c_[t, q.P.X[k] / q.sp[k][:, None], R.L.dummies(np.unique(q.g[k], return_inverse=True)[1])]; n = np.sqrt((Z ** 2).sum(0)); U, sv, _ = np.linalg.svd(Z[:, n > 1e-9] / n[n > 1e-9], full_matrices=False); U = U[:, sv > 1e-9 * sv[0]]; c = t * y[N[i] + k]; C.append(c - U @ (U.T @ c)); I.append(N[i] + k); ZZ.append(U)
    J = np.cumsum([0] + [len(i) for i in I])
    def clean(e): return np.concatenate([e[a:b] - U @ (U.T @ e[a:b]) for a, b, U in zip(J[:-1], J[1:], ZZ)])
    return np.concatenate(I), np.concatenate(C), clean
def draws(I, nb, seed):
    rng = np.random.default_rng(seed); o = []
    for _ in range(4): c = R.cubes_(POS[I], 40., rng); m = c.max() + 1; o.append((c, m, rng.multinomial(m, np.full(m, 1 / m), nb // 4).astype(float)))
    return o
def slope(e, use, y=None, nb=400, seed=3, eng=None):
    """slope on crowding of e (a miss in log speed), in log a0; error = larger of whole cubes and shuffles among like discs"""
    I, C, clean = engine(use, y) if eng is None else eng; E = clean((e / SP)[I]); g = np.unique(G[I], return_inverse=True)[1]; cc = C @ C; b = C @ E / cc; bb = []
    for c, m, w in draws(I, nb, seed): bb.append((w @ np.bincount(c, C * E, m)) / (w @ np.bincount(c, C * C, m)))
    rng = np.random.default_rng(seed + 1); sh = [C @ E[R.L.perm(g, rng)] / cc for _ in range(nb // 2)]; return b, max(np.std(np.concatenate(bb)), np.std(sh)), len(I)
def marks(use, names, M=None, plant=None):
    M = A if M is None else M; X = base(M.gr.values[use], LD[use]); o = np.zeros((len(A), len(names)))
    for i, n in enumerate(names): v = M[n].values[use] + (0 if plant is None else plant[use, i]); o[use, i] = left(v, X)[0]
    return o
def delta(use, sl, Rm):
    """colour part and marks part of true less listed star mass; the library's overall scale of star mass is no matter of place and is taken off"""
    c = base(A.gr.values) @ np.array(sl["colour"]) - C1 * A.gr.values; c = c - c[use].mean(); return np.where(use, c, 0.), np.where(use, np.nan_to_num(Rm) @ np.array(sl["slopes"]), 0.)
def m_of(use, sl, Rm=None, y=None, colour=True, eng=None, nb=400):
    """returns {division: (m, chance error)} for division by 1 and by the share seen"""
    Rm = marks(use, sl["marks"]) if Rm is None else Rm; c, d = delta(use, sl, Rm); eng = engine(use, y) if eng is None else eng; return {k: slope(GAM * ((c if colour else 0) + d / s), use, eng=eng, nb=nb)[:2] for k, s in (("whole", 1.), ("by share", sl["share"]))}
def word(m, e): return "STAR MASSES DO NOT MAKE IT" if m - 2 * e > -.04 else "STAR MASSES MAKE HALF OR MORE" if m + 2 * e < -.04 else "CANNOT TELL"
def verdict(r, sysm): w = {word(v[0], np.hypot(v[1], sysm[k])) for k, v in r.items()}; return w.pop() if len(w) == 1 else "CANNOT TELL"
def show(r, sysm): return "; ".join(f"{k}: m = {v[0]:+.4f} +- {np.hypot(v[1], sysm[k]):.4f} (chance {v[1]:.4f})" for k, v in r.items())
def libs(use, eng): return {l: m_of(use, SL[f"{l}|wise"], eng=eng) for l in LIBS}
def trait(v, use, y=None, nb=400, seed=3):
    """slope of a left-over mark on crowding at one colour, star light, distance, tilt and the level of its like discs (set, side of the sky, tenth of distance)"""
    y = Y if y is None else y; k = np.flatnonzero(use); lr = A.lr.values[k]; lr = lr - lr.mean(); X = np.c_[base(A.gr.values[k], LD[k]), lr, lr ** 2, np.cos(np.radians(A.inc.values[k])), R.L.dummies(np.unique(G[k], return_inverse=True)[1])]; e = left(v[k], X)[0]; c = R.out_of(X, y[k][:, None])[:, 0]; cc = c @ c; b = c @ e / cc; bb = [(w @ np.bincount(q, c * e, m)) / (w @ np.bincount(q, c * c, m)) for q, m, w in draws(k, nb, seed)]; rng = np.random.default_rng(seed); g = np.unique(G[k], return_inverse=True)[1]; sh = [c @ e[R.L.perm(g, rng)] / cc for _ in range(nb // 2)]; return b, max(np.std(np.concatenate(bb)), np.std(sh)), float(1.4826 * np.median(abs(e)))
def end(): open(os.path.join(HERE, f"sac1_{what}_{ft}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
if __name__ == "__main__":
    say(f"SAC1 {what}, {ft}; discs {len(A)}, with all marks {FULL.sum()}"); S0 = SL["main|wise"]
    if what in ("check1", "check2"):
        rng = np.random.default_rng(11); Rm = marks(FULL, S0["marks"]); z = {k: [] for k in ("whole", "by share")}; za = []
        for i in range(100 if what == "check1" else 0):
            y = Y[R.L.perm(np.where(FULL, G, G.max() + 1 + G), rng)]; r = m_of(FULL, S0, Rm, eng=engine(FULL, y), nb=200)
            for k in z: z[k].append(r[k][0] / r[k][1])
            t = trait(A.dn.values, FULL, y, nb=200); za.append(t[0] / t[1])
        for k, v in ({**z, "Dn4000": za} if what == "check1" else {}).items(): v = np.array(v); say(f"C1 {k:9s} crowding dealt out again, 100 times: mean {v.mean():+.2f}, spread {v.std():.2f} errors, beyond 3: {(abs(v) > 3).sum()}  {'PASS' if (abs(v) > 3).sum() <= 3 and abs(v.mean()) < .3 else 'FAIL'}")
        if what == "check1": say("expected chance error of m: " + ", ".join(f"{k} {v[1]:.4f}" for k, v in m_of(FULL, S0, Rm, eng=engine(FULL, Y[R.L.perm(G, rng)])).items())); end(); sys.exit()
        true = slope(GAM * -.10 * Y, FULL)[0]; say(f"C2 planted: star masses listed too high by 0.10 dex per unit of crowding make a slope of {true:+.4f}")
        for lv, sh in S0["shifts"].items():
            a = S0["levers"][lv][0]
            if abs(a) < .005: say(f"C2 {lv}: moves the star mass by {a:+.3f} dex per spread; cannot make it"); continue
            f = {k: [] for k in z}
            for s in range(8):
                M = A.copy(); p = R.L.perm(np.where(FULL, G, G.max() + 1 + G), np.random.default_rng(50 + s)); X = base(A.gr.values[FULL], LD[FULL]); 
                for n in S0["marks"]: v = A[n].values.copy(); e = np.zeros(len(v)); e[FULL] = left(v[FULL], X, cut=9.)[0]; v[FULL] = v[FULL] - e[FULL] + e[p][FULL]; M[n] = v
                pl = (-.10 * (Y - Y.mean()) / a)[:, None] * np.array(sh)[None]; r1 = m_of(FULL, S0, marks(FULL, S0["marks"], M, pl), colour=False, nb=40); r0 = m_of(FULL, S0, marks(FULL, S0["marks"], M), colour=False, nb=40)
                for k in f: f[k].append((r1[k][0] - r0[k][0]) / true)
            say(f"C2 {lv:7s} moves {a:+.3f} dex per spread, needs {-.1 / a:+.1f} spreads per unit of crowding; found share of the planted error: " + ", ".join(f"{k} {np.mean(v):.2f}" for k, v in f.items()))
        end()
    NEED = "SND2: -0.089 +- 0.021 and -0.078 +- 0.021; half = -0.04"; eng = engine(FULL)
    if what in ("main", "rows"):
        L_ = libs(FULL, eng); sysm = {k: float(np.std([v[k][0] for v in L_.values()])) for k in ("whole", "by share")}
    if what == "main":
        a, h = trait(A.dn.values, FULL), trait(A.hd.values, FULL); say(f"Dn4000 left over at one colour, slope on crowding A = {a[0]:+.4f} +- {a[1]:.4f} ({a[0] / a[1]:+.1f} errors; {a[0] / a[2]:+.2f} spreads); H-delta {h[0]:+.3f} +- {h[1]:.3f} A ({h[0] / h[1]:+.1f}; {h[0] / h[2]:+.2f} spreads)"); z, zh = a[0] / a[1], h[0] / h[1]
        w1 = "OLDER IN CROWDS" if z > 3 and zh < 2 else "YOUNGER IN CROWDS" if z < -3 and zh > -2 else "NO DIFFERENCE THAT MATTERS" if abs(a[0]) + 2 * a[1] < .066 else "CANNOT TELL"; say(f"FIRST WORD [{ft}]: {w1}"); r = L_["main"]; say("star masses' part of the slope, " + show(r, sysm) + f"   ({NEED})"); say("  library by library (whole / by share): " + "; ".join(f"{l} {v['whole'][0]:+.4f} / {v['by share'][0]:+.4f}" for l, v in L_.items())); c = m_of(FULL, {**S0, "slopes": [0.] * 4}, eng=eng)["whole"]; say(f"  of it the colour part {c[0]:+.4f} +- {c[1]:.4f}"); say(f"LANE WORD, this program [{ft}]: {verdict(r, sysm)}"); json.dump(dict(first=w1, A=a[:2], Hd=h[:2], m={k: [v[0], v[1], sysm[k]] for k, v in r.items()}, word=verdict(r, sysm)), open(os.path.join(HERE, f"sac1_main_{ft}.json"), "w"), indent=1); end()
    if what == "rows":
        W0 = verdict(L_["main"], sysm); fl = []; top = Y > np.quantile(Y[FULL], .9)
        def row(lab, use, sl=S0, **k):
            r = m_of(use, sl, **k); w = verdict(r, sysm); fl.append(lab) if w != W0 and not lab.startswith("(") else None; say(f"{lab:34s} n {use.sum():5d}  " + show(r, sysm) + f"  {w}")
        row("r1 without WISE", FULL, SL["main|all"])
        for i, l in enumerate(LIBS[1:]): row(f"r{i + 2} library {l}", FULL, SL[f"{l}|wise"])
        for lab, k in (("r8 signal to noise 15", A.sn >= 15), ("r9 beyond 70 Mpc", A.D > 70), ("r10 old discs", A.tag.isin(["oldF", "oldA"])), ("r11 fresh discs", ~A.tag.isin(["oldF", "oldA"])), ("r12 lone", LONE), ("r13 tilt below 60", A.inc < 60), ("r14 most crowded tenth out", ~top)): row(lab, FULL & np.asarray(k))
        row("r15 DESI star masses", FULL, SL["desi|wise"]); row("r16 colour part left out", FULL, colour=False); row("(colours only, all discs)", A.phot.values, SL["main|colours"]); row("(spectra only)", FULL, SL["main|spectra"]); row("(age only)", FULL, SL["main|age"]); say("FRAGILE in: " + (", ".join(fl) or "none")); end()
    if what == "side":
        miss = cat(lambda q: q.e) * SP; al = np.ones(len(A), bool); s = lambda r: f"{r[0]:+.4f} +- {r[1]:.4f} ({r[0] / r[1]:+.1f}), n {r[2]}"; Rm = marks(FULL, S0["marks"]); c, d = delta(FULL, S0, Rm); say("no word; SND2's words stand"); say("crowding slope, all discs, listed star masses:", s(slope(miss, al)), " [published in SND2 A1: -0.086 +- 0.018]"); say("same, discs with all marks:", s(slope(miss, FULL, eng=eng))); say("same, star masses corrected by colour and marks:", s(slope(miss - GAM * (c + d), FULL, eng=eng))); say("same, marks part divided by the share seen:", s(slope(miss - GAM * (c + d / S0["share"]), FULL, eng=eng)))
        for n in ("dn", "hd", "rz", "rw"): t = trait(A[n].values, FULL); say(f"{n} left over at one colour: {t[0]:+.4f} +- {t[1]:.4f} per unit of crowding ({t[0] / t[1]:+.1f} errors) = {t[0] / t[2]:+.2f} +- {t[1] / t[2]:.2f} spreads")
        end()
