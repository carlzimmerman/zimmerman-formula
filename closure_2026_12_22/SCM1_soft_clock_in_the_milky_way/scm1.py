"""SCM1: can the clock that is soft where it is held be the Milky Way's halo out to 80 kpc? FROZEN_CRITERIA.md (e4acf6181f, committed before this program).
  python3 -W ignore -B scm1.py check | run NPROC | grade [MUTATE]
Halos: KWH1's solver, unchanged (kwh1_lib.py, kwh1_halo.c). Masses: MWM1's stored files, unchanged.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, csv, time, importlib.util
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
sys.path.insert(0, UP + "/KWH1_whole_halo_of_the_soft_clock"); import kwh1_lib as K; import numpy as np
BIG = REPO + "/_external_data/scm1"; os.makedirs(BIG, exist_ok=True); K.STORE = BIG
MW = REPO + "/closure_2026_11_14/MWM1_desi_dr2_mw_mass"; RAW = REPO + "/closure_2026_11_12/RAW1_halo_stars_direct/raw1_model.py"
END = "SCM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
GMS, KPC, A0, LN = 6.6743e-11 * 1.98892e30, 3.0856776e19, dict(canonical=9.3603e-11, alt=1.1312e-10), math.log(10)
RAD = np.arange(20., 81., 5.); ALL = np.r_[RAD, 82.25]                                   # MWM1's 13 radii, and where the independent survey has its number
TH, MU, FR = (.95, .8, .5, .4, .25), (3.5, 5., 6.3, 7., 8., 10., 16.), (1., .9, .8, .65, .5); VOTE = (6.3, 7., 8., 10.)
YS = np.arange(-.32, .5601, .04); W0S = 1 / 3e-2 + np.geomspace(.004, 400, 420)          # ln of the ordinary mass against the census at 80 kpc; the clock's depth at the centre
rM = lambda M, f: math.sqrt(GMS * M / A0[f]) / KPC; law = lambda x: .5 + np.sqrt(.25 + x * x)   # mass whose pull is the law's, unit of the ordinary mass, x = r / r_M
def baryons():
    """ordinary mass inside ALL, Msun: census; as the rotation curve wants it, by footing; hot gas"""
    s = importlib.util.spec_from_file_location("raw1_model", RAW); R = importlib.util.module_from_spec(s); s.loader.exec_module(R); st, gs = (np.interp(np.log(ALL), np.log(R.RTAB), a) / R.MSUN for a in R._tab())
    return dict(census=st + gs, rc={f: st * R.MSTAR_RC[f] / R.MSTAR_CENSUS + gs for f in A0}, hot=st + gs + 4.3e10 * (ALL / 250) ** 1.5)
B = baryons(); M80 = float(B["census"][12]); STD = lambda foot, kind: B["rc"][foot] if kind == "rc" else B[kind]
def lawmass(foot, Mb): return Mb * law(ALL / np.array([rM(m, foot) for m in Mb]))
# ---- measured masses: ln of 1e11 Msun, errors, covariance with c and t taken in
J = json.load(open(MW + "/mwm1_results.json")); PN = list(csv.DictReader(open(MW + "/mwm1_published_numbers.csv")))
def pub(src, q, r=None): return next(x for x in PN if x["source"] == src and x["quantity"] == q and (r is None or x["r_kpc"] == str(r)))
def curves(which, t4):
    D, s = [], []
    for r in RAD.astype(int): v = np.log([J["data"][str(r)]["nimble"][k] for k in which]); e = pub("DESI_DR2_III", t4, r); D.append(v.mean()); s.append(math.hypot((float(e["err_minus"]) + float(e["err_plus"])) / 2 * LN, v.std(ddof=1)))
    return np.array(D), np.array(s)
FOUR = ("A-RRL", "A-BHB", "B-RRL", "B-BHB"); MAIN = curves(FOUR, "log10M_all"); RAMP = np.maximum(np.log(ALL / 30) / math.log(80 / 30), 0)
def li():
    v = [pub("Li_LAMOST", q) for q in ("M_Jeans_RRL", "M_TME_RRL", "M_Jeans_BHB", "M_TME_BHB")]; m = np.array([float(x["value"]) for x in v]); e = np.array([float(x["err_minus"]) for x in v]) / m; return np.log(m).mean(), math.hypot(e.mean(), np.log(m).std(ddof=1))
def row(D, s, use=None, sc=.10, st=.15, bar="census", xmax=150.):
    use = np.arange(13) if use is None else np.array(use); r, s_ = ALL[use], s[use]; C = np.outer(s_, s_) * np.exp(-abs(np.log(r[:, None] / r[None])) / math.log(2)); one, f = np.ones(len(use)), RAMP[use]
    return dict(D=D[use], use=use, V=np.linalg.inv(C + sc ** 2 * np.outer(one, one) + st ** 2 * np.outer(f, f)), sc=sc, st=st, bar=bar, xmax=xmax)
def rows(plant=None):
    """the eleven counts of criteria section 4; plant: two made-up data sets of one footing (section 6 c, d)"""
    D, s = (np.r_[a, b] for a, b in zip(MAIN, li())); far = np.where(ALL >= 50, math.log(.8), 0.)
    ext = lambda c: tuple(np.r_[a, 9.] for a in c)
    return {"main": row(D, s), "RR Lyrae only": row(*ext(curves(FOUR[::2], "log10M_RRL"))), "horizontal-branch stars only": row(*ext(curves(FOUR[1::2], "log10M_BHB"))), "masses times 0.80 from 50 kpc on": row(D + far, s), "the independent survey beyond 60 kpc": row(D, s, list(range(9)) + [13]),
            "ordinary matter as the rotation curve wants it": row(D, s, bar="rc"), "hot gas added": row(D, s, bar="hot"), "t +- 0.25": row(D, s, st=.25), "c +- 0.20": row(D, s, sc=.20), "40 to 80 kpc only": row(D, s, range(4, 13)), "X up to 60 only": row(D, s, xmax=60.), **{k: row(np.r_[v, 9.], s) for k, v in (plant or {}).items()}}
def chi(R, lnM):
    d = R["D"] - lnM[..., R["use"]]; return np.einsum("...i,ij,...j->...", d, R["V"], d)
def pulls(R, lnM): d = R["D"] - lnM[R["use"]]; q = R["V"] @ d; return float(R["sc"] ** 2 * q.sum()), float(R["st"] ** 2 * RAMP[R["use"]] @ q)
# ---- halos
def halos(foot, mu, th, Y):
    """ln of the mass inside ALL (1e11 Msun, before the census' profile is put in) for every halo that exists; X, end, core, shell start, fr"""
    M = M80 * math.exp(Y); r = rM(M, foot); m = mu / 1e3 * r; lx = np.log(ALL / r); P, I = [], []
    for fr in FR:
        for w in W0S:
            K._buf[:, 0] = 0; e = K.ends(w, m, th, fr); n = int(np.count_nonzero(K._buf[:, 0])); e = e[e[:, 0] <= 150.]
            if not len(e): continue
            lr, Mr = np.log(K._buf[:n, 0]), K._buf[:n, 1].copy()
            for x in e: P.append(np.where(lx < math.log(x[1]), np.minimum(np.interp(lx, lr, Mr), 1 + x[0]), 1 + x[0])); I.append((x[0], x[1] * r, x[2] * r, x[3] * r if x[3] > 0 else -1, w, fr))
            if e[:, 0].min() > 150: break
    return np.log(np.array(P).reshape(-1, 14) * M / 1e11), np.array(I).reshape(-1, 6)
def plants(foot):
    """made-up masses: the clock's own halo at 6.3 per Mpc, theta 0.5, with X nearest 20; and the law's own"""
    L, I = halos(foot, 6.3, .5, 0.); i = int(np.argmin(abs(np.log(I[:, 0] / 20)) + 9 * (I[:, 5] < 1))); fix = np.log(lawmass(foot, B["census"])) - np.log(M80 * law(ALL / rM(M80, foot))); return dict(own=(L[i] + fix)[:13].tolist(), law=np.log(lawmass(foot, B["census"])[:13] / 1e11).tolist()), I[i].tolist()
def job(a):
    """one setting at one ordinary mass: least chi-square per row"""
    foot, mu, th, Y, plant = a; R = rows(plant); L, I = halos(foot, mu, th, Y); out = {}
    # criteria section 2: the solver's mass times the law's mass for the census inside r over that for the census inside 80 kpc, both at the same r: the second is the point mass the solver used
    for k, r in R.items():
        kind = r["bar"]; b = STD(foot, kind) * math.exp(Y) * M80 / STD(foot, kind)[12]; fix = np.log(lawmass(foot, b)) - np.log(M80 * math.exp(Y) * law(ALL / rM(M80 * math.exp(Y), foot))); y = Y - math.log(STD(foot, kind)[12] / M80)
        if abs(y) > .33 or not len(I): continue
        c = chi(r, L + fix) + (y / .1) ** 2; c = np.where(I[:, 0] <= r["xmax"], c, 9e9); i = int(c.argmin()); q = L[i] + fix; o = dict(chi2=float(c[i]), y=y, halo=I[i].tolist(), lnM=q.tolist(), ct=pulls(r, q))
        if k == "main": j = np.flatnonzero(I[:, 5] == 1); o["full"] = float(c[j].min()) if len(j) else 9e9
        out[k] = o
    return (foot, mu, th), out
def plain(foot, r):
    """the law without any edge; an ordinary halo without the law. Least chi-square, y taken along"""
    from scipy.optimize import minimize, minimize_scalar
    b = STD(foot, r["bar"]); f = lambda y: float(chi(r, np.log(lawmass(foot, b * math.exp(y)) / 1e11)) + (y / .1) ** 2); a = minimize_scalar(f, bounds=(-.4, .4), method="bounded"); nf = lambda x: np.log1p(x) - x / (1 + x); H = 67.4 / 1e3 * 1e3 / KPC; rc = 3 * H ** 2 / 8 / math.pi / 6.6743e-11 * KPC ** 3 / 1.98892e30
    def g(p): y, lm, lc = p; M = 10 ** lm; c = math.exp(min(lc, 5)); R2 = (3 * M / 800 / math.pi / rc) ** (1 / 3); return float(chi(r, np.log((b * math.exp(y) + M * nf(ALL * c / R2) / nf(c)) / 1e11)) + (y / .1) ** 2)
    h = min((minimize(g, (0., lm, lc), method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-6)) for lm in (11.7, 12.1) for lc in (2., 3.)), key=lambda z: z.fun); return (float(a.fun), float(a.x)), (float(h.fun), h.x.tolist())
def every(n):
    from multiprocessing import Pool
    pl = {f: plants(f) for f in A0}; todo = [(f, m, t, float(Y), pl[f][0]) for t in TH for m in MU for f in A0 for Y in YS]; best = {"plants": {f: pl[f] for f in A0}}
    with Pool(n) as p:
        for i, (key, o) in enumerate(p.imap_unordered(job, todo, chunksize=2)):
            q = best.setdefault("%s|%g|%g" % key, {})
            for k, v in o.items():
                full = min(v.get("full", 9e9), q.get(k, {}).get("full", 9e9))
                if k not in q or v["chi2"] < q[k]["chi2"]: q[k] = v
                if "full" in v: q[k]["full"] = full
            if i % 100 == 0: print("%d/%d %s" % (i, len(todo), time.strftime("%H:%M:%S")), flush=True)
    return best
LG, BAD = [], 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def word(best, k, foot):
    """S of every setting in row k; the lane's word"""
    r = rows(best["plants"][foot][0])[k]; (a, ya), (h, _) = plain(foot, r); c = {(m, t): best["%s|%g|%g" % (foot, m, t)].get(k, {}).get("chi2", 9e9) for m in MU for t in TH}; z = min(a, h, min(c.values())); S = {q: math.sqrt(max(v - z, 0)) for q, v in c.items()}; v = [S[m, t] for m in VOTE for t in TH]
    return S, ("SHUT" if min(v) >= 5 else "OPEN" if min(v) < 3 else "STRAINED"), min(v), dict(law=a, y=ya, ordinary=h, reference=z)
def table(S): return ["    theta %-5g" % t + " ".join("%6.2f" % S[m, t] for m in MU) for t in TH]
if __name__ == "__main__":
    A = sys.argv[1:]
    if A[0] == "check":
        P("SCM1 checks before the word"); PR = {f: [x["M_line"] for x in J["cases"]["FW_census/" + f]["primary"]] for f in A0}
        for f in A0: q = lawmass(f, B["census"])[:13] / 1e11; w = float(abs(q / PR[f] - 1).max()); ck(w < .02, "(a) %s: the law without an edge against MWM1's line: at most %.1f per cent apart (20 kpc %.3f / %.3f, 80 kpc %.3f / %.3f)" % (f, 100 * w, q[0], PR[f][0], q[-1], PR[f][-1]))
        for M, mu, want in ((1e10, 6.3, 53.1), (1e11, 6.3, 80.5), (1e11, 10., 60.0)):
            r = rM(M, "canonical"); m = mu / 1e3 * r; lo, hi = 34., 40.; best = 0
            for _ in range(40):
                c = (lo + hi) / 2; e = K.ends(c, m, .8); o, inf = K.halo(c, m, .8); ok = len(e) and e[-1, 3] < 0 and e[-1, 1] <= (inf[0] if inf[0] > 0 else 1e9)
                if ok: lo, best = c, e[-1, 1]
                else: hi = c
            ck(abs(best * r / want - 1) < .02, "(b) theta 0.8, %g per Mpc, %.0e Msun canonical: the core ends at %.1f kpc; CLF3 has %g" % (mu, M, best * r, want))
        P("measured, 1e11 Msun: " + " ".join("%.2f" % x for x in np.exp(MAIN[0]))); P("errors, ln:          " + " ".join("%.3f" % x for x in MAIN[1]))
        P("ordinary matter:      " + " ".join("%.3f" % x for x in B["census"][:13] / 1e11)); P("ALL PASS" if not BAD else "%d FAILED" % BAD); P(END); open(HERE + "/scm1_checks.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD)
    if A[0] == "run":
        n = int(A[1]); K.outside(.25); [K.outside(t) for t in TH]; f = BIG + "/best_real.json"
        if not os.path.exists(f): b = every(n); json.dump(b, open(f, "w"))
    if A[0] == "grade":
        assert "ALL PASS" in open(HERE + "/scm1_checks.out").read(); mut = "MUTATE" in A; O = {}; best = json.load(open(BIG + "/best_real.json"))
        if mut:
            bad = 0
            for foot in A0: S, w, s, z = word(best, "own", foot); P("the clock's own halo (6.3 per Mpc, theta 0.5) as data, %s: least S %.2f, own setting %.2f: %s -> %s" % (foot, s, S[6.3, .5], w, "bites" if w != "SHUT" else "DOES NOT BITE")); bad += w != "SHUT"
            P(END); open(HERE + "/scm1_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
        R = rows(); P("SCM1: the clock that is soft where it is held against the mass of the Milky Way, 20 to 80 kpc"); P("S per setting; columns " + " ".join("%g" % m for m in MU) + " per Mpc")
        for foot in A0:
            S, w, s, z = word(best, "main", foot); frag = []; P(); P("== %s" % foot); P("  chi-square for 13 points: law without an edge %.1f (ordinary matter times %.2f), ordinary halo %.1f, reference %.1f" % (z["law"], math.exp(z["y"]), z["ordinary"], z["reference"])); [P(x) for x in table(S)]
            q = best["%s|%g|%g" % ((foot,) + min((k for k in S if k[0] in VOTE), key=lambda k: S[k]))]["main"]; h = q["halo"]; P("  kindest: X %.0f, core to %.0f kpc, shell from %s, end %.0f kpc, core at %.2f of the soft part; ordinary matter times %.2f, all measured masses times %.2f, at 80 kpc times %.2f more" % (h[0], h[2], "%.0f kpc" % h[3] if h[3] > 0 else "none", h[1], h[5], math.exp(q["y"]), math.exp(-q["ct"][0]), math.exp(-q["ct"][1])))
            P("    r      " + " ".join("%5.0f" % x for x in RAD)); P("    clock  " + " ".join("%5.2f" % x for x in np.exp(q["lnM"][:13]))); P("    data   " + " ".join("%5.2f" % x for x in np.exp(R["main"]["D"])))
            for k in list(R)[1:]:
                a = word(best, k, foot); P("  %-48s least S %5.2f  %-9s (reference %.1f; 5 per Mpc least %.2f, 16 least %.2f)" % (k, a[2], a[1], a[3]["reference"], min(a[0][5., t] for t in TH), min(a[0][16., t] for t in TH))); frag += [k] if a[1] != w else []
            ful = {k: best["%s|%g|%g" % ((foot,) + k)]["main"]["full"] for k in S}; P("  cores that end where the soft part ends, no shorter ones: least S %.2f" % min(math.sqrt(max(ful[m, t] - z["reference"], 0)) for m in VOTE for t in TH))
            O[foot] = dict(S={"%g|%g" % k: v for k, v in S.items()}, word=w, least=s, fragile=frag, reference=z); P("  WORD, %s: %s%s, least S %.2f" % (foot, w, " [FRAGILE: %s]" % "; ".join(frag) if frag else "", s))
            for nm, t in (("own", "planted: the clock's own halo as data"), ("law", "power: the law's own masses as data")): a = word(best, nm, foot); P("  %s: least S %.2f, own setting (6.3, theta 0.5) %.2f" % (t, a[2], a[0][6.3, .5])); [P(x) for x in (table(a[0]) if nm == "law" else [])]
        json.dump(O, open(HERE + "/scm1.json", "w"), indent=1); P(END); open(HERE + "/scm1.out", "w").write("\n".join(LG) + "\n")
