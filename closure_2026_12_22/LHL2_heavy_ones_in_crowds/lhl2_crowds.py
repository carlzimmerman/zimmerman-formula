"""LHL2: heavy companions in crowds, DESI against the box with its lost galaxies at t. FROZEN_CRITERIA.md (06cc3ebe3e).
  python3 -W ignore -B lhl2_crowds.py checks   known answers (a) to (d); of DESI only numbers of companions
  python3 -W ignore -B lhl2_crowds.py MUTATE   (e): other satellites moved in place of the lost ones; exit 1
  python3 -W ignore -B lhl2_crowds.py real     the reading, once
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; A = sys.argv[1:]; sys.argv = ["x"]; import lhl2_core as L; sys.argv = ["x"] + A
import numpy as np
CL, SH = (1, 1, 1, 0), dict(simba=(-.01, -.015, -.01, 0.), strong=(.05, .03, .01, 0.)); LG = []; BAD = []; iT = lambda t: list(L.TG).index(t); END = "LHL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
def save(n): P(END); open(L.HERE + "/" + n, "w").write("\n".join(LG) + "\n")
jv = lambda x: math.sqrt((len(x) - 1) / len(x) * ((np.array(x) - np.mean(x)) ** 2).sum())
class Box:
    """the box at one number of lost galaxies: mean histograms and templates, whole and with each room left out"""
    def __init__(s, q="main", shape=None, fixed=(3,), **tk): B = L.bank(q); s.R = B.sum(1).astype(float); s.shape, s.fixed, s.tk = shape, fixed, tk; s.H, s.T = s.make(s.R.sum(1))
    def make(s, H): H = H if s.shape is None else L.bent(H, s.shape); return H, L.templates(H, s.fixed, **s.tk)
    def less(s, r): return s.make(s.R.sum(1) - s.R[:, r])
def delta(D, H, T, **k):
    """T of the sky less its expected value for t = 0, for t = 1 and for LHL1's 1.56"""
    from scipy.interpolate import PchipInterpolator; x = L.stat(D, T, **k); y = L.curve(D[..., :T.shape[-1]].sum(-1), H, T, **k); return x - y[iT(0.)], x - y[iT(1.)], x - float(PchipInterpolator(L.TG, y)(1.56)), x, y
def reading(DP, bx, **k):
    """DP: patch x ring x class x speed. t, its range, how many sigma from t = 0, 1 and 1.56"""
    from scipy.interpolate import PchipInterpolator; D = DP.sum(0); d = delta(D, bx.H, bx.T, **k); J = np.array([delta(D - DP[p], bx.H, bx.T, **k)[:3] for p in range(len(DP))]); R = np.array([delta(D, *bx.less(r), **k)[:3] for r in range(27)]); eD, eB = np.array([jv(J[:, i]) for i in range(3)]), np.array([jv(R[:, i]) for i in range(3)]); e = np.hypot(eD, eB); g = PchipInterpolator(L.TG, d[4])(L.TF); m = int(np.argmax(g)); inv = lambda x: float(L.TF[int(np.argmin(np.abs(g[:m + 1] - x)))]); return dict(t=inv(d[3]), lo=inv(d[3] - e[0]), hi=inv(d[3] + e[1]), T=d[3], n0=d[0] / e[0], n1=d[1] / e[1], nS=d[2] / e[2], eD=float(eD[0]), eB=float(eB[0]), curve=[float(x) for x in d[4]])
def wordA(r): return "FAST" if r["n0"] >= 3 and r["n1"] > -3 else "SLOW" if r["n1"] <= -3 and r["n0"] < 3 else "BETWEEN" if r["n0"] >= 3 and r["n1"] <= -3 else "CANNOT TELL"
if __name__ == "__main__":
    bx = Box(); one = L.bank().sum(2)                                                     # t x direction x ring x class x speed
    if A[0] == "MUTATE":
        W = L.bank(wrong=True).sum(2); v = [L.read(W[iT(1.), d].astype(float), bx.H, bx.T, cls=CL)[0] for d in range(0, 96, 4)]; P(f"(e) as frozen: other satellites moved in place of the lost ones, planted 1.0: read {np.mean(v):.2f}; " + ("refused" if abs(np.mean(v) - 1) >= .25 else "NOT refused: the count sees how fast each ring is, not which galaxies are lost (DEPARTURES.md, D2)"))
        rng = np.random.default_rng(5); v = []
        for d in range(0, 96, 4):
            D = one[iT(1.), d].astype(float); Z = np.zeros_like(D)
            for c in range(4):                                                             # the class's speeds dealt out anew among its rings, each ring keeping its number
                x = rng.permutation(np.repeat(np.arange(100), D[:, c].sum(0).astype(int))); k = np.cumsum(D[:, c].sum(-1).astype(int)); Z[:, c] = [np.bincount(q, minlength=100) for q in np.split(x, k[:-1])]
            v.append(L.read(Z, bx.H, bx.T, cls=CL)[0])
        ok = abs(np.mean(v) - 1) >= .25; P(f"(e'), put in its place before any real speed was read: planted 1.0 with the speeds of each class dealt out anew among its rings: read {np.mean(v):.2f}: " + ("refused, exit 1" if ok else "passes: the test is blind")); save("lhl2_MUTATE.out"); sys.exit(1 if ok else 0)
    if A[0] == "checks":
        s0 = {}
        for t in (0., .5, 1., 1.5):
            v = np.array([L.read(one[iT(t), d].astype(float), bx.H, bx.T, cls=CL)[:2] for d in range(0, 96, 2)]); s0[t] = float(v[:, 1].std(ddof=1)); ck(abs(v[:, 0].mean() - t) < .10, f"(a) planted {t:g} in single views: {v[:, 0].mean():.2f}, scatter {v[:, 0].std(ddof=1):.2f}")
        rng = np.random.default_rng(1); B = L.bank(); R = {t: [] for t in (0., .5, 1., 1.5)}
        for sp in range(12):
            a = rng.permutation(27); H1 = B[:, :, a[:14]].sum((1, 2)).astype(float); T1 = L.templates(H1)
            for t in R: R[t] += [L.read(B[iT(t), d][a[14:]].sum(0).astype(float), H1, T1, cls=CL)[0] for d in range(sp, 96, 12)]
        for t, o in R.items(): ck(abs(np.mean(o) - t) < .25, f"(b) planted {t:g}, half of the box read against the other half: {np.mean(o):.2f}, scatter {np.std(o, ddof=1):.2f}")
        S_ = L.bank(S_=L.simba())[0].sum(0).astype(float) / 96; r = reading(S_, bx, cls=CL); z = (r["t"] - 1.56) / math.hypot(.27, .5 * (r["hi"] - r["lo"])); ck(abs(z) < 2, f"(c) Simba's crowds: t {r['t']:.2f} ({r['lo']:.2f} to {r['hi']:.2f}); LHL1 has 1.56 +- 0.27 from true places and speeds; {z:+.1f} joint errors; {r['n0']:+.1f} sigma from t = 0")
        T = L.desi(); N = L.hist(T).sum(-1); P("DESI's companions, ring x class (numbers only): " + str(N.astype(int).tolist())); y = L.curve(N, bx.H, bx.T, cls=CL); f = math.sqrt(N[:3, :3].sum() / one[2].sum((0, 3))[:3, :3].sum() * 96); eB = jv([L.curve(N, *bx.less(r), cls=CL)[iT(1.)] - L.curve(N, *bx.less(r), cls=CL)[iT(0.)] for r in range(27)]); sd = math.hypot(.5 * (s0[0.] + s0[1.5]) * f, .5 * eB); d = .5 * (y[iT(1.)] + y[iT(1.5)]) - y[iT(0.)]
        P("expected T with DESI's numbers, for t " + " ".join(f"{t:g}: {v:.1f}" for t, v in zip(L.TG, y))); ck(d / sd >= 3.5, f"(d) power: t = 0 and 1.25 lie {d:.1f} apart in T, sigma about {sd:.1f}: {d / sd:.1f} sigma"); P("ALL PASS" if not sum(BAD) else "NOT ALL PASS"); save("lhl2_checks.out"); json.dump(dict(power=d / sd, bad=sum(BAD)), open(L.HERE + "/lhl2_checks.json", "w")); sys.exit(sum(BAD) > 0)
    if A[0] == "real":
        assert json.load(open(L.HERE + "/lhl2_checks.json"))["bad"] == 0; HP = lambda T: L.hist(T, 40); T = L.desi(); DP = HP(T); main = reading(DP, bx, cls=CL); wA = wordA(main); OUT = dict(main=main, A=wA)
        P(f"DESI, {int(DP[..., :3, :].sum())} companions in crowds of 3 to 9: T {main['T']:.1f}; expected for t " + " ".join(f"{t:g}: {v:.1f}" for t, v in zip(L.TG, main["curve"]))); P(f"t = {main['t']:.2f} ({main['lo']:.2f} to {main['hi']:.2f}); {main['n0']:+.1f} sigma from t = 0, {main['n1']:+.1f} from t = 1, {main['nS']:+.1f} from Simba's 1.56; sigma of T: the sky {main['eD']:.1f}, the box {main['eB']:.1f}\nWORD A: {wA}\n\nrows")
        sub = lambda k: {a: (b[k] if len(b) == len(k) else b) for a, b in T.items()}; own = L.desi(own=True); lo, hi = sub(T["z"] < .12), sub(T["z"] >= .12); tw = Box(fixed=(2, 3)); C4 = (1, 1, 1, 1)
        rows = [("all lost galaxies kept", "one", DP, Box("one"), dict(cls=CL)), ("half of the main number", "half", DP, Box("half"), dict(cls=CL)), ("gas and stars as in Simba", "main", DP, Box(shape=SH["simba"]), dict(cls=CL)), ("gas and stars, stronger", "main", DP, Box(shape=SH["strong"]), dict(cls=CL)), ("a further flat share, free", "main", DP, Box(extra=True), dict(cls=CL)), ("speeds up to 1,500 km/s", "main", DP, Box(vmax=1500.), dict(cls=CL)), ("clusters of 9 and more too", "main", DP, bx, dict(cls=C4)), ("N 2 to 4 only", "main", DP, bx, dict(cls=(1, 1, 0, 0))), ("without the nearest ring", "main", DP, bx, dict(cls=CL, use=(0, 1, 1, 1))), ("own redshifts only", "main", HP(own), bx, dict(cls=CL)), ("two outer rings for the factor only", "main", DP, tw, dict(cls=CL)), ("z below 0.12", "main", HP(lo), bx, dict(cls=CL)), ("z above 0.12", "main", HP(hi), bx, dict(cls=CL))]; res = {}
        for n, q, D, b, k in rows: r = reading(D, b, **k); r["q"], r["A"] = q, wordA(r); res[n] = r; P(f"   {n:36s} t {r['t']:5.2f} ({r['lo']:5.2f} to {r['hi']:5.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1: {r['A']}")
        f = [n for n, r in res.items() if r["A"] != wA]; P(f"WORD A {wA}" + (", FRAGILE (" + "; ".join(f) + ")" if f else ", no row changes it")); P("\nprinted, no vote")
        for c in range(4): r = reading(DP, bx, cls=tuple(int(i == c) for i in range(4))); P(f"   class {('N 2', 'N 3 to 4', 'N 5 to 8', 'N 9 and more')[c]:14s} t {r['t']:5.2f} ({r['lo']:5.2f} to {r['hi']:5.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1")
        for i in range(3): r = reading(DP, bx, cls=CL, use=tuple(int(j in (i, 3)) for j in range(4))); P(f"   ring {('50 to 100', '100 to 200', '200 to 350')[i]:15s} t {r['t']:5.2f} ({r['lo']:5.2f} to {r['hi']:5.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1")
        D = DP.sum(0); wd = lambda H: np.sqrt((H[..., :50] * L.MID[:50] ** 2).sum(-1) / H[..., :50].sum(-1)); P("   spread of speeds below 1,000 km/s, ring x class: DESI " + str(np.round(wd(D)).astype(int).tolist()) + "; box t 0 " + str(np.round(wd(bx.H[iT(0.)])).astype(int).tolist()) + "; t 1 " + str(np.round(wd(bx.H[iT(1.)])).astype(int).tolist()))
        nr = lambda N: N[:3, :3].sum(1) / N[3, :3].sum(); cp = L.measured_share(); P("   companions by ring over those at 400 to 800 kpc: DESI " + " ".join(f"{x:.3f}" for x in nr(D.sum(-1))) + ", mended for galaxies without a redshift " + " ".join(f"{x:.3f}" for x in nr(D.sum(-1)) * cp[3] / cp[:3]) + "; box with all lost ones " + " ".join(f"{x:.3f}" for x in nr(res and Box("one").H[2].sum(-1))) + ", main " + " ".join(f"{x:.3f}" for x in nr(bx.H[2].sum(-1))) + ", half " + " ".join(f"{x:.3f}" for x in nr(Box("half").H[2].sum(-1))))
        P("\nWORD B, per footing (LHL1's scoring, weight 0.8821 +- 0.1078)"); sys.path.insert(0, L.UP + "/CLR1_closing_rule"); import clr1_rule as CR, lhl1_pairs as Q; WD = json.load(open(L.UP + "/CLR1_closing_rule/words.json")); AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); K0 = {"canonical": 5.87, "alt": 6.07}; w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"; B0 = Q.score("one", 0., AL); lim = lambda t: min(max(t, -.25), 2.)
        pts = [("DESI's t", "main", main["t"]), ("one sigma slower", "main", main["lo"]), ("one sigma faster", "main", main["hi"])] + [(n, r["q"], r["t"]) for n, r in res.items()]; SC = {n: Q.score(q, lim(t), AL) for n, q, t in pts}
        for ft in ("canonical", "alt"):
            ln = {}; P(f"{ft}; the sky as it was, with this weight: W1 {Q.least(B0, ft, 'kwh', 'T')[0]:.2f}, W2 {K0[ft]:.2f} by definition")
            for n, q, t in pts: s = SC[n]; a = Q.least(s, ft, "kwh", "T")[0]; c = K0[ft] + Q.one(s, ft, 2.) - Q.one(B0, ft, 2.); d = dict(WD[ft], KWH1=w1(a), KTP1=w2(c)); l1, l2 = CR.closing(d)[0], CR.closing(d, later=True)[0]; ln[n] = (l1, l2); OUT[f"{ft}|{n}"] = dict(t=t, q=q, W1=a, W2=c, line1=l1, line2=l2, clusters=Q.least(s, ft, "kwh", "J")[0]); P(f"   {n:36s} t {t:5.2f} q {q:4s}: W1 {a:.2f} {w1(a)}, W2 {c:.2f} {w2(c)}; with clusters {Q.least(s, ft, 'kwh', 'J')[0]:.2f}; line 1 {l1}; line 2 {l2}")
            three = {ln[n] for n, _, _ in pts[:3]}; wB = "STILL OPEN" if wA == "CANNOT TELL" or len(three) > 1 else "SETTLED: " + ln[pts[0][0]][0]; f = [n for n, _, _ in pts[3:] if ln[n] != ln[pts[0][0]]]; OUT[ft] = dict(B=wB, fragile=f); P(f"WORD B {ft}: {wB}" + (", FRAGILE (" + "; ".join(f) + ")" if f else ", no row changes it"))
        OUT["rows"] = res; json.dump(OUT, open(L.HERE + "/lhl2_real.json", "w"), indent=0, default=float); save("lhl2_real.out")
