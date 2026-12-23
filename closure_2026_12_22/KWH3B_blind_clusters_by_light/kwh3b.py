"""KWH3B: blind second program of KWH3, written from KWH3's frozen page alone. Clusters weighed by light bending (CLASH) against the clock that is soft where it is held.
  python3 -B kwh3b.py check | run | sabotage   -> kwh3b_check.out, kwh3b_run.out/.json, kwh3b_sabotage.out/.json (exit 1)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, ctypes as C, subprocess, tempfile, hashlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from multiprocessing import Pool
from scipy.stats import norm, chi2
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H)
END = "KWH3B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
tag = hashlib.sha256(open(H + "/kwh3b.c", "rb").read()).hexdigest()[:12]; so = os.path.join(os.environ.get("KWH3B_TMP", tempfile.gettempdir()), "kwh3b_%s.dylib" % tag)
if not os.path.exists(so):
    subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", so + ".%d" % os.getpid(), H + "/kwh3b.c", "-lm"], check=True); os.replace(so + ".%d" % os.getpid(), so)
Q = C.CDLL(so); d = C.c_double; Q.plant.restype = Q.Fsw.restype = Q.usw.restype = d
pd = lambda a: a.ctypes.data_as(C.POINTER(d)); pi = lambda a: a.ctypes.data_as(C.POINTER(C.c_int)); Q.setup()
KPC = 3.0857e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FT = ("canonical", "alt")
MERG = ("MACS0416", "MACS0647", "MACS0717", "MACS1149"); TH = (.5, .8); MU = (3.5, 5., 6.3, 7., 8., 10.); ND = 300; SEED = 33101
# ---- radii: steps of about 0.02 in ln r with 30, 100, 200, 400, 600, 2000 kpc on the grid
KN = (1., 30., 100., 150., 200., 400., 600., 2000., 6000.)
RR = np.ascontiguousarray(np.concatenate([np.geomspace(a, b, int(round(math.log(b / a) / .02)) + 1)[:-1] for a, b in zip(KN[:-1], KN[1:])] + [[KN[-1]]])); NR = len(RR); at = lambda x: int(np.argmin(abs(np.log(RR / x))))
I30, I100 = at(30.), at(100.); EDG = np.arange(at(150.), at(2000.) + 1, 2, dtype=np.int32); EDG = np.unique(np.append(EDG, at(2000.))).astype(np.int32)
def table():
    T = {}
    for l in open(os.path.dirname(UP) + "/real_research/data/clash_rar_tian2020_fig2.tsv"):
        f = l.rstrip("\n").split("\t")
        if l[0] == "#" or len(f) < 7 or not f[0].strip().isdigit(): continue
        T.setdefault(f[1].strip(), []).append([float(x) for x in f[2:7]])
    return {k: np.array(sorted(v)).T for k, v in T.items()}      # r, lg gbar, lg gtot, errors
def fields(r, lb, lt, a0):
    """table rows (draws, points) -> total pull in a0 and r^2 ordinary pull on the grid. Constant inside max(first radius, 30 kpc); total 1/r beyond the last radius, ordinary mass held there"""
    lb, lt = np.atleast_2d(lb), np.atleast_2d(lt); x = np.log(np.clip(RR, max(30., r[0]), r[-1])); lr = np.log(r); i = np.clip(np.searchsorted(lr, x, side="right") - 1, 0, len(r) - 2); w = (x - lr[i]) / (lr[i + 1] - lr[i]); f = lambda y: 10 ** (y[:, i] * (1 - w) + y[:, i + 1] * w) / a0
    u, g = f(lt), f(lb); o = RR > r[-1] * 1.000001; u = np.where(o, u * r[-1] / RR, u); return np.ascontiguousarray(u), np.ascontiguousarray(np.where(o, g * r[-1] ** 2, g * RR ** 2))
def stat(r, u, b, mu, th, ic, im, far, e):
    o = np.zeros((len(u), 5)); Q.statmany(len(u), len(r), pd(r), pd(u), pd(b), d(mu / 1e3), d(th), ic, im, far, len(e), pi(e), pd(o)); return o
def Acl(r, u, b, mu, th): return stat(RR, u, b, mu, th, I100, at(r[-1]), 1, EDG)
def plant(b, ut, im, mu, th):
    """standing halo of the term with pull ut (= the measured mass) at radius im: shallowest depth that does it. returns pull, edge, cold mass over target"""
    u = np.zeros(NR); b = np.ascontiguousarray(b); go = lambda W: (Q.plant(NR, pd(RR), pd(b), d(mu / 1e3), d(th), I30, d(W), pd(u)), u[im])
    W = np.geomspace(30, 1e5, 110); v = np.array([go(w)[1] for w in W]); k = np.flatnonzero((v[:-1] < ut) & (v[1:] >= ut))
    if len(k):
        lo, hi = W[k[0]], W[k[0] + 1]
        for _ in range(40):
            m = math.sqrt(lo * hi)
            if go(m)[1] < ut: lo = m
            else: hi = m
        w = math.sqrt(lo * hi)
    else: w = W[int(np.argmin(abs(np.log(v / ut))))]
    e, z = go(w); c = lambda x: RR[im] ** 2 * x * x / (1 + x) - b[im]; return u.copy(), e, c(z) / c(ut)
def one(job):
    """one cluster, one setting, one way of changing the masses"""
    n, i, f, th, mu, way, sab = job; r, lb, lt, eb, et = table()[n]; a0 = A0[f]
    if way == "less10": lt = lt + math.log10(.9)
    if way == "core20": lt = lt + np.where(r <= 100.5, math.log10(.8), 0.)
    im = at(r[-1]); u, b = fields(r, lb, lt, a0); p, e, q = plant(b[0], u[0, im], im, mu, th); tp = np.log10(np.interp(np.log(r), np.log(RR), p) * a0); a = Acl(r, *(fields(r, lb, tp, a0) if sab else (u, b)), mu, th)[0]
    full = Acl(r, np.ascontiguousarray(p[None]), b, mu, th)[0]; z = np.random.default_rng([SEED, i]).standard_normal((2, ND, len(r))); s = Acl(r, *fields(r, lb + z[0] * eb, tp + z[1] * et, a0), mu, th)
    return dict(name=n, foot=f, th=th, mu=mu, way=way, A=a[0], edge=a[1], found=a[2], D=a[3], E=a[4], off=s[:, 0].mean(), sd=s[:, 0].std(), pedge=e, pmass=q, ok=bool(abs(q - 1) < .01 and e >= 150), clean=full[0], cleanR=full[1], rm=r[-1])
def count(Z, common=.2):
    ok = np.array([z["ok"] for z in Z]); g = lambda k: np.array([z[k] for z in Z]); f = lambda k: np.where(ok, g(k), g(k)[ok].mean() if ok.any() else g(k).mean()); a, o, s = g("A"), f("off"), f("sd"); m = float((a - o).mean()); e = math.sqrt((s ** 2).sum() / len(Z) ** 2 + common ** 2); return dict(C=max(m / e, 0.), diff=m, err=e, A=float(a.mean()), off=float(o.mean()), nok=int(ok.sum()), n=len(Z), D=float(np.maximum(g("D"), 0).mean()), E=float(g("E").mean()), edge=float(np.median(g("edge"))), found=int(g("found").sum()))
def nsig(c, k): p = chi2.logsf(c, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
word = lambda x: "would read shut" if x >= 5 else "strained" if x >= 3 else "open"
L = []; BAD = 0
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
js = lambda p: json.load(open(UP + "/" + p))
K2 = js("KWH2_light_on_a_second_sky/kwh2_sum.json"); WA = js("CLR1_closing_rule/addendum2_window_all.json"); SV = js("CLR1_closing_rule/addendum2_seven.json"); K1 = js("KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json"); GA = {(f, t): js("KWH1_whole_halo_of_the_soft_clock/kwh1_clusters_run_%s_%g.json" % (f, t)) for f in FT for t in TH}
def gas(f, t, m):
    """C at common error 0.2 and 0.3, mean A less offset, for the gas-weighed clusters. At 7 per Mpc only the two C are stored; both fix the mean"""
    if m == 7: a, b = SV["%s|%g|7" % (f, t)]["clusters"][:2]; return a, b, math.sqrt(.05 / (1 / b ** 2 - 1 / a ** 2))
    q = GA[f, t]["%g" % m]; return q["C"], q["C3"], q["mean"]
kids = lambda f, t, m: SV["%s|%g|7" % (f, t)]["light"] if m == 7 else K1["light"][f]["%g" % t][K1["mu"].index(m)]
def sumup(f, CL, way, g3=False, kidsonly=False, near=False, ths=TH):
    """squares of the tests at every setting, kindest one. way 1 gas, 2 light, 3 both"""
    o = []
    for z in K2[f]["table"]:
        t, m = z["th"], z["mu"]
        if t not in ths or m not in (*MU,): continue
        w = [b for b in WA[f] if (b["th"], b["mu"]) == (t, m)][0]; sq = lambda x: x * x; k = kids(f, t, m); c0, c3, _ = gas(f, t, m) if t in TH else (0, 0, 0); allg = sq(w["rest"][1 if g3 else 0]) - k * k; rot = max(allg - sq(c3 if g3 else c0), 0.) if t in TH else None
        x = sq(k if kidsonly else z["light"]) + sq(w["bullet"][0] if near else z["bullet"]) + sq(z["mw"]); cg = c3 if g3 else c0; cl = CL[f, t, m]["C"] if way > 1 else 0
        x += allg if way == 1 else rot + cl * cl + (cg * cg if way == 3 else 0); o.append(dict(th=t, mu=m, x=math.sqrt(x), plain=nsig(x, 6 if way == 3 else 5), light=k if kidsonly else z["light"], gas=cg, lens=cl, rot=math.sqrt(rot) if rot is not None else None))
    return min(o, key=lambda q: q["x"]), o
def check():
    P("KWH3B checks"); r = np.random.default_rng(1); w = 0
    for _ in range(4000):                                   # the closed form against the definition: F(v) = integral of min[u/(1+u), J'(v)-J'(u)]
        if _ >= 60: break
        v = 10 ** r.uniform(-2, 1.5); x = np.linspace(0, v, 200001); j = lambda u: u * u / (1 + u); y = np.minimum(x / (1 + x), j(v) - j(x)); I = ((y[1:] + y[:-1]) / 2).sum() * (x[1] - x[0]); w = max(w, abs(Q.Fsw(d(v)) / I - 1))
    P("     switch: closed form against its definition, largest relative difference %.1e" % w); ck(w < 1e-4, "definition of the term")
    HH = lambda u, S, th: (lambda a, b: (Q.term(d(u), d(S), d(th), C.byref(a), C.byref(b)), a.value, b.value)[1:])(d(), d())
    def eta(u, S, th): v = Q.usw(d(S), d(th)); x = np.linspace(u, max(u, v), 100001); y = th * np.minimum(x / (1 + x), v * v / (1 + v) - x * x / (1 + x)); return ((y[1:] + y[:-1]) / 2).sum() * (x[1] - x[0])
    w = 0
    for _ in range(40):
        th = r.choice(TH); S = 10 ** r.uniform(-1, 1); v = Q.usw(d(S), d(th)); u = v * r.uniform(.05, .95); h = 1e-3 * S; w = max(w, abs((eta(u, S + h, th) - eta(u, S - h, th)) / (2 * h) - HH(u, S, th)[1]) / S)
    ck(w < 1e-3, "eta_S against differences of eta itself: %.1e" % w)
    sys.path.insert(0, UP + "/OFC1_clock_in_clusters"); import ofc1_core as O; CC = O.load(); X = np.ascontiguousarray(O.X); IX = lambda q: int(np.argmin(abs(np.log(X / q)))); w = []; keep = {}
    for n in ("A1795", "A2029", "A644", "A3158"):           # (a) gas-weighed clusters
        c = CC[n]; i = O.NAMES.index(n)
        for f in FT:
            a0 = O.A0[f]; g = O.G * c["M"] / X ** 2; g = np.where(X < 30, g[O.I30], g); u = np.ascontiguousarray((g / a0)[None]); b = np.ascontiguousarray(((c["gas"] + c["star"]) * O.G / a0)[None]); e = np.arange(IX(150.), int(np.searchsorted(X, c["R200"])), 2, dtype=np.int32)
            for t in TH:
                for m in MU:
                    if m == 7: continue
                    s = stat(X, u, b, m, t, IX(100.), IX(c["R500"]), 0, e)[0]; k = GA[f, t]["%g" % m]; w.append((abs(s[0] - k["A"][i]), n, f, t, m, s[0], k["A"][i], s[1], k["edge"][i]))
    for q in sorted(w, reverse=True)[:6]: P("     %s %s theta %g mu %g: A %.4f, KWH1 %.4f; edge %.0f, %.0f" % (*q[1:7], *q[7:]))
    ck(max(w)[0] < .02, "(a) KWH1's A for four gas-weighed clusters, %d numbers: largest difference %.4f, middle %.4f" % (len(w), max(w)[0], np.median([q[0] for q in w])))
def jobs(sab=False, ways=("asis", "less10", "core20")): return [(n, i, f, t, m, y, sab) for y in ways for f in FT for t in TH for m in MU for i, n in enumerate(sorted(table())) if y == "asis" or n not in MERG]
def main(mode):
    sab = mode == "sabotage"; J = jobs(sab, ("asis",) if sab else ("asis", "less10", "core20"))
    with Pool(4) as p: Z = p.map(one, J, chunksize=8)
    S = {}; [S.setdefault((z["foot"], z["th"], z["mu"], z["way"]), []).append(z) for z in Z]; no = lambda q: [z for z in q if z["name"] not in MERG]; R = {}
    if sab:
        P("KWH3B SABOTAGE: measured pulls replaced by the planted halo's, read at the table's radii"); w = 0
        for f in FT:
            for t in TH:
                for m in MU: c = count(no(S[f, t, m, "asis"])); R["%s|%g|%g" % (f, t, m)] = c; w = max(w, c["C"]); P("  %s theta %g mu %g: C %.2f (mean A %.3f, offset %.3f), usable %d of 16" % (f, t, m, c["C"], c["A"], c["off"], c["nok"]))
        ck(w < 1.5, "(d) C falls below 1.5 at every planted setting: largest %.2f" % w); return R
    q = [z for z in Z if z["way"] == "asis" and z["name"] not in MERG and z["ok"]]; q2 = [z for z in q if z["pedge"] <= 2000]; ck(max(z["clean"] for z in q2) < .05, "(b) planted halos read without errors on the full grid: largest A %.4f in %d with their edge inside 2,000 kpc" % (max(z["clean"] for z in q2), len(q2))); P("     beyond 2,000 kpc: %d planted halos, largest A %.3f; planted halos not usable: %d of %d" % (len(q) - len(q2), max([z["clean"] for z in q if z["pedge"] > 2000] or [0]), 384 - len(q), 384))
    for f in FT: z = sumup(f, None, 1, ths=(.5, .8, .95))[0]; m = K2[f]["main"]; ck(abs(z["x"] - m["x"]) < 1e-9 and (z["th"], z["mu"]) == (m["th"], m["mu"]) and abs(z["plain"] - m["plain"]) < 1e-9, "(c) KWH2's sum, %s: %.6f in squares, %.4f plain errors at theta %g, %g (theta 0.95 in)" % (f, z["x"], z["plain"], z["th"], z["mu"]))
    for f in FT:
        P("\n===== %s =====\nquestion 1: theta, per Mpc | gas: C, mean A less offset | light: C, C at 0.3, mean A, offset, less offset, error; mean of D and of E; middle edge; edge found; usable planted | light minus gas" % f); C0 = {}; C3 = {}
        for t in TH:
            for m in MU: c = count(no(S[f, t, m, "asis"])); C0[f, t, m] = c; C3[f, t, m] = count(no(S[f, t, m, "asis"]), .3); g = gas(f, t, m); P("  %3g %4g | %.2f, %.2f | %.2f, %.2f, %.2f, %.2f, %.2f, %.2f; %.2f, %.2f; %.0f kpc; %d; %d of 16 | %+.2f" % (t, m, g[0], g[2], c["C"], C3[f, t, m]["C"], c["A"], c["off"], c["diff"], c["err"], c["D"], c["E"], c["edge"], c["found"], c["nok"], c["diff"] - g[2]))
        k = lambda fn: {(f, t, m): fn(t, m) for t in TH for m in MU}; W = {i: sumup(f, C0, i) for i in (1, 2, 3)}; b = W[3][0]; dif = C0[f, b["th"], b["mu"]]["diff"] - gas(f, b["th"], b["mu"])[2]; ag = "AGREE" if abs(dif) < .28 else "DISAGREE"
        P("question 1 at the best setting of (iii), theta %g, %g per Mpc: light minus gas %+.3f: %s" % (b["th"], b["mu"], dif, ag)); P("question 2")
        for i, n in ((1, "(i) gas alone"), (2, "(ii) light alone"), (3, "(iii) both")): z = W[i][0]; P("  %s: %.2f plain errors (%.2f in squares) at theta %g, %g per Mpc: gas %.2f, lensing clusters %.2f, rotation curves %.2f; %s" % (n, z["plain"], z["x"], z["th"], z["mu"], z["gas"], z["lens"], z["rot"], word(z["plain"])))
        l6 = k(lambda t, m: count([z for z in no(S[f, t, m, "asis"]) if z["rm"] > 599])); RW = {"common error 0.3 in both": sumup(f, C3, 3, g3=True), "common error 0.3 for gas only": sumup(f, C0, 3, g3=True), "lensing masses 10 per cent lower": sumup(f, k(lambda t, m: count(S[f, t, m, "less10"])), 3), "core mass 20 per cent lower in lensing clusters": sumup(f, k(lambda t, m: count(S[f, t, m, "core20"])), 3), "only clusters that reach 600 kpc": sumup(f, l6, 3), "the four mergers in": sumup(f, k(lambda t, m: count(S[f, t, m, "asis"])), 3), "KiDS's light alone": sumup(f, C0, 3, kidsonly=True), "Bullet starts up to 300 kpc": sumup(f, C0, 3, near=True)}; fr = [n for n, z in RW.items() if word(z[0]["plain"]) != word(b["plain"])]
        for n, (z, _) in RW.items(): P("  row, %s: %.2f at theta %g, %g per Mpc (gas %.2f, lensing clusters %.2f); %s%s" % (n, z["plain"], z["th"], z["mu"], z["gas"], z["lens"], word(z["plain"]), "   [other reading]" if n in fr else ""))
        P("READING %s: (iii) %s, %.2f plain errors; %s; %s" % (f, word(b["plain"]), b["plain"], ag, "FRAGILE: " + "; ".join(fr) if fr else "no row changes it")); P("  sum (iii) by setting: " + "; ".join("%g %g: %.2f" % (z["th"], z["mu"], z["plain"]) for z in W[3][1])); P("  cluster by cluster at that setting: name, last radius, A (D, E), edge | offset, spread | planted edge, mass over target, usable")
        for z in S[f, b["th"], b["mu"], "asis"]: P("    %-9s %3.0f %.2f (%.2f, %.2f) %4.0f | %.2f, %.2f | %4.0f %.2f %s%s" % (z["name"], z["rm"], z["A"], z["D"], z["E"], z["edge"], z["off"], z["sd"], z["pedge"], z["pmass"], "yes" if z["ok"] else "NO", "  merger" if z["name"] in MERG else ""))
        R[f] = dict(word=word(b["plain"]), agree=ag, difference=dif, fragile=fr, ways={i: W[i][0] for i in W}, rows={n: z[0] for n, z in RW.items()}, light={"%g|%g" % x[1:]: dict(v, C3=C3[x]["C"], gasC=gas(*x)[0], gasC3=gas(*x)[1], gasdiff=gas(*x)[2]) for x, v in C0.items()}, table=W[3][1])
    R["clusters"] = Z; return R
if __name__ == "__main__":
    mode = sys.argv[1]; R = check() if mode == "check" else main(mode); P("ALL PASS" if not BAD else "%d FAIL" % BAD); P(END); open(H + "/kwh3b_%s.out" % mode, "w").write("\n".join(L) + "\n")
    if R: json.dump(R, open(H + "/kwh3b_%s.json" % mode, "w"), indent=0, default=float)
    sys.exit(1 if BAD or mode == "sabotage" else 0)
