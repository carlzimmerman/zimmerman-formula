"""RDS1 step 5: measured shapes against the forecasts at the right sizes. Rules: FROZEN_CRITERIA.md. Likelihood and fit are SYN14's (run unedited); new are the bends, the noise bins (by strength of the forecast) and the words.
python3 -B rds1_fit.py mock <foot> <table|c4> <live1|live2> [number]      made-up data only
                       real|mutate <foot> <table|c1..c5>         the word fits of one halo -> _external_data/rds1/fit_*.json
                       word|wordmutate <foot>                    joins them -> rds1_word*_<foot>.out
                       extra <foot> <1|2>                        subsets, controls and stress rows in the kindest case of word 1 or 2
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
from rds1_lib import *; import time, json, re; t0 = time.time(); mode, foot = sys.argv[1:3]; arg = sys.argv[3:]; BAD = 0; LINES = []
def P(*a): s = " ".join(map(str, a)); LINES.append(s); print(s, flush=True)
def save(nm): open(os.path.join(HERE, nm), "w").write("\n".join(LINES) + "\n")
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
BIG = 1.0 if mode == "mock" or not os.path.exists(os.path.join(XD, "widen.json")) else json.load(open(os.path.join(XD, "widen.json")))["factor"]                 # addendum A1: errors in the words are widened by this
L = float(re.search(r"FACTOR ([0-9.]+)", open(os.path.join(HERE, f"rds1_scatter_{foot}.out")).read()).group(1)); LOW = 0.55 * L; RANK = ["SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT BY THE DISCS"]
def judge(Z, T):
    """Z = list of dicts(A, E, n); the case kindest to the theory for the least allowed value T"""
    q = min(Z, key=lambda r: (T - r["A"]) / r["E"]); z = (T - q["A"]) / q["E"]; w = "SEEN" if q["A"] / q["E"] >= 5 and LOW <= q["A"] <= 1.8 else "NO POWER" if q["n"] < 500 or LOW / q["E"] < 3 else RANK[4] if z >= 5 else "STRAINED" if z >= 3 else "NOT DECIDED"; return w, z, q
def words(Z): a, b = judge(Z, 0.55), judge(Z, LOW); return min((a, b), key=lambda r: RANK.index(r[0]))[0], a, b
if mode in ("word", "wordmutate"):
    m_ = "real" if mode == "word" else "mutate"; Zs = {h: json.load(open(os.path.join(XD, f"fit_{m_}_{foot}_{h}.json"))) for h in ("table", "c1", "c2", "c3", "c4", "c5")}; P(f"RDS1 words, {m_}, {foot}. Least allowed value 0.55, and {LOW:.3f} with chance errors (factor {L})"); W = {}
    show = lambda q: f"n {q['reach']}, h {q['h']}, slope {q['g']}, {q['md']}"
    for h, Z in Zs.items():
        w, a, b = W[h] = words(Z); nm = "table's halo" if h == "table" else f"counted halo x {AMOUNT[foot][int(h[1]) - 1]}"; P(f"{nm:20s}: {w}; kindest case ({show(b[2])}): A = {b[2]['A']:+.3f} +- {b[2]['E']:.3f}, {(0.55-b[2]['A'])/b[2]['E']:.1f} errors from 0.55, {b[1]:.1f} from {LOW:.2f}, {b[2]['n']} discs held; smallest distance from 0.55 {a[1]:.1f}; range over the {len(Z)} cases {min((LOW-r['A'])/r['E'] for r in Z):.1f} to {max((LOW-r['A'])/r['E'] for r in Z):.1f}; largest |A|/error {max(abs(r['A']/r['E']) for r in Z):.1f}; word by likelihood error alone {words([dict(r, E=r['er']) for r in Z])[0]}")
    k2 = min(("c1", "c2", "c3", "c4", "c5"), key=lambda h: (RANK.index(W[h][0]), W[h][2][1])); w1, w2 = W["table"][0], W[k2][0]; P(f"WORD 1 {foot} (SYN14's test, the table's halo): {w1}"); P(f"WORD 2 {foot} (TTG1's written theory, kindest of five amounts, x {AMOUNT[foot][int(k2[1])-1]}): {w2}")
    if mode == "wordmutate": r = open(os.path.join(HERE, f"rds1_word_{foot}.out")).read(); old = [re.search(rf"WORD {i} {foot} \(.*?\): (.*)", r).group(1).split(" [")[0] for i in (1, 2)]; P(f"MUTATE: words {w1} | {w2}; real {old[0]} | {old[1]}: " + ("both changed, exit 1" if w1 != old[0] and w2 != old[1] else "NOT BOTH CHANGED")); save(f"rds1_word_mutate_{foot}.out"); sys.exit(1 if w1 != old[0] and w2 != old[1] else 0)
    json.dump({"1": ["table", W["table"][2][2], w1], "2": [k2, W[k2][2][2], w2]}, open(os.path.join(XD, f"kind_{foot}.json"), "w")); save(f"rds1_word_{foot}.out"); sys.exit(0)
F = fitter(foot, "mock" if mode == "mock" else "real"); fit, dA, like, cnt, close = (F[k] for k in ("fit", "dA", "like", "cnt", "close")); B = {h: np.load(os.path.join(XD, f"bends_{foot}_{h}.npz")) for h in HS}; med = np.median(np.linalg.norm(dA("main", 8), axis=2), 1)
def held(halo, h, g, md): ok = {"rigid": np.ones(len(med), bool), "live1": B[h][f"{halo}|{g}|ok1"], "live2": B[h][f"{halo}|{g}|ok2"]}[md]; b = B[h][f"{halo}|{g}|{md}"]; return (med < 0.5 * B[h][f"top|{halo}"]) & ok & np.isfinite(b)
def fc(halo, n, h, g, md, col=0, run="main"): a = dA(run, n)[:, :, col] * np.nan_to_num(B[h][f"{halo}|{g}|{md}"])[:, None]; return a.mean(1), a.std(1), a
k0 = held("table", 0.2, 0.5, "live1"); S0 = np.abs(fc("table", 8, 0.2, 0.5, "live1")[0]); F["bins"] = np.digitize(S0, np.percentile(S0[k0], [75, 95, 99]))                    # noise widths by strength, one fixed forecast, no sign
w, e = F["data"]("r"); nd = len(w)
if mode == "mock":
    halo, md = arg[:2]; NM = int(arg[2]) if len(arg) > 2 else 100; rng = np.random.default_rng([31, FOOT.index(foot), len(halo), int(md[-1])] + ([NM] if NM != 100 else [])); Fm, s, Dm = fc(halo, 8, 0.2, 0.5, md); k = held(halo, 0.2, 0.5, md); c0 = np.median(w)
    P(f"RDS1 mocks, {foot}, {halo}, {md}, h 0.2, slope 0.5, n 8: {k.sum()} discs held; |forecast w1| (16, 50, 84, 99) {np.percentile(np.abs(Fm[k]),[16,50,84,99])}")
    for At in (0.0, 1.0):
        R = np.array([fit((w - c0) * rng.choice([-1, 1], nd) + At * Dm[np.arange(nd), rng.integers(0, Dm.shape[1], nd)], e, Fm, s, k)[:2] for _ in range(NM)]); mA, sA, er = R[:, 0].mean(), R[:, 0].std(ddof=1), np.median(R[:, 1]); ck(abs(mA - At) < max(er, 3 * sA / NM ** 0.5) and 0.8 < sA / er < 1.2, f"{NM} mocks, A put in {At:.0f}: back {mA:+.3f}, scatter {sA:.4f}, stated error {er:.4f} (ratio {sA/er:.2f}); 0.55/error {0.55/er:.1f}, {LOW:.2f}/error {LOW/er:.1f} [{time.time()-t0:.0f} s]")
    save(f"rds1_mock_{foot}_{halo}_{md}" + (f"_{NM}" if NM != 100 else "") + ".out"); sys.exit(1 if BAD else 0)
rng = np.random.default_rng([23, FOOT.index(foot)])
if mode in ("real", "mutate"):
    halo = arg[0]; Z = []
    if mode == "mutate": Dm = fc(halo, 8, 0.2, 0.5, "live1")[2]; w = w + Dm[np.arange(nd), rng.integers(0, Dm.shape[1], nd)]
    for n in (8, 10):
        for h in HS:
            for g in (0.5, 1.0):
                for md in ("rigid", "live1", "live2") if halo == "table" else ("live1", "live2"):
                    Fm, s, _ = fc(halo, n, h, g, md); k = held(halo, h, g, md); A, er, ef, _, _ = fit(w, e, Fm, s, k, 1000, rng); q = dict(reach=n, h=h, g=g, md=md, A=float(A), er=float(er), ef=float(ef), E=float(max(er, ef)) * BIG, n=int((k & np.isfinite(w) & np.isfinite(e)).sum())); Z.append(q)
                    P(f"{halo:5s} n {n:2d} h {h} slope {g} {md:5s}: A = {A:+.4f} +- {q['E']:.4f} (likelihood {er:.4f}, flips {ef:.4f}); (0.55 - A)/error {(0.55-A)/q['E']:.1f}; ({LOW:.2f} - A)/error {(LOW-A)/q['E']:.1f}; {q['n']} discs")
    json.dump(Z, open(os.path.join(XD, f"fit_{mode}_{foot}_{halo}.json"), "w")); P(f"[{time.time()-t0:.0f} s]"); save(f"rds1_fit_{mode}_{foot}_{halo}.out"); sys.exit(0)
halo, q, word = json.load(open(os.path.join(XD, f"kind_{foot}.json")))[arg[0]]; n, h, g, md = q["reach"], q["h"], q["g"], q["md"]; kb = held(halo, h, g, md); wi, ei = F["data"]("i"); P(f"RDS1 rows beside word {arg[0]}, {foot}: {halo} (x {AMOUNT[foot][int(halo[1])-1] if halo != 'table' else 1}), n {n}, h {h}, slope {g}, {md}; word {word}; least value with chance errors {LOW:.3f}")
def line(tag, w_=None, e_=None, k=None, pl=1.0, col=0, run="main", nn=None, ha=None):
    ha = ha or halo; Fm, s, _ = fc(ha, n if nn is None else nn, h, g, md, col, run); Fm, s = pl * Fm, pl * s; k = held(ha, h, g, md) if k is None else k; w_ = w if w_ is None else w_; A, er, ef, _, _ = fit(w_, e if e_ is None else e_, Fm, s, k, 1000, rng); E = max(er, ef) * BIG; z = dict(A=A, E=E, n=int((k & np.isfinite(w_)).sum())); W = words([z])[0]; P(f"   {tag:38s}: A = {A:+.3f} +- {E:.3f}; {(0.55-A)/E:5.1f} errors from 0.55, {(LOW-A)/E:5.1f} from {LOW:.2f}; {z['n']:4d} discs; {W}"); return A, E, W
base = line("the case itself"); Fm, s, Dm = fc(halo, n, h, g, md); aF = np.abs(Fm); a = line("strongest 1 per cent out", k=kb & (aF < np.percentile(aF[kb], 99))); b = line("i band", w_=wi, e_=ei, k=kb & N["ok_i"][I]); P(f"FRAGILE {arg[0]} {foot}: " + ("yes" if a[2] != word or b[2] != word else "no"))
line("strongest 10 per cent out", k=kb & (aF < np.percentile(aF[kb], 90))); line("alone", k=kb & (cnt == 1)); line("pairs to groups of 4", k=kb & (cnt > 1) & (cnt < 5)); line("groups of 5 or more", k=kb & (cnt >= 5)); line("no close neighbour on the sky", k=kb & ~close); line("every pull x 0.7", pl=0.7); line("no range term", run="far", nn=0)
if halo == "table": [line(t, ha=x) for t, x in (("discs 0.8 times as large", "size08"), ("own mass x 2, pulls kept", "mass2"), ("halo x 0.7, same size", "t0.7"), ("halo x 0.5, same size", "t0.5"), ("halo x 0.35, same size", "t0.35"))]
A, E, _ = line("forecast along the disc (must be none)", col=1); ck(abs(A / E) < 3, "turned by 90 degrees: no signal"); hh = np.where(kb)[0]; R = []
for _ in range(40): pm = np.arange(nd); pm[hh] = rng.permutation(hh); R.append(fit(w, e, Fm[pm], s[pm], kb)[:2])
R = np.array(R); ck(abs(R[:, 0].mean()) < R[:, 0].std(), f"forecasts handed to the wrong disc, 40 times: A = {R[:,0].mean():+.4f}, scatter {R[:,0].std():.4f}, stated {np.median(R[:,1]):.4f}")
from scipy.optimize import minimize
_, _, _, _, p = fit(w, e, Fm, s, kb); k = kb & np.isfinite(w) & np.isfinite(e); a_ = (w[k], e[k] ** 2, Fm[k], s[k] ** 2, F["bins"][k]); LO = F["LO"]
def blind(A): f = lambda p_: -(np.logaddexp(like(np.concatenate([[A], p_]), *a_), like(np.concatenate([[-A], p_]), *a_)) - math.log(2)).sum(); return min(minimize(f, x0, method="L-BFGS-B", bounds=LO[1:]).fun for x0 in (p[1:], np.array([0, -2.5, math.log(4e-3)] + [math.log(7e-4)] * 4)))
b0 = blind(0.0); P("no signs used (every disc may bend either way), 2 dlnL against A = 0: " + ", ".join(f"at {x:.2f} {2*(blind(x)-b0):+.1f}" for x in (LOW, 0.55, 1.0)) + " (positive: worse than no bend)")
g_ = lambda A: like(np.concatenate([[A], p[1:]]), *a_); E_ = base[1]; d = 2 * g_(p[0]) - g_(p[0] + E_) - g_(p[0] - E_); o = np.argsort(-np.abs(Fm[k])); cs = np.cumsum(d[o]) / d.sum(); P(f"weight carried by the strongest tenth of the forecasts {cs[len(cs)//10]:.2f}"); P(f"[{time.time()-t0:.0f} s]"); P("controls ALL PASS" if not BAD else f"{BAD} controls FAIL"); save(f"rds1_extra_{foot}_{arg[0]}.out"); sys.exit(1 if BAD else 0)
