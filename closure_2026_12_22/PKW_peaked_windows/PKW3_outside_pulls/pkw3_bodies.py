"""PKW3 parts 3 and 6: outer clusters and dwarfs. python3 -B pkw3_bodies.py [clusters|dwarfs] -> pkw3_clusters.out, pkw3_dwarfs.out
Reused: D10's likelihood, X1's and Coma's rows, EFR1's test, DSB1's intervals, BLW3's host gas (from memory, PROVISIONAL)."""
from pkw3_lib import *
import csv, json, io, contextlib
PART = sys.argv[1]; O = open(HERE + f"/pkw3_{PART}{'_MUTATE' if MUT else ''}.out", "w"); MM = (0, 3, 4); LL = [Law(m) for m in MM]; BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(o, m):
    global BAD; P(("PASS " if o else "FAIL ") + m); BAD += not o
DD = REPO + "/doors_push_2026_10_22/D10_native_Lstar"; sys.path.insert(0, DD); src = open(DD + "/d10_native_lstar.py").read(); sys.argv = ["x"]; a, b, c, d = (src.index(s) for s in ("# ------------------------------------------------------------------ K1 sympy", "# ------------------------------------------------------------------ production", "def prior_of(pk, name):", 'if not MUT:\n    P("\\n--- L*_95')); GG = {"__file__": DD + "/d10_native_lstar.py", "__name__": "d10"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:a], "head", "exec"), GG)
S, GC = GG["S"], GG["GC"]
if PART == "clusters":
    UPSG = np.geomspace(.1, 8., 15); LG = np.geomspace(2., 500., 24); OLD = json.load(open(DD + "/d10_native_lstar_results.json")); GG.update(UPSG=UPSG, LG=LG, SIGI=np.array(OLD["sigma_int_grid"]), LIK={(k.split("|")[0], float(k.split("|")[1])): np.array(v) for k, v in OLD["lik_tables"].items()}); exec(compile(src[c:d], "lik", "exec"), GG); N = [g["name"] for g in GC]; RF = np.geomspace(1e-2, 40, 40); SP = Sph(RF)
    REF = {("canonical", 0): (34.05, 17.52), ("alt", 0): (36.50, 19.19)}; P("OUTER CLUSTERS: least width L (D10's likelihood, line 90 pc). m = 0 must return BLW3's S. Form B's rule (SYN17): 28.4 / 29.2, without Pal 14 20.8 / 21.8")
    for f, a0 in FOOT.items():
        for im, L_ in enumerate(LL):
            T = {}
            for g in GC:
                r = g["rhl"] * PC; tab = np.full((3, 15, 26), np.nan)
                for iu, U in enumerate(UPSG):
                    y = G * U * g["LV"] * MS / (r * r * a0); gN = y * RF / (1 + RF ** 2) ** 1.5; F = np.column_stack([gN[:, None] + SP.pull(L_, y, [0.] + [L * PC / r for L in LG]), gN])
                    for il in range(26): s2, v, wo = S.jeans(RF, F[:, il], [g["Rbin"]]); tab[:, iu, il] = [s2[0], v, wo]
                T[f, "E_mid", g["name"]] = np.sqrt(tab) * math.sqrt(a0 * r) / 1e3
            GG["SIGT"] = T; X = lambda pk, names: GG["L95"](GG["chi2_curve"](f, "E_mid", pk, .3, 0, names)); l, dd = X("P1", GG["PRIMARY"]); pr = [X(p, GG["PRIMARY"])[0] for p in ("P1", "P2", "P3")]; n14 = X("P1", ["Pal 4", "NGC 2419"])[0]
            P(f"   {f:9s} m {MM[im]}: least L {l:.2f} pc; priors {min(pr):.1f} to {max(pr):.1f}; without Pal 14 {n14:.2f}; chi2 at 24 pc {np.interp(math.log(24), np.log(LG), dd[1:-1]):.2f}; WORD {'NO CHANGE' if l <= 24 else 'L* MUST MOVE' if l <= 90 else 'G6 LOST'}; spread at M/L {UPSG[9]:.2f}, no cut / 24 pc / Newton: " + "; ".join(f"{n} " + " / ".join(f"{v:.2f}" for v in (T[f, 'E_mid', n][0, 9, 0], np.interp(math.log(24), np.log(LG), T[f, 'E_mid', n][0, 9, 1:-1]), T[f, 'E_mid', n][0, 9, 25])) for n in N))
            if MM[im] == 0: ck(abs(l / REF[f, 0][0] - 1) < .05 and abs(n14 / REF[f, 0][1] - 1) < .05, f"{f}: m 0 returns BLW3's S ({REF[f, 0][0]}, without Pal 14 {REF[f, 0][1]})")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
X1 = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))); CO = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/S1_v3_hosted_small/s1_coma_per_galaxy.csv"))); KI, SI = "Delta[iso AQUAL L*0]", "sdMC[iso AQUAL L*0]"
DSB1 = {"canonical": {"MW ultra-faint": (-.043, 1.173), "MW classical": (-.264, .596), "bright M31": (-.245, .609), "Coma UDGs": (-.670, .726), "LG field": (-.433, .238)}, "alt": {"MW ultra-faint": (-.087, 1.127), "MW classical": (-.305, .570), "bright M31": (-.271, .547), "Coma UDGs": (-.664, .691), "LG field": (-.481, .212)}}
def boot(v, s, nb=4000): rng = np.random.default_rng(11); v, s = np.array(v), np.array(s); k = rng.integers(0, len(v), (nb, len(v))); return float(np.median(np.median(v[k] + rng.normal(size=k.shape) * s[k], 1)))
mp = 1.67262e-27; den = lambda n: n * 1e6 * 1.17 * mp; COS = .0493 * 3 * (67.4e3 / 3.0857e22) ** 2 / 8 / np.pi / G; r12 = 4 / 3; NN = r12 / (1 + r12 ** 2) ** 1.5; wd = lambda f, cl, sh: "FAILS HIGH" if DSB1[f][cl][0] + sh > 0 else "FAILS LOW" if DSB1[f][cl][1] + sh < 0 else "NOT EXCLUDED"
vv = np.exp(np.arange(math.log(4.), math.log(900.), .35)) ** 2; gp = vv ** -.75                                  # r^-1.5 gas in kpc
ca, cv = mix(1.065, 14, 276.)
SD = Sph([r12]); DI = np.array([[math.sqrt(1 - c_ * c_), 0, c_] for c_ in np.polynomial.legendre.leggauss(4)[0]]); DWI = np.polynomial.legendre.leggauss(4)[1] / 2; PL = plum()
LC = {"canonical": (34.0, 84.4, 94.1), "alt": (36.4, 89.5, 101.1)}                                             # least widths from pkw3_clusters.out
def pulls(y, a_kpc, a0, Mh, D, hh, f):
    """[law][alone N, C (24 pc), K (the width the clusters ask), then the same with host and gas] in a0; Mh in Msun, D and a in kpc"""
    m = y * a0 * (a_kpc * KPC) ** 2 / G; cut = .024 / a_kpc; cs = (0., cut) + tuple(q / 1e3 / a_kpc for q in LC[f]); al = [SD.pull(L_, y, cs)[0] for L_ in LL]; X = (0, 0, D / a_kpc); E = comps(Mh * MS / m, X) if Mh else []; bg = COS * (a_kpc * KPC) ** 3 / m; dn = lambda A, V: [(float(p * (2 * math.pi * q) ** 1.5 * KPC ** 3 / m), X, float(q / a_kpc ** 2)) for p, q in zip(A, V)]
    if hh in ("MW", "M31"): E = E + dn(gp * den(.0135 * D ** -1.5) / (gp * np.exp(-D * D / 2 / vv)).sum(), vv)
    if hh == "Coma": E = dn(ca * den(3.4e-3), cv)
    o = cross(LL, r12 * DI, (PL + E, bg, 0), [(PL, 0, 0), (E, bg, 0)], y, .4, max(60, 40 * cut), cuts=cs, step=.47, dl=.17); ch = -(o * DI * DWI[:, None]).sum((-1, -2)); return [[max(y * NN + al[i][k] + e * ch[i, k], 1e-9) for e in (0, 1) for k in (0, 1, 2 + i)] for i in range(len(LL))]
P("DWARFS at 4/3 scale lengths: shift = log10 of the algebraic law over this law's pull; plus = lower forecast, the dwarf looks faster. m = 0 beside for BLW3's S"); ALLW = {}
for f, a0 in FOOT.items():
    cls = {}
    for r in [r for r in X1 if r["footing"] == f] + [dict(r, cls="Coma UDGs", host="Coma", rh_pc=1e3 * float(r["Re_kpc"]), d_host_kpc=r["d_mean_kpc"]) for r in CO if r["footing"] == f]:
        if r["cls"] not in DSB1[f] and r["name"] not in ("NGC 147", "IC 1613"): continue
        y, a_ = float(r["y_plummer"]), float(r["rh_pc"]) / 1e3; hh = r["host"]; gl = float(law(y * NN)); v = pulls(y, a_, a0, {"MW": 6e10, "M31": 1.2e11}.get(hh, 0), float(r["d_host_kpc"]) if hh in ("MW", "M31", "Coma") else 1., hh, f)
        try: rs, gs, _ = S.iso_1d(y, .024 / a_); sc = math.log10(gl / float(np.interp(math.log(r12), np.log(rs), gs)))
        except Exception: sc = np.nan
        cls.setdefault(r["cls"], []).append((r["name"], float(r.get(KI) or 0), float(r.get(SI) or 0), float(r.get("s_i") or 0), [sc] + [math.log10(gl / max(q, 1e-9)) for w in v for q in w]))
    P(f"\n{f}. shift and word: form B | form B screened at 24 pc | per m, alone then with host and gas: N no cut | C cut at 24 pc | K cut at the width the clusters ask, {LC[f]} pc for m 0, 3, 4")
    for cl in DSB1[f]:
        z = cls[cl]; sh = np.array([q[4] for q in z])
        if cl == "Coma UDGs": s_ = np.nanmedian(sh, 0)
        else: b0 = boot([q[1] for q in z], [q[2] for q in z]); s_ = [boot([q[1] + q[4][k] for q in z], [q[2] for q in z]) - b0 for k in range(19)]
        w = [wd(f, cl, v) for v in s_]; ALLW[f, cl] = w, s_; P(f"   {cl} (n {len(z)}): form B {wd(f, cl, 0)}; screened {s_[0]:+.3f} {w[0]}")
        for i, m in enumerate(MM): k = 1 + 6 * i; ho = sh[:, k + 3] - sh[:, k]; P(f"      m {m}: " + " | ".join(f"{n_} {s_[k+j]:+.3f} {w[k+j]}, {s_[k+3+j]:+.3f} {w[k+3+j]} (host and gas {s_[k+3+j]-s_[k+j]:+.3f})" for j, n_ in enumerate("NCK")) + f"; largest single {ho.max():+.3f} ({z[int(np.argmax(ho))][0]})")
    P("   row 36 (LOW = more than 2 sigma below)")
    for nm in ("NGC 147", "IC 1613"): q = [q for v in cls.values() for q in v if q[0] == nm][0]; P(f"      {nm}: form B {q[1]:+.3f}; " + "; ".join(f"m {m} " + ", ".join(f"{t} {q[1]+q[4][1+6*i+k]:+.3f} {'LOW' if q[1]+q[4][1+6*i+k]+2*q[3] < 0 else 'not low'}" for t, k in (("N alone", 0), ("N with host", 3), ("K with host", 5))) for i, m in enumerate(MM)))
    for nm, Ms, Re, obs, dp in (("DF2", 2e8, 2., (8.5, 2.3, 3.1), 79.3), ("DF4", 1.5e8, 1.6, (6.3, 2.5, 1.6), 165.3)):
        rv = 1.30477; a_ = r12 * Re / rv; y = G * Ms * MS / ((a_ * KPC) ** 2 * a0); v = pulls(y, a_, a0, 1e11, dp, "NGC1052", f); gl = float(law(y * NN)); t = []
        for lab, gg in [("form B", gl)] + [(f"m {m} N with host", v[i][3]) for i, m in enumerate(MM)]: sp = math.sqrt(r12 * Re * KPC * gg * a0 / 3) / 1e3; e = obs[2] if obs[0] > sp else obs[1]; E = 2 * math.log(obs[0] / sp); t.append(f"{lab} {E:+.2f} ({sp:.1f} km/s) {'LOW' if E + 4 * e / obs[0] < 0 else 'not low'}")
        P(f"      {nm}: " + "; ".join(t))
    for i, m in enumerate(MM):
        k = 1 + 6 * i; g_ = lambda t: ", ".join(t) or "none"; W = lambda cl: ALLW[f, cl][0]; s = lambda cl: ALLW[f, cl][1]
        for j, n_ in enumerate("NCK"): P(f"   {f} m {m} {n_}: words a host or gas changes: {g_([c for c in DSB1[f] if W(c)[k+j] != W(c)[k+3+j]])}; moved by more than 0.05 dex: {g_([c for c in DSB1[f] if s(c)[k+3+j]-s(c)[k+j] > .05])}; other word than form B {'without' if j == 0 else 'with its 24 pc'} screen: {g_([c for c in DSB1[f] if W(c)[k+3+j] != (wd(f, c, 0) if j == 0 else W(c)[0])])}")
