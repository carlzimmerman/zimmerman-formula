"""BLW3 part (d): Pal 4, Pal 14, NGC 2419, wide binaries and the dwarfs of EFR1's rows 35 to 37 in the window law, alone and with the host in the balls. python3 -B blw3_bodies.py -> blw3_bodies.out
Reused: D10's likelihood (as SYN17's floor), X1's rows, RB2's bootstrap, DSB1's intervals and EFR1's test as printed there. Hosts: stars and cold gas as a point (Milky Way 6e10, M31 1.2e11, NGC 1052 1e11 Msun); hot gas as an even medium at the dwarf's place: n_e = 0.0135 (r/kpc)^-1.5 cm^-3 for both spirals, Coma n_e = 3.4e-3 (1 + (r/276 kpc)^2)^(-1.065) (both from memory, PROVISIONAL; doubled in a side line)."""
from blw3_lib import *
import csv, json, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); DD = REPO + "/doors_push_2026_10_22/D10_native_Lstar"; sys.path.insert(0, DD); O = open(HERE + f"/blw3_bodies{'_MUTATE' if MUT else ''}.out", "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
src = open(DD + "/d10_native_lstar.py").read(); sys.argv = ["x"]; a, b, c, d = (src.index(s) for s in ("# ------------------------------------------------------------------ K1 sympy", "# ------------------------------------------------------------------ production", "def prior_of(pk, name):", 'if not MUT:\n    P("\\n--- L*_95')); GG = {"__file__": DD + "/d10_native_lstar.py", "__name__": "d10"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:a], "head", "exec"), GG)
S, GC = GG["S"], GG["GC"]; UPSG = np.geomspace(.1, 8., 15); LG = np.geomspace(2., 500., 24); OLD = json.load(open(DD + "/d10_native_lstar_results.json")); GG.update(UPSG=UPSG, LG=LG, SIGI=np.array(OLD["sigma_int_grid"]), LIK={(k.split("|")[0], float(k.split("|")[1])): np.array(v) for k, v in OLD["lik_tables"].items()}); exec(compile(src[c:d], "lik", "exec"), GG); N = [g["name"] for g in GC]; RF = np.geomspace(1e-3, 60, 56)
P("== outer clusters: least L* (D10's likelihood, prior P1; SYN17 without outside pull: 28.41 / 29.24 pc, without Pal 14 20.8 / 21.8) ==")
FL = {}
for f, a0 in FOOT.items():
    for host in (False, True):
        T = {}
        for g in GC:
            r = g["rhl"] * PC; tab = np.full((3, 15, 26), np.nan); unit = math.sqrt(a0 * r) / 1e3
            for iu, U in enumerate(UPSG):
                m = U * g["LV"] * MS; y = G * m / (r * r * a0); F = plummer_window(RF, y, host=(6e10 * MS / m, g["RGC"] * KPC / r) if host else None, Lcuts=[0.0] + [L * PC / r for L in LG])
                for il in range(25): s2, v, wo = S.jeans(RF, F[:, il], [g["Rbin"]]); tab[:, iu, il] = [s2[0], v, wo]
                s2, v, wo = S.jeans(RF, y * RF / (1 + RF ** 2) ** 1.5, [g["Rbin"]]); tab[:, iu, 25] = [s2[0], v, wo]
            T[f, "E_mid", g["name"]] = np.sqrt(tab) * unit
        GG["SIGT"] = T; L_ = lambda pk, est, names: GG["L95"](GG["chi2_curve"](f, "E_mid", pk, .3, est, names)); l = L_("P1", 0, GG["PRIMARY"])[0]; pr = [L_(p, 0, GG["PRIMARY"])[0] for p in ("P1", "P2", "P3")]; dd = L_("P1", 0, GG["PRIMARY"])[1]; n14 = L_("P1", 0, ["Pal 4", "NGC 2419"])[0]; FL[f, host] = l, n14
        P(f"   {f:9s} {'Milky Way in the balls' if host else 'alone':22s}: least L* {l:.2f} pc; priors {min(pr):.1f} to {max(pr):.1f}; without Pal 14 {n14:.2f}; chi2 above the best: no cut {dd[0]:.2f}, 24 pc {np.interp(math.log(24), np.log(LG), dd[1:-1]):.2f}, Newton {dd[-1]:.2f}; spread at M/L {UPSG[9]:.2f}, no cut / 24 pc / Newton: " + "; ".join(f"{n} " + " / ".join(f"{v:.2f}" for v in (T[f, 'E_mid', n][0, 9, 0], np.interp(math.log(24), np.log(LG), T[f, 'E_mid', n][0, 9, 1:-1]), T[f, 'E_mid', n][0, 9, 25])) for n in N))
    not MUT and ck(abs(FL[f, True][0] / FL[f, False][0] - 1) < .03, f"{f}: the Milky Way in the balls moves the least L* by {FL[f, True][0]-FL[f, False][0]:+.2f} pc")
    P(f"   WORD {f}: {'NO CHANGE' if FL[f, True][0] <= 24 else 'L* MUST MOVE' if FL[f, True][0] <= 90 else 'G6 LOST'} (SYN17 for form B's rule: L* MUST MOVE)")
P("\n== wide binaries, two stars of 0.75 Msun, 20,000 AU: speed over Newton's (SYN17 for the law with no outside pull 1.62 / 1.68, with the screen 1.00; measured 1.14 +- 0.06 / 1.16 +- 0.06) ==")
for f, a0 in FOOT.items():
    s = 2e4 * AU; m = .75 * MS; t = np.linspace(0, 1, 20001) ** 2; Q = lambda M: a0 * np.trapz(g_(G * t * M / s ** 2 / a0), t * M); R = np.exp(np.linspace(math.log(s / 2), math.log(300 * PC), 6000)); o = []
    W = lambda M: (lambda u: a0 ** 2 / (np.pi * G * R) * (u * K(u) - 2 * u * g_(u / 4)))(G * M / (a0 * R ** 2))
    for rho in (0., .1): Mu = 4 / 3 * np.pi * R ** 3 * rho * MS / PC ** 3 + 1e-6 * m; F = np.pi * np.trapz((R ** 2 - s * s / 4) * (W(Mu + 2 * m) + W(Mu) - 2 * W(Mu + m)) * R, np.log(R)); o.append(math.sqrt(F / (G * m * m / s ** 2)))
    dl = np.log(R[1:] / R[:-1]); k = R > 24 * PC; Mu = 4 / 3 * np.pi * R ** 3 * .1 * MS / PC ** 3; ext = np.pi * np.trapz((((R ** 2 - s * s / 4) * (W(Mu + 2 * m) + W(Mu) - 2 * W(Mu + m)) - m * m * G / np.pi / R ** 3 * 2 / 2 * (1 - s * s / 4 / R ** 2))* R)[k], np.log(R[k]))
    P(f"   {f}: P alone {o[0]:.3f} (check, Q formula {math.sqrt((Q(2*m)-2*Q(m))/(G*m*m/s**2)):.3f}), P with 0.1 Msun/pc^3 around {o[1]:.3f}; L with stars around {math.sqrt(1+ext/(G*m*m/s**2)):.6f}. WORD: P FAILS as the unscreened law does; L is Newton, as form B with its screen (G2 FAILS as now)")
P("\n== dwarfs: change of the forecast pull at 4/3 half-light radii, log10; plus = the forecast falls, the dwarf looks faster ==")
X1 = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))); CO = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/S1_v3_hosted_small/s1_coma_per_galaxy.csv"))); KI, SI = "Delta[iso AQUAL L*0]", "sdMC[iso AQUAL L*0]"
DSB1 = {"canonical": {"MW ultra-faint": (-.043, 1.173), "MW classical": (-.264, .596), "bright M31": (-.245, .609), "Coma UDGs": (-.670, .726), "LG field": (-.433, .238)}, "alt": {"MW ultra-faint": (-.087, 1.127), "MW classical": (-.305, .570), "bright M31": (-.271, .547), "Coma UDGs": (-.664, .691), "LG field": (-.481, .212)}}
BI = {"canonical": {"Coma UDGs": .326}, "alt": {"Coma UDGs": .283}}
def boot(v, s, nb=4000): rng = np.random.default_rng(11); v, s = np.array(v), np.array(s); k = rng.integers(0, len(v), (nb, len(v))); return float(np.median(np.median(v[k] + rng.normal(size=k.shape) * s[k], 1)))
mp = 1.67262e-27; ne = lambda r: .0135 * r ** -1.5; nc = lambda r: 3.4e-3 * (1 + (r / 276) ** 2) ** -1.065; den = lambda n: n * 1e6 * 1.17 * mp; COS = .0493 * 3 * (67.4e3 / 3.0857e22) ** 2 / 8 / np.pi / G; r12 = 4 / 3
wd = lambda f, cl, sh: "FAILS HIGH" if DSB1[f][cl][0] + sh > 0 else "FAILS LOW" if DSB1[f][cl][1] + sh < 0 else "NOT EXCLUDED"; ALLW = {}
def shifts(y, a, a0, Mh, D, rho):
    m = y * a0 * a * a / G; gl = float(law(y * r12 / (1 + r12 ** 2) ** 1.5)); h = (Mh / m, D / a) if Mh else None; L = [0., 24 * PC / a]; A = plummer_window([r12], y, None, 0, L)[0]; B = plummer_window([r12], y, h, rho * a ** 3 / m, L)[0]; B2 = plummer_window([r12], y, h, 2 * rho * a ** 3 / m, L)[0]
    try: rs, gs, _ = S.iso_1d(y, 24 * PC / a); sc = float(np.interp(math.log(r12), np.log(rs), gs))
    except Exception: sc = np.nan
    return [math.log10(gl / v) for v in (A[0], B[0], B2[0], sc, A[1], B[1], B2[1])]
for f, a0 in FOOT.items():
    rows = [r for r in X1 if r["footing"] == f]; cls = {}
    for r in rows:
        rh = float(r["rh_pc"]) * PC; y = float(r["y_plummer"]); D = float(r["d_host_kpc"]); hh = r["host"]; Mh, rho = {"MW": (6e10, den(ne(D))), "M31": (1.2e11, den(ne(D)))}.get(hh, (0, 0)); rho += COS; cls.setdefault(r["cls"], []).append((r["name"], float(r[KI]), float(r[SI]), float(r["s_i"]), shifts(y, rh, a0, Mh * MS, D * KPC, rho)))
    cls["Coma UDGs"] = [(r["name"], None, None, None, shifts(float(r["y_plummer"]), float(r["Re_kpc"]) * KPC, a0, 0, 1, den(nc(float(r["d_mean_kpc"]))))) for r in CO if r["footing"] == f]
    P(f"{f}. Class: form B's word | P alone, P with host | form B screened at 24 pc | L alone, L with host (class-median shift, word by EFR1's test); largest single neighbour effect")
    for cl in ("MW ultra-faint", "bright M31", "MW classical", "Coma UDGs", "LG field"):
        z = cls[cl]; sh = np.array([q[4] for q in z])
        if cl == "Coma UDGs": s_ = [float(np.median(sh[:, k])) for k in range(7)]
        else: b0 = boot([q[1] for q in z], [q[2] for q in z]); s_ = [boot([q[1] + q[4][k] for q in z], [q[2] for q in z]) - b0 for k in range(7)]
        w = [wd(f, cl, 0)] + [wd(f, cl, v) for v in s_]; ALLW[f, cl] = w, s_
        P(f"   {cl:15s} n {len(z):2d}: {w[0]} | {s_[0]:+.3f} {w[1]}, {s_[1]:+.3f} {w[2]} | {s_[3]:+.3f} {w[4]} | {s_[4]:+.3f} {w[5]}, {s_[5]:+.3f} {w[6]} | host alone adds: P {s_[1]-s_[0]:+.4f}, L {s_[5]-s_[4]:+.4f}, gas doubled P {s_[2]-s_[0]:+.4f}; worst row {max(sh[:,1]-sh[:,0]):+.3f} ({z[int(np.argmax(sh[:,1]-sh[:,0]))][0]})")
    P("   row 36 one by one (LOW = more than 2 sigma below; form B: all four LOW)")
    for nm in ("NGC 147", "IC 1613"):
        q = [q for v in cls.values() for q in v if q[0] == nm][0]; P(f"      {nm}: " + ", ".join(f"{t} {q[1]+q[4][k]:+.3f} +- {q[3]:.3f} {'LOW' if q[1]+q[4][k]+2*q[3] < 0 else 'not low'}" for t, k in (("P alone", 0), ("P with host", 1), ("L with host", 5))) + f"; form B {q[1]:+.3f}")
    for nm, Ms, Re, obs, dp in (("DF2", 2e8, 2., (8.5, 2.3, 3.1), 79.3), ("DF4", 1.5e8, 1.6, (6.3, 2.5, 1.6), 165.3)):
        rv = 1.30477; a_ = r12 * Re * KPC / rv; y = G * Ms * MS / (a_ ** 2 * a0); t = []
        for gg_ in (float(law(y * rv / (1 + rv * rv) ** 1.5)), plummer_window([rv], y)[0, 0], plummer_window([rv], y, (1e11 / Ms, dp * KPC / a_))[0, 0]): sp = math.sqrt(r12 * Re * KPC * gg_ * a0 / 3) / 1e3; e = obs[2] if obs[0] > sp else obs[1]; E = 2 * math.log(obs[0] / sp); t.append(f"{E:+.3f} ({sp:.1f} km/s) {'LOW' if E + 4 * e / obs[0] < 0 else 'not low'}")
        P(f"      {nm}: form B {t[0]}; window law alone {t[1]}; with NGC 1052 {t[2]}")
    ok = all(ALLW[f, cl][0][1] == ALLW[f, cl][0][2] and ALLW[f, cl][0][5] == ALLW[f, cl][0][6] for cl in ALLW and DSB1[f]); same = [cl for cl in DSB1[f] if ALLW[f, cl][0][2] != ALLW[f, cl][0][0]]; sl = [cl for cl in DSB1[f] if ALLW[f, cl][0][6] != ALLW[f, cl][0][4]]
    P(f"   WORD {f}: a neighbour changes {'NO' if ok else 'SOME'} word; P against form B's rule: {'SAME WORD' if not same else 'OTHER WORD in ' + ', '.join(same)}; L against form B screened at 24 pc: {'SAME WORD' if not sl else 'OTHER WORD in ' + ', '.join(sl)}")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
