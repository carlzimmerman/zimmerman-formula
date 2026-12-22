#!/usr/bin/env python3
"""SYN8: equations from life and collective behaviour. python3 -B syn8.py [MUTATE] -> syn8.out / syn8_MUTATE.out (exit 1).
Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, io, json, math, contextlib
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); MUT = "MUTATE" in sys.argv
OUT = []; RES = {}; BAD = []
def P(s=""): print(s, flush=True); OUT.append(s)
src = os.path.join(REPO, "closure_2026_12_21", "FLP1_flip_shape_galaxies_clusters", "flp1.py"); code = open(src).read(); F = {"__file__": src, "__name__": "flp1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(code[:code.index("RES = dict(lane")], src, "exec"), F)
G, MS, KPC, A0 = F["G"], F["MS"], F["KPC"], F["A0"]; SH = 5.41
SP, XC = F["sparc"](), F["xcop"]()
law = lambda gn, a: (gn + np.sqrt(gn * gn + 4 * a * gn)) / 2

# ------------------------------------------------ A. sorting
l_ = [q.rstrip("\n").split("\t") for q in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if not q.startswith("#")]; LOV = [dict(zip(l_[0], r)) for r in l_[1:]]
FR = json.load(open(os.path.join(REPO, "closure_2026_11_19", "FRD1_frida_udg_sealed_prediction", "frd1_results.json")))["galaxies"]
S = {"SPARC": [], "UDG": [], "GROUPS": [], "XCOP": []}                 # (baryons Msun, radius kpc)
for n, d in SP.items(): i = int(np.argmax(d["r"])); S["SPARC"].append((d["gb"][i] * (d["r"][i] * KPC) ** 2 / G / MS, d["r"][i]))
for n, q in FR.items(): S["UDG"].append((q["Mb"], q["Rlast"]))
for q in LOV: S["GROUPS"].append((float(q["Mgas2500_1e12"]) * 1e12 + .75 * 1.7e12 * (float(q["M500_1e13"]) / 10) ** .6, float(q["R2500_kpc"])))
for n, d in XC.items(): R = .45 * F["S"]["PROF"][n]["R500"]; i = int(np.argmin(abs(d["r"] - R))); S["XCOP"].append((d["gb"][i] * (d["r"][i] * KPC) ** 2 / G / MS, d["r"][i]))
rho = 10 * .0493 * 2.775e11 * .674 ** 2 * 27 / 1e9; rw = 500.; S["WEB z2 (10 x mean, 0.5 Mpc)"] = [(4 / 3 * math.pi * rho * rw ** 3, rw)]
S = {k: np.array(v, float) for k, v in S.items()}
VAR = {"law speed (G Mb a0)^1/4, km/s": lambda M, r: (G * M * MS * A0["canonical"]) ** .25 / 1e3, "column Mb/pi r^2, Msun/pc^2 (quorum, short loss length)": lambda M, r: M / math.pi / r ** 2 / 1e6,
       "depth sqrt(G Mb/r), km/s (quorum, long loss length)": lambda M, r: np.sqrt(G * M * MS / r / KPC) / 1e3, "mean density, Msun/kpc^3 (crowding, Allee, R0)": lambda M, r: M / (4 / 3 * math.pi * r ** 3)}
P("A. SORTING (law side: SPARC, UDG; other side: groups at R2500, X-COP at 0.45 R500)"); rng = np.random.default_rng(1)
for v, f in VAR.items():
    x = {k: f(q[:, 0], q[:, 1]) for k, q in S.items()}; K = ("SPARC", "UDG", "GROUPS", "XCOP"); c_ = dict((k, x[k]) for k in K)
    if MUT: z = rng.permutation(np.concatenate([c_[k] for k in K])); j = np.cumsum([0] + [len(c_[k]) for k in K]); c_ = {k: z[j[i]:j[i + 1]] for i, k in enumerate(K)}
    def score(t, sg): lo = lambda k: float(np.mean(sg * c_[k] < sg * t)); return min(lo("SPARC") / .95, lo("UDG"), (1 - lo("GROUPS")) / .95, 1 - lo("XCOP"))      # frozen rule: 95 % / all / 95 % / all; 1 or more passes
    best = max(((score(t, sg), t, sg) for t in np.concatenate(list(c_.values())) for sg in (1, -1)), key=lambda q: q[0]); w = "SORTS" if best[0] >= 1 else "OVERLAPS"; kd = f(3e10, 300.); side = "law side" if best[2] * kd < best[2] * best[1] else "WRONG SIDE"
    P(f"  {v}: " + "; ".join(f"{k} {np.min(q):.3g} to {np.max(q):.3g} (med {np.median(q):.3g})" for k, q in x.items()) + f" -> best split {best[1]:.3g}, score {best[0]:.2f}: {w}; an isolated lens (3e10 Msun) at 300 kpc reads {kd:.3g}: {side}"); RES["A " + v] = dict(word=w, score=float(best[0]), at=float(best[1]), lens=side)
if RES["A law speed (G Mb a0)^1/4, km/s"]["word"] != "SORTS": BAD.append("A law speed no longer sorts")

# ------------------------------------------------ B. critical mass
P("\nB. CRITICAL MASS (cold component at fixed temperature s^2 = D/chi, pull = the law)")
w, wb, s2, X, m, n = sp.symbols("w w_b s2 X m n", positive=True)
F1 = 3 * w ** 2 - sp.Rational(2, 3) * w ** 3 / s2                     # G a0 (4 pi r^3 rho), w = v^2, w^2 = G a0 M
ode = sp.simplify(sp.diff(F1, w) / (2 * w) - (3 - w / s2)); P(f"  first integral of the profile, residual {ode}; self-bound ball alone: w = {[r for r in sp.solve(F1, w) if r != 0]} -> G a0 M = 81/4 s^4 (Milgrom 1984)")
wc = sp.simplify(sp.solve(sp.Eq(F1, F1.subs(w, w * sp.sqrt(1 + X))), w)[0]); c = float(sp.sqrt(wc / s2).subs(X, SH)); P(f"  baryons Mb plus cold X Mb: critical law speed v^2 = {wc}; X = 5.41: v_crit = {c:.4f} s. X -> 0: v = {float(sp.sqrt(sp.limit(wc / s2, X, 0))):.4f} s")
P(f"  critical diffusion exponent in 3D: Newton m = {sp.solve(3 * (m - 1) - 1, m)[0]} (= 2 - 2/n), the law's weak limit m = {sp.solve(3 * (m - 1), m)[0]} (log potential in 3D, as Newton in 2D)")
P(f"  flux-limited chemotaxis, drift |grad c|^(1 - 2 alpha), critical alpha = (n-2)/(2(n-1)): n = 3 gives power {1 - 2 * sp.Rational(1, 4)}, drift ~ sqrt(g_N); n = 2 gives {1 - 0}")
def bound(sig, lr0, mut=False, r1=1e5):                              # G = a0 = Mb = 1, Hernquist a = 0.15 r_M; cold mass inside r1
    a = .15
    def f(s, y):
        r = math.exp(s); gn = ((r / (r + a)) ** 2 + y[0]) / r ** 2; g = gn if mut else (gn + math.sqrt(gn * gn + 4 * gn)) / 2; return [4 * math.pi * r ** 3 * math.exp(y[1]), -r * g / sig ** 2]
    s = solve_ivp(f, (math.log(1e-4), math.log(r1)), [0., lr0], method="LSODA", rtol=1e-8, atol=1e-12); return s.y[0, -1], s
def mrange(sig): v = np.array([bound(sig, q, MUT)[0] for q in np.linspace(-14, 16, 31)]); return v
RES["B"] = {}; ok = []
for sig in (.55, .65, .75, .79, .85, .95, 1.2):
    v = mrange(sig); t = brentq(lambda z: float(F1.subs({s2: sig ** 2}).subs(w, z) - F1.subs({s2: sig ** 2}).subs(w, 1)), max(3 * sig ** 2 * 1.0000001, 1.0000001) if sig > .578 else 1, 4.5 * sig ** 2 * 1.5) if sig > .578 else 1.0
    P(f"  s / v_law = {sig}: cold mass an equilibrium can hold, full {'NEWTON' if MUT else 'law'}, over all central densities: {v.min():.3g} to {v.max():.3g} Mb; weak-limit formula {t * t - 1:.2f}"); RES["B"][sig] = [float(v.min()), float(v.max()), t * t - 1]
grow = [bound(.8, 0, MUT, r1)[0] for r1 in (1e4, 1e6)]; P(f"  finite mass check, s = 0.8: inside 1e4 and 1e6 r_M {grow[0]:.4g}, {grow[1]:.4g}")
if grow[1] > 2 * grow[0]: BAD.append("B no finite critical mass: critical speed lost")
fs = [brentq(lambda q: pick([bound(q, z, MUT, 1e5)[0] for z in np.linspace(-14, 16, 31)]) - SH, .5, 1.6, xtol=2e-3) for pick in (max, min)] if not MUT else [np.nan] * 2
P(f"  full law, share 5.41: some equilibrium holds it for v_law / s between {1 / max(fs):.3f} and {1 / min(fs):.3f} (weak limit {c:.3f}); slower: the cold part disperses, faster: no equilibrium, it falls in"); RES["B crit"] = [float(1 / max(fs)), float(1 / min(fs)), c]
Om, h = .315, .674; kJ = lambda s, z: math.sqrt(1.5 * Om * (1 + z)) * 100 / s                                     # h/Mpc comoving, s in km/s
for ft, (v1, v2) in {"canonical": (253, 405), "alt": (266, 425)}.items():
    a, b = v1 / c, v2 / c; smax3 = math.sqrt(1.5 * Om * 4) * 100 * h / 10; smax25 = math.sqrt(1.5 * Om * 3.5) * 100 * h / 10
    P(f"  [{ft}] switch at {v1} to {v2} km/s asks for s = {a:.0f} to {b:.0f} km/s; smoothing wavenumber at z = 0: {kJ(a, 0) * h:.2f} to {kJ(b, 0) * h:.2f}, z = 3: {kJ(a, 3) * h:.2f} to {kJ(b, 3) * h:.2f} per comoving Mpc (line 10)")
    P(f"      forest line at z = 3 needs s < {smax3:.1f} km/s, at z = 2.5 {smax25:.1f}; discs of 150 to 200 km/s kept empty at z = 2.5 need s > {150 / c:.0f} to {200 / c:.0f}: gap x {150 / c / smax25:.0f} to {200 / c / smax25:.0f} at the same date, so no history of s helps"); RES["B " + ft] = dict(s=[a, b], k3=[kJ(a, 3) * h, kJ(b, 3) * h], gap=[150 / c / smax25, 200 / c / smax25])
    wordB = "FAILS (growth)" if kJ(a, 3) * h < 10 else "survives growth"; RES["word B " + ft] = wordB; P(f"      word: {wordB}")
# 4/3: Chandrasekhar case
P("  diffusion exponent 4/3 (Newton's critical case): Jeans mass of a uniform medium against the critical mass")
Gs, K, rh = sp.symbols("G K rho", positive=True); xi2 = 2.01823595; Mc = 4 * sp.pi * (K / sp.pi / Gs) ** sp.Rational(3, 2) * xi2; cs2 = sp.Rational(4, 3) * K * rh ** sp.Rational(1, 3); kj = sp.sqrt(4 * sp.pi * Gs * rh / cs2); MJ = sp.simplify(sp.Rational(4, 3) * sp.pi * rh * (sp.pi / kj) ** 3); rat = sp.simplify(MJ / Mc); P(f"  M_J / M_c = {float(rat):.3f}, d/drho = {sp.simplify(sp.diff(MJ, rh))}: the same mass at every density and date")
k10 = 4 / 3 * math.pi * Om * 2.775e11 * h * h * (math.pi / 10) ** 3
for ft, (v1, v2) in {"canonical": (253, 405), "alt": (266, 425)}.items():
    M = [SH * (v * 1e3) ** 4 / G / A0[ft] / MS for v in (v1, v2)]; P(f"  [{ft}] critical cold mass {M[0]:.2g} to {M[1]:.2g} Msun; the forest's mass at wavenumber 10: {k10:.2g}; too large by {float(rat) * M[0] / k10:.0f} to {float(rat) * M[1] / k10:.0f}"); RES["B43 " + ft] = [float(rat) * q / k10 for q in M]
def ball(Mt, Mcr, a0):                                                # radius of a 4/3 ball in the weak limit from the virial theorem, int P dV = GM^2 (Mcr/M)^(2/3)/R x 1/2 x 1/3 x 3/ (n=3: W = 3/2 GM^2/R)
    return .5 * G * Mt ** 2 * (Mcr / Mt) ** (2 / 3) * 3 / ((2 / 3) * math.sqrt(G * a0) * Mt ** 1.5)
for Mb in (1e10, 1e11): Mt = SH * Mb * MS; Mcr = SH * (300e3) ** 4 / G / A0["canonical"]; P(f"  below the critical mass the law still holds a 4/3 ball: Mb {Mb:.0e}: about {ball(Mt, Mcr, A0['canonical']) / KPC:.0f} kpc in radius, with the whole share, so it is not kept out")

# ------------------------------------------------ C. tuning to threshold
P("\nC. SELF-TUNING: m g + g^2/a0 = g_N, tuner dm/dt = e (g - g*) (homeostatic rule; units a0 = 1)")
for gN in (1e-3, 1e-2, 1e-1):
    s = solve_ivp(lambda t, y: [.01 * ((-y[0] + math.sqrt(y[0] ** 2 + 4 * gN)) / 2 - .03)], (0, 5e4), [0.], method="LSODA", rtol=1e-9); m_ = s.y[0, -1]; g_ = (-m_ + math.sqrt(m_ ** 2 + 4 * gN)) / 2; P(f"  g_N = {gN}: settles at g = {g_:.4f}, m = {m_:+.3f} (law without tuner g = {math.sqrt(gN):.4f})"); RES[f"C {gN}"] = [g_, m_]
P("  the tuner fixes the RESPONSE at g*, for every drive: a galaxy long under one drive loses the law. It works only if it reads an average the galaxy does not touch; then m = <g_N>/g* - g*/a0, which is zero for one g* only")

# ------------------------------------------------ G. Goldstone response
P("\nG. GOLDSTONE RESPONSE (ordered medium, three dimensions, nothing tuned)")
k, y, L = sp.symbols("k y Lambda", positive=True); I = sp.integrate(k ** 2 * (1 / k ** 2 - 1 / (k ** 2 + y ** 2)), (k, 0, L)); P(f"  extra order M(h) - M0 ~ int d3k [1/k^2 - 1/(k^2 + h)] ~ {sp.simplify(I)} with y = sqrt h: exponent (n - 2)/2 = 1/2 in 3D, cap at strong field {sp.limit(I, y, sp.oo)}")
f = lambda x: 2 / math.pi * math.sqrt(x) * math.atan(math.pi / 2 / math.sqrt(x)); xs = np.logspace(-4, 4, 400); p = np.array([f(x) for x in xs]); pl = law(xs, 1.) - xs; d = np.log10((xs + p) / (xs + pl)); P(f"  both ends matched to the law (cap a0, weak limit sqrt(a0 g_N)): largest difference in g {abs(d).max():.4f} dex (CAP1's line for an exact curve is tighter: a near miss, not the curve)"); RES["G shape dex"] = float(abs(d).max())
Q = [(q["gb"], q["gb"] * q["D"]) for q in SP.values()]
def chi(M0, B, C, a0): return sum(np.mean((np.log10(go / (gb + a0 * (M0 + B * np.sqrt(gb / a0) * np.arctan(C / np.sqrt(gb / a0))))) / .13) ** 2) for gb, go in Q)
for ft, a0 in A0.items():
    fit = {}
    for M0 in (0, .02, .05, .1, .15, .2, .3, .5, 1.): r = minimize(lambda q: chi(M0, abs(q[0]), abs(q[1]), a0), [.6, 1.5], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3)); fit[M0] = r.fun
    b = min(fit.values()); al = max(q for q in fit if fit[q] < b + 9); P(f"  [{ft}] SPARC, one weight per galaxy (0.13 dex): " + ", ".join(f"M0 {q}: {v:.1f}" for q, v in fit.items()) + f"; law itself {sum(np.mean((np.log10(go / law(gb, a0)) / .13) ** 2) for gb, go in Q):.1f}; largest M0 within 9 of the best: {al} a0; the spin-wave regime needs M0 of order a0 or more"); RES["G M0 " + ft] = al; RES["word G " + ft] = "FAILS" if al < .3 else "survives"; P(f"      word: {RES['word G ' + ft]}")
P("\nMUTATE bites: " + "; ".join(BAD) if BAD else "\nno control broken"); P("Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
t = "_MUTATE" if MUT else ""; open(os.path.join(HERE, f"syn8{t}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, f"syn8{t}.json"), "w"), indent=1, default=float); sys.exit(1 if BAD else 0)
