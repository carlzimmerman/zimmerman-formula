#!/usr/bin/env python3
"""OVL1, third version: the first field energy with a shorter reach (range term n 4 or 6; FROZEN_CRITERIA_LIGHT.md section 8). Everything but the shear, which is in ovl1_light.py (runs r4, r6).
    nice -n 5 python3 -W ignore -B ovl1_reach.py [short | MUTATE] -> ovl1_reach[_short | _MUTATE].out, .json
short: the two still shorter runs of section 9 (n 4, xi 4e6 and 1.2e7; ovl1_light.py runs s4, t4). They miss T5 on purpose; exit 1 is expected. A bound on the reach, no candidate.
T3 (expansion), T4 (growth), T5 (reach round 1e11 Msun), T8 (galaxy at z 2.5), T9 (stability) with the lines of FROZEN_CRITERIA.md and the lane's own solvers, executed unchanged: SYN11A's back(), ovl1_growth.py, ovl1_round.py (only its grid of start values goes further down, 1e-16 for 1e-11, because a short range leaves smaller wells).
Then, information only, with the range in: the isolated lenses in the six set-ups of ovl1_lens.py and row G11a in its own set-up. The disc test needs no new run: its kindest case already sets the neighbours' extra pull to zero (ovl1_discs.out, u = 0).
n and xi are set by hand. MUTATE: xi x 100, T5 and T8 must fail, exit 1. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; MUT = "MUTATE" in sys.argv[1:]; SHORT = "short" in sys.argv[1:]; sys.argv = [sys.argv[0]]; OUT, RES, BAD = [], {}, []
import numpy as np; from scipy.optimize import brentq
def P(s=""): print(s, flush=True); OUT.append(str(s))
def lib(fn, cut, reps=()):
    s = open(os.path.join(HERE, fn)).read()
    for a, b in reps: assert s.count(a) == 1, (fn, a); s = s.replace(a, b)
    g = {"__file__": os.path.join(HERE, fn), "__name__": "lib"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index(cut)], fn, "exec"), g)
    return g
REACH = {("canonical", 4): 1.3e6, ("canonical", 6): 1.0e6, ("alt", 4): 7e5, ("alt", 6): 6e5}; FAC = 100 if MUT else 1; A0 = {"canonical": "9.3603e-11", "alt": "1.1312e-10"}
CASES = [(f, 4, x) for f in A0 for x in (4e6, 1.2e7)] if SHORT else [(f, n, x) for (f, n), x in REACH.items()]
R_ = lib("ovl1_round.py", 'P(f"OVL1 part B, round systems', [("np.geomspace(1e-11, 1e-3, 240)", "np.geomspace(1e-16, 1e-3, 400)")]); Round, M200, GM = R_["Round"], R_["M200"], R_["GM"]
src = open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN11A_join", "syn11a_linear.py")).read(); B_ = dict(np=np, math=math, brentq=brentq, SC=1.0, MUT=False); exec(src[src.index("C, MPC = "):src.index('P(f"SYN11A linear')], B_); exec(src[src.index("def back("):src.index("def matrix(")], B_); back, H0, Om, Or = (B_[k] for k in ("back", "H0", "Om", "Or"))
def t3(xi, n):
    zz = np.concatenate([[0], np.geomspace(0.02, 1100, 60)]); return max((100 * (back(1 / (1 + z), xi, n, rad=True)["K"] / 3 / (H0 * math.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + 1 - Om - Or)) - 1) for z in zz), key=abs)
def t4(f, n, xi):
    s = open(os.path.join(HERE, "ovl1_growth.py")).read(); i, j, k = (s.index(q) for q in ('P("\\n== 1. The solver against known answers")', 'P("\\n== 2. Response tables")', 'if TAG:\n    P("\\n== 4.')); s = s[:i] + s[j:k]
    for a, b in (("NL = (2,) if TAG else (8, 10)", f"NL = ({n},)"), ('("canonical", 2): 1e3', f'("{f}", {n}): {xi}, ("canonical", 2): 1e3'), ('A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; XI', 'A0 = {"%s": %s}; XI' % (f, A0[f]))): assert s.count(a) == 1, a; s = s.replace(a, b)
    g = {"__file__": os.path.join(HERE, "ovl1_growth.py"), "__name__": "lib"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, "ovl1_growth.py", "exec"), g)
    return g["RES"]["T4"][f"{f}|{n}"]
L_ = lib("ovl1_lens.py", 'P(f"OVL1 lenses'); L, fun0 = L_["L"], L_["fun"]; GRID = np.arange(8.0, 12.51, 0.25)
def table(f, n, xi, z):
    """share of the extra pull that the range leaves, on (lg Mb, ln r); where the pulls are locked there is no extra pull and the value of the nearest open radius multiplies zero"""
    lr = np.linspace(math.log(2e-3), math.log(20.0), 300); T = []
    for lg in GRID:
        s = Round(f, n, z, 10 ** lg, 2e-3, M200(10 ** lg), xi=xi).solve(); b = np.array([GM * s.Mb(r) for r in s.r]) / s.r ** 2; N = b + np.array([GM * s.Mc(r) for r in s.r]) / s.r ** 2; rule = np.maximum(0.5 * b + np.sqrt(0.25 * b * b + s.a0 * b), N); ok = rule > 1.0001 * N; T.append(np.interp(lr, np.log(s.r[ok]), np.clip((s.tot[ok] - N[ok]) / (rule[ok] - N[ok]), 0, 1)))
    return lr, np.array(T)
def share(tb, Mb, r):
    lr, T = tb; x = np.clip((math.log10(Mb) - GRID[0]) / 0.25, 0, len(GRID) - 1.001); i = int(x); q = np.log(np.maximum(np.asarray(r, float) / 1e3, 2e-3)); return (1 - x + i) * np.interp(q, lr, T[i]) + (x - i) * np.interp(q, lr, T[i + 1])
SET = (("cut", None, False, 0.), ("long", None, False, 0.), ("soft", None, False, 0.), ("soft", "mock", False, 0.), ("soft", "mock", True, 0.), ("soft", "mock", True, -.1))
def lenses(f, n, xi):
    def arm(tb):
        def fun(a, ff, edge, scat, z=None):
            if a == "bc": return fun0("bc", ff, edge, scat)
            F0, Fb = fun0("max", ff, edge, scat), fun0("bc", ff, edge, scat)
            def F(Mb, r): p, q = F0(Mb, r), Fb(Mb, r); return q + np.maximum(p - q, 0) * share(tb, Mb, r)
            return F
        return fun
    fn = arm(table(f, n, xi, 0.19)); li = []
    for e, env, sc, d in SET: q1, q2 = L.L.parts(fn("max", f, e, sc), dlg=d); li.append(float(L.L.chi2(q1 + q2 + (L.SLI[env] if env else 0.))))
    L_["fun"] = arm(table(f, n, xi, 0.3)); k = [float(L_["rows"]("max", f, e, env, sc, d)[3]) for e, env, sc, d in (SET[0], SET[4], SET[5])]; L_["fun"] = fun0; return li, k
P(f"OVL1 third version, shorter reach{' MUTATE (xi x 100)' if MUT else ', still shorter (section 9; T5 missed on purpose)' if SHORT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED; n and xi by hand\nLines: T3 0.5 per cent; T4 total matter 2 per cent (k 0.05, 0.2), gas 5 per cent (k 3, z 3); T5 0.90 to 1.10 out to 0.5 Mpc; T8 0.90; T9 0.667; isolated lenses 30.58; KRR 73.68\n")
def ends(w):
    """radius in kpc where the total pull has fallen to 0.90 of the rule"""
    q = np.geomspace(0.03, 3.0, 400); v = np.array([w.at(x) for x in q]); i = int(np.argmax(v < 0.9)); return 1e3 * float(np.interp(0.9, v[i - 1:i + 1][::-1], q[i - 1:i + 1][::-1])) if v.min() < 0.9 and i else float("nan")
for f, n, xi in CASES:
    xi = xi * FAC; w = Round(f, n, 0.2, 1e11, 2e-3, M200(1e11), xi=xi).solve(); a = [w.at(q) for q in (0.03, 0.1, 0.2, 0.3, 0.5)]; e11 = ends(w); w = Round(f, n, 0.2, 1e10, 2e-3, M200(1e10), xi=xi).solve(); a10 = [w.at(q) for q in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0)]; e10 = ends(w); t8 = Round(f, n, 2.5, 1e10, 2e-3, xi=xi).solve().at(0.01, "extra"); d3 = t3(xi, n)
    t9 = max(Round(f, n, z, M, c, q, xi=xi).solve().crit() for M, c, z in ((1e11, 2e-3, 0.0), (1e11, 2e-3, 2.5), (1e14, 0.1, 1.0), (1e14, 0.1, 2.5)) for q in (0.0, M200(M) if M < 1e13 else 6.41 * M)); g = t4(f, n, xi)
    ok = dict(T3=abs(d3) < 0.5, T4=bool(g["ok"]), T5=min(a) >= 0.9 and max(a) <= 1.1, T8=t8 >= 0.9, T9=t9 < 2 / 3); miss = [k for k, v in ok.items() if not v]; tb = g["table"]; reach = 1 / math.sqrt(xi / 2 * 1.0) / R_["G_"]["K0"] / math.sqrt(1.0)
    P(f"[{f}] n {n}, xi {xi:.2g} (the range term's own length today {reach:.2f} Mpc): T3 {d3:+.1e} per cent; T4 total {g['total']:.3f}, gas {g['gas']:+.3f} per cent; T5 at 0.03 / 0.1 / 0.2 / 0.3 / 0.5 Mpc " + " / ".join(f"{q:.3f}" for q in a) + f"; T8 {t8:.3f}; T9 {t9:.3f} -> " + ("all five met" if not miss else "missed: " + ", ".join(miss)))
    P(f"      ordinary matter alone, today, over standard: " + ", ".join(f"k {k} {tb[f'{k}|0'][1]:+.1f}" for k in (0.05, 0.2, 1.0, 3.0)) + " per cent; round 1e10 Msun, total pull over the rule at 0.05 / 0.1 / 0.2 / 0.3 / 0.5 / 1 Mpc: " + " / ".join(f"{q:.2f}" for q in a10) + f"; the total pull falls to 0.90 of the rule at {e10:.0f} kpc round 1e10 and {e11:.0f} kpc round 1e11 Msun"); BAD += miss; KEY = f"{f}|{n}" + (f"|{xi:.2g}" if SHORT else ""); RES[KEY] = dict(end10=e10, end11=e11, xi=xi, T3=d3, T4=g, T5=a, T8=t8, T9=t9, small=a10, missed=miss)
    if not MUT: li, kr = lenses(f, n, xi); RES[KEY].update(isolated=li, KRR=kr); P(f"      with the range in, information only: isolated lenses in six set-ups " + ", ".join(f"{q:.1f}" for q in li) + f" ({sum(q <= 30.58 for q in li)} of 6 pass); row G11a in its own set-up {kr[0]:.0f}, most realistic set-up {kr[1]:.0f}, the same with lenses 0.1 dex lighter {kr[2]:.0f}")
P(f"\nlines missed: {BAD}"); s = "_MUTATE" if MUT else "_short" if SHORT else ""; json.dump(RES, open(os.path.join(HERE, f"ovl1_reach{s}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_reach{s}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
