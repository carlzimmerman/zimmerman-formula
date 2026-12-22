#!/usr/bin/env python3
"""OVL1 light, part 3 (FROZEN_CRITERIA_LIGHT.md section 4, run 5): can a shorter range save the first equation? For xi x 1, 10, 30, 100, 1000 (n 8), everything but the shear.
    nice -n 5 python3 -W ignore -B ovl1_range.py -> ovl1_range.out, .json        The shear side: ovl1_light.py, runs x10, x30, x100, x1000.
T5 as frozen (1e11 Msun, z 0.2, out to 0.5 Mpc). Added, because the counted halo of 1e11 Msun is locked out to 0.4 Mpc and T5 hardly feels the range: the same round 1e10 Msun, and Li et al.'s isolated lenses (line 30.58) with the range in, in the six set-ups of ovl1_lens.py.
The range enters as the ratio total pull with range term / without, from ovl1_round.py's solver (class Round, executed unchanged but for a finer grid of start values), halo cut at R200, z 0.19. Sensitivity only: no xi picked here is a result. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; sys.argv = [sys.argv[0]]
import numpy as np
src = open(os.path.join(HERE, "ovl1_round.py")).read(); R_ = {"__file__": os.path.join(HERE, "ovl1_round.py"), "__name__": "round_lib"}; assert src.count("np.geomspace(1e-11, 1e-3, 240)") == 1; src = src.replace("np.geomspace(1e-11, 1e-3, 240)", "np.geomspace(1e-16, 1e-3, 400)"); exec(compile(src[:src.index('P(f"OVL1 part B, round systems')], "ovl1_round.py", "exec"), R_); Round, M200, GM = R_["Round"], R_["M200"], R_["GM"]
lsrc = open(os.path.join(HERE, "ovl1_lens.py")).read(); L_ = {"__file__": os.path.join(HERE, "ovl1_lens.py"), "__name__": "lens_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(lsrc[:lsrc.index('P(f"OVL1 lenses')], "ovl1_lens.py", "exec"), L_)
L = L_["L"]; OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
GRID = np.arange(8.0, 12.51, 0.25)
def table(f, xi):
    """share of the extra pull that the range term leaves, on (lg Mb, ln r in Mpc), one solve per mass"""
    lr = np.linspace(math.log(2e-3), math.log(20.0), 300); T = []
    for lg in GRID:
        s = Round(f, 8, 0.19, 10 ** lg, 2e-3, M200(10 ** lg), xi=xi).solve(); b = np.array([GM * s.Mb(r) for r in s.r]) / s.r ** 2; N = b + np.array([GM * s.Mc(r) for r in s.r]) / s.r ** 2; rule = np.maximum(0.5 * b + np.sqrt(0.25 * b * b + s.a0 * b), N); ok = rule > 1.0001 * N
        w = np.clip((s.tot[ok] - N[ok]) / (rule[ok] - N[ok]), 0, 1); T.append(np.interp(lr, np.log(s.r[ok]), w))                                     # where the pulls are locked there is no extra pull to keep: the value of the nearest open radius is carried, and multiplies zero
    return lr, np.array(T)
def share(tb, Mb, r):
    """r in kpc, as the lens library has it"""
    lr, T = tb; x = np.clip((math.log10(Mb) - GRID[0]) / 0.25, 0, len(GRID) - 1.001); i = int(x); q = np.log(np.maximum(np.asarray(r, float) / 1e3, 2e-3)); return (1 - x + i) * np.interp(q, lr, T[i]) + (x - i) * np.interp(q, lr, T[i + 1])
fun0 = L_["fun"]
P("OVL1, can a shorter range save the first equation? The lens side. Sensitivity only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n")
SET = (("cut at R200, nothing round it", "cut", None, False, 0.), ("carried on to 4 R200", "long", None, False, 0.), ("soft edge, nothing round it", "soft", None, False, 0.), ("soft edge + surroundings", "soft", "mock", False, 0.), ("the same + scatter", "soft", "mock", True, 0.), ("the same, 0.1 dex lighter", "soft", "mock", True, -.1))
for f in L.FEET:
    for m in (1.0, 10.0, 30.0, 100.0, 1000.0):
        xi = m * {"canonical": 1.29e4, "alt": 1.17e4}[f]; tb = table(f, xi); t11, t10 = (Round(f, 8, 0.2, M, 2e-3, M200(M), xi=xi).solve() for M in (1e11, 1e10)); a11, a10 = [t11.at(q) for q in (0.1, 0.2, 0.3, 0.5)], [t10.at(q) for q in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0)]
        def fun(arm, ff, edge, scat, z=None):
            F0 = fun0("max", ff, edge, scat); Fb = fun0("bc", ff, edge, scat)
            def F(Mb, r):
                a, b = F0(Mb, r), Fb(Mb, r); return b + np.maximum(a - b, 0) * share(tb, Mb, r)                                                   # the extra pull keeps its share
            return F
        chi = []
        for _, e, env, sc, d in SET: q1, q2 = L.L.parts(fun("max", f, e, sc), dlg=d); chi.append(L.L.chi2(q1 + q2 + (L.SLI[env] if env else 0.)))
        def law_only(z): w = Round(f, 8, z, 1e10, 2e-3, xi=xi).solve(); return w.at(0.01, "extra")
        t8 = law_only(2.5); cr = max(Round(f, 8, z, M, a, q, xi=xi).solve().crit() for M, a, z in ((1e11, 2e-3, 0.0), (1e11, 2e-3, 2.5), (1e14, 0.1, 1.0), (1e14, 0.1, 2.5)) for q in (0.0, M200(M) if M < 1e13 else 6.41 * M))
        RES[f"{f}|{m:g}"] = dict(T5=a11, small=a10, li=chi, T8=t8, T9=cr)
        P(f"[{f}] xi x {m:g}: T5 round 1e11 Msun at 0.1 / 0.2 / 0.3 / 0.5 Mpc: " + " / ".join(f"{q:.3f}" for q in a11) + f" ({'met' if min(a11) >= 0.9 else 'missed'}); round 1e10 Msun at 0.05 / 0.1 / 0.2 / 0.3 / 0.5 / 1 Mpc: " + " / ".join(f"{q:.3f}" for q in a10) + f"; T8 {t8:.3f} (line 0.9: {'met' if t8 >= 0.9 else 'missed'}), T9 {cr:.4f} (limit 0.667: {'met' if cr < 2 / 3 else 'missed'}); isolated lenses (line 30.58), six set-ups: " + ", ".join(f"{q:.1f}" for q in chi) + f": {sum(q <= 30.58 for q in chi)} of 6 pass")
LJ = json.load(open(os.path.join(HERE, "ovl1_lens.json"))); NM = [k.split("|")[0] for k in LJ if "|canonical|first" in k]; dif = max(abs(RES[f"{f}|1"]["li"][i] - LJ[f"{n}|{f}|first equation"][0]) for f in L.FEET for i, n in enumerate(NM)); ok = dif < 6
P(f"\n{'PASS' if ok else 'FAIL'} known_answer: at xi x 1 the six set-ups differ from ovl1_lens.out (no range term) by at most {dif:.1f} in chi^2")
json.dump(RES, open(os.path.join(HERE, "ovl1_range.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "ovl1_range.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
