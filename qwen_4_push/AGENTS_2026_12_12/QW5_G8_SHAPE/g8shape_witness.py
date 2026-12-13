"""QW5_G8_SHAPE witnesses: the decisive numbers printed independently of the main table.

W1  the in-band member (`din`, class I, c = 2): its four PQ-population fits and its sixteen EXT fits, both
    footings, with the spread (so an edge pass is reported as an edge pass);
W2  Lemma H1's binding point: S_hi vs S_lo at M = 1e11 M_sun for every shape, c = 1 and 6;
W3  the r_e lengths at the binding cells and the mass M_c above which r_M > L*.
Run:  OMP_NUM_THREADS=1 python3 -B g8shape_witness.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g8shape_common as C
M, G, MSUN, PC, AU = C.M, C.G, C.MSUN, C.PC, C.AU
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

t0 = __import__("time").time()
A = M.harness("arm")
P("QW5_G8_SHAPE witnesses")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
P("")

P("## W1  the in-band member: `din` (x^2/(1+x^2)) at c = 2, class I")
P("")
P("| footing | population fits (four PQ) | mean S4 | EXT fits (sixteen draws) | mean EXT |")
P("|---|---|---|---|---|")
for foot in C.FOOT:
    a0 = C.A0[foot]
    scr = C.member("din", 2.0, "I", foot)["scr"]
    s4 = []
    for k_, pop in enumerate(A.SAVED[foot]):
        Sp = M.pair_S(scr, pop, foot, a0)
        gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
        v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
        s4.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, 0])))
    ex = []
    for k_, pop in enumerate(A.EXT):
        Sp = M.pair_S(scr, pop, foot, a0)
        gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
        v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
        ex.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, 1])))
    P("| %s | %s | %.4f (sd %.4f) | %s | %.4f (sd %.4f) |"
      % (foot, " / ".join("%.4f" % x for x in s4), float(np.mean(s4)), float(np.std(s4, ddof=1)),
         " / ".join("%.4f" % x for x in ex[:8]) + (" ..." if len(ex) > 8 else ""),
         float(np.mean(ex)), float(np.std(ex, ddof=1))))
    P("| | | | (all sixteen: %s) | |" % " ".join("%.4f" % x for x in ex))
P("")
P("The band is 0.0200 wide (canonical); the four-population spread above is the same order, so the canonical")
P("pass (`1.1625` vs the `1.1614` floor) is an EDGE pass, exactly as SFA1 A1's window was 'AT THE EDGE'.")
P("")

P("## W2  Lemma H1's binding point: M = 1e11 M_sun, g_ext = a0, S_lo = 1 for every r > 25 pc")
P("")
P("| footing | r_M(1e11) pc | shape | c | S_hi(25 pc) | S_hi(100 pc) | S_hi(1000 pc) | violation |")
P("|---|---|---|---|---|---|---|---|")
rr = np.array([25.0, 100.0, 1000.0]) * PC
for foot in C.FOOT:
    a0 = C.A0[foot]
    rM = math.sqrt(G * 1e11 * MSUN / a0)
    for s in ("step", "gk", "din", "mu", "css01", "ss231", "ss3", "cedge", "css12"):
        for c in (1.0, 6.0):
            ell = C.ell_of(c, rM, "I")
            S = C.h_shape(s, rr / ell, None)
            P("| %s | %.1f | `%s` | %g | %.3e | %.3e | %.3e | max(1-S) %.3f |"
              % (foot, rM / PC, s, c, S[0], S[1], S[2], float(1 - S.min())))
P("")

P("## W3  the lengths at the binding cells")
P("")
for foot in C.FOOT:
    a0 = C.A0[foot]
    re_wb = math.sqrt(G * 1.5 * MSUN / 1.9e-10) / PC
    re_p4_strong = math.sqrt(G * 3e4 * MSUN / max(M.GE[foot]["P4"])) / PC
    re_p4_weak = math.sqrt(G * 3e4 * MSUN / min(M.GE[foot]["P4"])) / PC
    rM11 = math.sqrt(G * 1e11 * MSUN / a0) / PC
    Mc = C.LSTAR ** 2 * a0 / (G * MSUN)
    P("  %-9s r_e(WB, 1.5 Msun, 1.9e-10) %.6f pc = %.5f kAU | r_e(P4, 3e4) %.2f-%.2f pc | "
      "r_M(1e11) %.1f pc | M_c(r_M = L*) %.3e Msun | x_on = L*/r_M(1e11) %.4e"
      % (foot, re_wb, re_wb * PC / AU / 1e3, re_p4_strong, re_p4_weak, rM11, Mc, (C.LSTAR / PC) / rM11))
P("")
P("  the required ratio: r_e(P4, strong)/r_e(WB) = %.1f (canonical) / %.1f (alt)"
  % (math.sqrt(G * 3e4 * MSUN / max(M.GE["canonical"]["P4"])) / math.sqrt(G * 1.5 * MSUN / 1.9e-10),
     math.sqrt(G * 3e4 * MSUN / max(M.GE["alt"]["P4"])) / math.sqrt(G * 1.5 * MSUN / 1.9e-10)))
P("")
P("wall %.1f s" % (__import__("time").time() - t0))

P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "g8shape_witness.out"), "w").write("\n".join(OUT) + "\n")
