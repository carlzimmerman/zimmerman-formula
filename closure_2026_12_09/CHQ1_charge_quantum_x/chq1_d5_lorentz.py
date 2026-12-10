"""CHQ1 departure D5: the Lorentz-scalar transfer operators for a spin-0 X carry two units of B or L
(X^dag (udd)(udd), X^dag (LH)(LH)), so mu_X doubles and c_T = 2 x 11/14 = 11/7.  Re-runs Q1's confinement alphabet with
c_T = 11/7 beside the frozen one.  Reuses chq1_q1's functions.  -> chq1_d5_lorentz.out"""
import math
import chq1_q1 as Q
from fractions import Fraction as Fr
c = 2 * Q.transfer_ratio("O_B")[0]
out = [f"c_T (two-unit operators) = {c} = {float(c):.4f}; m_X needed for R_P: {Q.R_P/float(c)*Q.MP:.3f} GeV"]
hits = 0; best = None
for N in (2, 3, 4, 5):
    for nf in range(1, 7):
        for lab, MU in Q.MU_LIST.items():
            for pres in ("S", "U"):
                if pres == "U" and lab != "GUT 2e16": continue
                aU = Q.alpha3_inv_at(MU, Q.ASMZ) if pres == "S" else Q.AU_UNIFIED
                R = Q.member_R(N, nf, MU, aU, float(c))[0]
                hits += abs(R - Q.R_P) <= Q.SIG_P
                d = abs(math.log(R / Q.R_P))
                if best is None or d < best[0]: best = (d, N, nf, lab, pres, R)
out.append(f"members 96, lands {hits}; nearest N {best[1]} n_f {best[2]} {best[3]} {best[4]}: R {best[5]:.3f} ({best[0]:.2f} in ln R)")
print("\n".join(out)); open("chq1_d5_lorentz.out", "w").write("\n".join(out) + "\n")
