#!/usr/bin/env python3
"""EJB1 (FROZEN_CRITERIA.md): can the Milky Way pay, in energy, to put the matter of its patch that is missing inside R_vir outside it?
Missing matter M_out(X) = X D / 5.41 - C, C = SMZ1's census (119.3e9 Msun at y = 0.97). Cost of lifting at rest from r1 to r2 through a flat v_c:
e = v_c^2 ln(r2/r1). Energy: core-collapse supernovae of all stars ever formed, and the black hole at radiative efficiency 0.1. Word by the coupling needed.
SI throughout. Sources in SRC and RESULT.md.
python3 -I -B ejb1.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, re, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))

MSUN, KPC, C_LIGHT, KB, MP, G_SI, ERG = 1.98847e30, 3.0857e19, 2.99792458e8, 1.380649e-23, 1.67262e-27, 6.674e-11, 1e-7
NAT, D = 5.41, 66e9
need = lambda X: X / NAT * D
C_MAIN, C_LOW = 119.3e9, 96.3e9                  # SMZ1 (smz1.out): main census at y = 0.97; with the lowest corona (N16A)
R_VIR, R1 = 236.0, 10.0                          # kpc; R_vir as in PAM1 addendum 1 and VIR1
S_FORMED = 54e9 / (1 - 0.4)                      # Msun of stars ever formed, R = 0.4 (MTL1)
exec(open(os.path.join(HERE, "ejb1_sources.py")).read())   # N_SN (per Msun formed: main, low, high), E_SN, M_BH, EPS_R, THRESH, SHOWN_* (data only)

def cost(Mout, vc=200e3, r2=2 * R_VIR, r1=R1):            # J, lifted at rest through a flat speed
    return Mout * MSUN * vc ** 2 * math.log(r2 / r1)
def cost_heat(Mout, vc=200e3, mu=0.59):                    # J, heated to T_vir before falling in
    T = mu * MP * vc ** 2 / (2 * KB); return Mout * MSUN * 1.5 * KB * T / (mu * MP), T
def e_sn(nsn=None, esn=None): return S_FORMED * (nsn or N_SN[0]) * (esn or E_SN[0]) * ERG
def e_bh(): return EPS_R * M_BH[0] * MSUN * C_LIGHT ** 2
def word(Mout, thr=None, **kw):
    thr = thr or THRESH; c = cost(Mout, **{k: v for k, v in kw.items() if k in ("vc", "r2", "r1")})
    es = e_sn(kw.get("nsn"), kw.get("esn")); f1, f2 = c / es, c / (es + e_bh())
    w = "THE GALAXY PAYS" if f1 <= thr else ("IT PAYS WITH THE BLACK HOLE" if f2 <= thr else "IT CANNOT PAY")
    return w, f1, f2, c

P("EJB1: can the Milky Way pay to put the rest of its patch outside R_vir?")
P("  stars ever formed %.1fe9 Msun; supernovae %.2e (%.4f per Msun), energy %.2e J (%.2e erg)" % (S_FORMED / 1e9, S_FORMED * N_SN[0], N_SN[0], e_sn(), e_sn() / ERG))
P("  black hole %.2e Msun, at efficiency %.2f: %.2e J (%.2e erg)" % (M_BH[0], EPS_R, e_bh(), e_bh() / ERG))

P("\nchecks")
check("K1: lifting 1 kg from 10 to 472 kpc at 200 km/s = %.4e J (by hand 4e10 x 3.8544 = 1.5418e11; the page wrote 1.543e11, a slip in the last digit)" % (cost(1 / MSUN)), abs(cost(1 / MSUN) - 1.5418e11) < 0.0005e11)
M0 = need(11.9) - C_MAIN
check("K2: M_out(11.9) = %.1fe9 (25.9e9), need(23.2) = %.1fe9 (283.0e9)" % (M0 / 1e9, need(23.2) / 1e9), abs(M0 - 25.9e9) < 0.1e9 and abs(need(23.2) - 283.0e9) < 0.1e9)
ids = sorted(set(re.findall(r"arXiv:(\d{4}\.\d{4,5})", open(os.path.join(HERE, "ejb1_sources.py")).read())))
res = open(os.path.join(HERE, "RESULT.md")).read() if os.path.exists(os.path.join(HERE, "RESULT.md")) else ""
miss = [i for i in ids if i not in res]
check("K3: every arXiv source (%d) is named in RESULT.md%s" % (len(ids), (" (missing: " + ", ".join(miss) + ")") if miss else ""), not miss and len(ids) >= 2)
ws, f1s, _, _ = word(M0, vc=600e3)
check("S1: v_c = 600 km/s does not pay with supernovae alone (f %.2f)" % f1s, ws != "THE GALAXY PAYS")
check("S2: ten times the missing matter costs ten times as much (%.3f)" % (cost(10 * M0) / cost(M0)), abs(cost(10 * M0) / cost(M0) - 10) < 1e-9)

P("\nthe vote (alt, X = 11.9, blown out)")
W, f1, f2, c = word(M0)
P("  missing %.1fe9 Msun; cost %.2e J; supernovae alone need f = %.3f; with the black hole %.3f; threshold %.2f: %s" % (M0 / 1e9, c, f1, f2, THRESH, W))
P("\nrows that can add FRAGILE")
fr = []
for lab, Mout, kw in (("1 v_c = 230 km/s", M0, {"vc": 230e3}), ("2 r2 = 3 R_vir", M0, {"r2": 3 * R_VIR}),
                      ("3 supernovae at the low end, 0.5e51 erg", M0, {"nsn": N_SN[1], "esn": 0.5e51}),
                      ("4 lowest corona (C = 96.3e9)", need(11.9) - C_LOW, {}), ("5 threshold 0.1", M0, {"thr": 0.1}),
                      ("6 X = 23.2 (top of VIR1's window)", need(23.2) - C_MAIN, {})):
    w, a, b, cc = word(Mout, **kw); P("  %-42s missing %6.1fe9  f SN %.3f  f SN+BH %.3f  %s" % (lab, Mout / 1e9, a, b, w)); fr += [lab] * (w != W)

P("\nshown, no vote")
for X, lab in ((16.0, "canonical"), (17.6, "middle of the window"), (23.2, "top of VIR1's window"), (26.4, "PAM1's main row")):
    Mo = need(X) - C_MAIN; w, a, b, cc = word(Mo); ch, T = cost_heat(Mo)
    P("  X %4.1f (%-20s) missing %6.1fe9  blown out: f SN %.3f, SN+BH %.3f, %s;  kept out (T_vir %.2e K): f SN %.3f"
      % (X, lab, Mo / 1e9, a, b, w, T, ch / e_sn()))
ch, T = cost_heat(M0); P("  X 11.9 kept out: f SN %.3f" % (ch / e_sn()))
for X in (11.9, 16.0, 17.6, 23.2, 26.4):
    P("  retained share C / P at X %4.1f: %.2f" % (X, C_MAIN / need(X)))
for lab, lo, hi, src in SHOWN_RETAINED: P("  simulations keep inside R_200 at 1e12 Msun: %-10s %.2f to %.2f of the cosmic share   (%s)" % (lab, lo, hi, src))
for lab, v, src in SHOWN_WIND: P("  wind coupling: %-50s %s   (%s)" % (lab, v, src))
for lab, v, src in SHOWN_VC: P("  measured v_c: %-30s %s   (%s)" % (lab, v, src))
A0 = 1.1312e-10; Mb = C_MAIN * MSUN
P("  the law's flat speed far out for the ordinary matter seen, (G M a0)^(1/4) with a0 alt: %.0f km/s" % ((G_SI * Mb * A0) ** 0.25 / 1e3))

ok = all(OK)
P("\nWORD: %s" % ((W + ((", FRAGILE (" + "; ".join(fr) + ")") if fr else "")) if ok else "NOT EVALUABLE"))
P("checks: %d of %d pass" % (sum(OK), len(OK)))
P("EJB1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "ejb1.out"), "w").write("\n".join(LOG) + "\n")
