# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 step 5: the alternative reading. Lambda_s free, fixed by K_min and a PA2 mass (diagnostic 2.02 / 2.69 eV; G3
window centre); the factor Lambda_s / rho^(1/4) and the alpha a0 then needs. Two routes: direct from K_nat, and by
scaling step 2 (Lambda ~ m^-3 at fixed K). --mutate: Lambda ~ m^-2 in the direct route; exit 1.
kappa = 1/2 and 5.41 FITTED. POST HOC. Adopts nothing."""
import sys, math
from pa4_common import *

MUT = "--mutate" in sys.argv
OUT = []; FAIL = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok: FAIL.append(name)
S1 = json.load(open(os.path.join(HERE, "pa4_step1.json")))["results"]
S2 = json.load(open(os.path.join(HERE, "pa4_step2.json")))["results"]
P(BANNER); P("PA4 step 5: Lambda_s left free" + (" (MUTATE)" if MUT else ""))
res = {}
for f in FEET:
    Kn = S2[f]["K_nat_eV_m8"]; Lid = S1[f]["Lambda_s_eV"]; mid = S2[f]["m_eV"]; a0n = S1[f]["a0_SI"] / C * HBAR / EV
    w = PA2_WIN[f]; r = {}
    for lab, m in (("PA2 diagnostic", w["diag"]), ("PA2 G3 window centre", 0.5 * sum(w["G3"]))):
        L1 = 1 / math.sqrt(12 * Kn * m ** (4 if MUT else 6)); L2 = Lid * (mid / m) ** 3
        check(f"[{f}] {lab}: two routes {L1:.6e} vs {L2:.6e} eV", abs(L1 / L2 - 1) < 1e-9)
        al = (a0n * MPL_RED_EV / L1 ** 2) ** (1 / 3)
        r[lab] = dict(m_eV=m, Lambda_s_eV=L1, factor=L1 / Lid, alpha=al)
        P(f"[{f}] {lab} m = {m:.3f} eV: Lambda_s = {L1*1e6:.4g} micro-eV = {L1/Lid:.3g} x rho^(1/4) ({Lid*1e3:.4f} meV); "
          f"rho^(1/4) / Lambda_s = {Lid/L1:.4g}; alpha then {al:.4g}")
    res[f] = r
if MUT: P(f"MUTATE: {len(FAIL)} checks failed -> {'BITES, exit 1' if FAIL else 'DOES NOT BITE'}")
dump("pa4_step5_MUTATE.json" if MUT else "pa4_step5.json", dict(results=res, fails=FAIL))
open(os.path.join(HERE, "pa4_step5_MUTATE.out" if MUT else "pa4_step5.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)
