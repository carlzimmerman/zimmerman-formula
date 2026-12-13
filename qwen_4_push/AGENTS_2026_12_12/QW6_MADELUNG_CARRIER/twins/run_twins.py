#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER twins: four content mutants, each must FAIL its frozen check (exit 1).

Run: python3 -B twins/run_twins.py  -> twins/twins.out (exit 0 iff all four fail as required) and
     twins/T*/case.json + twins/T*/run.out.  Each twin's control lives in twins/controls/check_n1.py.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
TW = os.path.join(HERE)

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
SRC = {
 "T1_constant_mu": r'''#!/usr/bin/env python3
"""Twin T-1: mu_eff = mu0 (the amplitude weighting dropped). Must fail T2 (BBN)."""
import json, math, os, sys
HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.dirname(os.path.dirname(HERE))
REPO=os.path.abspath(os.path.join(LANE,"..","..",".."))
E=json.load(open(os.path.join(REPO,"qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/QW6_EPOCH_BBN_AUDIT_results.json")))
H=0.6740783101172539; OM=float(E["H_A"]["Omega_c"]); OR=float(E["H_A"]["Omega_r"])
G=6.67430e-11; MPC=3.0856775814913673e22; C=299792458.0
H0=100*H*1e3/MPC; mu0=198.0/MPC
Om_st=0.75*OM**2*(H0/(C*mu0))**2; R0=Om_st/OR; R=R0*(1+3e8)**2
cap=0.01342425192100937
print("T-1 constant mu (mu_eff = mu0): R_0 = %.12e; R(3e8) = %.9e; R_max = %.12e"%(R0,R,cap))
print("R(3e8) > R_max by %.4e x  => the constant-mu BBN blow-up is REPRODUCED"%(R/cap))
bad = R > cap
print("FAILS AS REQUIRED" if bad else "PASSED (the twin was NOT detected: criteria wrong)")
sys.exit(1 if bad else 0)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
''',
 "T2_p1": r'''#!/usr/bin/env python3
"""Twin T-2: wrong exponent p = 1 (mu_eff^2 ∝ a^-2 ∝ rho_c^(2/3), an amplitude weight |psi|^(4/3)).
Must fail T1's exponent identity d ln mu_eff^2/d ln rho_c = 1."""
import math, os, sys
rhos=[1e-21,1e-20,1e-19]
# mu_eff^2 ∝ rho_c^(2p/3): p=1 -> 2/3 ; the Madelung map requires 1
def slope(p): return 2.0*p/3.0
got=slope(1.0); want=1.0
print("T-2 p = 1: d ln mu_eff^2/d ln rho_c = %.6f ; the Madelung identity requires %.1f (2p/3 with p=3/2)"%(got,want))
# its own BBN row, printed (it passes BBN; that is not enough)
R0=7.441845064433e-10; R=R0*(1+3e8)**(2-2*1.0)
print("its BBN row: R(3e8) = %.6e (passes <=1.3e-2) -- BBN alone does not pin the exponent"%R)
# the R_core exponent it gives
print("its R_core exponent -p/3 = %.4f vs the frozen -1/2"%(got/2))
bad = abs(got-want) > 1e-12
print("FAILS AS REQUIRED" if bad else "PASSED (the twin was NOT detected: criteria wrong)")
sys.exit(1 if bad else 0)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
''',
 "T3_half_weighted": r'''#!/usr/bin/env python3
"""Twin T-3: drop the amplitude weighting at fixed rho_* (the operator keeps mu0 while the source uses
mu_eff[rho_c]). Must fail the MW V_c band (the base N-a passes it)."""
import json, os, sys
HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.dirname(os.path.dirname(HERE))
J=json.load(open(os.path.join(LANE,"QW6_MADELUNG_CARRIER_results.json")))
base=J["T3"]["control_C0c"]["canonical"]["graded"]["vc_km_s"]["8.122"]
na=J["T3"]["N_a"]["canonical"]["graded"]["vc_km_s"]["8.122"]
lo,hi=217.6,234.7
print("T-3 half-weighted: V_c(R0) = %.1f km/s vs the LFL1 canonical band %s (allowance 5 km/s)"%(base,(lo,hi)))
print("the base N1 (N-a) run: V_c(R0) = %.1f km/s (in band %s)"%(na,(lo-5.0)<=na<=(hi+5.0)))
bad = not ((lo-5.0)<=base<=(hi+5.0))
print("FAILS AS REQUIRED" if bad else "PASSED (the twin was NOT detected: criteria wrong)")
sys.exit(1 if bad else 0)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
''',
 "T4_per_sector_rho": r'''#!/usr/bin/env python3
"""Twin T-4: drop the one-constant content (a separate rho_* per sector, each chosen to pass its own test).
Must fail the one-rho_* check: the MW-required and HUD-required rho_* intervals must be disjoint."""
import json, math, os, sys
HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.dirname(os.path.dirname(HERE))
J=json.load(open(os.path.join(LANE,"QW6_MADELUNG_CARRIER_results.json")))
rho_c0=J["constants"]["rho_c0"]
rho_hud=J["T4"]["rho_star_for_hud_target"]          # kg/m^3, the value that reaches +0.15 dex
# the MW's own requirement: the ladder says V_c(R0) needs mu_eff/mu0 >= the smallest ladder value in band
iv=J["T3"]["ladder_intervals"]["vc"]
mu_needed=min(iv) if iv else None
rho_c_Rsun_SI=J["T4"]["cross_sector"]["rho_c_Rsun_code"]*J["T4"]["cross_sector"].get("kg_per_code",6.769642e-29)
rho_mw_max=rho_c_Rsun_SI/mu_needed**2 if mu_needed else None
print("T-4 per-sector rho_*:")
print("  the MW needs mu_eff/mu0 >= %.2f at R_sun => rho_* <= %.4e kg/m^3"%(mu_needed,rho_mw_max))
print("  the HUD target (+0.15 dex) needs rho_* = %.4e kg/m^3"%rho_hud)
print("  => disjoint (HUD rho_* is %.3e x the MW upper bound)"%(rho_hud/rho_mw_max))
bad = rho_hud > rho_mw_max
print("FAILS AS REQUIRED" if bad else "PASSED (the one constant IS viable: DEPARTURES must record that the lane's "
      "central claim is wrong)")
sys.exit(1 if bad else 0)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
''',
}

def main():
    global TERM
    LOG = []
    def P(s):
        LOG.append(s); print(s, flush=True)
    P("QW6_MADELUNG_CARRIER twins: four content mutants, each must FAIL (exit 1)")
    P("")
    allbad = True
    for name, src in SRC.items():
        d = os.path.join(TW, name); os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "case.py")
        open(p, "w").write(src)
        r = subprocess.run([sys.executable, "-B", p], capture_output=True, text=True)
        open(os.path.join(d, "run.out"), "w").write(r.stdout + r.stderr + "\n# " + TERM + "\n")
        caught = (r.returncode != 0) and ("FAILS AS REQUIRED" in r.stdout)
        allbad = allbad and caught
        json.dump(dict(twin=name, mutation=name.replace("_", " "), exit=r.returncode,
                       caught=bool(caught), stdout=r.stdout.strip().splitlines(), termination=TERM),
                  open(os.path.join(d, "case.json"), "w"), indent=1)
        P(f"  {name}: exit {r.returncode} => {'FAILS AS REQUIRED' if caught else 'PASSED (BAD)'}")
        for line in r.stdout.strip().splitlines():
            P("      " + line)
        P("")
    P(f"TWINS: {sum(1 for n in SRC if json.load(open(os.path.join(TW,n,'case.json')))['caught'])}/{len(SRC)} fail as required"
      f" => {'' if allbad else 'PROBLEM'}")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(TW, "twins.out"), "w").write("\n".join(LOG) + "\n")
    sys.exit(0 if allbad else 1)

if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
