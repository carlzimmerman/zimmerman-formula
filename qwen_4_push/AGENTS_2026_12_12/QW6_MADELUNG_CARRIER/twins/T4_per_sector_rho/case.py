#!/usr/bin/env python3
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
