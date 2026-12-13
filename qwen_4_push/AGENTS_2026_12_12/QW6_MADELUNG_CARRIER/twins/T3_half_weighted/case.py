#!/usr/bin/env python3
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
