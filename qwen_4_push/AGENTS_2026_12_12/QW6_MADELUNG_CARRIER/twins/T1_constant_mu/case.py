#!/usr/bin/env python3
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
