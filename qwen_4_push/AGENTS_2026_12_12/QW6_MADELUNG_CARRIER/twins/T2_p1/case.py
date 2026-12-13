#!/usr/bin/env python3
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
