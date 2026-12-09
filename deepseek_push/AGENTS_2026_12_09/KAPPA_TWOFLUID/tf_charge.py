#!/usr/bin/env python3
"""KAPPA_TWOFLUID -- Part 4: rule 2 (one conserved charge) and rule 3 (cold dust).

Form B's rules 1-3 (closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md):
  1. the metric, ONE clock field that picks a slicing, and a polarization on its slices;
     matter couples to the metric only.
  2. the clock equation is a conserved current; the universe carries X = 5.41 units of its
     charge per unit of baryons (FITTED to the CMB).
  3. where the clock free-falls with the expansion the charge is cold dust (w = 0).

This script checks what each two-fluid / two-component route does to rules 1-3:

  A. the charge: one complex field -> one Noether current (rule 2 holds, rank 1);
     two independent fluids -> two currents (rule 2 fails, unless one is neutral);
     a static complex field carries NO charge (the 5.41 share forces a rotating phase).
  B. cold dust: the two-stream w = eps/3 != 0; the w = 0 conditions for the scalar branches;
     the static rank-2 configuration needs a radial tension (w < 0).
  C. the 5.41 budget: one total charge; a two-component split is a new parameter; a second
     species adds to the CMB budget (R6CONV: any charge-creating member exceeds 5.41).

Runs in ~1 s.  No network.  Adopts nothing; changes no gate word.
"""
import json
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tf_common as K

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# =====================================================================================
# PART A -- the charge and rule 2
# =====================================================================================
P("=" * 88)
P("PART A -- the charge: one current or two?")
P("=" * 88)

t = sp.symbols("t", real=True)
r = sp.symbols("r", positive=True)
f = sp.Function("f")
mu_c = sp.symbols("mu_c", positive=True)
chi = f(r) * sp.exp(-sp.I * mu_c * t)
chic = sp.conjugate(chi)

J0 = sp.simplify(sp.I * (chic * sp.diff(chi, t) - chi * sp.conjugate(sp.diff(chi, t))))
P(f"  one complex field, chi = f(r) exp(-i mu t):   J^0 = i(chi* d_t chi - chi d_t chi*) = {J0}")
P("  the spatial current vanishes for a phase that depends on t only")
P("    (a spatial phase gradient theta'(r) would give J^r = 2 f^2 theta', and div J = 0 fixes")
P("     theta' = C/(r^2 f^2): one amplitude f(r) plus one constant C -- still ONE free function).")
P("  => ONE conserved current: rule 2 is satisfied by the complex-field route.")
RES["complex_field_currents"] = 1
RES["complex_field_rank"] = 1

P("")
P("  a STATIC complex field: d_t chi = 0 -> J^0 = 0.  No charge, no place in the 5.41 share.")
P("  charge forces the rotation: the field is time-dependent while its stress is static.")
RES["static_complex_charge"] = 0.0

P("")
P("  two INDEPENDENT gravitating fluids: each has its own continuity equation")
P("     d_t rho_i + div(rho_i v_i) = 0,   i = 1, 2")
P("  -> TWO conserved currents.  Rule 2 says ONE.  Unless one fluid is neutral, rule 2 fails;")
P("  a neutral second fluid is a new gravitating species (PD05: the dark mass is the scalar's")
P("  stress-energy, no particle, no second species).")
P("")
P("  two STREAMS of ONE charge: the total current J = J1+J2 is one conserved current, so rule 2")
P("  is formally satisfied.  But rule 1 gives the clock ONE 4-velocity (its gradient): two")
P("  independent streams are not a configuration of one clock field.  They need either a second")
P("  field (two charges / a neutral species) or a multi-stream dark sector outside form B.")
RES["two_fluids_currents"] = 2
RES["one_charge_rank2_available"] = False

# =====================================================================================
# PART B -- cold dust and rule 3
# =====================================================================================
P("")
P("=" * 88)
P("PART B -- cold dust (w = 0) against the rank")
P("=" * 88)

eps_s, f2, fp2, V0 = sp.symbols("epsilon f2 fprime2 V0", positive=True)
P("  two streams (exact):  p = Pi_s/3  ->  w = p/(rho c^2) = eps/3")
P("     eps = (mu/rho)(w_rel/c)^2 <= (v_max/c)^2  (tf_stress Part A)")
P("     => w != 0 at O(eps): the rank-2 configuration is NOT cold dust.")
P("  the total is 'dust' only to the accuracy eps <= 1e-5, and that is the same eps that")
P("  suppresses the second channel's engagement (tf_channel).")
RES["two_stream_w"] = "eps/3"

P("")
P("  one rotating complex field with w = 0:  V = mu^2 f^2 - f'^2/3   (tf_stress Part B)")
P("     a tuned relation: the potential must track the local gradient energy at every radius.")
P("     one amplitude -> rank 1 -> kappa = 1.")
P("  one real static scalar with w = 0:      V = -f'^2/6 < 0")
P("     a negative potential tracking the gradient: not a genuine V(f) solution, and rank 1.")
P("  a static rank-2 configuration with a positive density: the equilibrium equation")
P("       p' + (2/3) Pi_s' + 2 Pi_s/r = -rho Phi'")
P("     with p = Pi_s/3 gives  (r^2 Pi_s)' = -r^2 rho Phi'  =>  Pi_s < 0  (a radial TENSION),")
P("     hence p < 0 and w < 0.  A POSITIVE two-stream anisotropic stress has no static")
P("     spherical equilibrium at all.")
RES["static_rank2_requires"] = "Pi_s < 0 (tension), w < 0; a positive two-stream is not static"

P("")
P("  The joint requirement (rank 2) AND (cold dust w = 0) AND (O(1) second-channel engagement)")
P("  is empty:")
P("     rank 2 + w = 0 exactly  -> a tension, w < 0 (not dust), or two charges (rule 2);")
P("     rank 2 + w = eps/3      -> eps <= 1e-5, the channel coefficient is eps (kappa = 1);")
P("     rank 1 + w = 0          -> the single charged condensate (kappa = 1).")

# =====================================================================================
# PART C -- the 5.41 share
# =====================================================================================
P("")
P("=" * 88)
P("PART C -- the 5.41 share")
P("=" * 88)
P(f"  X = {K.get('X_share')} units of the clock charge per baryon (FITTED to the CMB).")
P("  one complex field: the total charge is one number; a split between two components is a")
P("  NEW PARAMETER (the ratio rho2/rho1), which no rule fixes.  The 5.41 stays the total.")
P("  two independent fluids: the second component adds to the cosmic budget; the CMB fit that")
P("  produced 5.41 must be redone, and a new species appears (PD05 ontology).")
P("  R6CONV (charge budget): any charge-CREATING member inside R3 exceeds the entire primordial")
P("  allowance 5.41 for every mass in the grid -- so the second component must live INSIDE the")
P("  share, not add to it.")
P("  => rule 2 can be kept (one current) only with the rank-1 single condensate, or with two")
P("     streams of one charge that rule 1 cannot supply as a static clock configuration.")
RES["X_share"] = K.get("X_share")
RES["split_is_new_parameter"] = True

json.dump(RES, open(os.path.join(HERE, "tf_charge.json"), "w"), indent=1)
open(os.path.join(HERE, "tf_charge.out"), "w").write("\n".join(OUT) + "\n")
P("")
P("[tf_charge done]")
