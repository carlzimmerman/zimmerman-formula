#!/usr/bin/env python3
"""KAPPA_TWOFLUID -- Part 1: the cold sector's stress algebra and the source rank.

The capstone (opus_48_extended_research/kappa_audit_2026/CAPSTONE_kappa_nogo.md) closes the
channel-count derivation for ONE pressureless dust: rank 1, kappa = 1.  This lane tests the
distinct crack -- a cold sector made of TWO gravitating fluids, or of TWO components of ONE
complex field.  This script computes, from the actions

  S_i    = -INT d^4x sqrt(-g) rho_i sqrt(-g_{mu nu} u_i^mu u_i^nu)          (pressureless fluids)
  S_chi  = -INT d^4x sqrt(-g) [ g^{mu nu} d_mu chi* d_nu chi + V(|chi|^2) ] (complex field)

  A. Two dust streams: the exact total stress, its isotropic pressure, its anisotropic stress,
     its equation of state w, and the reduced-density bound eps <= v^2/4c^2.
  B. One complex field: the charged (rotating-phase) branch; one Noether current J^mu; the
     w = 0 conditions; the anisotropic stress; the uncharged static branch.
  C. The source-to-response rank: what the free data of each model can vary independently.
  D. Numbers: eps, w, the slip and the channel coefficient for astrophysical velocities.

Runs in ~2 s.  No network.  kappa = 1/2 and 5.41 are FITTED; nothing here changes a gate word.
"""
import json
import math
import os
import sys

import numpy as np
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
# PART A -- two dust streams
# =====================================================================================
P("=" * 88)
P("PART A -- two pressureless fluids (dust streams): the exact total stress")
P("=" * 88)

r1, r2 = sp.symbols("rho1 rho2", positive=True)
rho = r1 + r2
wx, wy, wz = sp.symbols("wx wy wz", real=True)
wvec = sp.Matrix([wx, wy, wz])

# energy frame: rho1 v1 + rho2 v2 = 0  ->  v1 = (rho2/rho) w, v2 = -(rho1/rho) w, w = v1-v2
v1e = (r2 / rho) * wvec
v2e = -(r1 / rho) * wvec
T0i = sp.simplify(r1 * v1e + r2 * v2e)
Tij = sp.simplify(r1 * (v1e * v1e.T) + r2 * (v2e * v2e.T))
mu = sp.simplify(r1 * r2 / rho)
Tij_mu = sp.simplify(mu * (wvec * wvec.T))
P(f"  energy frame  rho1 v1 + rho2 v2 = {list(T0i)}")
P(f"  T^ij = rho1 v1^i v1^j + rho2 v2^i v2^j = mu w^i w^j :  {sp.simplify(Tij - Tij_mu) == sp.zeros(3)}")
P(f"  mu = rho1 rho2 / (rho1 + rho2)   (reduced density)")

tr = sp.simplify(sum(Tij[i, i] for i in range(3)))
p_iso = sp.simplify(tr / 3)
w2 = sp.simplify(wvec.dot(wvec))
P(f"  isotropic pressure p = T^i_i/3 = mu w^2/3   (check: {sp.simplify(p_iso - mu * w2 / 3)} == 0)")

P("  radial w:  pi^i_j = mu w^2 (rhat^i rhat_j - delta^i_j/3)")
P("             T^r_r = p + (2/3) Pi_s ,  T^th_th = p - (1/3) Pi_s ,  Pi_s := pi^r_r - pi^th_th = mu w^2")
P("             =>  p = Pi_s/3  and  w_eos = p/(rho c^2) = (1/3) eps ,  eps := Pi_s/(rho c^2)")
P("  (the two-stream total is NOT pressureless: the relative motion carries kinetic pressure;")
P("   'cold dust' survives only at O(eps).)")

P("")
P("  BOUND.  In the energy frame sum_i rho_i v_i = 0 with |v_i| <= v_max:")
P("     u^T T u = sum_i rho_i (v_i.u)^2  <=  rho v_max^2   for every unit u,")
P("     attained by two equal streams at +v_max u and -v_max u (there w = 2 v_max, mu = rho/4,")
P("     so T = mu w^2 = rho v_max^2).")
bound = sp.simplify((mu / rho).subs({r1: r2}))
P(f"     mu/rho at rho1 = rho2 = {bound}  (the maximum over splits); with w = 2 v_max")
P("     =>  eps = Pi_s/(rho c^2) = (mu/rho)(w/c)^2 <= (v_max/c)^2.")
RES["eps_bound_coefficient"] = 1.0
RES["eps_bound_attained"] = "two equal counter-streams, eps = (v/c)^2"

# numeric check of the bound by random search (two- to four-stream)
rng = np.random.default_rng(20261209)
best = 0.0
for _ in range(20000):
    n = int(rng.integers(2, 5))
    dens = rng.random(n)
    vel = rng.normal(size=(n, 3))
    vel /= np.max(np.linalg.norm(vel, axis=1))
    vmax = rng.random()
    vel *= vmax
    vbar = (dens[:, None] * vel).sum(0) / dens.sum()
    vel = vel - vbar
    if np.max(np.linalg.norm(vel, axis=1)) > 0:
        vel *= vmax / np.max(np.linalg.norm(vel, axis=1))
    T = (dens[:, None, None] * vel[:, :, None] * vel[:, None, :]).sum(0)
    ev = np.linalg.eigvalsh(T).max()
    best = max(best, ev / (dens.sum() * vmax ** 2))
P(f"  random search over 20000 two-to-four-stream configurations: max eigenvalue/(rho v_max^2) = {best:.6f}")
P("     (<= 1 as the bound says; equality at two equal counter-streams)")
RES["random_search_max_ratio"] = float(best)
assert best <= 1.0 + 1e-12

# =====================================================================================
# PART B -- one complex field
# =====================================================================================
P("")
P("=" * 88)
P("PART B -- one complex field: the charged branch")
P("=" * 88)

t = sp.symbols("t", real=True)
rpos = sp.symbols("r", positive=True)
f = sp.Function("f")
mu_c = sp.symbols("mu_c", positive=True)
V = sp.Function("V")
chi = f(rpos) * sp.exp(-sp.I * mu_c * t)
chic = sp.conjugate(chi)

# S = -INT sqrt(-g) X,  X = g^{ab} d_a chi* d_b chi + V(|chi|^2)
# T_ab = d_a chi* d_b chi + d_b chi* d_a chi - g_ab X
dt = lambda e: sp.diff(e, t)
dr = lambda e: sp.diff(e, rpos)
X = sp.simplify(-(dt(chic) * dt(chi)) + (dr(chic) * dr(chi)) + V(f(rpos) ** 2))
Ttt = sp.simplify((dt(chic) * dt(chi) + dt(chi) * dt(chic)) - (-1) * X)
Trr = sp.simplify((dr(chic) * dr(chi) + dr(chi) * dr(chic)) - (1) * X)
Tthth_over_r2 = sp.simplify(-X)
P("  chi = f(r) exp(-i mu t);   |d_t chi|^2 = mu^2 f^2,  |d_r chi|^2 = f'^2,  X = -mu^2 f^2 + f'^2 + V")
P(f"  rho = T_tt = {sp.simplify(Ttt)}")
P(f"  T_rr        = {sp.simplify(Trr)}")
P(f"  T_thth/r^2  = {sp.simplify(Tthth_over_r2)}")

rho_c = sp.simplify(Ttt)
p_c = sp.simplify((Trr + 2 * Tthth_over_r2) / 3)
Pi_c = sp.simplify(Trr - Tthth_over_r2)
P(f"  p  = (T_rr + 2 T_thth/r^2)/3 = {sp.simplify(p_c)}")
P(f"  Pi_s = T_rr - T_thth/r^2     = {sp.simplify(Pi_c)}")

Vsol = sp.solve(sp.Eq(p_c, 0), V(f(rpos) ** 2))[0]
P("")
P(f"  w = 0  <=>  V(f^2) = {sp.simplify(Vsol)}   (positive when mu^2 f^2 > f'^2/3)")
rho_w0 = sp.simplify(rho_c.subs(V(f(rpos) ** 2), Vsol))
Pi_w0 = sp.simplify(Pi_c.subs(V(f(rpos) ** 2), Vsol))
ratio_w0 = sp.simplify(Pi_w0 / rho_w0)
P(f"  then rho = {sp.simplify(rho_w0)} ,  Pi_s = {sp.simplify(Pi_w0)}")
P(f"  Pi_s / rho = {ratio_w0}  -- a FUNCTION of f'/f (the local gradient fraction),")
P("  hence of the one amplitude; not a free function.")

# Noether current
J0 = sp.simplify(sp.I * (chic * dt(chi) - chi * sp.conjugate(dt(chi))))
P("")
P(f"  Noether current:  J^0 = i(chi* d_t chi - chi d_t chi*) = {J0}")
P("  one global U(1) -> ONE conserved current.  A STATIC complex field has d_t chi = 0 -> J^0 = 0;")
P("  charge forces the rotating phase, i.e. a time-dependent field with a static stress.")

# the real static scalar
P("")
P("  For comparison, ONE real static scalar (no charge at all):")
fr = sp.Function("F")
chi_r = fr(rpos)
Xr = sp.simplify(sp.Rational(1, 2) * dr(chi_r) ** 2 + V(fr(rpos) ** 2))
Ttt_r = sp.simplify(-(-1) * Xr)
Trr_r = sp.simplify(dr(chi_r) ** 2 - Xr)
Tth_r = sp.simplify(-Xr)
rho_r = sp.simplify(Ttt_r)
p_r = sp.simplify((Trr_r + 2 * Tth_r) / 3)
Pi_r = sp.simplify(Trr_r - Tth_r)
V_r = sp.solve(sp.Eq(p_r, 0), V(fr(rpos) ** 2))[0]
P(f"     w = 0  <=>  V = {sp.simplify(V_r)}   (a NEGATIVE potential at every radius)")
rho_r0 = sp.simplify(rho_r.subs(V(fr(rpos) ** 2), V_r))
Pi_r0 = sp.simplify(Pi_r.subs(V(fr(rpos) ** 2), V_r))
P(f"     rho = {rho_r0},  Pi_s = {Pi_r0}")
P(f"     Pi_s/rho = {sp.simplify(Pi_r0 / rho_r0)}  -- a FIXED number")

RES["complex_Pi_over_rho_expr"] = str(ratio_w0)
RES["complex_rho_w0"] = str(sp.simplify(rho_w0))
RES["complex_Pi_w0"] = str(sp.simplify(Pi_w0))
RES["complex_V_w0"] = str(sp.simplify(Vsol))
RES["real_scalar_V_w0"] = str(sp.simplify(V_r))
RES["real_scalar_Pi_over_rho"] = str(sp.simplify(Pi_r0 / rho_r0))

# =====================================================================================
# PART C -- the source-to-response rank
# =====================================================================================
P("")
P("=" * 88)
P("PART C -- the rank of the source -> response map")
P("=" * 88)
P("  The capstone's invariant: the rank of the map from the source's independent stress")
P("  functions to the two static metric potentials (Psi from T_00; Phi-Psi from the")
P("  traceless T^i_j).  At a point, for two dust streams the map is")
P("     (rho1, rho2, w) -> (rho = rho1+rho2, Pi_s = mu w^2),  mu = rho1 rho2/(rho1+rho2).")

Pi_expr = mu * w2
Jac = sp.Matrix([[sp.diff(rho, r1), sp.diff(rho, r2), sp.Integer(0)],
                 [sp.diff(Pi_expr, r1), sp.diff(Pi_expr, r2), sp.diff(Pi_expr, wx)]])
P(f"  Jacobian d(rho, Pi_s)/d(rho1, rho2, wx) =")
for i in range(2):
    P("     [" + ", ".join(str(sp.simplify(Jac[i, j])) for j in range(3)) + "]")
P("  the two rows are independent whenever w != 0 and rho1, rho2 > 0 -> rank 2.")
P("  as w -> 0 the second row -> 0: the rank drops to 1 (the single pressureless stream).")
RES["two_stream_rank"] = 2
RES["rank_requires_w_nonzero"] = True

P("")
P("  One complex field: the free data of a static spherical halo is ONE amplitude f(r)")
P("  (mu is a constant of the solution; a phase gradient theta'(r) is fixed by charge")
P("  conservation, div J = 0).  rho and Pi_s are both functionals of that one function:")
P("  the realized (rho, Pi_s) pairs form a 1-dimensional set -> rank 1.")
P("  A static UNCHARGED complex field has two real amplitudes -> rank 2, but J^0 = 0.")
P("  CHARGE AND RANK 2 ARE MUTUALLY EXCLUSIVE for one complex field.")

RES["one_complex_field_rank_charged"] = 1
RES["one_complex_field_rank_static"] = 2
RES["complex_charge_requires_rotation"] = True

# numerical demonstration: same rho(r), two different Pi_s(r) for two streams
P("")
P("  Numerical demonstration (two streams): same total rho(r), two different Pi_s(r):")
rr = np.linspace(0.05, 5.0, 400)
rho_tot = 1.0 / (rr * (1 + rr) ** 3)
v_a = 0.5 * rr / (1 + rr)
v_b = 0.5 * (1 - np.exp(-rr))
Pi_a = 0.25 * rho_tot * v_a ** 2
Pi_b = 0.25 * rho_tot * v_b ** 2
rel = np.max(np.abs(Pi_a - Pi_b)) / np.max(np.abs(Pi_a))
P(f"     max |Pi_a - Pi_b| / max|Pi_a| = {rel:.4f}  with identical rho(r): the pair is free")
RES["rank2_same_rho_diff_Pi_rel"] = float(rel)
assert rel > 0.1

# =====================================================================================
# PART D -- numbers
# =====================================================================================
P("")
P("=" * 88)
P("PART D -- eps, w, the slip and the channel coefficient at astrophysical speeds")
P("=" * 88)
P("  eps = Pi_s/(rho c^2) <= (v/c)^2 ;  w_eos = eps/3 ;  |Phi-Psi|/Phi ~ 2 eps ;  kappa = 1/(1+2 eps)")
P("  (the slip coefficient 2 and the channel coefficient 2 are derived in tf_lensing.py /")
P("   tf_channel.py; here only the eps table.)")
P("")
P(f"  {'system':22s} {'v [km/s]':>10s} {'eps_max':>12s} {'w_eos':>12s} {'2 eps':>12s} {'kappa':>14s}")
rows = []
for name, v_kms in [("wide binary", 1.0), ("dwarf galaxy", 30.0), ("SPARC galaxy", 150.0),
                    ("massive galaxy", 300.0), ("galaxy cluster", 1000.0),
                    ("v = 0.7c (reference)", 0.7 * K.C_SI / 1e3)]:
    eps = (v_kms * 1e3 / K.C_SI) ** 2
    w_eos = eps / 3
    two_eps = 2 * eps
    kap = 1.0 / (1.0 + 2.0 * eps)
    rows.append(dict(system=name, v_kms=v_kms, eps_max=eps, w_eos=w_eos, slip_2eps=two_eps, kappa=kap))
    P(f"  {name:22s} {v_kms:10.1f} {eps:12.3e} {w_eos:12.3e} {two_eps:12.3e} {kap:14.10f}")
P("")
P("  =>  for every cold, non-relativistic source, kappa = 1 - O(1e-5): the two-fluid route delivers")
P("      kappa = 1, not 1/2.  It reaches 1/2 only at eps = 1/2, i.e. v ~ 0.7c (not dust).")
RES["epsilon_table"] = rows

json.dump(RES, open(os.path.join(HERE, "tf_stress.json"), "w"), indent=1)
open(os.path.join(HERE, "tf_stress.out"), "w").write("\n".join(OUT) + "\n")
P("")
P("[tf_stress done]")
