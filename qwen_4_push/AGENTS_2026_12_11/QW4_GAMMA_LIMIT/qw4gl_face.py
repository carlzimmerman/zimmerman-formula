#!/usr/bin/env python3
"""QW4_GAMMA_LIMIT numerical lane, part 2: the production face lattice of A10 (HLZ1's face field, A10's weights).

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

This part tests the Gamma-limit CONSTANT of the production discretisation on a uniform axisymmetric (R, z >= 0)
box, so that the refinement sequence is exact and the measurement is not confounded by HLZ1's geometric stretching.

Face field, HLZ1 `closure_2026_12_10/HLZ1_helmholtz_curl_term/hlz1_core.py`, Grid.face_fields (lines 84-119),
uniform-grid instance: on every face the 2-vector g_f = (n_f, t_f) with
  n_f  the normal difference between the two adjacent cells (or the Dirichlet cell value on a boundary face),
  t_f  the transverse component interpolated linearly from the two adjacent cells' central-difference gradients
       (weights (1-wl), wl with wl = 1/2 on a uniform grid) - HLZ1's `tr` line, with t_f = 0 for the normal-only
       family (HLZ1's `no_transverse`).
Weights, FROZEN_CRITERIA_A10.md section 1: w_f = (1/2) A_f d_f (A_f face area, d_f centre-to-centre or
centre-to-boundary distance); the 1/2 because the R faces and the z faces each tile the volume once.

Continuum target: S(phi) = int f(|grad phi|/a0) 2 pi R dR dz with a0 = 1, c_d = 1 (lattice units) on the box
[0, Rmax] x [0, Zmax], phi = sin(pi R/Rmax) sin(pi z/Zmax) (vanishes on all four sides).

Sections
  T8  full face field, A10's 1/2 weights: the ratio E_h/S -> 1
  W3  the same with FULL weights A_f d_f: the ratio -> 2 (twin: the recovery half fails)
  T9  normal-only face field (t_f = 0), 1/2 weights: the ratio -> R_aniso != 1 (the statement is FALSE for it)
  C3/C4 controls: the unmutated counterparts on the same data
"""
import math, sys
import numpy as np

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)

def check(tag, ok, detail):
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")
    return ok

A0 = 1.0
CD = 1.0
def fB(t):
    t = np.asarray(t, dtype=float)
    return t*t - 2.0*t + 2.0*np.log1p(t)

RMAX, ZMAX = 1.0, 1.0

def phi_exact(R, z):
    return np.sin(math.pi*R/RMAX)*np.sin(math.pi*z/ZMAX)

def dR_exact(R, z):
    return (math.pi/RMAX)*np.cos(math.pi*R/RMAX)*np.sin(math.pi*z/ZMAX)

def dZ_exact(R, z):
    return (math.pi/ZMAX)*np.sin(math.pi*R/RMAX)*np.cos(math.pi*z/ZMAX)

def gradmag_exact(R, z):
    return np.hypot(dR_exact(R, z), dZ_exact(R, z))

def continuum_S(nq=400):
    """int f(|grad phi|/a0) 2 pi R dR dz by the trapezoid on a very fine tensor grid (integrand smooth)"""
    R = np.linspace(0.0, RMAX, nq+1); z = np.linspace(0.0, ZMAX, nq+1)
    RR, ZZ = np.meshgrid(R, z, indexing='ij')
    F = CD*fB(gradmag_exact(RR, ZZ)/A0)*2.0*math.pi*RR
    return float(np.trapz(np.trapz(F, z, axis=1), R, axis=0))

def continuum_aniso(nq=400):
    """(1/2) int [f(|d_R|) + f(|d_z|)] 2 pi R dR dz, the candidate limit of the normal-only family"""
    R = np.linspace(0.0, RMAX, nq+1); z = np.linspace(0.0, ZMAX, nq+1)
    RR, ZZ = np.meshgrid(R, z, indexing='ij')
    F = CD*0.5*(fB(np.abs(dR_exact(RR, ZZ))/A0) + fB(np.abs(dZ_exact(RR, ZZ))/A0))*2.0*math.pi*RR
    return float(np.trapz(np.trapz(F, z, axis=1), R, axis=0))

def face_energy(n, full_weight=False, transverse=True):
    """A10's face-lattice energy on a uniform n x n (R,z) grid with Dirichlet data on all four sides"""
    hR, hz = RMAX/n, ZMAX/n
    Rf = np.linspace(0.0, RMAX, n+1); zf = np.linspace(0.0, ZMAX, n+1)
    Rc = 0.5*(Rf[1:]+Rf[:-1]); zc = 0.5*(zf[1:]+zf[:-1])
    Phi = phi_exact(*np.meshgrid(Rc, zc, indexing='ij'))
    # cell gradients, HLZ1 cell_grad (central differences, one-sided at the boundary)
    gR = np.zeros_like(Phi); gz = np.zeros_like(Phi)
    gR[1:-1, :] = (Phi[2:, :]-Phi[:-2, :])/(Rc[2:]-Rc[:-2])[:, None]
    gR[0, :] = (Phi[1, :]-Phi[0, :])/(Rc[1]-Rc[0])
    gR[-1, :] = (Phi[-1, :]-Phi[-2, :])/(Rc[-1]-Rc[-2])
    gz[:, 1:-1] = (Phi[:, 2:]-Phi[:, :-2])/(zc[2:]-zc[:-2])[None, :]
    gz[:, 0] = (Phi[:, 1]-Phi[:, 0])/(zc[1]-zc[0])
    gz[:, -1] = (Phi[:, -1]-Phi[:, -2])/(zc[-1]-zc[-2])
    t = 1.0 if transverse else 0.0
    E = 0.0
    # interior R faces: between cells (i,j) and (i+1,j), at R = Rf[i+1]
    dRc = (Rc[1:]-Rc[:-1])[:, None]
    nrm = (Phi[1:, :]-Phi[:-1, :])/dRc
    wl = ((Rf[1:-1]-Rc[:-1])/(Rc[1:]-Rc[:-1]))[:, None]
    tr = t*((1.0-wl)*gz[:-1, :]+wl*gz[1:, :])
    A = 2.0*math.pi*Rf[1:-1][:, None]*hz*np.ones((1, n))
    w = (1.0 if full_weight else 0.5)*A*dRc
    E += float(np.sum(w*fB(np.hypot(nrm, tr)/A0)))
    # outer R faces (Dirichlet at R = RMAX; the R = 0 face has zero area)
    dout = Rf[-1]-Rc[-1]
    nrm = (0.0-Phi[-1, :])/dout
    tr = t*gz[-1, :]
    A = 2.0*math.pi*Rf[-1]*hz*np.ones(n)
    w = (1.0 if full_weight else 0.5)*A*dout
    E += float(np.sum(w*fB(np.hypot(nrm, tr)/A0)))
    # inner R face at R = 0: n = 0 by symmetry of phi about the axis (phi even in R); area 0 anyway
    # interior z faces
    dzc = (zc[1:]-zc[:-1])[None, :]
    nrm = (Phi[:, 1:]-Phi[:, :-1])/dzc
    wl = ((zf[1:-1]-zc[:-1])/(zc[1:]-zc[:-1]))[None, :]
    tr = t*((1.0-wl)*gR[:, :-1]+wl*gR[:, 1:])
    A = (math.pi*(Rf[1:]**2-Rf[:-1]**2))[:, None]*np.ones((1, n-1))
    w = (1.0 if full_weight else 0.5)*A*dzc
    E += float(np.sum(w*fB(np.hypot(nrm, tr)/A0)))
    # z = 0 and z = ZMAX Dirichlet faces
    for jj, sgn in ((0, +1.0), (n-1, -1.0)):
        if jj == 0:
            dout = zc[0]-zf[0]
            nrm = (0.0-Phi[:, 0])/dout
            tr = t*gR[:, 0]
        else:
            dout = zf[-1]-zc[-1]
            nrm = (0.0-Phi[:, -1])/dout
            tr = t*gR[:, -1]
        A = (math.pi*(Rf[1:]**2-Rf[:-1]**2))
        w = (1.0 if full_weight else 0.5)*A*dout
        E += float(np.sum(w*fB(np.hypot(nrm, tr)/A0)))
    return E

P("#"*110)
P("# QW4_GAMMA_LIMIT part 2: the production face lattice of A10 (HLZ1 face field; A10 weights 1/2 A_f d_f)")
P("# lattice units a0 = 1, c_d = 1; box [0,1] x [0,1]; phi = sin(pi R) sin(pi z), Dirichlet on all four sides")
P("# toolchain: python %s, numpy %s" % (sys.version.split()[0], np.__version__))
P("#"*110)
S = continuum_S()
San = continuum_aniso()
P(f"# continuum S = {S:.12e}; anisotropic candidate of the normal-only family = {San:.12e};")
P(f"# anisotropic/isotropic ratio = {San/S:.9f}")
P("")

P("## T8 (frozen criterion 3.T8): full face field (HLZ1's transverse interpolation) with A10's 1/2 weights")
P("# predicted R_h = E_h/S -> 1; threshold |R_h - 1| <= 2e-2 at the finest grid")
okT8 = True
P("     n      E_h                     R_h                |R_h-1|")
t8 = []
for n in [16, 32, 64, 128, 256]:
    E = face_energy(n, full_weight=False, transverse=True)
    r = E/S
    t8.append((n, r))
    okT8 &= check(f"     T8/n={n:4d}", abs(r-1) <= 2e-2, f"E_h = {E:.12e}  R_h = {r:.9f}  |R_h-1| = {abs(r-1):.3e}")
trend = abs(t8[-1][1]-1) <= abs(t8[-2][1]-1)+1e-12
okT8 &= check("     T8 trend", trend, f"|R_h-1| non-increasing on the last two refinements: {trend}")
P("T8 production family constant: " + ("PASS" if okT8 else "FAIL"))
P("")

P("## W3 (frozen criterion 6, twin): the same face field with FULL weights A_f d_f. Predicted: the recovery")
P("# half FAILS because the measured constant is 2, not 1 (E_h - S -> S > 0)")
okW3 = True
P("     n      E_h                     R_h                |R_h-2|")
for n in [16, 32, 64, 128, 256]:
    E = face_energy(n, full_weight=True, transverse=True)
    r = E/S
    okW3 &= check(f"     W3/n={n:4d}", abs(r-2) <= 5e-2, f"E_h = {E:.12e}  R_h = {r:.9f}  |R_h-2| = {abs(r-2):.3e}")
P("W3 doubled weight: " + ("FAILS AS REQUIRED (constant 2)" if okW3 else "DOES NOT FAIL"))
P("")

P("## T9 / W4 (frozen criterion 3.T9): normal-only face field (t_f = 0, HLZ1's no_transverse; the energy of")
P("# drv1_a8_regress.py). Predicted: R_h -> R_aniso = (1/2) int [f(|d_R phi|)+f(|d_z phi|)] / int f(|grad phi|),")
P("# which is not 1: the identification 'this lattice -> AQUAL' is FALSE for this family")
okT9 = True
P("     n      E_h                     R_h                |R_h-R_aniso|      |R_h-1|")
for n in [16, 32, 64, 128, 256]:
    E = face_energy(n, full_weight=False, transverse=False)
    r = E/S
    okT9 &= check(f"     T9/n={n:4d}", abs(r-San/S) <= 5e-2 and abs(r-1) >= 0.10,
                  f"E_h = {E:.12e}  R_h = {r:.9f}  |R_h-R_aniso| = {abs(r-San/S):.3e}  |R_h-1| = {abs(r-1):.3e}")
P("T9 normal-only family: " + ("NOT AQUAL AS REQUIRED" if okT9 else "UNEXPECTED"))
P("")
P("#"+"="*108)
allok = okT8 and okW3 and okT9
P("PART 2 SUMMARY: " + " ".join([
    "T8(production)=" + ("PASS" if okT8 else "FAIL"),
    "W3(doubled weight caught)=" + ("YES" if okW3 else "NO"),
    "T9(normal-only not AQUAL)=" + ("YES" if okT9 else "NO")]))
P("PART 2 EXIT 0" if allok else "PART 2 EXIT 1")
open(__file__.replace('.py', '.out'), 'w').write("\n".join(OUT)+"\n")
sys.exit(0 if allok else 1)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
