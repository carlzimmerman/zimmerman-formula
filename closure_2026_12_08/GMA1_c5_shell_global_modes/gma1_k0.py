"""GMA1 K0 and the information numbers (criteria sections 2 I2, 4, 5 K0). Adopts nothing. kappa = 1/2 and 5.41 FITTED.

K0 (a): at S = 1, rho~ assembled by gma1_modes.background equals div((nu - 1) grad chi) = GM / (r^3 y sqrt(1/4 + 1/y)).
K0 (b): the S' double divergence adds no net charge outside the shell: int_{r_in}^{r_out} rho~ 4 pi r^2 dr equals the
        Gauss-law charge 4 pi GM (nu(r_out) - 1) (|rel| < 1e-3).
K0 (c) (information, a check of the sign of rho~): -(1/2) dW/de along a radial test function equals int rho~ phi d^3x.
I2: mu_K at P9 against the shell's trial wavenumber. Times: orbital periods at r_s and at 10 kAU (1 Msun), 10 Gyr.
Writes gma1_k0.out / .json.
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gma1_modes as M

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {'K0a': {}, 'K0b': {}, 'K0c': {}, 'I2': {}, 'times': {}}
GM = M.GM
for foot in ('canonical', 'alt'):
    a0 = M.A0[foot]
    for eps in (0.1, 0.3, 1.0, 3.0):
        Ts, rs, rin, W = M.geometry(foot, eps)
        r = np.linspace(rin, rs + 10 * W, 400001)
        # (a)
        b1 = M.background(foot, eps, r[::1000], 'K1')
        y = GM / r[::1000]**2 / a0
        closed = GM / (r[::1000]**3 * y * np.sqrt(0.25 + 1 / y))
        rel_a = float(np.max(np.abs(b1['rho'] / closed - 1)))
        # (b)
        b = M.background(foot, eps, r, 'C5')
        Q = float(np.trapz(b['rho'] * 4 * math.pi * r**2, r))
        yo = GM / r[-1]**2 / a0
        Qg = 4 * math.pi * GM * (M.nu(yo) - 1)
        rel_b = Q / Qg - 1
        # (c) first variation along a radial Gaussian in the outer half of the shell
        rc = (2 * GM / (Ts * (1 + eps * 0.25)))**(1 / 3); sg = 0.05 * W
        phi = np.exp(-0.5 * ((r - rc) / sg)**2)
        dphi = -(r - rc) / sg**2 * phi
        d2phi = ((r - rc)**2 / sg**4 - 1 / sg**2) * phi
        def Wfun(e):
            c1 = GM / r**2 + e * dphi                       # chi' (chi = -GM/r + e phi)
            c2 = -2 * GM / r**3 + e * d2phi
            K = (2 / 3) * np.abs(c2 - c1 / r)
            s, _, _ = M.step((K - Ts) / (eps * Ts))
            yy = np.abs(c1) / a0
            return float(np.trapz(s * a0**2 * M.W_over_a0sq(yy) * 4 * math.pi * r**2, r))
        h = 1e-5 * eps * Ts * sg**2           # keeps max dK / (eps T*) near 1e-5 (a linear step)
        dWde = (Wfun(h) - Wfun(-h)) / (2 * h)
        lhs = -0.5 * dWde
        rhs = float(np.trapz(b['rho'] * phi * 4 * math.pi * r**2, r))
        rel_c = lhs / rhs - 1
        key = f"{foot}_e{eps}"
        res['K0a'][key] = rel_a; res['K0b'][key] = rel_b; res['K0c'][key] = rel_c
        P(f"[{foot} eps {eps}] K0a max rel {rel_a:.1e} | K0b shell charge / Gauss {Q:.6e} / {Qg:.6e} rel {rel_b:+.1e} | "
          f"K0c -(1/2)dW/de vs int rho~ phi: {lhs:.4e} / {rhs:.4e} rel {rel_c:+.1e}")
        if eps == 0.1:
            mu = 1e9 / 3.0857e22
            kT = 1 / (0.05 * W)
            res['I2'][foot] = dict(mu_per_m=mu, k_trial_per_m=kT, k_over_mu=kT / mu)
            P(f"   I2: mu_K(P9) = {mu:.3e} /m; trial k ~ 1/(0.05 width) = {kT:.3e} /m = {kT/mu:.1f} mu: "
              f"the shell modes sit at k >> mu, where the mixed kinetic coefficient -> k^2 w (d1, 1b)")
res['K0a_pass'] = bool(max(res['K0a'].values()) < 1e-6)
res['K0b_pass'] = bool(max(abs(v) for v in res['K0b'].values()) < 1e-3)
P("K0a:", 'PASS' if res['K0a_pass'] else 'FAIL', "; K0b:", 'PASS' if res['K0b_pass'] else 'FAIL',
  "; K0c (information): max |rel|", f"{max(abs(v) for v in res['K0c'].values()):.1e}")
YR = M.YR
for foot in ('canonical', 'alt'):
    rs = (2 * GM / M.TIN[foot])**(1 / 3)
    Prs = 2 * math.pi * math.sqrt(rs**3 / GM) / YR
    res['times'][foot] = dict(P_orb_rs_yr=Prs)
P_10k = 2 * math.pi * math.sqrt((1e4 * 1.495978707e11)**3 / GM) / YR
res['times']['P_orb_10kAU_yr'] = P_10k; res['times']['age_yr'] = 1e10
P(f"times: P_orb(r_s) canonical {res['times']['canonical']['P_orb_rs_yr']:.3e} yr, alt {res['times']['alt']['P_orb_rs_yr']:.3e} yr; "
  f"P_orb(10 kAU, 1 Msun) {P_10k:.3e} yr; age 1e10 yr")
json.dump(res, open(os.path.join(HERE, 'gma1_k0.json'), 'w'), indent=1)
open(os.path.join(HERE, 'gma1_k0.out'), 'w').write("\n".join(out) + "\n")
