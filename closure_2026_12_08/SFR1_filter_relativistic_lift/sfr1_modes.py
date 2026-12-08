"""SFR1 numbers (criteria sections 3-5): B1 isolated 1 Msun radial modes, B2 Sun / binary in the Galactic field,
controls KI, KC, KG, KL, KN, G4 / G5 / G9 scalings and the words.
Usage: nice -n 15 python3 sfr1_modes.py [--mutate]   (--mutate: filter dropped from the kinetic form only)
Adopts nothing. kappa = 1/2, 5.41 and ell FITTED. Footings never pooled.
"""
import os, sys, json, math, importlib.util, time
import numpy as np
import scipy.linalg as sla
from scipy.special import erf

np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
GMA1_PY = os.path.join(HERE, '..', 'GMA1_c5_shell_global_modes', 'gma1_modes.py')
spec = importlib.util.spec_from_file_location('gma1_modes_ro', GMA1_PY)
gm = importlib.util.module_from_spec(spec); spec.loader.exec_module(gm)     # read only: run_cell is never called

G, MS, C = 6.6743e-11, 1.98892e30, 2.99792458e8
GM = G * MS
AU = 1.495978707e11; KAU = 1e3 * AU; YR = 3.15576e7
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
ELL = {'canonical': 6.49 * KAU, 'alt': 7.50 * KAU}
GE = {'Sun': 2.32e-10, 'binary': 1.9e-10}
MU_P9 = 1e9 / 3.0857e22
MEMBERS = ('GA', 'Y1', 'P2', 'P4')
A1 = '--a1' in sys.argv          # addendum A1: GA only, ell = 6.978 kAU on both footings
A1B = '--a1b' in sys.argv        # addendum A1 extension: GA at each footing's own interior length
if A1:
    ELL = {'canonical': 6.978 * KAU, 'alt': 6.978 * KAU}
    MEMBERS = ('GA',)
if A1B:
    ELL = {'canonical': 6.732 * KAU, 'alt': 7.105 * KAU}
    MEMBERS = ('GA',)
A1 = A1 or A1B
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)


def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def resp(y):
    """transverse (nu - 1) and radial (d(y nu)/dy - 1) response eigenvalues; W'/g = 2 x first, W'' = 2 x second."""
    return nu(y) - 1, 0.5 + (y / 2 + 1) / np.sqrt(y * y + 4 * y) - 1


def Fhat(mem, q):
    q = np.asarray(q, float)
    if mem == 'GA': return np.exp(-q * q / 2)
    if mem == 'Y1': return 1 / (1 + q * q)
    if mem == 'P2': return (1 + q * q / 2) ** -2
    if mem == 'P4': return (1 + q * q / 4) ** -4
    if mem == 'PLANT': return 1 - 2 * np.exp(-(q - 3) ** 2)
    if mem == 'ID': return np.ones_like(q)
    raise ValueError(mem)


def kernel(mem, s, ell):
    """real-space kernel of F (normalised, positive)."""
    if mem == 'GA': return (2 * math.pi * ell**2) ** -1.5 * np.exp(-s * s / (2 * ell**2))
    if mem == 'Y1': return np.exp(-s / ell) / (4 * math.pi * ell**2 * s)
    if mem == 'P2':
        a = ell / math.sqrt(2); return np.exp(-s / a) / (8 * math.pi * a**3)
    if mem == 'P4':
        a = ell / 2; x = s / a; return np.exp(-x) * (x * x + 3 * x + 3) / (192 * math.pi * a**3)
    raise ValueError(mem)


def tables(mem, ell):
    """fine s grid: m_F(s) (enclosed fraction of F delta) and I(s) = int_0^s s' k(s') ds'."""
    s = np.concatenate([[0.0], np.logspace(-9, 3, 60001)]) * ell
    ss = np.where(s > 0, s, 1e-300)
    sk = ss * kernel(mem, ss, ell)
    mk = 4 * math.pi * ss * sk
    cum = lambda f: np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(s))])
    m = cum(mk); I = cum(sk)
    if mem == 'GA':
        t = s / ell; m = erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2)
    if mem == 'Y1':
        t = s / ell; m = 1 - np.exp(-t) * (1 + t)
    return s, m, I


def b1_background(mem, foot, ell, r_nodes):
    """psi = F phi_N: g, response; rho_ph(psi) on a log grid; rho~ = F rho_ph at the nodes (spherical convolution)."""
    a0 = A0[foot]
    s, m, I = tables(mem if mem in MEMBERS else 'GA', ell)
    mF = lambda r: np.interp(r, s, m)
    Iint = lambda x: np.interp(x, s, I)
    ag = np.logspace(-7, math.log10(300), 4000) * ell
    gg = GM * mF(ag) / ag**2
    Fa = mF(ag) * (nu(gg / a0) - 1)
    rho_ph = GM / ag**2 * np.gradient(Fa, ag)
    da = np.gradient(ag)
    def filt(r):
        J = Iint(r[:, None] + ag[None, :]) - Iint(np.abs(r[:, None] - ag[None, :]))
        return (2 * math.pi / r) * (J * (ag * rho_ph * da)[None, :]).sum(1)
    rho_t = np.concatenate([filt(r_nodes[i:i + 400]) for i in range(0, len(r_nodes), 400)])
    rho0 = float(filt(np.array([1e-6 * ell]))[0])          # central filtered phantom density (planets)
    g = GM * mF(r_nodes) / r_nodes**2
    return dict(g=g, y=g / a0, rho=rho_t, rho_ph_min=float(rho_ph.min()), rho_ph_max=float(rho_ph.max()), rho0=rho0)


def b1_cell(mem, foot, l, N, kin_filter=True):
    ell = ELL[foot]
    r = np.linspace(0.02 * ell, 40 * ell, N); h = r[1] - r[0]
    bgx = b1_background(mem if mem in MEMBERS else 'GA', foot, ell, r)
    tr, rd = resp(bgx['y'])
    a0 = A0[foot]
    bg = dict(S=np.ones(N), S1=np.zeros(N), S2=np.zeros(N), W=a0**2 * gm.W_over_a0sq(bgx['y']),
              W1=2 * bgx['g'] * tr, W2=2 * rd, g=bgx['g'], K=2 * GM / r**3, rho=bgx['rho'])
    Hc, Lc, Vc = gm.coeff_matrices(bg, r, l, 'K1')
    ops = gm.fd_mats(r)
    Hf = gm.assemble(Hc, r, ops, math.pi).toarray(); Lf = gm.assemble(Lc, r, ops, 2 * math.pi).toarray()
    Vf = gm.assemble(Vc, r, ops, 2 * math.pi).toarray()
    Ri = np.diag(1 / r)
    H0, L, V = Ri @ Hf @ Ri, Ri @ Lf @ Ri, Ri @ Vf @ Ri              # g = r f variables
    T = (np.diag(-2 * np.ones(N)) + np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1)) / h**2 - np.diag(l * (l + 1) / r**2)
    lam, Q = np.linalg.eigh(T)
    q = np.sqrt(np.maximum(-lam, 0)) * ell
    def Fmat(m_):
        return (Q * Fhat(m_, q)[None, :]) @ Q.T
    Fm = Fmat(mem)
    HF = Fm @ H0 @ Fm if kin_filter else H0.copy()
    keep = np.arange(N - 1)
    sub = lambda M: M[np.ix_(keep, keep)]
    HFk, H0k, Lk, Vk = sub(HF), sub(H0), sub(L), sub(V)
    w_ell = float(np.interp(ell, r, rd))
    tol = -1e-9 * w_ell
    bF = sla.eigh(HFk, Lk, eigvals_only=True); b0 = sla.eigh(H0k, Lk, eigvals_only=True)
    vv = sla.eigh(Vk, Lk, eigvals_only=True)
    fT = np.exp(-0.5 * ((r - ell) / (0.05 * ell))**2) * r
    fT = fT[keep]
    RT = float(fT @ HFk @ fT / (fT @ Lk @ fT))
    out = dict(mem=mem, foot=foot, l=l, N=N, R_T=RT, w_ell=w_ell, nneg_HF=int((bF < tol).sum()), bmin_HF=float(bF.min()),
               nneg_H0=int((b0 < tol).sum()), nneg_V=int((vv < -1e-9 * abs(vv).max()).sum()),
               rho_min=float(bgx['rho'].min()), rho_max=float(bgx['rho'].max()),
               rho_ph_min=bgx['rho_ph_min'], rho0=bgx['rho0'])
    if mem == 'Y1':
        try:
            om = sla.eigh(Vk, HFk, eigvals_only=True)
            out['omega2_min'] = float(om.min())
        except np.linalg.LinAlgError:
            out['omega2_min_note'] = 'H_F not numerically positive definite for the solver'
    return out, (HFk, H0k, Lk, Q, q, Fmat, keep, H0)


def b1_plant(foot, N=600):
    """KG: planted F^ = 1 - 2 exp(-(q-3)^2); single form (F H0 + H0 F)/2 must ghost; double F H0 F must not."""
    o, (HFk, H0k, Lk, Q, q, Fmat, keep, H0) = b1_cell('GA', foot, 0, N)
    Fp = Fmat('PLANT')
    sub = lambda M: M[np.ix_(keep, keep)]
    Hs = sub((Fp @ H0 + H0 @ Fp) / 2); Hd = sub(Fp @ H0 @ Fp)
    tol = -1e-9 * o['w_ell']
    bs = sla.eigh(Hs, Lk, eigvals_only=True); bd = sla.eigh(Hd, Lk, eigvals_only=True)
    return dict(nneg_single=int((bs < tol).sum()), bmin_single=float(bs.min()), nneg_double=int((bd < tol).sum()),
                bmin_double=float(bd.min()), n_modes_in_band=int(((q > 3 - 0.83) & (q < 3 + 0.83)).sum()))


def b2_cell(mem, foot, ge, N):
    """rho~ = F div[(nu - 1) grad psi], psi = F phi_N + ge z, real-space divergence, FFT filter."""
    a0 = A0[foot]; ell = ELL[foot]; Lbox = 16 * ell; h = Lbox / N
    s, m, I = tables(mem, ell)
    x1 = (np.arange(N) - N // 2) * h
    X, Y, Z = np.meshgrid(x1, x1, x1, indexing='ij')
    R = np.sqrt(X * X + Y * Y + Z * Z); Rs = np.where(R > 0, R, 1e-30)
    gk = GM * np.interp(R, s, m) / Rs**3
    Gx, Gy, Gz = gk * X, gk * Y, gk * Z + ge
    gmag = np.sqrt(Gx * Gx + Gy * Gy + Gz * Gz)
    f = nu(gmag / a0) - 1
    Px, Py, Pz = f * Gx, f * Gy, f * Gz
    rho = np.gradient(Px, h, axis=0) + np.gradient(Py, h, axis=1) + np.gradient(Pz, h, axis=2)
    del Px, Py, Pz
    kx = 2 * math.pi * np.fft.fftfreq(N, d=h)
    KX, KY, KZ = np.meshgrid(kx, kx, kx, indexing='ij')
    qk = np.sqrt(KX**2 + KY**2 + KZ**2) * ell
    del KX, KY, KZ
    rt = np.real(np.fft.ifftn(np.fft.fftn(rho) * Fhat(mem, qk)))
    shell = (R >= ell) & (R <= 4 * ell)
    imin = np.argmin(np.where(shell, rt, np.inf))
    rmin = float(rt.flat[imin])
    yloc = float(gmag.flat[imin] / a0); tr, rd = resp(yloc)
    # KL: at (4 ell, 0, 0)
    i4 = N // 2 + int(round(4 * ell / h)); j0 = N // 2
    ye = ge / a0; lam = ye * (-0.5 / ye**2 / np.sqrt(0.25 + 1 / ye))
    lin = lam * GM / (4 * ell)**3
    return dict(mem=mem, foot=foot, ge=ge, N=N, rho_min_shell=rmin, rho_max_shell=float(rt[shell].max()),
                negfrac_shell=float((rt[shell] < 0).mean()), r_min=float(R.flat[imin] / ell),
                costh_min=float(Z.flat[imin] / max(R.flat[imin], 1e-30)), w_max=float(max(tr, rd)),
                rho_4ell_eq=float(rt[i4, j0, j0]), lin_4ell_eq=float(lin), lam=float(lam))


def rates(rho_neg, w, mem, ell):
    """WKB growth rates (s^-1) at q = k ell; mu = 0 and P9."""
    outd = {}
    G0 = math.sqrt(abs(rho_neg) / w)
    outd['unfiltered'] = G0
    for qv in (1, 10, 100, 1000):
        Fq = float(Fhat(mem, qv)); k = qv / ell
        g0 = G0 / Fq if Fq > 0 else float('inf')
        c = -k**2 * (k**2 * w * Fq**2 + Fq**2 * MU_P9**2 * w + MU_P9**2) / (Fq**2 * MU_P9**2 * w - k**2 + MU_P9**2)
        gP9 = math.sqrt(abs(rho_neg) * k**2 / c) if c > 0 else None
        outd[f'q{qv}'] = dict(mu0=g0, P9=gP9, P9_note=None if c > 0 else 'k below the P9 pole (dust Jeans branch, not graded)')
    return outd


def main():
    t0 = time.time(); res = dict(mutate=MUT, B1=[], B2=[], controls={})
    P(f"SFR1 sfr1_modes.py {'MUTATE (filter dropped from the kinetic form)' if MUT else ''}")
    P("ell: canonical 6.49 kAU, alt 7.50 kAU (FITTED, SFA1's GA points)" if not A1 else ("ADDENDUM A1: GA, ell 6.978 kAU on both footings (FITTED, SFA1 A1)" if not A1B else "ADDENDUM A1 extension: GA, ell 6.732 kAU canonical, 7.105 kAU alt (FITTED)"))
    # KI (a): GMA1's own K1 cell
    B = gm.build('canonical', 0.1, 0, 100, 'K1'); RT, _ = gm.trial_quotient(B, 'canonical', 0.1)
    ref = json.load(open(os.path.join(HERE, '..', 'GMA1_c5_shell_global_modes', 'parts', 'K1_canonical_e0.1_l0_N100.json')))['R_T']
    kia = abs(RT - ref) / abs(ref)
    P(f"KI(a) GMA1 K1 rebuilt: R_T {RT:.10f} vs stored {ref:.10f}, rel {kia:.1e}  -> {'PASS' if kia < 1e-10 else 'FAIL'}")
    res['controls']['KI_a'] = dict(R_T=RT, stored=ref, rel=kia, ok=kia < 1e-10)
    for foot in ('canonical', 'alt'):
        o, _ = b1_cell('ID', foot, 0, 1200, kin_filter=True)
        kib = abs(o['R_T'] - o['w_ell']) / o['w_ell']
        P(f"KI(b) {foot} F = 1 on SFR1's grid: R_T {o['R_T']:.4f} vs w(ell) {o['w_ell']:.4f}, rel {kib:.2e} -> {'PASS' if kib < 0.02 else 'FAIL'}; nneg {o['nneg_HF']}")
        res['controls'][f'KI_b_{foot}'] = dict(R_T=o['R_T'], w=o['w_ell'], rel=kib, ok=kib < 0.02 and o['nneg_HF'] == 0)
    # B1
    P("\nB1 isolated 1 Msun (rho~ in s^-2):")
    kc_ok = True; kn_ok = True
    for foot in ('canonical', 'alt'):
        for mem in MEMBERS:
            for l in range(4):
                o, _ = b1_cell(mem, foot, l, 1200, kin_filter=not MUT)
                o6, _ = b1_cell(mem, foot, l, 600, kin_filter=not MUT)
                o['KN'] = abs(o['R_T'] - o6['R_T']) / abs(o6['R_T'])
                kc = (o['nneg_HF'] == o['nneg_H0']); kc_ok &= kc; kn_ok &= o['KN'] < 0.01
                res['B1'].append(o)
                P(f"  {foot:9s} {mem} l{l}: R_T {o['R_T']:.4e} (KN {o['KN']:.1e}) nneg(H_F,L) {o['nneg_HF']} nneg(H0,L) {o['nneg_H0']} "
                  f"bmin {o['bmin_HF']:+.2e} nneg(V) {o['nneg_V']} rho~ [{o['rho_min']:.2e}, {o['rho_max']:.2e}] rho_ph min {o['rho_ph_min']:.2e}"
                  + (f" omega2_min {o['omega2_min']:.2e}" if 'omega2_min' in o else ""))
    res['controls']['KC'] = kc_ok; res['controls']['KN'] = kn_ok
    P(f"KC congruence (nneg H_F = nneg H0 in every cell): {'PASS' if kc_ok else 'FAIL'}; KN (N 600 -> 1200 < 1 %): {'PASS' if kn_ok else 'FAIL'}")
    # KG
    kg_ok = True
    for foot in ('canonical', 'alt'):
        k = b1_plant(foot)
        ok = k['nneg_single'] >= 1 and k['nneg_double'] == 0
        kg_ok &= ok
        P(f"KG {foot}: planted F^ < 0 band ({k['n_modes_in_band']} grid modes): single-filter nneg {k['nneg_single']} (bmin {k['bmin_single']:+.2e}); "
          f"double F H0 F nneg {k['nneg_double']} (bmin {k['bmin_double']:+.2e}) -> {'PASS' if ok else 'FAIL'}")
        res['controls'][f'KG_{foot}'] = k
    res['controls']['KG'] = kg_ok
    # B2
    P("\nB2 1 Msun in a uniform field (rho~ on the shell ell <= r <= 4 ell):")
    kl_ok = True; conv_ok = True
    for foot in ('canonical', 'alt'):
        for mem in MEMBERS:
            for src, ge in GE.items():
                b = b2_cell(mem, foot, ge, 128); b96 = b2_cell(mem, foot, ge, 96)
                b['conv_sign_same'] = (b['rho_min_shell'] < 0) == (b96['rho_min_shell'] < 0)
                b['rho_min_96'] = b96['rho_min_shell']
                kl = abs(b['rho_4ell_eq'] / b['lin_4ell_eq'] - 1); b['KL'] = kl
                kl_ok &= kl < 0.15; conv_ok &= b['conv_sign_same']
                b['rates'] = rates(b['rho_min_shell'], b['w_max'], mem, ELL[foot]) if b['rho_min_shell'] < 0 else None
                b['src'] = src
                res['B2'].append(b)
                rt = b['rates']
                P(f"  {foot:9s} {mem} {src:6s}: rho~ min {b['rho_min_shell']:.3e} (N96 {b96['rho_min_shell']:.3e}) at r {b['r_min']:.2f} ell, cos {b['costh_min']:+.2f}; "
                  f"neg frac {b['negfrac_shell']:.2f}; KL {b['rho_4ell_eq']:.3e} vs lin {b['lin_4ell_eq']:.3e} ({kl:.1%}); w {b['w_max']:.3f}")
                if rt:
                    fm = lambda G_: (f"{1 / G_ / YR:.2e} yr" if G_ else "-")
                    P(f"      growth time: unfiltered {fm(rt['unfiltered'])}; filtered mu=0: q1 {fm(rt['q1']['mu0'])}, q10 {fm(rt['q10']['mu0'])}, "
                      f"q100 {fm(rt['q100']['mu0'])}; P9: q100 {fm(rt['q100']['P9'])}, q1000 {fm(rt['q1000']['P9'])}")
    res['controls']['KL'] = kl_ok; res['controls']['B2_conv'] = conv_ok
    P(f"KL (linear EFE tail at 4 ell, 15 %): {'PASS' if kl_ok else 'FAIL'}; B2 sign N96 vs N128: {'SAME' if conv_ok else 'DIFFERS'}")
    # G4, G5, G9
    P("\nG4 / G5 / G9 by scaling:")
    gmax, Tmax = 1e-8, 1e-20; kL = 2 * math.pi * 100 / C
    g4 = {}
    for foot in ('canonical', 'alt'):
        yv = gmax / A0[foot]; tr, rd = resp(yv)
        bnd = 2 * max(2 * tr, 2 * rd) * gmax**2 / (C**4 * kL**2) + Tmax**2 / (C**4 * kL**4)
        g4[foot] = bnd
        P(f"  G4 {foot}: |c_T - 1| <= {bnd:.2e} (line 7e-16) -> {'PASSES' if bnd < 7e-16 else 'FAILS'}")
    slip = 10 * GM / (C**2 * AU)
    P(f"  G5 both: |Phi - Psi|/Phi <= 10 GM/(c^2 AU) = {slip:.2e} (line 2.3e-5) -> {'PASSES' if slip < 2.3e-5 else 'FAILS'}")
    g9 = {}
    gN = GM / AU**2
    for foot in ('canonical', 'alt'):
        aph = max(o['rho0'] for o in res['B1'] if o['foot'] == foot) * AU / 3
        ae = 10 * aph / gN
        g9[foot] = dict(a_ph_earth=aph, alpha_equiv=ae)
        P(f"  G9 {foot}: a_ph(1 AU, worst member, isolated) {aph:.2e} m/s^2; alpha_equiv <= {ae:.2e} (alpha1 < 1e-4, alpha2 < 4e-7) -> "
          f"{'PASSES' if ae < 4e-7 else 'FAILS'}")
    res['G4'] = g4; res['G5'] = slip; res['G9'] = g9
    # words
    P("\nWORDS (G8 per member and footing):")
    ctrl_ok = (res['controls']['KI_a']['ok'] and res['controls']['KI_b_canonical']['ok'] and res['controls']['KI_b_alt']['ok']
               and kc_ok and kg_ok and kl_ok and kn_ok and conv_ok)
    words = {}
    for foot in ('canonical', 'alt'):
        for mem in MEMBERS:
            ghost = any(o['nneg_HF'] > 0 for o in res['B1'] if o['foot'] == foot and o['mem'] == mem)
            b1grow = any(o['nneg_V'] > 0 or o.get('omega2_min', 0) < 0 for o in res['B1'] if o['foot'] == foot and o['mem'] == mem)
            b2neg = any(b['rho_min_shell'] < 0 for b in res['B2'] if b['foot'] == foot and b['mem'] == mem)
            unbounded = (not MUT) and (b2neg or b1grow)
            wd = 'NOT EVALUABLE' if not ctrl_ok else 'GHOST' if ghost else 'UNSTABLE' if unbounded else 'HEALTHY'
            words[f'{foot}_{mem}'] = dict(word=wd, ghost=ghost, b1_growth=b1grow, b2_rho_negative=b2neg)
            P(f"  {foot:9s} {mem}: G8 {wd}  (ghost {ghost}; B1 growth {b1grow}; B2 rho~ < 0 {b2neg}"
              + ("; bounded rate only, kinetic unfiltered" if MUT and b2neg else "") + ")")
    res['words'] = words; res['controls_ok'] = ctrl_ok
    P(f"\n({time.time() - t0:.0f} s)")
    tag = ('_A1b' if A1B else '_A1' if A1 else '') + ('_MUTATE' if MUT else '')
    json.dump(res, open(os.path.join(HERE, f'sfr1{tag}.json'), 'w'), indent=1, default=float)
    open(os.path.join(HERE, f'sfr1_modes{tag}.out'), 'w').write("\n".join(lines) + "\n")


if __name__ == '__main__':
    main()
