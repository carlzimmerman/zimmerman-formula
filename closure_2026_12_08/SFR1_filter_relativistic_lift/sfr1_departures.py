"""SFR1 departures D1-D3 (information beside the frozen words; see DEPARTURES.md). Adopts nothing.
D1: KN with a trial the grids resolve (sigma 0.2 ell in place of 0.05 ell; at N 600 the frozen trial has sigma/h = 0.75).
D2: KL on the UNFILTERED phantom density (the frozen KL compared the filtered rho~, which also carries the filter's
    spread of the positive inner phantom charge, so the 15 % line could not hold there by construction).
D3: rho~'s sign on a wider shell, 4 ell <= r <= 12 ell (box 32 ell; N 128 and 160), every member, both footings, Sun.
kappa = 1/2, 5.41 and ell FITTED.
"""
import os, sys, math, json
import numpy as np
FLAGS = [a for a in sys.argv[1:] if a in ('--a1', '--a1b')]
sys.argv = [sys.argv[0]] + FLAGS
TAG = ('_A1b' if '--a1b' in FLAGS else '_A1' if '--a1' in FLAGS else '')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sfr1_modes as S

lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)
res = {'D1': [], 'D2': [], 'D3': []}

# D1
import scipy.linalg as sla
for foot in ('canonical', 'alt'):
    for mem in S.MEMBERS:
        RT = {}
        for N in (600, 1200):
            o, (HFk, H0k, Lk, Q, q, Fmat, keep, H0) = S.b1_cell(mem, foot, 0, N)
            ell = S.ELL[foot]; r = np.linspace(0.02 * ell, 40 * ell, N)
            fT = (np.exp(-0.5 * ((r - ell) / (0.2 * ell))**2) * r)[keep]
            RT[N] = float(fT @ HFk @ fT / (fT @ Lk @ fT))
        ch = abs(RT[1200] - RT[600]) / abs(RT[600])
        res['D1'].append(dict(foot=foot, mem=mem, RT600=RT[600], RT1200=RT[1200], change=ch))
        P(f"D1 {foot:9s} {mem} l0: R_T(sigma 0.2 ell) N600 {RT[600]:.5e} N1200 {RT[1200]:.5e} change {ch:.2e} (> 0: {RT[1200] > 0})")


def field(mem, foot, ge, N, Lb):
    a0 = S.A0[foot]; ell = S.ELL[foot]; h = Lb * ell / N
    s, m, I = S.tables(mem, ell)
    x1 = (np.arange(N) - N // 2) * h
    X, Y, Z = np.meshgrid(x1, x1, x1, indexing='ij')
    R = np.sqrt(X * X + Y * Y + Z * Z); Rs = np.where(R > 0, R, 1e-30)
    gk = S.GM * np.interp(R, s, m) / Rs**3
    Gx, Gy, Gz = gk * X, gk * Y, gk * Z + ge
    f = S.nu(np.sqrt(Gx**2 + Gy**2 + Gz**2) / a0) - 1
    rho = np.gradient(f * Gx, h, axis=0) + np.gradient(f * Gy, h, axis=1) + np.gradient(f * Gz, h, axis=2)
    kx = 2 * math.pi * np.fft.fftfreq(N, d=h)
    KX, KY, KZ = np.meshgrid(kx, kx, kx, indexing='ij')
    rt = np.real(np.fft.ifftn(np.fft.fftn(rho) * S.Fhat(mem, np.sqrt(KX**2 + KY**2 + KZ**2) * ell)))
    return R, Z, rho, rt, h


# D2
for foot in ('canonical', 'alt'):
    ell = S.ELL[foot]; ge = S.GE['Sun']; ye = ge / S.A0[foot]; lam = -1 / (2 * ye * math.sqrt(0.25 + 1 / ye))
    R, Z, rho, rt, h = field('GA', foot, ge, 128, 16)
    j = 64; i = j + int(round(4 * ell / h))
    lin = lam * S.GM / (4 * ell)**3
    d = abs(rho[i, j, j] / lin - 1)
    res['D2'].append(dict(foot=foot, rho_unfilt=float(rho[i, j, j]), lin=lin, rel=d))
    P(f"D2 {foot}: unfiltered rho_ph at 4 ell, equator {rho[i, j, j]:.4e} vs linear {lin:.4e}: {d:.1%} (line 15 %: {'PASS' if d < 0.15 else 'FAIL'})")

# D3
for foot in ('canonical', 'alt'):
    for mem in S.MEMBERS:
        out = {}
        for N in (128, 160):
            R, Z, rho, rt, h = field(mem, foot, S.GE['Sun'], N, 32)
            ell = S.ELL[foot]
            sh = (R >= 4 * ell) & (R <= 12 * ell)
            imin = np.argmin(np.where(sh, rt, np.inf))
            out[N] = dict(rho_min=float(rt.flat[imin]), r=float(R.flat[imin] / ell),
                          cos=float(Z.flat[imin] / R.flat[imin]), negfrac=float((rt[sh] < 0).mean()))
        res['D3'].append(dict(foot=foot, mem=mem, N128=out[128], N160=out[160]))
        P(f"D3 {foot:9s} {mem}: rho~ min on [4, 12] ell: {out[128]['rho_min']:.3e} at r {out[128]['r']:.2f} ell cos {out[128]['cos']:+.2f} "
          f"neg frac {out[128]['negfrac']:.2f} | N160 {out[160]['rho_min']:.3e} neg frac {out[160]['negfrac']:.2f}")

json.dump(res, open(os.path.join(HERE, f'sfr1_departures{TAG}.json'), 'w'), indent=1, default=float)
open(os.path.join(HERE, f'sfr1_departures{TAG}.out'), 'w').write("\n".join(lines) + "\n")
