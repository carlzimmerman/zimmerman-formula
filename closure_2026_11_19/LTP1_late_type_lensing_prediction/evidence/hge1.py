"""HGE1: can measured hot gas lift the law onto KiDS's early types? (scratch; criteria HGE1_FROZEN_CRITERIA.md)"""
import hashlib
src = open("ilc1.py").read().split("# ---------------------------------------------------------------- run")[0]
src = src.replace('os.path.dirname(os.path.abspath(__file__))', 'os.path.dirname(os.path.abspath("ilc1.py"))')
exec(src)
OUT.clear(); CHK.clear()
P("HGE1 criteria sha256 " + hashlib.sha256(open("HGE1_FROZEN_CRITERIA.md", "rb").read()).hexdigest())
BETA, RC, RVIR = 0.43, 5 * kpc, 200 * kpc
KS = (1, 2, 3)
FGRID = np.array([0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6])
WIN = (10 ** -0.05, 10 ** 0.05)
CEIL100 = 9.0e10; STACK_HI = 1.8e11

# ---- gas: beta-model cumulative shape on a radius grid, normalised to 1 inside the cut
rgrid = np.logspace(np.log10(0.01 * kpc), np.log10(1e5 * kpc), 3000)
def gas_shape(rc, rcut, beta=BETA):
    dens = (1 + (rgrid / rc) ** 2) ** (-1.5 * beta) * (rgrid <= rcut)
    dm = 4 * np.pi * rgrid ** 2 * dens
    cum = np.concatenate([[0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(rgrid))])
    cum += 4 * np.pi * rgrid[0] ** 3 / 3                 # inner sphere at the core density
    return cum / np.interp(rcut, rgrid, cum)
# K1: beta = 2/3 closed form  M(<r) ∝ x - arctan(x)
x = rgrid / RC; sh = gas_shape(RC, 1e9 * kpc, beta=2 / 3)
ref = (x - np.arctan(x)) / np.interp(1e9 * kpc, rgrid, x - np.arctan(x))
sel = (rgrid > 0.5 * kpc) & (rgrid < 1e4 * kpc)
d1 = float(np.max(np.abs(sh[sel] / ref[sel] - 1)))
check("K1 beta-model mass integral vs the beta = 2/3 closed form", d1 < 2e-3, f"max relative difference {d1:.1e}")

# ---- law profile and projection for one (Mgal, Mgas, shape)
Rg = np.logspace(np.log10(5 * kpc), np.log10(3.2 * Mpc), 90)
ug = np.concatenate([[0.0], np.logspace(-5, 4.5, 700)])          # u / R
def project(Mgal, Mgas, shape, a0):
    Mb = Mgal + Mgas * shape
    gN = G * Mb / rgrid ** 2
    g = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
    Md = g * rgrid ** 2 / G
    lr = np.log(rgrid); dMdr = np.gradient(Md, rgrid)
    ct = dMdr[-1]; rmax = rgrid[-1]
    out = np.empty(len(Rg))
    for i, R in enumerate(Rg):
        u = ug * R; r = np.sqrt(R * R + u * u)
        dm = np.interp(np.log(r), lr, dMdr, right=ct)
        sig = np.trapz(dm / (2 * np.pi * r * r), u) + ct / (2 * np.pi * rmax) * 0      # tail beyond u_max below
        um = u[-1]; sig += ct / (2 * np.pi) * (np.pi / 2 - np.arctan(um / R)) / R       # analytic tail, dm = ct
        outer = np.trapz(dm * (1 - u / r) * (u / r), u) + ct * R * R / (2 * um)
        m2d = np.interp(np.log(R), lr, Md) + outer
        out[i] = 4 * G * (m2d / (np.pi * R * R) - sig)
    return out
# check the projection against ILC1's law table for a point mass
F0 = project(1e11 * Msun, 0.0, np.zeros_like(rgrid), A0["canonical"])
rM = np.sqrt(G * 1e11 * Msun / A0["canonical"])
Fil = A0["canonical"] * np.exp(np.interp(np.log(Rg / rM), np.log(LX), np.log(LF)))
d2 = float(np.max(np.abs(F0 / Fil - 1)))
check("K0 general projection reproduces ILC1's point-mass law profile (5 kpc - 3.2 Mpc)", d2 < 5e-3, f"max relative difference {d2:.1e}")
# K3: tiny-core gas inside a tiny cut behaves as a bigger point mass
Ft = project(1e11 * Msun, 1e11 * Msun, gas_shape(1e-3 * kpc, 0.05 * kpc), A0["canonical"])
Fp = project(2e11 * Msun, 0.0, np.zeros_like(rgrid), A0["canonical"])
d3 = float(np.max(np.abs(Ft / Fp - 1)))
check("K3 point-like gas equals a bigger point mass", d3 < 5e-3, f"max relative difference {d3:.1e}")

# ---- tables over (log Mgal, q = Mgas / Mgal) per k and footing
LMG = np.arange(9.4, 11.95, 0.1); QG = np.array([0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8])
TAB = {}
for f in A0:
    for k in KS:
        shp = gas_shape(RC, k * RVIR)
        T = np.empty((len(LMG), len(QG), len(Rg)))
        for i, lm in enumerate(LMG):
            for j, q in enumerate(QG):
                T[i, j] = project(10 ** lm * Msun, q * 10 ** lm * Msun, shp, A0[f])
        TAB[(f, k)] = np.log(T)
P(f"tables built: {len(LMG)} x {len(QG)} x {len(Rg)} per (footing, k)")
lRg = np.log(Rg)
def cells_gas(f, k, mask, fgas):
    R, ok = nodes(Mg[mask]); n = int(mask.sum())
    lmg = np.log10(Mg[mask] / Msun); q = fgas * 10 ** logMs[mask] / (Mg[mask] / Msun)
    i = np.clip(np.searchsorted(LMG, lmg) - 1, 0, len(LMG) - 2); ti = (lmg - LMG[i]) / (LMG[i + 1] - LMG[i])
    j = np.clip(np.searchsorted(QG, q) - 1, 0, len(QG) - 2); tj = (q - QG[j]) / (QG[j + 1] - QG[j])
    lR = np.log(R).reshape(n, -1)
    a = np.clip(np.searchsorted(lRg, lR) - 1, 0, len(Rg) - 2); ta = (lR - lRg[a]) / (lRg[a + 1] - lRg[a])
    T = TAB[(f, k)]; acc = 0
    for di, wi in ((0, 1 - ti), (1, ti)):
        for dj, wj in ((0, 1 - tj), (1, tj)):
            row = T[i + di, j + dj]                                  # (n, nR)
            v0 = np.take_along_axis(row, a, 1); v1 = np.take_along_axis(row, a + 1, 1)
            acc = acc + (wi * wj)[:, None] * ((1 - ta) * v0 + ta * v1)
    return cellmean(np.exp(acc).reshape(R.shape), ok)

sets = {"early": hf & (typ == 1), "late": hf & (typ == 0)}
DC_ = {s: stack(m)[:2] for s, m in sets.items()}
Acurve = {}
for f in A0:
    for k in KS:
        for s, m in sets.items():
            D, C = DC_[s]; As = []
            for fg in FGRID:
                M = stack(m, cells_gas(f, k, m, fg))[2]
                A, x2, sA = fit(D, C, M); As.append((A, x2, sA))
            Acurve[(f, k, s)] = np.array(As)
# K2: f = 0 reproduces ILC1
ilc = {"early": 1.75, "late": 1.02}
d4 = max(abs(Acurve[("canonical", 1, s)][0, 0] - ilc[s]) for s in sets)
check("K2 f = 0 reproduces ILC1's law amplitudes (1.75 early / 1.02 late) to 0.01", d4 < 0.01,
      f"early {Acurve[('canonical', 1, 'early')][0, 0]:.3f}, late {Acurve[('canonical', 1, 'late')][0, 0]:.3f}")

# M3 parity bound
rng = np.random.default_rng(19)
LQ = rng.normal(1.1, 0.4, 2_000_000); LS = rng.normal(0.8, 0.5, 2_000_000); okp = (LQ > 0) & (LS > 0)
rat = np.sqrt(LQ[okp] / LS[okp]); PAR = float(np.quantile(rat, 0.95))
P(f"M3 parity: median M_QU/M_SF {np.median(rat):.2f}, 95 % upper {PAR:.2f}")

ffine = np.linspace(0, 6, 1201)
def interpA(c):
    return np.interp(ffine, FGRID, c[:, 0])
medMs = {s: float(np.median(10 ** logMs[m])) for s, m in sets.items()}
P(f"median M*: early {medMs['early']:.3e}, late {medMs['late']:.3e} Msun; lenses early {int(sets['early'].sum())}, late {int(sets['late'].sum())}")
labels = {}
for f in A0:
    P(f"\n=== {f}")
    g1k, g2k, g3k = {}, {}, {}
    for k in KS:
        AE = interpA(Acurve[(f, k, "early")]); AL = interpA(Acurve[(f, k, "late")])
        P(f"  k {k}: f      " + " ".join(f"{x:5.2f}" for x in FGRID))
        P(f"        A_early " + " ".join(f"{x:5.2f}" for x in Acurve[(f, k, 'early')][:, 0]) + f"   (+- {Acurve[(f, k, 'early')][0, 2]:.2f})")
        P(f"        A_late  " + " ".join(f"{x:5.2f}" for x in Acurve[(f, k, 'late')][:, 0]) + f"   (+- {Acurve[(f, k, 'late')][0, 2]:.2f})")
        P(f"        chi2_e  " + " ".join(f"{x:5.1f}" for x in Acurve[(f, k, 'early')][:, 1]))
        fneed = float(ffine[np.argmin(np.abs(AE - 1))]) if AE.min() <= 1 <= AE.max() else None
        if fneed is None:
            P("        early: A = 1 not reached on the grid"); g1k[k] = g3k[k] = False
        else:
            shp = gas_shape(RC, k * RVIR); frac100 = float(np.interp(100 * kpc, rgrid, shp))
            m100 = fneed * medMs["early"] * frac100; mtot = fneed * medMs["early"]
            g1k[k] = m100 <= CEIL100; g3k[k] = mtot <= STACK_HI
            P(f"        early f_need {fneed:.2f}: gas inside the cut {mtot:.2e}, inside 100 kpc {m100:.2e} Msun "
              f"(ceiling 9.0e10: {'PASS' if g1k[k] else 'FAIL'}; stack generous 1.8e11: {'PASS' if g3k[k] else 'FAIL'})")
        # G2 parity: exists fE, fL with both in window and fE <= PAR * fL
        inE = (AE >= WIN[0]) & (AE <= WIN[1]); inL = (AL >= WIN[0]) & (AL <= WIN[1])
        fE = ffine[inE]; fL = ffine[inL]
        g2 = bool(len(fE) and len(fL) and (np.any(fE == 0) and np.any(fL == 0) or (fL.max() > 0 and fE.min() <= PAR * fL.max())))
        g2k[k] = g2
        P(f"        windows: early f in {[round(float(fE.min()), 2), round(float(fE.max()), 2)] if len(fE) else 'none'}, "
          f"late f in {[round(float(fL.min()), 2), round(float(fL.max()), 2)] if len(fL) else 'none'}; parity (fE <= {PAR:.2f} fL): {'PASS' if g2 else 'FAIL'}")
    ok = all(CHK.values())
    if not ok: lab = "NO VERDICT"
    elif g1k[1] and g2k[1] and g3k[1]: lab = "GAS LIFTS THE LAW"
    elif all((not g1k[k]) or (not g2k[k]) for k in KS): lab = "GAS CANNOT LIFT THE LAW"
    else: lab = "NOT DECIDED"
    labels[f] = lab
    P(f"  ==> {f}: {lab}   (G1 {g1k}, G2 {g2k}, G3 {g3k})")
open("hge1.out", "w").write("\n".join(OUT) + "\n")
