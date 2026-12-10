"""WEB1 core (FROZEN_CRITERIA.md, committed alone first): QUMOND on NFS1's periodic FFT box.
NFS1's `nfs1_core.py` (read-only) supplies the Box (Gaussian bodies, source mean removed, k-space derivatives, the
lens-centred flux mass from shell sums) and the isotropic-LOS projection `delta_sigma`. The only new physics line is
QUMOND's one pass: g = PL[nu(|g_N + e|) (g_N + e)], rho_eff = -div g / (4 pi G).
Units: Mpc, Msun, s. Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import importlib.util, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
_spec = importlib.util.spec_from_file_location(
    "nfs1_core", os.path.join(REPO, "closure_2026_11_19", "NFS1_neighbour_field_solve", "nfs1_core.py"))
N1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(N1); N1.WORKERS = 6
G = N1.G; MPC = N1.MPC; a0_mpc = N1.a0_mpc; delta_sigma = N1.delta_sigma; gauss_frac_inside = N1.gauss_frac_inside
law_Mdyn = N1.law_Mdyn


def make_box(L, N, a0, kind="law", sigma=None):
    b = N1.Box(L, N, a0, mu_kind=kind)
    if sigma is not None: b.sigma = sigma
    return b


def phase(box, pos, w):
    """sum_j w_j exp(-i k.x_j) on the rfft half grid."""
    ph = np.zeros(box.k2.shape, complex)
    for (x, y, z), ww in zip(pos, w):
        ph += ww * (np.exp(-1j * (box.kx * x)) * np.exp(-1j * (box.ky * y)) * np.exp(-1j * (box.kz * z)))
    return ph


def qumond(box, pos, mass, e_vec=(0.0, 0.0, 0.0)):
    """rho_eff(k) of QUMOND for Gaussian bodies (signed masses allowed; mean removed) in a uniform Newtonian field e
    (Mpc/s^2). kind 'newton' gives the Newtonian rho (K2)."""
    rk = np.exp(-0.5 * box.k2 * box.sigma ** 2) * phase(box, pos, mass); rk[0, 0, 0] = 0.0
    coef = 4 * np.pi * G * rk * box.inv_dk2
    gN = np.stack([box.to_real(1j * d * coef) for d in (box.dx_, box.dy_, box.dz_)])
    del coef
    for i in range(3): gN[i] += e_vec[i]
    F = gN if box.mu_kind == "newton" else box.nu_apply(gN)
    del gN
    divk = 1j * (box.dx_ * box.to_k(F[0]) + box.dy_ * box.to_k(F[1]) + box.dz_ * box.to_k(F[2]))
    del F
    return -divk / (4 * np.pi * G)


def flux_M(box, Fk, r, pos=None, w=None):
    """lens-centred (origin) flux mass M(<r) of the field whose rho_eff(k) is Fk, optionally translated by phases."""
    if pos is None:
        S = box.shell_sums(Fk)
    else:
        S = np.bincount(box.n2.ravel(), weights=(box.hw * (Fk * phase(box, pos, w)).real).ravel(), minlength=box.n2max + 1)
    return box.flux_mass(S, r)


def deproj_matrix(edges):
    """NFS1's frozen isotropic shell -> annulus projection matrix for arbitrary edges."""
    n = len(edges) - 1
    def Fin(s, r): return np.where(r <= s, 1.0, 1 - np.sqrt(np.maximum(0, 1 - (s / r) ** 2)))
    Pm = np.zeros((n, n))
    for j in range(n):
        rr = np.linspace(edges[j], edges[j + 1], 400); wq = rr ** 2 / np.trapz(rr ** 2, rr)
        for i in range(n):
            Pm[i, j] = np.trapz(wq * (Fin(edges[i + 1], rr) - Fin(edges[i], rr)), rr)
    return Pm


def draw_bodies(dM, pmf, MC, edges, rng):
    """NFS1's `draw`: signed Poisson bodies per 3-D shell. Returns positions, mass-bin index, sign."""
    pos, mb_all, sg = [], [], []
    for j in range(len(edges) - 1):
        mbar = float((pmf[j] * MC).sum())
        if mbar <= 0: continue
        n = rng.poisson(abs(dM[j]) / mbar)
        if n == 0: continue
        mb = rng.choice(len(MC), size=n, p=pmf[j])
        u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        r = (edges[j] ** 3 + rng.random(n) * (edges[j + 1] ** 3 - edges[j] ** 3)) ** (1 / 3)
        for k in range(n):
            pos.append(tuple(u[k] * r[k])); mb_all.append(int(mb[k])); sg.append(float(np.sign(dM[j])))
    return pos, mb_all, sg
