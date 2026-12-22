"""NWT6 library: field solver for the three-potential subclass F = Q(a) + sigma |b - beta(a) a|^2, and Amendment 10's estimator.
Units G M = 1, a0 = 1, length r_M. a = grad psi (points away from the star), theta from the external ACCELERATION direction.
The estimator functions (oriented population, compositions, two-body quadrature, fit) are copied from HSX5's band solver."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "prep_2026", "gaia_dr4_prep"))
np.seterr(divide='ignore', over='ignore', invalid='ignore')   # Accelerate BLAS raises spurious flags in matmul; results are checked finite in the scripts
import wide_binary_pipeline as wbp  # noqa: E402  (the frozen estimator, read only)
G, MSUN, AU = 6.67430e-11, 1.98892e30, 1.495978707e11; GM = G * MSUN
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; PARK = 5.2e-27
FIELDS = (1.778, 1.90, 2.32)
BANDS = {("canonical", 1.778): (1.1614, 1.1814), ("canonical", 1.90): (1.1439, 1.1589), ("canonical", 2.32): (1.1089, 1.1189),
         ("alt", 1.778): (1.1917, 1.2267), ("alt", 1.90): (1.1792, 1.2067), ("alt", 2.32): (1.1292, 1.1567)}
PLAN = {"Mars": (1.5237, 1.40e-15), "Saturn": (9.5826, 6.9e-15)}

# ---------------------------------------------------------------- laws (nu - 1 without cancellation, and y nu')
class Law:
    def __init__(s, name): s.name = name
    def nu1(s, y):
        y = np.maximum(y, 1e-300)
        if s.name == "formB": q = 1 / y; return q / (0.5 + np.sqrt(0.25 + q))
        t = np.sqrt(y); return np.exp(-t) / (-np.expm1(-t))
    def nu(s, y): return 1 + s.nu1(y)
    def lam(s, y):                                       # y nu'(y)
        y = np.maximum(y, 1e-300)
        if s.name == "formB": return -(1 / y) / (2 * np.sqrt(0.25 + 1 / y))
        t = np.sqrt(y); return -0.5 * t * np.exp(-t) / np.expm1(-t) ** 2
    def ye(s, x):                                        # Newtonian from actual field
        if s.name == "formB": return x * x / (1 + x)
        from scipy.optimize import brentq
        return brentq(lambda y: y * float(s.nu(y)) - x, 1e-12, x)
FORMB, ROUTEA = Law("formB"), Law("routeA")

# ---------------------------------------------------------------- beta: beta(a) a = C a^p / (1 + (a/a1)^m)
class Beta:
    def __init__(s, C, a1, p, m, sigma): s.C, s.a1, s.p, s.m, s.sigma = C, a1, p, m, sigma
    def f(s, a): a = np.maximum(a, 1e-200); return s.C * a ** (s.p - 1) / (1 + (a / s.a1) ** s.m)
    def n(s, a): t = (np.maximum(a, 1e-200) / s.a1) ** s.m; return s.p - 1 - s.m * t / (1 + t)   # dln beta / dln a
    def __repr__(s): return f"C {s.C:.4g} a1 {s.a1:.4g} p {s.p:.4g} m {s.m:.4g} sigma {s.sigma:+d}"

def Tresp(law, be, a, s):
    """response of phi to a density wave, s = cos^2(angle to the field); u = -(transverse part of beta a), so -sigma J u = +sigma J P_T(beta a)"""
    t = law.nu(a) + law.lam(a) * s
    return t if be is None else t + be.sigma * (be.f(a) * be.n(a)) ** 2 * s * (1 - s)

class Grid:
    def __init__(s, nr=1000, nth=96, lmax=40, rmin=1e-4, rmax=3e3):
        s.r = np.geomspace(rmin, rmax, nr); s.h = math.log(s.r[1] / s.r[0]); s.lmax = lmax
        s.u, s.w = np.polynomial.legendre.leggauss(nth); s.sin = np.sqrt(1 - s.u ** 2)
        P = np.zeros((lmax + 1, nth)); P[0] = 1; P[1] = s.u
        for l in range(1, lmax): P[l + 1] = ((2 * l + 1) * s.u * P[l] - l * P[l - 1]) / (l + 1)
        D = np.zeros_like(P)
        for l in range(1, lmax + 1): D[l] = -s.sin * l * (s.u * P[l] - P[l - 1]) / (s.u ** 2 - 1)   # dP_l/dtheta
        s.P, s.D = P, D; s.l = np.arange(lmax + 1)[:, None]
    def moments(s, Wr, Wt):
        c = (np.arange(s.lmax + 1) + 0.5)[:, None]
        return c * ((s.P * s.w) @ Wr.T), c * ((s.D * s.w) @ Wt.T)
    def gradproj(s, Wr, Wt):
        """gradient part of the vector field W (decaying): grad X with lap X = div W, by moments of W itself (no derivative taken)"""
        W, w = s.moments(Wr, Wt); l, r, h = s.l, s.r, s.h; lam = 1.0 * l
        # scaled running integrals: I_in(r) = int_0^r (l W + w)(r'/r)^(l+2) dr'/r' ;  I_out(r) = int_r^inf ((l+1)W - w)(r/r')^(l-1) dr'/r'
        fi, fo = lam * W + w, (lam + 1) * W - w; di, do = np.exp(-h * (lam[:, 0] + 2)), np.exp(-h * (lam[:, 0] - 1))
        # product integration: the integrand is linear in ln r between nodes, the power is integrated exactly (a uniform field gives exactly zero)
        def wts(q):
            q = q[:, 0]; qs = np.where(q == 0, 1.0, q); e = -np.expm1(-qs * h); w1 = 1 / qs - e / (qs * qs * h); w0 = e / (qs * qs * h) - np.exp(-qs * h) / qs
            return np.where(q == 0, h / 2, w0), np.where(q == 0, h / 2, w1)
        i0, i1 = wts(lam + 2); o0, o1 = wts(lam - 1); Ii, Io = np.zeros_like(W), np.zeros_like(W)
        Ii[:, 0] = fi[:, 0] / (lam[:, 0] + 2)                                   # constant W inside the first radius
        for k in range(1, r.size): Ii[:, k] = di * Ii[:, k - 1] + i0 * fi[:, k - 1] + i1 * fi[:, k]
        for k in range(r.size - 2, -1, -1): Io[:, k] = do * Io[:, k + 1] + o0 * fo[:, k + 1] + o1 * fo[:, k]
        k2 = 2 * lam + 1; Xr = W - ((lam + 1) * Ii + lam * Io) / k2; Xt = (Ii - Io) / k2
        return s.P.T @ Xr, s.D.T @ Xt, Io, Xr, Xt
    # shapes: returned fields are (theta, r)

def nl_fields(g, ye):
    r = g.r[None, :]; u, sn = g.u[:, None], g.sin[:, None]
    ar = 1 / r ** 2 - ye * u; at = ye * sn * np.ones_like(r); return ar, at, np.hypot(ar, at)

def solve(g, law, ye, be=None, diag=False):
    """returns dict: Br(theta, r) = radial pull of phi (star part) times r^2; Q2 coefficient; radial multipoles of the extra field"""
    ar, at, A = nl_fields(g, ye); u, sn = g.u[:, None], g.sin[:, None]; n1 = law.nu1(A); ne = float(law.nu1(ye)) if ye > 0 else 0.0
    Wr, Wt = n1 * ar + ne * ye * u, n1 * at - ne * ye * sn                      # (nu - 1) a minus its uniform far value
    if be is not None:
        b, n = be.f(A), be.n(A); b0 = float(be.f(ye)) if ye > 0 else 0.0
        Sr, St = b * ar + b0 * ye * u, b * at - b0 * ye * sn
        Gr, Gt = g.gradproj(Sr.T, St.T)[:2]; ur, ut = Gr - Sr, Gt - St          # u = b - beta a (divergence-free)
        dot = (ar * ur + at * ut) / A ** 2; Er, Et = b * (ur + n * dot * ar), b * (ut + n * dot * at)      # J u
        Wr = Wr - be.sigma * Er; Wt = Wt - be.sigma * Et
    Xr, Xt, Io, xr, xt = g.gradproj(Wr.T, Wt.T)
    out = dict(Br=1 + Xr * g.r ** 2, Bt=Xt * g.r ** 2, xr=xr, xt=xt, W=(Wr, Wt)); r = g.r
    out["C2"] = -Io[2] / 5 / r                                                 # Phi_2 = C2 r^2 P2 (outer part), a function of r
    if diag and be is not None: out["u"] = (ur, ut); out["Smax"] = np.hypot(Sr, St)
    return out

def aqual(g, law, ye, it=400, relax=0.6, tol=1e-9):
    """one-field member: div[mu grad phi] = 4 pi G rho by Picard on the same projector"""
    xe = ye * float(law.nu(ye)); r = g.r[None, :]; u, sn = g.u[:, None], g.sin[:, None]; s0 = solve(g, law, ye); cr, ct = (s0["Br"] - 1) / r ** 2, s0["Bt"] / r ** 2
    Y = np.geomspace(1e-14, 1e10, 200001); lx = np.log(Y * law.nu(Y)); lm = np.log(law.nu1(Y) / law.nu(Y))        # 1 - mu
    om = lambda x: np.exp(np.interp(np.log(np.maximum(x, 1e-13)), lx, lm)); we = float(om(xe))
    for k in range(it):
        gr, gt = 1 / r ** 2 - xe * u + cr, xe * sn + ct; w = om(np.hypot(gr, gt))
        Xr, Xt, Io, xr, xt = g.gradproj((w * gr + we * xe * u).T, (w * gt - we * xe * sn).T); d = np.max(np.abs(Xr - cr)) / np.max(np.abs(cr))
        cr, ct = (1 - relax) * cr + relax * Xr, (1 - relax) * ct + relax * Xt
        if d < tol: break
    return dict(Br=1 + cr * r ** 2, Bt=ct * r ** 2, C2=-Io[2] / 5 / g.r, conv=d, it=k + 1)

def q2_si(g, sol, foot):
    """|Q2| = 3 C2 a0 / r_M at the origin and at Saturn's distance"""
    a0 = A0[foot]; rM = math.sqrt(GM / a0); C = sol["C2"]; rs = PLAN["Saturn"][0] * AU / rM
    return 3 * float(C[0]) * a0 / rM, 3 * float(np.interp(math.log(rs), np.log(g.r), C)) * a0 / rM

def planets(g, sol, foot):
    """monopole pull and the largest non-uniform l >= 1 pull at each planet, as parts of the line. For l = 1 the uniform (free-fall) part is the
    value at the smallest radius."""
    a0 = A0[foot]; rM = math.sqrt(GM / a0); lr = np.log(g.r); out = {}
    for nm, (R, line) in PLAN.items():
        q = math.log(R * AU / rM); f = lambda y: float(np.interp(q, lr, y)); m0 = f(sol["xr"][0]) * a0 / line
        l1 = max(abs(f(sol["xr"][1]) - sol["xr"][1][0]), abs(f(sol["xt"][1]) - sol["xt"][1][0])) * a0 / line
        l2 = max(abs(f(sol["xr"][2])), abs(f(sol["xt"][2]))) * a0 / line; out[nm] = dict(l0=m0, l1=l1, l2=l2)
    return out

# ---------------------------------------------------------------- Amendment 10's estimator, copied from the band solver
REG = {"canonical": 1.2139, "alt": 1.2592}; WA0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
Y_BENCH = np.array([3.162, 5.62, 10.0, 17.8, 31.6]); SEEDS = [4242, 1111, 2222, 3333, 5555, 7777]
def population(N, rng):
    M1 = rng.uniform(0.45, 1.25, N); q = rng.uniform(0.30, 1.00, N); M2 = np.clip(q * M1, 0.15, None); Mt = M1 + M2
    d = (rng.uniform(25. ** 3, 250. ** 3, N)) ** (1 / 3.); p = -0.6; lo, hi = (2 * 0.5) ** p, (30 * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * wbp.KAU; e = np.sqrt(rng.uniform(0, 1, N)); Ma = rng.uniform(0, 2 * np.pi, N); E = Ma.copy()
    for _ in range(60): E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n_ = np.sqrt(wbp.G * Mt * wbp.MSUN / a_sma ** 3); b_ = a_sma * np.sqrt(1 - e ** 2); xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n_ / (1 - e * np.cos(E)); vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N); ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw]); Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv; v3 = vxo * Pv + vyo * Qv; r3d = np.linalg.norm(r3, axis=0); s_proj = np.hypot(r3[0], r3[1]); g_true = wbp.G * Mt * wbp.MSUN / r3d ** 2
    eh = rng.standard_normal((3, N)); eh /= np.linalg.norm(eh, axis=0); psi = np.arccos(np.clip(np.sum(r3 * eh, axis=0) / r3d, -1, 1))
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.); G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, True) ** 2 + wbp.sigma_pm(G2, True) ** 2); splx = 1 / np.sqrt(wbp.sigma_plx(G1, True) ** -2 + wbp.sigma_plx(G2, True) ** -2)
    d_obs = 1000. / (1000. / d + splx * rng.standard_normal(N)); dk = d / 1000.; pmx, pmy = v3[0] / (4.74e3 * dk), v3[1] / (4.74e3 * dk)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N); s_obs = s_proj * (d_obs / d); M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > 2 * wbp.KAU) & (s_obs < 30 * wbp.KAU) & (d < 250.) & (np.maximum(G1, G2) < 17.) & (d_obs > 0) & (M_obs > 0.2))
    D = dict(pmx=pmx, pmy=pmy, npmx=npmx, npmy=npmy, d_obs=d_obs, s_obs=s_obs, M_obs=M_obs, g_true=g_true, psi=psi, Mt=Mt)
    D = {k: v[sel] for k, v in D.items()}; D["g_proj"] = wbp.G * D["M_obs"] * wbp.MSUN / D["s_obs"] ** 2; D["vc_obs"] = np.sqrt(D["g_proj"] * D["s_obs"]); return D
def vt_inj(p, g):
    k = 4.74e3 * (p['d_obs'] / 1000.); return np.hypot((g * p['pmx'] + p['npmx']) * k, (g * p['pmy'] + p['npmy']) * k) / p['vc_obs']

class Estimator:
    """one footing, one field; population, master and bias per seed built once, then any boost table is graded with the same noise"""
    def __init__(s, foot, field, seeds=(SEEDS[0],) + tuple(SEEDS)):
        # entry 0 replays the band solver's base run, entries 1-6 its six-seed battery (they differ only in how many bootstrap draws come before)
        wbp.GEXT_PHYS = field * 1e-10; s.foot, s.field, s.a0, s.S = foot, field, WA0[foot], []
        for i, sd in enumerate(seeds):
            rng = np.random.default_rng(sd + (0 if foot == "canonical" else 1)); pop = population(140000, rng)
            keep = rng.permutation(len(pop['pmx']))[:30000]; pop = {k: v[keep] for k, v in pop.items()}; pm = wbp.make_population(400000, rng, dr4=True)
            mod = wbp.model_medians(pm, s.a0, wbp.GRID, rng); gi = wbp.gamma_of_y(pop['g_true'] / s.a0, REG[foot], wbp.y_extN(s.a0))
            bias = s.fit(pop, gi, mod, rng) - REG[foot]
            for _ in range(2 if i == 0 else 1): s.fit(pop, gi, mod, rng)     # the record's other fits before the total-mass one (random draws only)
            s.S.append((pop, mod, bias, rng.bit_generator.state))
    def fit(s, pop, g, mod, rng):
        m, sg, _ = wbp.bin_medians(np.log10(pop['g_proj'] / s.a0), vt_inj(pop, g), boot=200, rng=rng); return float(wbp.fit_gamma(m, sg, mod, wbp.GRID)[0])
    def grade(s, g, Br, ftm=None, n=None):
        """[base run, six battery seeds] debiased gamma_v for a table Br(theta, r) on the grid g; ftm -> benchmark-corrected composition"""
        from scipy.ndimage import map_coordinates
        th = np.arccos(g.u)[::-1]; T = Br[::-1]; l0 = math.log(g.r[0]); out = []
        for pop, mod, bias, st in s.S[:n]:
            yt = np.maximum(pop['g_true'] / s.a0, 1e-12); x = np.clip((-0.5 * np.log(yt) - l0) / g.h, 0, g.r.size - 1); j = np.interp(pop['psi'], th, np.arange(th.size))
            B = map_coordinates(T, [j, x], order=1)
            if ftm is not None: B = 1 + (B - 1) / np.where(yt >= Y_BENCH[0], np.interp(np.log10(yt), np.log10(Y_BENCH), ftm), 1.0)
            rng = np.random.default_rng(); rng.bit_generator.state = st; out.append(s.fit(pop, np.sqrt(np.maximum(B, 0)), mod, rng) - bias)
        return np.array(out)

def f_tm(law):
    """two-body correction factor, isolated QUMOND quadrature, copied from the band solver (Part C2) with the law as input"""
    def exact(y_tot, q, nrho=480, nz=960):
        M1, M2 = 1 / (1 + q), q / (1 + q); r0 = np.sqrt(1 / y_tot); z1, z2 = -r0 / 2, r0 / 2; rmax = 3e3 * max(r0, 1.0); rho = np.geomspace(1e-3 * r0, rmax, nrho); zp = np.geomspace(1e-3 * r0, rmax, nz // 2)
        z = np.concatenate([-zp[::-1], zp]); R, Z = np.meshgrid(rho, z, indexing="ij"); a, b = Z - z1, Z - z2; s1, s2 = np.hypot(R, a), np.hypot(R, b)
        gr, gz = -(M1 * R / s1 ** 3 + M2 * R / s2 ** 3), -(M1 * a / s1 ** 3 + M2 * b / s2 ** 3); gm = np.hypot(gr, gz)
        Jrr = -(M1 * (1 / s1 ** 3 - 3 * R ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * R ** 2 / s2 ** 5)); Jzz = -(M1 * (1 / s1 ** 3 - 3 * a ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * b ** 2 / s2 ** 5))
        Jrz = -(M1 * (-3 * R * a / s1 ** 5) + M2 * (-3 * R * b / s2 ** 5)); dr, dz = (gr * Jrr + gz * Jrz) / gm, (gr * Jrz + gz * Jzz) / gm; S = -law.lam(gm) / gm * (dr * gr + dz * gz)
        def az(zs): k = (zs - Z) * R / np.maximum(R ** 2 + (zs - Z) ** 2, 1e-300) ** 1.5; return -0.5 * np.trapz(np.trapz(S * k, rho, axis=0), z)
        return float(law.nu1(y_tot)) / ((az(z1) - az(z2)) * r0 ** 2)
    return np.array([np.median([exact(y, q) for q in (0.3, 0.5, 0.7, 1.0)]) for y in Y_BENCH])   # the caller applies the record's floor of 1
