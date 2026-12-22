#!/usr/bin/env python3
"""OVL1 light, part 2 (FROZEN_CRITERIA_LIGHT.md sections 3 to 5, repaired as section 7 says): raw KiDS-Legacy cosmic shear and Planck PR4 lensing against the web's pull on light.
    nice -n 5 python3 -B ovl1_light.py [MUTATE] [only=first,L1,...] -> ovl1_light[_MUTATE].out, .json      (ovl1_web.py runs first; only= is for trials and writes ovl1_light_trial.*)
Own code. Matter power: HMcode-2020 with free feedback. The light power is R(k, z) times it. R: ovl1_web.py. The survey's files are only read. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. MUTATE: the extra pull on light is switched off (R = 1) and the first equation's word must change, exit 1."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, astropy.io.fits as fits
from scipy.optimize import minimize
from scipy.special import jv
HERE = os.path.dirname(os.path.abspath(__file__)); C = os.path.join(HERE, "cache_light"); MUT = "MUTATE" in sys.argv[1:]; ONLY = next((q[5:].split(",") for q in sys.argv[1:] if q.startswith("only=")), None); EXT = os.path.join(HERE, "..", "..", "..", "_external_data"); LEG = os.path.join(EXT, "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release"); PR4 = os.path.join(EXT, "cmb_lensing_raw", "planck_PR4_lensing", "planckpr4lensing", "data_pr4"); OUT, RES, BAD, T0 = [], {}, [], time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n]); return ok
h, ob, oc, ns, S8 = 0.6736, 0.02237, 0.1200, 0.965, 0.811; Om = (ob + oc + 0.06 / 93.14) / h ** 2; CH = 2997.92458 / h; FEET = ("canonical", "alt")                       # lengths in Mpc
Z = np.linspace(0.005, 3.5, 300); a_ = 1 / (1 + Z); LN = np.geomspace(1, 1e5, 140); SG, TG, KG = np.round(np.arange(0.40, 1.101, 0.05), 2), (7.3, 7.8, 8.3), np.geomspace(1e-4, 200, 400); ZT = np.r_[np.linspace(0, 1.2, 13), 1.5, 2.0, 2.7, 3.5]
E = lambda z: np.sqrt(Om * (1 + z) ** 3 + 1 - Om); fine = np.linspace(0, 3.5, 7001); ch = np.r_[0, np.cumsum(0.5 * (1 / E(fine[1:]) + 1 / E(fine[:-1])) * np.diff(fine))] * CH; CHI = np.interp(Z, fine, ch); WZ = np.gradient(Z)
def camb_table():
    """matter power on (sigma8, feedback, z, k); last feedback entry = none"""
    fn = os.path.join(C, "hmcode.npz")
    if os.path.exists(fn): q = np.load(fn); return q["P"], q["cl"], q["D"]
    import camb
    p = camb.CAMBparams(); p.set_cosmology(H0=100 * h, ombh2=ob, omch2=oc, mnu=0.06, omk=0); p.InitPower.set_params(ns=ns, As=2.1e-9); p.set_matter_power(redshifts=list(ZT[::-1]), kmax=60.0, nonlinear=True); p.NonLinearModel.set_params(halofit_version="mead2020"); r = camb.get_transfer_functions(p); r.calc_power_spectra(r.Params); s0 = r.get_sigma8_0(); T = np.zeros((len(SG), len(TG) + 1, len(ZT), len(KG))); D = np.array(r.get_sigma8())[::-1] / s0
    for i, s in enumerate(SG):
        r.Params.InitPower.set_params(ns=ns, As=2.1e-9 * (s / s0) ** 2)
        for j, t in enumerate(TG + (None,)):
            r.Params.NonLinearModel.set_params(**(dict(halofit_version="mead2020") if t is None else dict(halofit_version="mead2020_feedback", HMCode_logT_AGN=t))); r.calc_power_spectra(r.Params); f = r.get_matter_power_interpolator(nonlinear=True, hubble_units=False, k_hunit=False, extrap_kmax=250.0); T[i, j] = f.P(ZT, KG)
    p.InitPower.set_params(ns=ns, As=2.1e-9 * (S8 / s0) ** 2); p.set_for_lmax(2600, lens_potential_accuracy=1); cl = camb.get_results(p).get_lens_potential_cls(2500)[:, 0]; np.savez(fn, P=T, cl=cl, D=D); return T, cl, D
PT, CLPP, DT = camb_table(); LNP = np.log(PT); DZ = np.interp(Z, ZT, DT)
KK = (LN[:, None] + 0.5) / CHI[None]; ik = np.clip(np.interp(np.log(KK), np.log(KG), np.arange(len(KG))), 0, len(KG) - 1.001); iz = np.clip(np.interp(Z, ZT, np.arange(len(ZT))), 0, len(ZT) - 1.001)
def on(T2, ik=ik, iz=iz): i, j = ik.astype(int), np.broadcast_to(iz.astype(int), ik.shape); u, v = ik - i, np.broadcast_to(iz, ik.shape) - j; return (1 - v) * ((1 - u) * T2[j, i] + u * T2[j, i + 1]) + v * ((1 - u) * T2[j + 1, i] + u * T2[j + 1, i + 1])
ONL = np.array([[on(LNP[i, j]) for j in range(4)] for i in range(len(SG))])                                                                             # ln P on the Limber grid
def pmat(s8, t):
    x = np.clip(np.interp(s8, SG, np.arange(len(SG))), 0, len(SG) - 1.001); i = int(x); u = x - i
    if t is None: return np.exp((1 - u) * ONL[i, 3] + u * ONL[i + 1, 3])
    y = min(max((t - 7.3) / 0.5, 0), 1.999); j = int(y); v = y - j; return np.exp((1 - u) * ((1 - v) * ONL[i, j] + v * ONL[i, j + 1]) + u * ((1 - v) * ONL[i + 1, j] + v * ONL[i + 1, j + 1]))
# ---- survey
F = fits.open(os.path.join(LEG, "data", "KiDS_Legacy_xipm.fits")); ROW = [(s, int(q["BIN1"]) - 1, int(q["BIN2"]) - 1, int(q["ANGBIN"]) - 1, float(q["ANG"]), float(q["VALUE"])) for s, e in ((0, "xiP"), (1, "xiM")) for q in F[e].data]; EDGE = np.geomspace(2, 300, 10); KEEP = np.array([r[4] >= 2 if r[0] == 0 else r[4] >= 4 for r in ROW]); DAT, COV = np.array([r[5] for r in ROW]), np.array(F["COVMAT"].data, float); NZ = F["NZ_SOURCE"].data; ZM = np.array(NZ["Z_MID"], float); NB = 6; NOFZ = [np.array(NZ[f"BIN{i + 1}"], float) for i in range(NB)]
SH = np.linalg.cholesky(np.loadtxt(os.path.join(LEG, "data", "Nz_covariance.txt"))); MU = [float(l.split()[3]) for l in open(os.path.join(LEG, "chains_and_config_files", "xipm", "KiDS_Legacy_priors.ini")) if l.startswith("uncorr_bias")]; MU = np.array(MU); PAIR = [(i, j) for i in range(NB) for j in range(i, NB)]; IP = np.array([PAIR.index((min(r[1], r[2]), max(r[1], r[2]))) for r in ROW]); IA = np.array([r[3] for r in ROW]); IS = np.array([r[0] for r in ROW])
lf = np.geomspace(1, 1e5, 45000); tap = np.where(lf < 5e4, 1, 0.5 * (1 + np.cos(np.pi * (lf - 5e4) / 5e4))); pos = np.interp(np.log(lf), np.log(LN), np.arange(len(LN))); i0 = np.minimum(pos.astype(int), len(LN) - 2); MI = np.zeros((len(lf), len(LN))); MI[np.arange(len(lf)), i0] = (1 - pos + i0) * (LN[i0] / lf) ** 2; MI[np.arange(len(lf)), i0 + 1] = (pos - i0) * (LN[i0 + 1] / lf) ** 2
def hank(nu):
    H = []
    for lo, hi in zip(EDGE[:-1], EDGE[1:]): th = np.linspace(lo, hi, 40) * math.pi / 10800; w = th / th.sum(); H.append(((w[:, None] * jv(nu, lf[None] * th[:, None])).sum(0) * lf * np.gradient(lf) / (2 * math.pi) * tap) @ MI)
    return np.array(H)
HP, HM = hank(0), hank(4); KER = np.where(CHI[None] > CHI[:, None], (CHI[None] - CHI[:, None]) / CHI[None], 0) * WZ[None]; PRE = 1.5 * Om / CH ** 2 * CHI / a_; JAC = CH / E(Z)
GIR = None
def model(x, A, Pm, R):
    """xi+- of every row. x: six decorrelated shifts, A: alignment amplitude, Pm: matter power, R: light over matter on the Limber grid"""
    d = SH @ x; q, I = np.zeros((NB, len(Z))), np.zeros((NB, len(Z)))
    for i in range(NB): n = np.interp(Z - d[i], ZM, NOFZ[i], left=0, right=0); n = n / (n * WZ).sum(); q[i] = PRE * (KER @ n); I[i] = n / JAC
    W = Pm * (JAC * WZ / CHI ** 2)[None]; g = -0.0134 * Om / DZ * I; sr = np.sqrt(R) if GIR is None else GIR; GG = np.einsum("lj,aj,bj->lab", W * R, q, q); GI = np.einsum("lj,aj,bj->lab", W * sr, q, g); II = np.einsum("lj,aj,bj->lab", W, g, g); T = GG + A * (GI + GI.transpose(0, 2, 1)) + A * A * II; Cl = np.array([T[:, i, j] for i, j in PAIR]); return np.where(IS == 0, (Cl @ HP.T)[IP, IA], (Cl @ HM.T)[IP, IA])
def fit(R, free=False, wide=1.0, ia=True, keep=KEEP, scale=1.0, data=DAT, full=False):
    CI = np.linalg.inv(COV[np.ix_(keep, keep)]) / scale; lo = np.r_[MU - 5 * wide, -6, 7.3, 0.4]; hi = np.r_[MU + 5 * wide, 6, 8.3, 1.1]; best = None
    def f(x): r = (data - model(x[:6], x[6] if ia else 0.0, pmat(x[8], x[7]), R))[keep]; return float(r @ CI @ r) + float((((x[:6] - MU) / wide) ** 2).sum()) + (0 if free else ((x[8] - S8) / 0.02) ** 2)
    for A0, s0 in ((0.5, S8), (0.0, 0.6)) if free else ((0.5, S8), (-0.5, S8)):
        r = minimize(f, np.r_[MU, A0, 7.8, s0], method="L-BFGS-B", bounds=list(zip(lo, hi)), options=dict(maxiter=300, ftol=1e-10))
        if best is None or r.fun < best.fun: best = r
    x = best.x; return dict(chi2=float(best.fun), sigma8=float(x[8]), logT=float(x[7]), A=float(x[6]), shift=float(np.abs((x[:6] - MU) / wide).max()), **(dict(model=model(x[:6], x[6] if ia else 0.0, pmat(x[8], x[7]), R)) if full else {}))
def klass(d, rob): return "EXCLUDED" if d >= 9 and min(rob) >= 9 else "TENSION" if d >= 4 else "CONSISTENT" if d < 4 and max(rob) < 9 else "NOT DIAGNOSTIC"
# ---- the web's R(k, z)
LINT = {}
for l in open(os.path.join(HERE, "ovl1_growth.out")):
    if l.startswith("[") and " n  8 " in l and " z " in l and "ordinary" in l and "rms cold" in l:
        ft = l[1:l.index("]")]; z = float(l.split(" z ")[1].split(":")[0])
        for part in l.split(": ", 1)[1].split(" | ")[0].split("; "): LINT[ft, float(part.split(":")[0].split()[1]), z] = float(part.split("ordinary ")[1].split(",")[0])
def web(run, foot, seed, L=120):
    for t in ("", "_64", "_32"):
        f = os.path.join(C, f"R_{run}_{foot}_{L}_{seed}{t}.json")
        if os.path.exists(f): q = json.load(open(f)); [v.__setitem__("top", 0.6 * math.pi * q["N"] / L) for v in q["z"].values()]; return q["z"]
def Rtab(run, foot, seeds=(11, 12), low=False, cross=False):
    """ln R on (z, k): 120 Mpc box, mean over the webs, held above k 2 (64^3 meshes: above k 1, 0.6 of their grid limit); z > 1.1: the lane's linear web for the first equation, dying out by z 2.2 for the others. Below the box the extra is held flat for the long ranges (open, g runs) and for the L and K runs, and falls as k^2 for the others. low: none there for the L and K runs. cross: ln of the solved cross response (light with Newton's pull) in place of ln R"""
    W = [web(run, foot, q) for q in seeds]; zs = sorted(float(z) for z in W[0]); kk = np.geomspace(0.004, 200, 160); T = []
    for z in zs:
        L = []
        for w in W: a = w[f"{z:g}"]; k = np.array(a["k"]); v = a["T"] if cross else a["R"]; r = np.interp(np.log(np.minimum(kk, min(2.0, a["top"]))), np.log(k), np.log(np.maximum(v, 1e-3))); L.append(np.where(kk < k[0], 0.0 if low else np.log1p(np.expm1(math.log(v[0])) * (kk / k[0]) ** (0 if run == "open" or run[0] in "LKg" else 2)), r))
        T.append(np.mean(L, 0))
    if run == "first":
        for z in (1.6, 2.2): T.append(np.interp(np.log(kk), np.log([0.05, 0.2, 1.0, 3.0]), [(1 if cross else 2) * math.log(LINT[foot, k, z]) for k in (0.05, 0.2, 1.0, 3.0)])); zs.append(z)
    else: T.append(np.zeros(len(kk))); zs.append(2.2)                                                                                              # no linear table for these: the extra dies out by z 2.2, kind to them (without a range term it would stay)
    return np.array(zs + [3.2]), kk, np.array(T + [np.zeros(len(kk))])
def Rgrid(run, foot, seeds=(11, 12), K=KK, Zg=Z, low=False, cross=False):
    if run == "one" or (MUT and run == "first"): return np.ones_like(K)
    zs, kk, T = Rtab(run, foot, seeds, low, cross); i = np.clip(np.interp(np.log(K), np.log(kk), np.arange(len(kk))), 0, len(kk) - 1.001); j = np.clip(np.interp(Zg, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(on(T, i, j))
# ---- Planck PR4 lensing
stem = os.path.join(PR4, "pp_consext8_npipe_smicaed_TiPi_jTP_pre30T_kfilt_rdn0cov_PS1"); bp = np.loadtxt(stem + "_bandpowers.dat"); CB = np.linalg.inv(np.loadtxt(stem + "_CMBmarged_cov.dat")); FC = np.loadtxt(stem + "_CMBmarged_lensing_fiducial_correction.dat")[:, 1]
def win(d): o = np.zeros((9, 2501)); [o.__setitem__((b, w[:, 0].astype(int)[(w[:, 0] >= 2) & (w[:, 0] <= 2500)]), w[:, 1][(w[:, 0] >= 2) & (w[:, 0] <= 2500)]) for b in range(9) for w in [np.loadtxt(f"{stem}{d}/window{b + 1}.dat", ndmin=2)]]; return o
WB = win("_window") + win("_CMBmarged_lens_delta_window"); ZC = np.r_[np.geomspace(0.01, 3.4, 220), np.geomspace(3.5, 1000, 120)]; gz = np.r_[np.linspace(0, 20, 20001), np.geomspace(20.01, 1090, 4000)]; Er = np.sqrt(Om * (1 + gz) ** 3 + 9.2e-5 * (1 + gz) ** 4 + 1 - Om); gc = np.r_[0, np.cumsum(0.5 * (1 / Er[1:] + 1 / Er[:-1]) * np.diff(gz))] * CH; XC = np.interp(ZC, gz, gc)
def planck(run, foot, low=False):
    L = np.unique(np.geomspace(2, 2500, 60).astype(int)); K = (L[:, None] + 0.5) / XC[None]; i0 = np.argmin(abs(SG - 0.8)); j = np.clip(np.interp(ZC, ZT, np.arange(len(ZT))), 0, len(ZT) - 1.001); Pk = np.exp(on(LNP[i0, 3], np.clip(np.interp(np.log(K), np.log(KG), np.arange(len(KG))), 0, len(KG) - 1.001), j)) * np.where(ZC > 3.5, ((1 + 3.5) / (1 + ZC)) ** 2, 1)[None]; W = ((1 - XC / gc[-1]) * (1 + ZC)) ** 2 / np.interp(ZC, gz, Er) * np.gradient(ZC)              # Limber, C_L up to a factor of L
    top = lambda R: (Pk * R * W[None]).sum(1); r = top(Rgrid(run, foot, K=K, Zg=ZC, **(dict(low=True) if low else {}))) / top(np.ones_like(K)); ell = np.arange(2501.0); X = np.zeros(2501); n = min(2501, len(CLPP)); X[:n] = CLPP[:n]; Y = X * np.interp(np.log(np.maximum(ell, 2)), np.log(L), r); amp = lambda V: (lambda u: (u @ CB @ (bp[:, 4] + FC)) / (u @ CB @ u))(WB @ V); return amp(X), amp(X) / amp(Y), [float(np.interp(math.log(q), np.log(L), r)) for q in (10, 40, 100, 200, 400)]
P(f"OVL1 light in the web{' MUTATE (extra pull on light off)' if MUT else ''}. Raw KiDS-Legacy xi+-, {int(KEEP.sum())} points. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. Known answers"); ONE = np.ones_like(KK); base = fit(ONE); bfree = fit(ONE, free=True); s8 = bfree["sigma8"] * math.sqrt(Om / 0.3)
hd = open(os.path.join(LEG, "chains_and_config_files", "xipm", "output_nautilus_xipm_Fiducial.txt")).readline().lstrip("#").strip().split("\t"); ch_ = np.genfromtxt(os.path.join(LEG, "chains_and_config_files", "xipm", "output_nautilus_xipm_Fiducial.txt"), usecols=[hd.index("cosmological_parameters--s_8_input"), hd.index("log_weight"), hd.index("prior"), hd.index("post")]); w_ = np.exp(ch_[:, 1] - np.nanmax(ch_[:, 1])); pub = float((w_ * ch_[:, 0]).sum() / w_.sum()); cbest = float(-2 * np.nanmax(ch_[:, 3] - ch_[:, 2]))
check("K1", abs(s8 - pub) < 0.03 and abs(bfree["chi2"] - cbest) < 25, f"R = 1, amplitude free: S8 {s8:.3f} (the survey's own chain, xi+-: mean {pub:.3f}), chi^2 {bfree['chi2']:.1f} (chain's best {cbest:.1f}); amplitude tied: chi^2 {base['chi2']:.1f}, sigma8 {base['sigma8']:.3f}, log T {base['logT']:.2f}, alignment {base['A']:.2f}")
def true_power(seed, z, L=120.0):
    """power of a particle run from true waves only (grid-limit planes left out), cloud-in-cell smoothing divided out; and its power-weighted ratio to its own starting web below k 0.12"""
    d = np.fft.rfftn(np.load(os.path.join(C, f"pm_{L:g}_{seed}.npz"))[f"{z:g}"].astype(float)); n = 128; bx = G_["Box"](n, L); q = [np.fft.fftfreq(n), np.fft.fftfreq(n), np.fft.rfftfreq(n)]; cicw = np.prod([np.sinc(v) for v in np.meshgrid(*q, indexing="ij")], 0) ** 2; d = d / cicw; kb = np.geomspace(2 * np.pi / L * 0.95, np.pi * n / L, 16); i = np.digitize(bx.km, kb) - 1; ok = (~bx.ny) & (i >= 0) & (i < 15) & (bx.k2 > 0); s_ = lambda A: np.bincount(i[ok], weights=(bx.w * A)[ok], minlength=15); N = s_(np.ones_like(bx.km)); g = N > 0; l = G_["web"](bx, seed) * G_["D"](1 / (1 + z)); m = (bx.km < 0.12) & (~bx.ny) & (bx.k2 > 0); return s_(bx.km)[g] / N[g], s_(np.abs(d) ** 2)[g] / N[g] * L ** 3 / n ** 6, float((bx.w * (d * np.conj(l)).real)[m].sum() / (bx.w * np.abs(l) ** 2)[m].sum())
gs = open(os.path.join(HERE, "ovl1_growth.py")).read(); G_ = {"__file__": os.path.join(HERE, "ovl1_growth.py"), "__name__": "growth_lib"}; ag = sys.argv; sys.argv = [ag[0]]; exec(compile(gs[:gs.index('P(f"OVL1 growth')], "ovl1_growth.py", "exec"), G_); sys.argv = ag
kt = np.array([0.2, 0.3, 0.4, 0.6, 0.8, 1.2, 1.6, 2.0]); hm = np.exp([np.interp(math.log(k), np.log(KG), (LNP[np.argmin(abs(SG - 0.8)), 3, 3] * 0.78 + LNP[np.argmin(abs(SG - 0.85)), 3, 3] * 0.22)) for k in kt]); tp = [true_power(q, 0.3) for q in (11, 12)]; my = np.array([np.exp(np.interp(np.log(kt), np.log(k), np.log(p))) for k, p, _ in tp]); rat = my.mean(0) / hm; fol = [true_power(q, 1.1)[2] for q in (11, 12)]
check("K2", bool(np.all(abs(rat - 1) < 0.15)) and max(abs(q - 1) for q in fol) < 0.05, "power of my webs over HMcode without feedback, z 0.3, mean of two: " + ", ".join(f"k {k} {r:.2f}" for k, r in zip(kt, rat)) + "; long waves (k < 0.12) over their own start, z 1.1: " + ", ".join(f"{q:.3f}" for q in fol))
lin = web("linear", "canonical", 11, 260)["0.3"]; hu = web("huge", "canonical", 11); tl = float(np.interp(math.log(0.2), np.log(lin["k"]), lin["T"])); worst = max(abs(r - 1) for z in hu for r in hu[z]["R"]); tb = LINT["canonical", 0.2, 0.3]; check("K3", worst < 1e-3 and abs(tl / tb - 1) < 0.05, f"huge range term: R - 1 at most {worst:.1e}; linear web, k 0.2, z 0.3: {tl:.3f} (the lane's table {tb:.3f})")
P("\n== 2. R(k, z) = power of the pull on light over power of Newton's pull, real web")
RUNS = [("first", "first equation"), ("second", "second equation (threshold)"), ("open", "first equation without range term"), ("L0", "any local theory with the law wherever the first equation has it (check against the line above)"), ("L1", "any local theory, law demanded round 1e10 Msun only, 100 to 300 kpc"), ("L2", "any local theory, 3e9 to 1e11 Msun, to 300 kpc"), ("L3", "any local theory, 3e9 to 1e11 Msun, from half of R200 to 1 Mpc"), ("r4", "third version: first equation, n 4, short reach"), ("r6", "third version: first equation, n 6, short reach"), ("s4", "still shorter, n 4, xi 4e6 (T5 missed on purpose; section 9)"), ("t4", "still shorter, n 4, xi 1.2e7 (T5 missed on purpose; section 9)"), ("g1", "fourth version: only settled matter feeds the law, share 0.011, spread like all matter"), ("g2", "fourth version, share doubled"), ("g4", "fourth version, share times four"), ("x10", "first equation, xi x 10"), ("x30", "first equation, xi x 30"), ("x100", "first equation, xi x 100"), ("x1000", "first equation, xi x 1000")] + [(f"K{q}", f"information, not in the criteria: any local theory, 3e9 to 1e11 Msun, law demanded only out to {q} kpc") for q in (50, 75, 100, 150, 200)]
if ONLY: RUNS = [q for q in RUNS if q[0] in ONLY]
if MUT: RUNS = RUNS[:2]                                                                                                                       # the sabotage touches the first equation alone
miss = [r[0] for r in RUNS if not all(web(r[0], f, q) for f in FEET for q in (11, 12))]; assert not miss, f"runs missing: {miss}"
for run, name in RUNS:
    for f in FEET:
        zs, kk, T = Rtab(run, f); P(f"[{f}] {name}: " + "; ".join(f"z {z}: " + ", ".join(f"k {k} {math.exp(np.interp(math.log(k), np.log(kk), [np.interp(z, zs, T[:, i]) for i in range(len(kk))])):.2f}" for k in (0.1, 0.3, 1.0, 3.0)) for z in (0.3, 0.5)))
P("\n== 3. Raw cosmic shear: chi^2 beyond the best with Newton's web"); keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in ROW]); b0 = dict(free=bfree["chi2"], wide=fit(ONE, wide=2.0)["chi2"], noIA=fit(ONE, ia=False)["chi2"], large=fit(ONE, keep=keepL)["chi2"]); m0 = fit(ONE, full=True)["model"]
def grade(rf):
    run, f = rf; R = Rgrid(run, f); q = fit(R, full=True); d = q["chi2"] - base["chi2"]; fr = fit(R, free=True); med = float(np.median((q["model"] / m0)[KEEP & (IS == 0)])); sc = max(med, 1.0) ** 2
    rob = dict(free=fr["chi2"] - b0["free"], wide=fit(R, wide=2.0)["chi2"] - b0["wide"], noIA=fit(R, ia=False)["chi2"] - b0["noIA"], large=fit(R, keep=keepL)["chi2"] - b0["large"], half=fit(1 + (R - 1) / 2)["chi2"] - base["chi2"], cov=fit(R, scale=sc)["chi2"] - fit(ONE, scale=sc)["chi2"]); A, r, cl = planck(run, f)
    ext = {f"web {q} alone": fit(Rgrid(run, f, seeds=(q,)))["chi2"] - base["chi2"] for q in (11, 12)}                                                # beside the frozen rule, never in the word
    global GIR
    if run[0] in "LK": R1 = Rgrid(run, f, low=True); ext["no extra below the box"] = fit(R1)["chi2"] - base["chi2"]; ext["the same, amplitude free"] = fit(R1, free=True)["chi2"] - b0["free"]; ext["its Planck, per cent"] = 100 * (planck(run, f, low=True)[1] - 1)
    elif not MUT: GIR = Rgrid(run, f, cross=True); ext["alignment by the solved cross response"] = fit(R)["chi2"] - base["chi2"]; GIR = None
    return dict(d=d, robust=rob, extra=ext, word=klass(d, list(rob.values())), fit={k: v for k, v in q.items() if k != "model"}, free=fr, median_ratio=med, planck=dict(A=A, r=r, passes=abs(r - 1) <= 0.048, ratio=cl))
import multiprocessing as mp
JOB = [(run, f) for run, _ in RUNS for f in FEET]
with mp.get_context("fork").Pool(4 if MUT else 8) as pool: ANS = pool.map(grade, JOB, chunksize=1)
for (run, f), g in zip(JOB, ANS):
    RES[f"{run}|{f}"] = g; q, fr, r = g["fit"], g["free"], g["planck"]["r"]; P(f"[{f}] {dict(RUNS)[run]}: d {g['d']:+.1f}; robust " + ", ".join(f"{k} {v:+.1f}" for k, v in g["robust"].items()) + f" -> {g['word']} (beside the rule: " + ", ".join(f"{k} {v:+.1f}" for k, v in g["extra"].items()) + f"). Best fit: sigma8 {q['sigma8']:.3f}, log T {q['logT']:.2f}, alignment {q['A']:.2f}, largest shift {q['shift']:.1f}; amplitude free: sigma8 {fr['sigma8']:.3f}. xi+ is {g['median_ratio']:.2f} times Newton's (median). Planck lensing: amplitude moved by {100 * (r - 1):+.1f} per cent (line 4.8): {'passes' if g['planck']['passes'] else 'FAILS'}")
if ONLY and "first" not in ONLY: open(os.path.join(HERE, "ovl1_light_trial.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, "ovl1_light_trial.json"), "w"), indent=0, default=float); sys.exit(0)
P("\n== 4. Teeth")
for f in FEET:
    R = Rgrid("first", f) if not MUT else ONE; o = []
    for tag, R1, R2 in (("data made by the first equation, Newton's web worse by", R, ONE), ("data made by Newton's web, the first equation worse by", ONE, R)):
        mk = model(MU, 0.5, pmat(S8, 7.8), R1); o.append((tag, *[fit(R2, data=mk, free=q)["chi2"] - fit(R1, data=mk, free=q)["chi2"] for q in (False, True)]))
    check(f"K4_{f}", min(o[0][1:]) >= 9 or MUT, "; ".join(f"{t} {a:+.1f} (amplitude tied), {b:+.1f} (free)" for t, a, b in o))
if ONLY: open(os.path.join(HERE, "ovl1_light_trial.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, "ovl1_light_trial.json"), "w"), indent=0, default=float); sys.exit(0)
P(f"\nWords, light in the web: " + "; ".join(f"[{f}] first {RES[f'first|{f}']['word']}, second {RES[f'second|{f}']['word']}" for f in FEET if f"second|{f}" in RES)); changed = [f for f in FEET if RES[f"first|{f}"]["word"] != "EXCLUDED"]
if not MUT:
    D = json.load(open(os.path.join(HERE, "ovl1_reach.json"))); S9 = json.load(open(os.path.join(HERE, "ovl1_reach_short.json")))
    D4 = json.load(open(os.path.join(HERE, "ovl1_settled.json")))
    for f in FEET:                                                                                                                                 # section 8: the door; section 9: the bound on the reach
        g = {n: RES[f"r{n}|{f}"] for n in (4, 6)}; good = {n: not D[f"{f}|{n}"]["missed"] for n in g}; door = "OPEN" if any(good[n] and g[n]["word"] == "CONSISTENT" and g[n]["planck"]["passes"] for n in g) else "AJAR" if any(g[n]["word"] == "TENSION" for n in g) and not any(g[n]["word"] == "CONSISTENT" for n in g) else "CLOSED"; RES[f"door|{f}"] = door
        P(f"[{f}] third version, door {door}: " + "; ".join(f"n {n}: theory tests {'met' if good[n] else 'MISSED ' + str(D[f'{f}|{n}']['missed'])}, shear {g[n]['word']}, Planck {'passes' if g[n]['planck']['passes'] else 'FAILS'}" for n in g))
        P(f"[{f}] how short must the reach be: " + "; ".join(f"{t}: {RES[f'{t}|{f}']['word']}, law (0.90 of the rule) to {q['end10']:.0f} kpc round 1e10 and {q['end11']:.0f} kpc round 1e11 Msun" for t, q in (("r4", D[f"{f}|4"]), ("s4", S9[f"{f}|4|4e+06"]), ("t4", S9[f"{f}|4|1.2e+07"]))))
        g = RES[f"g1|{f}"]; ms = D4[f]["missed"]; door = "OPEN" if not ms and g["word"] == "CONSISTENT" and g["planck"]["passes"] else "AJAR" if not ms and g["word"] == "TENSION" else "CLOSED"; RES[f"door4|{f}"] = door
        P(f"[{f}] fourth version, door {door} (settled matter spread like all matter; galaxies in their places: ovl1_placed.py): theory tests {'met' if not ms else 'MISSED ' + str(ms)}, shear {g['word']}, Planck {'passes' if g['planck']['passes'] else 'FAILS'}; share doubled {RES[f'g2|{f}']['word']}, times four {RES[f'g4|{f}']['word']}")
if MUT: P(f"MUTATE: the first equation's word is no longer EXCLUDED on {changed}"); BAD += changed
P(f"known answers failed: {BAD}"); s = "_MUTATE" if MUT else ""; json.dump(RES, open(os.path.join(HERE, f"ovl1_light{s}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_light{s}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
