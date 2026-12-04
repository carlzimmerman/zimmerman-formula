#!/usr/bin/env python3
"""MWR1 calibration (K1-K3), forecast with the error budget, and twin T3. Reads, from the DR4 curve files, only R,
sigma_stat, norm_frac and the distance-bracket half-difference (criteria section 5); no V of the headline file enters any
estimate here. K1 reads KDR4's own input file (its a0 is already published).

  nice -n 10 python3 -B mwr1_calib.py > mwr1_calib.out
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
import mwr1_core as C

RNG = np.random.default_rng(20261204)
NMOCK = 400
OUT = {}


def P(*a):
    print(*a, flush=True)


def cov_V(M, st, nf, floor=C.FLOOR):
    u = nf * M
    return np.diag(st ** 2 + (floor * M) ** 2) + np.outer(u, u)


def draw(M, st, nf, floor=C.FLOOR):
    L = np.linalg.cholesky(cov_V(M, st, nf, floor))
    return M + L @ RNG.standard_normal(len(M))


# ---------------------------------------------------------------- inputs (no V of the headline file is used)
H = C.load(C.CURVE)
HR = C.load(C.CURVE_RAND)
assert np.allclose(H["R"], HR["R"])
R, st, nf = H["R"], H["st"], H["nf"]
st_rand = HR["st"]
st_sys = np.sqrt(np.maximum(st ** 2 - st_rand ** 2, 0))
d98 = C.load(os.path.join(C.FRAG, "mwd1_dr4_mwb1_dist0.98.json")); d102 = C.load(os.path.join(C.FRAG, "mwd1_dr4_mwb1_dist1.02.json"))
assert len(d98["R"]) == len(R) and len(d102["R"]) == len(R)     # same bins; their radii are stretched (DEPARTURES E1)
B = C.Bary(R)


def dist_mode(f):
    """coherent distance mode (DEPARTURES E1): half-difference of the bracket files' ln-residuals about the footing's
    reading-A curve at s = 1, each at its own radii; returned as a multiplicative V factor for the headline bins."""
    r = []
    for D in (d102, d98):
        gm = C.model_V(C.Bary(D["R"]), "A", 1.0, C.A0_SI[f]) ** 2 / D["R"]
        r.append(np.log(D["V"] ** 2 / D["R"]) - np.log(gm))
    return np.exp((r[0] - r[1]) / 2 / 2)


dV_dist = {f: dist_mode(f) for f in C.FOOTS}
P("MWR1 calibration and forecast. POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
P(f"headline bins: {len(R)} (data-frame R {H['Rd'].min():.2f}-{H['Rd'].max():.2f} kpc, R < 13); norm_frac {nf:.4f}; "
  f"sigma_stat {st.min():.2f}-{st.max():.2f}; random-only {st_rand.min():.2f}-{st_rand.max():.2f} km/s")
for f in C.FOOTS:
    y = B.gbar(1.0) / (C.A0_SI[f] / C.SI)
    P(f"  y range at s = 1 [{f}]: {y.min():.3f}-{y.max():.3f}; Sun's bin (0.9-1.8) holds {int(((y >= 0.9) & (y < 1.8)).sum())} bins")
P("distance-bracket mode, V factor: " + "; ".join(f"{f} {dV_dist[f].min():.4f}-{dV_dist[f].max():.4f}" for f in C.FOOTS))

# ---------------------------------------------------------------- K1: KDR4 reproduction
P("\n=== K1: KDR4's a0 from KDR4's own inputs (release-day 39-bin file, B1 s = 1, floor 2 %, norm 0.03)")
K = C.load(C.KDR4_FILE, rmax_data=None)
BK = C.Bary(K["R"])
k1 = {}
lna_fine = np.linspace(math.log(0.8e-10), math.log(1.4e-10), 1201)
c2 = np.array([C.chi2_sm(K["V"], C.model_V(BK, "B", 1.0, math.exp(l)), K["st"], 0.03) for l in lna_fine])
a_best = math.exp(lna_fine[np.argmin(c2)])
for f, ref in (("canonical", 1.086e-10), ("alt", 1.090e-10)):
    dev = a_best / ref - 1
    k1[f] = dict(a0_lane=a_best, a0_kdr4=ref, rel=dev, ok=abs(dev) <= 0.01)
    P(f"  [{f} route] lane a0 {a_best:.4e} vs KDR4 {ref:.3e}: {dev * 100:+.2f} %  {'PASS' if abs(dev) <= 0.01 else 'FAIL'} (1 %)")
P("  (KDR4's kappa grid step 0.0025 quantises its a0 to 0.5 %; the lane fits a0 continuously)")
OUT["K1"] = k1

# ---------------------------------------------------------------- model tables for reading A
MT = C.model_table(B, "A")
MT1 = C.model_table(B, "A", s_grid=np.array([1.0]))


def est_a0(V, st_=st, nf_=nf, floor=C.FLOOR, fixed_s=False):
    p, _ = C.post_a0(V, st_, nf_, MT1 if fixed_s else MT, floor=floor)
    return C.summarise(p)


def truth_V(f, s, kernel=None):
    a = C.A0_SI[f]
    if kernel is None:
        return C.model_V(B, "A", s, a)
    return C.model_V(B, "K", s, a, kernel=kernel)


# ---------------------------------------------------------------- K2
P(f"\n=== K2: a0 estimator (reading A) on {NMOCK} mocks per footing; truth s uniform on the band; noise from C at the truth")
k2 = {}
for f in C.FOOTS:
    pulls, cover, rel = [], 0, []
    lt = math.log(C.A0_SI[f])
    for i in range(NMOCK):
        s = RNG.uniform(C.S_LO, C.S_HI)
        M = truth_V(f, s)
        sm = est_a0(draw(M, st, nf))
        lm = math.log(sm["a0_med"]); hw = math.log(sm["hi68"] / sm["lo68"]) / 2
        pulls.append((lm - lt) / hw); rel.append(sm["rel68"])
        cover += (math.log(sm["lo68"]) <= lt <= math.log(sm["hi68"]))
    mp = float(np.mean(pulls)); cv = cover / NMOCK
    ok = abs(mp) <= 0.2 and 0.63 <= cv <= 0.73
    k2[f] = dict(mean_pull=mp, coverage68=cv, median_rel68=float(np.median(rel)), ok=ok)
    P(f"  [{f}] mean pull {mp:+.3f} (|.| <= 0.2); 68 % coverage {cv:.3f} (0.63-0.73); median 68 % half-width {np.median(rel) * 100:.1f} % -> {'PASS' if ok else 'FAIL'}")
OUT["K2"] = k2

# ---------------------------------------------------------------- forecast
P("\n=== FORECAST (mocks; reading A for a0, nu_RAR band for the kernel)")
fc = {}
for f in C.FOOTS:
    a = C.A0_SI[f]
    r_m, r_f, h_m, h_f = [], [], [], []
    for i in range(200):
        s = RNG.uniform(C.S_LO, C.S_HI)
        V = draw(truth_V(f, s), st, nf)
        r_m.append(est_a0(V)["rel68"]); h_m.append(1.96 * C.band_fast(V, R, st, nf, B, a)[1])
        V1 = draw(truth_V(f, 1.0), st, nf)
        r_f.append(est_a0(V1, fixed_s=True)["rel68"]); h_f.append(1.96 * C.band_fast(V1, R, st, nf, B, a, s_grid=np.array([1.0]))[1])
    fc[f] = dict(a0_rel68_marg=float(np.median(r_m)), a0_rel68_fixed=float(np.median(r_f)),
                 hw95_marg=float(np.median(h_m)), hw95_fixed=float(np.median(h_f)))
    fc[f]["a0_readable"] = fc[f]["a0_rel68_marg"] <= 0.065
    fc[f]["kernel_readable"] = fc[f]["hw95_marg"] < C.TSTAR[f]
    P(f"  [{f}] expected 68 % error on a0: {fc[f]['a0_rel68_marg'] * 100:.1f} % (baryons marginalised), "
      f"{fc[f]['a0_rel68_fixed'] * 100:.1f} % (baryons fixed); line 6.5 % -> a0 {'READABLE' if fc[f]['a0_readable'] else 'NOT READABLE'}")
    P(f"  [{f}] expected 95 % half-width of d in the Sun's bin: {fc[f]['hw95_marg']:.3f} dex (marginalised), "
      f"{fc[f]['hw95_fixed']:.3f} dex (fixed); t* {C.TSTAR[f]} -> kernel {'READABLE' if fc[f]['kernel_readable'] else 'NOT READABLE'}")
OUT["forecast"] = fc

# budget (Asimov: the noise-free truth at s = 1; interval widths equal the expected ones)
P("\n=== ERROR BUDGET (Asimov truth, s = 1 truth; contribution = sqrt(full^2 - without^2))")
bud = {}
for f in C.FOOTS:
    a = C.A0_SI[f]; M = truth_V(f, 1.0)

    def widths(st_, nf_, floor, fixed):
        sm = est_a0(M, st_, nf_, floor, fixed_s=fixed)
        sg = np.array([1.0]) if fixed else C.S_GRID
        return sm["rel68"], 1.96 * C.band_fast(M, R, st_, nf_, B, a, s_grid=sg, floor=floor)[1] / 1.96
    full = widths(st, nf, C.FLOOR, False)
    var = {"curve statistics": widths(st_sys + 1e-6, nf, C.FLOOR, False),
           "curve systematics (brackets + normalisation)": widths(st_rand, 0.0, C.FLOOR, False),
           "model floor (2 %)": widths(st, nf, 0.0, False),
           "baryons (s band)": widths(st, nf, C.FLOOR, True)}
    # distance scale: coherent shift from the bracket half-difference
    sA = est_a0(M * dV_dist[f]); s0 = est_a0(M)
    dist_a = abs(math.log(sA["a0_med"] / s0["a0_med"]))
    dist_d = abs(C.band_fast(M * dV_dist[f], R, st, nf, B, a)[0] - C.band_fast(M, R, st, nf, B, a)[0])
    bud[f] = {"full": dict(a0_rel68=full[0], d_sd=full[1])}
    P(f"  [{f}] full: a0 68 % {full[0] * 100:.1f} %; d sd (Sun's bin) {full[1]:.4f} dex")
    for k, (wa, wd) in var.items():
        ca = math.sqrt(max(full[0] ** 2 - wa ** 2, 0)); cd = math.sqrt(max(full[1] ** 2 - wd ** 2, 0))
        bud[f][k] = dict(a0=ca, d=cd)
        P(f"    {k:<46} a0 {ca * 100:5.1f} %   d {cd:.4f} dex")
    bud[f]["distance scale (x0.98 / x1.02 coherent)"] = dict(a0=dist_a, d=dist_d)
    P(f"    {'distance scale (x0.98 / x1.02 coherent)':<46} a0 {dist_a * 100:5.1f} %   d {dist_d:.4f} dex")
OUT["budget"] = bud

# ---------------------------------------------------------------- K3
P(f"\n=== K3: kernel band on {NMOCK} mocks per footing (Gaussian-moment reading of the s mixture; flag = |mean| > 1.96 sd)")
k3 = {}
for f in C.FOOTS:
    a = C.A0_SI[f]
    plant = 0.066
    kern = lambda y, p=plant: C.nu_rar(y) * np.where((y >= 0.9) & (y < 1.8), 10 ** p, 1.0)
    nul, pl = [], []
    for i in range(NMOCK):
        s = RNG.uniform(C.S_LO, C.S_HI)
        nul.append(C.band_fast(draw(truth_V(f, s), st, nf), R, st, nf, B, a))
        # plant defined on the truth's own y (which moves with s); the bin is assigned at s = 1
        pl.append(C.band_fast(draw(truth_V(f, s, kern), st, nf), R, st, nf, B, a))
    nul, pl = np.array(nul), np.array(pl)
    fr0 = float(np.mean(np.abs(nul[:, 0]) > 1.96 * nul[:, 1]))
    lim = 0.05 + 3 * math.sqrt(0.05 * 0.95 / NMOCK)
    bias = float(np.mean((pl[:, 0] - plant) / pl[:, 1]))
    frp = float(np.mean(np.abs(pl[:, 0]) > 1.96 * pl[:, 1]))
    need = fc[f]["kernel_readable"]
    ok = fr0 <= lim and abs(bias) <= 0.2 and (frp >= 0.5 if need else True)
    k3[f] = dict(null_flag_rate=fr0, null_limit=lim, plant_bias_sigma=bias, plant_mean=float(pl[:, 0].mean()),
                 plant_flag_rate=frp, required_flag=need, ok=ok)
    P(f"  [{f}] null flag rate {fr0:.3f} (<= {lim:.3f}); plant 0.066: mean {pl[:, 0].mean():.4f}, bias {bias:+.3f} sigma (|.| <= 0.2); "
      f"flag rate {frp:.3f} ({'>= 0.5 required' if need else 'not required: forecast NOT READABLE'}) -> {'PASS' if ok else 'FAIL'}")
OUT["K3"] = k3

# ---------------------------------------------------------------- T3: Sun-safe survivor kernel
P("\n=== T3: mocks with KLP1's survivor kernels (100 per footing)")
t3 = {}
for f, col in (("canonical", "C_canonical_B1_0.1"), ("alt", "C_alt_B1_0.15")):
    a = C.A0_SI[f]
    kern = C.load_survivor(col)
    y1 = B.gbar(1.0) / (a / C.SI)
    m = (y1 >= 0.9) & (y1 < 1.8)
    dep = float(np.mean(np.log10(kern(y1[m]) / C.nu_rar(y1[m]))))
    pred = abs(dep) > fc[f]["hw95_marg"]
    fl = []
    for i in range(100):
        s = RNG.uniform(C.S_LO, C.S_HI)
        mu, sd = C.band_fast(draw(truth_V(f, s, kern), st, nf), R, st, nf, B, a)
        fl.append(abs(mu) > 1.96 * sd)
    nf0 = C.band_fast(truth_V(f, 1.0, kern), R, st, nf, B, a)
    rate = float(np.mean(fl))
    ok = (rate >= 0.5) == pred
    t3[f] = dict(kernel=col, mean_departure_sun_bin=dep, predicted_flag=pred, flag_rate=rate, noise_free=nf0, ok=ok)
    P(f"  [{f}] {col}: mean departure over the Sun's bin {dep:+.4f} dex; predicted flag {pred}; flag rate {rate:.2f}; "
      f"noise-free d {nf0[0]:+.4f} +- {nf0[1]:.4f} -> {'PASS' if ok else 'FAIL'}")
OUT["T3"] = t3

json.dump(OUT, open(os.path.join(C.HERE, "mwr1_calib.json"), "w"), indent=1, default=float)
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
