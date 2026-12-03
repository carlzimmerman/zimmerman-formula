# WMC1 twins T1 (planted calibration error) and T2 (null), per FROZEN_CRITERIA.md (commit 68bcc13d89).
# Model stars: a copy of wbp.make_population (same RNG sequence as DP8's registered population) that also returns the true
# per-star masses; checked bit-identical against dp8_sepbins.model_population(). Adopts nothing.
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(ROOT, "prep_2026", "gaia_dr4_prep")); sys.path.insert(0, os.path.join(ROOT, "dr4_push_2026_11_05", "DP8_release_path_wiring"))
import wide_binary_pipeline as wbp, dp8_sepbins as dp8

def make_pop(N, rng, dr4=True, dmax_pc=250., smin_kAU=2., smax_kAU=30., Gcut=17.):
    KAU = wbp.KAU; MSUN = wbp.MSUN; GG = wbp.G
    M1 = rng.uniform(0.45, 1.25, N); q = rng.uniform(0.30, 1.00, N); M2 = np.clip(q*M1, 0.15, None); Mt = M1 + M2
    d = (rng.uniform(25.**3, dmax_pc**3, N))**(1/3.)
    p = -0.6; lo, hi = (smin_kAU*0.5)**p, (smax_kAU*2.0)**p
    a_sma = (rng.uniform(hi, lo, N))**(1/p) * KAU
    e = np.sqrt(rng.uniform(0, 1, N)); Ma = rng.uniform(0, 2*np.pi, N); E = Ma.copy()
    for _ in range(60): E -= (E - e*np.sin(E) - Ma)/(1 - e*np.cos(E))
    n = np.sqrt(GG*Mt*MSUN/a_sma**3); b_ = a_sma*np.sqrt(1-e**2)
    xo, yo = a_sma*(np.cos(E)-e), b_*np.sin(E); Ed = n/(1-e*np.cos(E)); vxo, vyo = -a_sma*np.sin(E)*Ed, b_*np.cos(E)*Ed
    Om, w = rng.uniform(0, 2*np.pi, N), rng.uniform(0, 2*np.pi, N); ci = rng.uniform(-1, 1, N); si = np.sqrt(1-ci**2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO*cw - ci*sO*sw, sO*cw + ci*cO*sw, si*sw]); Q = np.stack([-cO*sw - ci*sO*cw, -sO*sw + ci*cO*cw, si*cw])
    r3 = xo*P + yo*Q; v3 = vxo*P + vyo*Q; s_proj = np.hypot(r3[0], r3[1])
    g1 = wbp.MG_of_mass(M1) + 5*np.log10(d/10.); g2 = wbp.MG_of_mass(M2) + 5*np.log10(d/10.)
    spm = np.sqrt(wbp.sigma_pm(g1, dr4)**2 + wbp.sigma_pm(g2, dr4)**2)
    splx = 1/np.sqrt(wbp.sigma_plx(g1, dr4)**-2 + wbp.sigma_plx(g2, dr4)**-2)
    plx = 1000./d; d_obs = 1000./(plx + splx*rng.standard_normal(N)); dkpc = d/1000.
    pmx, pmy = v3[0]/(4.74e3*dkpc), v3[1]/(4.74e3*dkpc); npmx, npmy = spm*rng.standard_normal(N), spm*rng.standard_normal(N)
    s_obs = s_proj*(d_obs/d); M_obs = Mt*(1 + 0.05*rng.standard_normal(N))
    sel = ((s_obs > smin_kAU*KAU) & (s_obs < smax_kAU*KAU) & (d < dmax_pc) & (np.maximum(g1, g2) < Gcut) & (d_obs > 0) & (M_obs > 0.2))
    vc = np.sqrt(GG*M_obs*MSUN/s_obs); vt1 = np.hypot(pmx + npmx, pmy + npmy) * 4.74e3 * (d_obs/1000.) / vc
    return (s_obs/KAU)[sel], vt1[sel], M_obs[sel], M1[sel], M2[sel]

ms, mvt, mM, mM1, mM2 = make_pop(dp8.NPOP, np.random.default_rng(dp8.POPSEED))
_, sk, vtk = dp8.model_population()
ident = bool(np.array_equal(ms, sk) and np.array_equal(mvt, vtk))
MGa, MGb = wbp.MG_of_mass(mM1), wbp.MG_of_mass(mM2)
bj = json.load(open(os.path.join(ROOT, "closure_2026_12_02", "BMS1_binary_mass_scale_and_veto", "partA_dr4.json")))
bb = bj["primary_per_component"]["bins"]; bb = [b for b in bb if b.get("mu") is not None and b.get("sigma_mu") is not None]
xs = np.array([b["MG_mean"] for b in bb]); mus = np.array([b["mu"] for b in bb]); sig = np.array([b["sigma_mu"] for b in bb])
r_of = lambda MG, m: np.exp(np.interp(MG, xs, m))
EDGES = [2, 3, 5, 7, 10, 15, 20, 30]; VTCAP = 6.0; B = 400

def D(s, vt, M, boot=True, W=None):
    c = np.median(M); out = []
    for half in (M < c, M >= c):
        mh = (mM < c) if half is (M < c) else None
    lo_d, hi_d = M < c, M >= c; lo_m, hi_m = mM < c, mM >= c
    res = []
    for dsel, msel in ((lo_d, lo_m), (hi_d, hi_m)):
        rng = np.random.default_rng(11); rows = []
        for a_, b_ in zip(EDGES[:-1], EDGES[1:]):
            a = dsel & (s >= a_) & (s < b_) & (vt < VTCAP); bm = msel & (ms >= a_) & (ms < b_) & (mvt < VTCAP)
            if a.sum() < 30: rows.append(None); continue
            v = vt[a]; m0 = np.median(mvt[bm])
            e = np.median(v[rng.integers(0, len(v), (B, len(v)))], axis=1).std(ddof=1)/m0 if boot else np.nan
            rows.append((np.median(v)/m0 - 1, e))
        res.append(rows)
    num = den = 0.0; ws = []
    for k, (a, b) in enumerate(zip(*res)):
        if a is None or b is None: ws.append(None); continue
        w = 1/(a[1]**2 + b[1]**2) if W is None else W[k]
        if w is None: continue
        ws.append(w); num += w*(a[0]-b[0]); den += w
    return num/den, (den**-0.5 if W is None else np.nan), ws

def run_case(seed, plant):
    rng = np.random.default_rng(1000 + seed); i = rng.choice(len(ms), 7416, replace=False)
    s, vt0, Mo, Ma, Mb, ga, gb = ms[i], mvt[i], mM[i], mM1[i], mM2[i], MGa[i], MGb[i]
    if plant:   # reported masses = true / r(M_G): the catalogue's relation is off by BMS1's measured factor
        f = (Ma/r_of(ga, mus) + Mb/r_of(gb, mus)) / (Ma + Mb)
    else: f = np.ones(len(s))
    Mrep = Mo*f; vt = vt0/np.sqrt(f)
    Db, eb, Wb = D(s, vt, Mrep)
    def corr(m):  # correct each reported star mass by r(M_G); per-star split of Mrep in proportion to the star's reported mass
        ra, rb = r_of(ga, m), r_of(gb, m)
        sa = (Ma/r_of(ga, mus) if plant else Ma); sb = (Mb/r_of(gb, mus) if plant else Mb)
        g = (sa*ra + sb*rb)/(sa + sb); return Mrep*g, vt/np.sqrt(g)
    Mc, vtc = corr(mus); Da, ea, Wa = D(s, vtc, Mc)
    r2 = np.random.default_rng(20261203); Dd = []
    for k in range(200):
        Mk, vk = corr(mus + sig*r2.standard_normal(len(mus))); Dd.append(D(s, vk, Mk, boot=False, W=Wa)[0])
    scal = np.std(Dd, ddof=1); sa_ = np.hypot(ea, scal); R = Db - Da
    if R >= 2*scal: word = "EXPLAINED" if abs(Da) < 2*sa_ else "PARTLY EXPLAINED"
    else: word = "NOT EXPLAINED"
    return Db, eb, Da, sa_, R, scal, word

out = {"model_copy_identical": ident}; print("model copy identical to DP8:", ident)
for name, plant in (("T1 planted", True), ("T2 null", False)):
    rows = [run_case(k, plant) for k in range(10)]
    for k, r in enumerate(rows): print(f"{name} seed {k}: D_before {r[0]:+.4f}+-{r[1]:.4f}  D_after {r[2]:+.4f}+-{r[3]:.4f}  R {r[4]:+.4f}+-{r[5]:.4f}  {r[6]}")
    if plant: ok = sum(r[6] == "EXPLAINED" for r in rows); rule = "EXPLAINED in >= 8/10"
    else: ok = sum(abs(r[2]) < 2*r[3] for r in rows); rule = "|D_after| < 2 sigma_after in >= 8/10"
    print(f"{name}: {ok}/10 ({rule}) -> {'PASS' if ok >= 8 else 'FAIL'}"); out[name] = dict(rows=rows, ok=ok, passed=ok >= 8)
json.dump(out, open(os.path.join(HERE, "wmc1_twins.json"), "w"), indent=1, default=float)
print("Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
