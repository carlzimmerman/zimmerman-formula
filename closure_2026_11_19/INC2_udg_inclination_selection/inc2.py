#!/usr/bin/env python3
"""INC2: can an inclination selection bias explain the HI-rich UDG (HUD) low?  Criteria: FROZEN_CRITERIA.md
(sha256 in CRITERIA_SHA256.txt, frozen before any INC2 residual).

    python3 inc2.py            -> inc2.out, inc2.json, inc2_table.csv
    python3 inc2.py --mutate   -> inc2_MUTATE.out (nu = 1: form B must equal Newton on HUD rows)

Law side, HUD rows, FRIDA rows and the HI-profile forward model are imported unchanged from HIW1
(closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py, itself copying UDP1).  Only the inclination distribution
that feeds the data-side V_c changes.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  No particle."""
import os, sys, json, math, csv
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
sys.dont_write_bytecode = True   # never write __pycache__ into the HIW1 folder
sys.path.insert(0, os.path.join(CL, "HIW1_udg_hi_width_red_team"))
import hiw1 as H                      # builds HUD / FRIDA rows and the forward model; no run on import
MUT = H.MUT
TAG = "inc2_MUTATE" if MUT else "inc2"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
LN10 = math.log(10.0)
CEN = dict(H.CENTRAL)                 # sig 8, rt 0.5, ADC on, H0 70, HI x1, He 1.33, M/L x1
RNG = np.random.default_rng(20261119)
NMC = 400_000

# ------------------------------------------------------------- 1. shapes and projections
SHAPES = {"T35": (0.90, 0.05, 0.35, 0.08), "O20": (1.0, 0.0, 0.20, 0.05), "O50": (1.0, 0.0, 0.50, 0.08),
          "R45": (0.85, 0.07, 0.45, 0.10), "P55": None, "O35fix": (1.0, 0.0, 0.35, 0.0), "O25fix": (1.0, 0.0, 0.25, 0.0)}
def draw_shapes(name, n, rng):
    if name == "P55":
        c = np.clip(rng.normal(0.55, 0.10, n), 0.05, 1.0); return c.copy(), c
    mb, sb, mc, sc = SHAPES[name]
    b = np.clip(rng.normal(mb, sb, n), 0.05, 1.0) if sb > 0 else np.full(n, mb)
    c = np.clip(rng.normal(mc, sc, n), 0.05, 1.0) if sc > 0 else np.full(n, mc)
    c = np.minimum(c, b)
    return b, c
def project(B, C, n):
    """axes (1, B, C) along body x, y, z; isotropic line of sight n. Returns b/a, S = a'b'/(A B), cos i (vs C)."""
    nx, ny, nz = n[:, 0], n[:, 1], n[:, 2]
    # projected ellipse: Q = M - M n n^T M / (n^T M n) on the plane perpendicular to n
    m = np.stack([np.ones_like(B), 1 / B ** 2, 1 / C ** 2], axis=1)
    nMn = np.sum(m * n * n, axis=1)
    # orthonormal basis e1, e2 perpendicular to n
    ref = np.where(np.abs(nz)[:, None] < 0.9, np.array([[0, 0, 1.0]]), np.array([[1.0, 0, 0]]))
    e1 = np.cross(n, ref); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(n, e1)
    def q(u, v):
        return np.sum(m * u * v, axis=1) - np.sum(m * u * n, axis=1) * np.sum(m * v * n, axis=1) / nMn
    a11, a22, a12 = q(e1, e1), q(e2, e2), q(e1, e2)
    tr, det = a11 + a22, a11 * a22 - a12 * a12
    disc = np.sqrt(np.maximum(tr * tr / 4 - det, 0))
    l1, l2 = tr / 2 - disc, tr / 2 + disc               # l1 <= l2 -> a' = l1^-1/2 (major)
    ba = np.sqrt(np.maximum(l1, 1e-30) / l2)
    S = C * np.sqrt(nx * nx + ny * ny / B ** 2 + nz * nz / C ** 2)   # a'b' / (A B), exact for an ellipsoid
    S_chk = 1 / np.sqrt(det) / B
    return ba, S, np.abs(nz), float(np.max(np.abs(S / S_chk - 1)))
def iso(n, rng):
    v = rng.normal(size=(n, 3)); return v / np.linalg.norm(v, axis=1)[:, None]
MC = {}
for nm in SHAPES:
    B, C = draw_shapes(nm, NMC, RNG)
    ba, S, ci, chk = project(B, C, iso(NMC, RNG))
    MC[nm] = dict(ba=ba, S=S, ci=ci, chk=chk)

# ------------------------------------------------------------- 2. betas from the HUDs' own selection margins
LT = {r["AGC"]: r for r in H.vtab(os.path.join(H.DATA, "alfalfa_huds_leisman2017.tsv")) if r["AGC"].isdigit()}
names = [h["name"] for h in H.HUD]
mug0 = np.array([float(LT[n.split()[1]]["mug0"]) for n in names])
gr = np.array([float(LT[n.split()[1]]["g-r"]) for n in names])
rh = np.array([h["rh"] for h in H.HUD])
GR_MED = float(np.median(gr))
def ml_exp_rate(x, L):
    """ML rate lam of a density ~ exp(-lam x) truncated to [0, L]."""
    x = x[(x >= 0) & (x <= L)]; xm = x.mean()
    f = lambda lam: (1 / lam - L / np.expm1(lam * L)) - xm if abs(lam) > 1e-9 else L / 2 - xm
    return brentq(f, -20, 20), len(x)
mue_med = mug0 - GR_MED + 1.12
mue_ind = mug0 - gr + 1.12
lam_med, n_med = ml_exp_rate(mue_med - 24.0, 2.5)
lam_ind, n_ind = ml_exp_rate(mue_ind - 24.0, 2.5)
k_med, k_ind = lam_med / LN10, lam_ind / LN10
BETA_SB = 2.5 * k_med
rr = rh[rh >= 1.5]
alpha_r = len(rr) / np.sum(np.log(rr / 1.5))
BETA_R = alpha_r / 2.0
def med_i_sb_only(nm, beta):
    m = MC[nm]; w = m["S"] ** beta
    return math.degrees(math.acos(H.wmedian(m["ci"], w)))
BETA_FRIDA = brentq(lambda b: med_i_sb_only("O25fix", b) - 48.0, 0.0, 30.0)

# ------------------------------------------------------------- 3. per-galaxy inclination posterior on HIW1's grid
NB = 100
BAE = np.linspace(0, 1, NB + 1); BAC = 0.5 * (BAE[1:] + BAE[:-1])
CIE = np.linspace(0, 1, H.NCI + 1)
HCACHE = {}
def hist2(nm, beta):
    k = (nm, round(beta, 6))
    if k not in HCACHE:
        m = MC[nm]
        h, _, _ = np.histogram2d(m["ci"], m["ba"], bins=[CIE, BAE], weights=m["S"] ** beta)
        HCACHE[k] = h
    return HCACHE[k]
def pci(nm, beta, ba_obs, sba):
    h = hist2(nm, beta)
    if ba_obs is None or sba is None: return h.sum(axis=1)
    g = np.exp(-0.5 * ((BAC - ba_obs) / sba) ** 2) + np.exp(-0.5 * ((BAC - (2 - ba_obs)) / sba) ** 2)  # reflect at 1
    return h @ g
def solve_vf_w(W, p, sig, rt, adc, alf=True):
    T = H.table(rt, adc)
    def f(V):
        Wi = V * H.interp_T(T, H.CIG, sig / V)
        w = p * (np.maximum(Wi, 1e-3) ** (-0.75) if alf else 1.0)
        return H.wmedian(Wi, w) - W
    lo, hi = 0.3, 2000.0
    if f(lo) > 0: return lo
    return brentq(f, lo, hi, xtol=1e-4)
def hud_vc_w(h, p, Pm, alf=True):
    Vf = solve_vf_w(h["W"], p, Pm["sig"], Pm["rt"], Pm["adc"], alf)
    R = 3 * h["rh"] * (70.0 / Pm["H0"]); x = R / H.hud_R50HI(h, Pm)
    return Vf * (1 - math.exp(-x / Pm["rt"]))
def med_i_pop(nm, beta, V=30.0, alf=True):
    p = pci(nm, beta, None, None); T = H.table(CEN["rt"], CEN["adc"])
    Wi = V * H.interp_T(T, H.CIG, CEN["sig"] / V)
    w = p * (Wi ** -0.75 if alf else 1.0)
    return math.degrees(math.acos(H.wmedian(H.CIG, w)))

def residuals(vcs, Pm, laws=("B", "N", "M"), feet=("canonical", "alt")):
    out = {}
    for foot in feet:
        for law in laws:
            if law != "B" and foot == "alt": continue
            d, s = [], []
            for h, V in zip(H.HUD, vcs):
                g, R, _ = H.hud_pred(h, law, foot, Pm)
                d.append(math.log10((V * 1e3) ** 2 / R / g)); s.append(h["s"])
            out[(law, foot)] = dict(H=H.boot_median(d, s), rows=d)
    return out
def run(nm, beta, sba=0.15, use_ba=True, alf=True, laws=("B", "N", "M"), feet=("canonical", "alt")):
    vcs = []
    for h in H.HUD:
        ba = h["ba"] if use_ba else None
        vcs.append(hud_vc_w(h, pci(nm, beta, ba, sba if use_ba else None), CEN, alf))
    r = residuals(vcs, CEN, laws, feet); r["_vc"] = vcs
    return r
def fmt(b): return f"{b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}]"

if __name__ == "__main__":
    P(f"INC2 {'MUTATE (nu = 1)' if MUT else ''}  HUD rows {len(H.HUD)}; Durbala b/a for "
      f"{sum(h['ba'] is not None for h in H.HUD)}; MC {NMC} orientations per shape family")
    # KC2
    m = MC["O20"]; P(f"KC2 MC: thin-oblate random median i (no weight) {math.degrees(math.acos(np.median(m['ci']))):.2f} deg "
                     f"(expect 60.0); mean cos i {m['ci'].mean():.4f} (expect 0.5); projected-area identity max err "
                     f"{max(MC[k]['chk'] for k in MC):.1e}")
    if MUT:
        r = run("T35", BETA_SB, laws=("B", "N"), feet=("canonical",))
        d = max(abs(a - b) for a, b in zip(r[("B", "canonical")]["rows"], r[("N", "canonical")]["rows"]))
        P(f"KC3 MUTATE: max |Delta_B - Delta_N| over HUD rows = {d:.2e}  {'PASS' if d < 1e-12 else 'FAIL'}")
        open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

    P("\n== Part 1a: selection weights from the HUDs' own margins ==")
    P(f"<mu_r>_e = mug0 - (g-r) + 1.12; median g-r {GR_MED:.2f}. Exponential-tail ML on [24, 26.5]:")
    P(f"  median colour: lam {lam_med:.3f} /mag (n {n_med}) -> k {k_med:.3f} dex/mag -> beta_SB = 2.5 k = {BETA_SB:.3f}  (CENTRAL, upper bound)")
    P(f"  own colour   : lam {lam_ind:.3f} /mag (n {n_ind}) -> k {k_ind:.3f} -> beta {2.5 * k_ind:.3f} (reported)")
    P(f"  r_e tail (Hill, r >= 1.5 kpc, n {len(rr)}): alpha {alpha_r:.3f} -> beta_r = {BETA_R:.3f}")
    P(f"  beta_FRIDA (q0 0.25 oblate, SB weight alone -> median i 48 deg as in FRIDA I): {BETA_FRIDA:.3f}")
    hist = np.histogram(mue_med, bins=np.arange(23.5, 26.6, 0.25))
    P("  <mu_r>_e histogram (median colour): " + " ".join(f"{e:.2f}:{c}" for e, c in zip(hist[1][:-1], hist[0])))
    BET = {"beta_SB": BETA_SB, "beta_r": BETA_R, "beta_FRIDA": BETA_FRIDA, "beta_0": 0.0}

    P("\n== Part 1b: selected inclination distributions (population; ALFALFA weight at V 30 km/s, sigma 8) ==")
    P(f"{'shape':6s} " + " ".join(f"{k:>16s}" for k in BET))
    for nm in ("T35", "O20", "O50", "R45", "P55"):
        P(f"{nm:6s} " + " ".join(f"{med_i_pop(nm, b):10.1f} deg     " for b in BET.values()))
    P("Durbala SDSS b/a of the HUDs: fraction > 0.7 = 0.343 (HIW1); Hu+2023 re-measured: 0.56.")
    for nm in ("T35", "O20", "O50", "R45"):
        mm = MC[nm]
        for bn, b in BET.items():
            w = mm["S"] ** b
            f0 = float(np.sum(w * (mm["ba"] > 0.7)) / w.sum())
            ban = np.abs(mm["ba"] + RNG.normal(0, 0.15, NMC)); ban = np.where(ban > 1, 2 - ban, ban)
            f1 = float(np.sum(w * (ban > 0.7)) / w.sum())
            if bn in ("beta_SB", "beta_0"):
                P(f"  {nm} {bn:10s}: model fraction b/a > 0.7 = {f0:.3f} (noise-free), {f1:.3f} (sigma_ba 0.15)")

    # KC1: HIW1 central reproduction (oblate q0 0.35 fixed, beta 0, population i)
    r0 = run("O35fix", 0.0, use_ba=False, laws=("B",), feet=("canonical",))
    kc1 = r0[("B", "canonical")]["H"]["median"]
    P(f"\nKC1 HIW1 central reproduced: HUD form B median {kc1:+.4f} (HIW1 -0.647)  {'PASS' if abs(kc1 + 0.647) < 0.005 else 'FAIL'}")

    P("\n== Part 1c: corrected HUD class medians (dex in g; boot 95 %) ==")
    res = {}
    def show(label, nm, beta, **kw):
        r = run(nm, beta, **kw); res[label] = r
        P(f"{label:44s} B can {fmt(r[('B','canonical')]['H'])}  B alt {r[('B','alt')]['H']['median']:+.3f}  "
          f"N {r[('N','canonical')]['H']['median']:+.3f}  MOND {r[('M','canonical')]['H']['median']:+.3f}")
        return r
    cen = show("CENTRAL T35, beta_SB, b/a sigma 0.15", "T35", BETA_SB)
    var = [("shape O20", dict(nm="O20")), ("shape O50", dict(nm="O50")), ("shape R45", dict(nm="R45")),
           ("shape P55 (reported)", dict(nm="P55")),
           ("beta_r", dict(beta=BETA_R)), ("beta_FRIDA", dict(beta=BETA_FRIDA)), ("beta 0", dict(beta=0.0)),
           ("beta own-colour SB", dict(beta=2.5 * k_ind)),
           ("sigma_ba 0.08", dict(sba=0.08)), ("sigma_ba 0.25", dict(sba=0.25)), ("population (b/a ignored)", dict(use_ba=False)),
           ("ALFALFA weight off", dict(alf=False))]
    for lab, ch in var:
        a = dict(nm="T35", beta=BETA_SB); a.update(ch); nm = a.pop("nm"); b = a.pop("beta")
        show(lab, nm, b, **a)
    # most favourable corner: search the bracket ends jointly for the highest median
    best = None
    for nm in ("T35", "O20", "O50", "R45"):
        for b in (BETA_SB, BETA_R, 2.5 * k_ind):
            for ub in (True, False):
                for sba in ((0.08, 0.15, 0.25) if ub else (None,)):
                    r = run(nm, b, sba=sba if sba else 0.15, use_ba=ub, laws=("B",), feet=("canonical",))
                    mdv = r[("B", "canonical")]["H"]["median"]
                    if best is None or mdv > best[0]: best = (mdv, nm, b, ub, sba, r)
    fav = run(best[1], best[2], sba=best[4] if best[4] else 0.15, use_ba=best[3]); res["FAVOURABLE"] = fav
    P(f"{'FAVOURABLE corner ' + best[1] + f' beta {best[2]:.2f} ' + ('b/a ' + str(best[4]) if best[3] else 'pop'):44s} "
      f"B can {fmt(fav[('B','canonical')]['H'])}  B alt {fav[('B','alt')]['H']['median']:+.3f}  "
      f"N {fav[('N','canonical')]['H']['median']:+.3f}  MOND {fav[('M','canonical')]['H']['median']:+.3f}")

    def word(c, f):
        cu, fu, cm = c[("B", "canonical")]["H"]["ci95"][1], f[("B", "canonical")]["H"]["ci95"][1], c[("B", "canonical")]["H"]["median"]
        if cu >= -0.10: return "INCLINATION BIAS EXPLAINS THE LOW"
        if fu >= -0.10: return "NO VERDICT"
        return "PARTLY" if cm - (-0.647) >= 0.10 else "CANNOT"
    W0 = word(cen, fav)
    frag = []
    for lab, _ in var:
        if "reported" in lab: continue
        if word(res[lab], fav) != W0: frag.append(lab)
    P(f"\nWORD (form B canonical, HUDs): {W0}{'  FRAGILE: ' + ', '.join(frag) if frag else '  (not FRAGILE)'}")
    P(f"central shift vs HIW1 central: {cen[('B','canonical')]['H']['median'] + 0.647:+.3f} dex")

    P("\n== Part 1d: required beta (T35, population and b/a sigma 0.15) ==")
    req = {}
    for ub in (False, True):
        def medB(b):
            return run("T35", b, use_ba=ub, laws=("B",), feet=("canonical",))[("B", "canonical")]["H"]["median"]
        grid = [0, 2, 4, 6, 8, 12, 16, 24, 32, 48]
        vals = [medB(b) for b in grid]
        P(f"  {'b/a' if ub else 'pop'}: " + " ".join(f"b{b}:{v:+.3f}" for b, v in zip(grid, vals)))
        for tgt in (-0.10, 0.0):
            j = next((k for k in range(len(grid) - 1) if vals[k] < tgt <= vals[k + 1]), None)
            if j is None: P(f"    target {tgt:+.2f}: not reached up to beta 48"); continue
            bq = brentq(lambda b: medB(b) - tgt, grid[j], grid[j + 1], xtol=0.05)
            mm = MC["T35"]; w = mm["S"] ** bq
            f0 = float(np.sum(w * (mm["ba"] > 0.7)) / w.sum())
            ban = np.abs(mm["ba"] + RNG.normal(0, 0.15, NMC)); ban = np.where(ban > 1, 2 - ban, ban)
            f1 = float(np.sum(w * (ban > 0.7)) / w.sum())
            req[(ub, tgt)] = bq
            P(f"    target {tgt:+.2f}: beta {bq:.2f} ({bq / BETA_SB:.1f} x beta_SB); median i {med_i_pop('T35', bq):.1f} deg; "
              f"fraction b/a > 0.7: {f0:.3f} noise-free, {f1:.3f} with sigma_ba 0.15 (Durbala 0.343, Hu+2023 0.56)")

    P("\n== Part 2: empirical tests ==")
    # UDP1 fixed-i residuals (i = 60 deg, V = W50 / 2 sin i)
    dfix, bas, Vp = [], [], []
    for h in H.HUD:
        g, R, _ = H.hud_pred(h, "B", "canonical", CEN)
        V = h["W"] / (2 * 0.866)
        dfix.append(math.log10((V * 1e3) ** 2 / R / g)); bas.append(h["ba"]); Vp.append(math.sqrt(g * R) / 1e3)
    dfix, Vp = np.array(dfix), np.array(Vp)
    okb = np.array([b is not None for b in bas]); bav = np.array([b if b is not None else np.nan for b in bas])
    def slope(x, y): return float(np.polyfit(x, y, 1)[0])
    def mad(y): return float(1.4826 * np.median(np.abs(y - np.median(y))))
    s_obs = slope(bav[okb], dfix[okb]); m_obs = mad(dfix)
    bs = [slope(bav[okb][ix], dfix[okb][ix]) for ix in (RNG.integers(0, okb.sum(), okb.sum()) for _ in range(2000))]
    from scipy.stats import spearmanr
    rs = spearmanr(bav[okb], dfix[okb])
    P(f"E1 observed: fixed-i (60 deg) Delta_B vs Durbala b/a: slope {s_obs:+.3f} dex per unit b/a "
      f"[{np.percentile(bs, 2.5):+.3f}, {np.percentile(bs, 97.5):+.3f}], Spearman {rs.correlation:+.3f} (p {rs.pvalue:.2f}), n {okb.sum()}")
    P(f"E2 observed: median {np.median(dfix):+.3f}, robust scatter {m_obs:.3f} dex (n {len(dfix)})")
    # simulate the hypothesis: law true, Delta is all inclination, i from the required-beta population
    T = H.table(CEN["rt"], CEN["adc"])
    xs = np.array([3 * h["rh"] / H.hud_R50HI(h, CEN) for h in H.HUD])
    Vf_true = Vp / (1 - np.exp(-xs / CEN["rt"]))
    eW = np.array([h["eW"] for h in H.HUD])
    for ub in (False, True):
        bq = req.get((ub, 0.0))
        for label, beta in (("required beta (zero)", bq), ("beta_SB", BETA_SB)):
            if beta is None: continue
            mm = MC["T35"]; ws = mm["S"] ** beta
            sims_s, sims_m, sims_med = [], [], []
            idx_g = []
            for k in range(len(H.HUD)):
                Wi = Vf_true[k] * H.interp_T(T, mm["ci"], CEN["sig"] / Vf_true[k])
                p = ws * Wi ** -0.75; p = p / p.sum()
                idx_g.append(RNG.choice(NMC, size=1000, p=p))
            idx_g = np.array(idx_g)
            Wd = np.array([Vf_true[k] * H.interp_T(T, mm["ci"][idx_g[k]], CEN["sig"] / Vf_true[k]) for k in range(len(H.HUD))])
            for r_ in range(1000):
                j = idx_g[:, r_]
                Wm = Wd[:, r_].copy()
                Wm = np.maximum(Wm + RNG.normal(0, 1, len(Wm)) * eW, 5.0)
                d = 2 * np.log10(Wm / (2 * 0.866) / Vp)
                ba = np.abs(mm["ba"][j] + RNG.normal(0, 0.15, len(j))); ba = np.where(ba > 1, 2 - ba, ba)
                sims_s.append(slope(ba[okb], d[okb])); sims_m.append(mad(d)); sims_med.append(np.median(d))
            sims_s, sims_m, sims_med = map(np.array, (sims_s, sims_m, sims_med))
            ps = 2 * min(np.mean(sims_s <= s_obs), np.mean(sims_s >= s_obs))
            pm = 2 * min(np.mean(sims_m <= m_obs), np.mean(sims_m >= m_obs))
            P(f"  H[{label}, beta {beta:.2f}]: sim median {np.median(sims_med):+.3f}; slope 99 % "
              f"[{np.percentile(sims_s, 0.5):+.3f}, {np.percentile(sims_s, 99.5):+.3f}] p {ps:.3f} -> E1 "
              f"{'REJECTED' if ps < 0.01 else 'not rejected'}; scatter 99 % [{np.percentile(sims_m, 0.5):.3f}, "
              f"{np.percentile(sims_m, 99.5):.3f}] p {pm:.3f} -> E2 {'REJECTED' if pm < 0.01 else 'not rejected'}")
        break   # population form of the hypothesis is the one tested (b/a enters through the simulated noise)
    # E3: per-galaxy b/a inclinations (Durbala estimator)
    Pd = dict(CEN, inc="durbala")
    dd, bb = [], []
    for h in H.HUD:
        V = H.hud_vc(h, Pd, {})
        if V is None: continue
        g, R, _ = H.hud_pred(h, "B", "canonical", CEN)
        dd.append(math.log10((V * 1e3) ** 2 / R / g)); bb.append(h["ba"])
    dd, bb = np.array(dd), np.array(bb)
    bs3 = [slope(bb[ix], dd[ix]) for ix in (RNG.integers(0, len(bb), len(bb)) for _ in range(2000))]
    rs3 = spearmanr(bb, dd)
    P(f"E3 per-galaxy b/a inclination (q0 0.35, i >= 20): median {np.median(dd):+.3f}; slope {slope(bb, dd):+.3f} "
      f"[{np.percentile(bs3, 2.5):+.3f}, {np.percentile(bs3, 97.5):+.3f}], Spearman {rs3.correlation:+.3f} (p {rs3.pvalue:.3f}); law predicts 0")
    for lo_, hi_ in ((0, 0.5), (0.5, 0.7), (0.7, 1.01)):
        sel = (bav >= lo_) & (bav < hi_)
        P(f"   b/a [{lo_:.1f}, {min(hi_,1):.1f}): n {sel.sum():3d}  fixed-i median {np.median(dfix[sel]):+.3f}  "
          f"W50 median {np.median([h['W'] for h, s in zip(H.HUD, sel) if s]):.0f} km/s")

    # FRIDA
    P("\nFRIDA rows (HIW1 central chain, FRIDA i_HI):")
    fr_d, fr_i, fr_io = [], [], []
    for nm in H.FRN:
        V = H.frida_vc(nm, CEN); g, R = H.frida_pred(nm, "B", "canonical", CEN)
        d = math.log10((V * 1e3) ** 2 / R / g); iHI = H.T2[nm][4]
        ba = H.DUR.get(nm.split()[1], {}).get("b/a", "")
        io = None
        if ba:
            c2 = (float(ba) ** 2 - 0.35 ** 2) / (1 - 0.35 ** 2); io = math.degrees(math.acos(min(math.sqrt(max(c2, 0)), 1)))
        fr_d.append(d); fr_i.append(iHI); fr_io.append(io)
        P(f"  {nm}: i_HI {iHI:2d} +- {H.T2[nm][5]:2d}  SDSS b/a {ba or '--':>5s} -> i_opt {('%.0f' % io) if io is not None else '--':>3s}  Delta_B {d:+.3f}")
    rsf = spearmanr(fr_i, fr_d)
    P(f"  Spearman(Delta_B, i_HI) {rsf.correlation:+.3f} (p {rsf.pvalue:.2f}); median FRIDA Delta_B {np.median(fr_d):+.3f}")
    pairs = [(a, b) for a, b in zip(fr_i, fr_io) if b is not None]
    if pairs:
        P(f"  i_HI - i_opt(SDSS): median {np.median([a - b for a, b in pairs]):+.1f} deg (n {len(pairs)})")

    P("\n== Part 3: AGC 114905 (UDP1 resolved row: V 26.9 at i 31, R 9.9 kpc, V_bar 21.4) ==")
    dB31 = -0.7265
    gobs = (26.9e3) ** 2 / (9.9 * H.KPC); gN = (21.4e3) ** 2 / (9.9 * H.KPC)
    gM = float(H.gl(np.array([gN / H.A0_MOND]))[0]) * H.A0_MOND
    gB = float(H.gl(np.array([gN / H.A0["canonical"]]))[0]) * H.A0["canonical"]
    P(f"  check: direct form B at i 31 {math.log10(gobs / gB):+.3f} (UDP1 row {dB31:+.3f}); Newton {math.log10(gobs / gN):+.3f}; MOND {math.log10(gobs / gM):+.3f}")
    a114 = {}
    for lab, i in (("Mancera Pina+2022 HI", 32), ("Mancera Pina+2024 optical", 31), ("Lelli 2024 fit", 15), ("MOND-required (MP2022)", 10.8)):
        sh = 2 * math.log10(math.sin(math.radians(31)) / math.sin(math.radians(i)))
        a114[lab] = (i, dB31 + sh, math.log10(gobs / gN) + sh, math.log10(gobs / gM) + sh)
        P(f"  i {i:5.1f} ({lab:26s}): form B {dB31 + sh:+.3f}  Newton {math.log10(gobs / gN) + sh:+.3f}  MOND {math.log10(gobs / gM) + sh:+.3f}")

    # outputs
    with open(os.path.join(HERE, "inc2_table.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["name", "W50", "ba_durbala", "Vc_central", "D_B_can_central", "D_B_can_fixed60", "D_N_central", "D_M_central"])
        for k, h in enumerate(H.HUD):
            w.writerow([h["name"], h["W"], h["ba"] if h["ba"] is not None else "", f"{cen['_vc'][k]:.2f}",
                        f"{cen[('B','canonical')]['rows'][k]:.4f}", f"{dfix[k]:.4f}", f"{cen[('N','canonical')]['rows'][k]:.4f}",
                        f"{cen[('M','canonical')]['rows'][k]:.4f}"])
    J = dict(word=W0, fragile=frag, betas=BET, kc1=kc1,
             central={f"{a}_{b}": res["CENTRAL T35, beta_SB, b/a sigma 0.15"][(a, b)]["H"] for a, b in (("B", "canonical"), ("B", "alt"), ("N", "canonical"), ("M", "canonical"))},
             favourable={f"{a}_{b}": fav[(a, b)]["H"] for a, b in (("B", "canonical"), ("B", "alt"), ("N", "canonical"), ("M", "canonical"))},
             variants={k: v[("B", "canonical")]["H"] for k, v in res.items()},
             required_beta={f"{'ba' if k[0] else 'pop'}_{k[1]}": v for k, v in req.items()}, agc114905=a114)
    json.dump(J, open(os.path.join(HERE, "inc2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
