#!/usr/bin/env python3
"""EBM1 (EBM1_CRITERIA.md, local commit da4962e05d): both wide-binary estimators on one planted mock with
unresolved companions.

  python3 -I -B ebm1.py --smoke            harness and timing check on a small throwaway mock (seed 31337, 60,000 draws); its fit is not read
  python3 -I -B ebm1.py --mocks            draw every mock, his statistic, tail match, K0, K2, row CSVs
  python3 -I -B ebm1.py --fit              our frozen estimator on every row CSV (sequential, niced)
  python3 -I -B ebm1.py --words            words, ebm1.json, Lean integers
  EBM1_MUTATE=1 python3 -I -B ebm1.py --mutate   kick amplitude 0 at f_match (reads ebm1.json)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, importlib.util, json, os, re, subprocess, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
VET1 = REPO / "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py"
HIS_DIR = REPO / "real_research/data/widebinaries/dvn1_devine_24903799/x/catalogs"
HIS_CAT = HIS_DIR / "wave7A_dr4_wide_binaries_catalog.csv"
HIS_BINS = HIS_DIR / "wave7A_dr4_accel_bins_and_stress_tests.csv"
HIS_CAT_SHA = "ecd530b4e2adf43e2f10bbbedd4468d1dccb27d62c19e062d188451037fa8e56"
HIS_BINS_SHA = "aa35e1f58a068ab5125830f110615f51f22dcfdb5d7f218bf74c4a6722cb49d3"
ROWS = HERE / "rows"
COLS = ["sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc"]

EDGES_AU = np.array([200., 350., 550., 850., 1300., 2000., 3200., 5000., 8000., 14000., 30000.])
CTRL = (200., 850.)
WIDE = (5000., 30000.)
TAIL_T1 = np.array([0.0145, 0.0125, 0.0269, 0.0376])        # his Tier 1 table, four widest bins
FH = [0.0, 0.10, 0.20, 0.30, 0.40]
PLANT = {"N": 1.0, "B_can": 1.1375, "B_alt": 1.1575}
REG = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}   # registered gamma-hat, sigma_fit
D1 = {"canonical": (1.1700, 0.0500, 0.9686), "alt": (1.1625, 0.0525, 0.9708)}
FOOT = (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]"))
TRUTH_OF = {"canonical": "B_can", "alt": "B_alt"}
N_DRAW = 265_000      # sized from the throwaway timing mock (11.3 % of draws land inside 2-30 kAU) to hold about 30,000
NBOOT = 200
TOL = 0.03


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def pipe():
    if sha(PIPE) != PIPE_SHA: raise SystemExit("pipeline sha256 differs from the frozen one")
    sp = importlib.util.spec_from_file_location("wbp_frozen", str(PIPE))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def kepler_E(Ma, e):
    """Eccentric anomaly. Newton from E = pi on the folded branch [0, pi] (convex there, so monotone)."""
    M = np.mod(Ma, 2 * np.pi)
    flip = M > np.pi
    Mf = np.where(flip, 2 * np.pi - M, M)
    E = np.full_like(Mf, np.pi)
    for _ in range(80):
        E = E - (E - e * np.sin(E) - Mf) / (1 - e * np.cos(E))
    assert np.max(np.abs(E - e * np.sin(E) - Mf)) < 1e-9
    return np.where(flip, 2 * np.pi - E, E)


def make_mock(P, seed, truth, f_h, a_hi_kAU=60.0, ecc_alpha=1.0, ain_lo_au=10.0, res_arcsec=0.5,
              kick_amp=1.0, n_draw=N_DRAW):
    """Own generator (EBM1_CRITERIA.md section 3). Returns observables for pairs with 0.2 < s_obs < 30 kAU."""
    rng = np.random.default_rng(seed)
    G, MSUN, AU, KAU = P.G, P.MSUN, P.AU, P.KAU
    N = n_draw
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mvis = M1 + M2
    d = (rng.uniform(25.0 ** 3, 250.0 ** 3, N)) ** (1 / 3.0)
    # unresolved companion
    hid = rng.uniform(0, 1, N) < f_h
    host = np.where(rng.uniform(0, 1, N) < 0.5, M1, M2)
    q_in = rng.uniform(0.1, 1.0, N)
    a_res = res_arcsec * d                                    # AU
    a_in = np.exp(rng.uniform(np.log(ain_lo_au), np.log(np.maximum(a_res, ain_lo_au * 1.0000001)), N)) * AU
    hid &= a_res > ain_lo_au
    Mc = np.where(hid, q_in * host, 0.0)
    Mtrue = Mvis + Mc
    # wide orbit
    p = -0.6
    lo, hi = 0.1 ** p, a_hi_kAU ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * KAU
    e = rng.uniform(0, 1, N) ** (1.0 / (ecc_alpha + 1.0))     # f(e) ~ e^alpha; alpha 1 is thermal
    Ma = rng.uniform(0, 2 * np.pi, N)
    E = kepler_E(Ma, e)
    n = np.sqrt(G * Mtrue * MSUN / a_sma ** 3)
    b_ = a_sma * np.sqrt(1 - e ** 2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    vv = np.sum(v3[:, :2000] ** 2, axis=0)
    assert np.allclose(vv, G * Mtrue[:2000] * MSUN * (2 / r3d[:2000] - 1 / a_sma[:2000]), rtol=1e-8)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = G * Mtrue * MSUN / r3d ** 2
    # plant
    ginf = PLANT[truth]
    a0 = P.A0_ALT if truth == "B_alt" else P.A0_CAN
    gam = P.gamma_of_y(g_true / a0, ginf, P.y_extN(a0))
    # kick: photocentre motion of the inner pair, isotropic, two sky components
    l = q_in ** 3.5
    B = np.abs(q_in / (1 + q_in) - l / (1 + l))
    v_in = np.sqrt(G * host * (1 + q_in) * MSUN / a_in)
    ct = rng.uniform(-1, 1, N); st = np.sqrt(1 - ct ** 2); ph = rng.uniform(0, 2 * np.pi, N)
    kx = np.where(hid, kick_amp * v_in * B * st * np.cos(ph), 0.0)
    ky = np.where(hid, kick_amp * v_in * B * st * np.sin(ph), 0.0)
    vx, vy = gam * v3[0] + kx, gam * v3[1] + ky
    # Gaia noise (the pipeline's error table and DR4 factors)
    G1 = P.MG_of_mass(M1) + 5 * np.log10(d / 10.0)
    G2 = P.MG_of_mass(M2) + 5 * np.log10(d / 10.0)
    spm = np.sqrt(P.sigma_pm(G1, True) ** 2 + P.sigma_pm(G2, True) ** 2)
    splx = 1 / np.sqrt(P.sigma_plx(G1, True) ** -2 + P.sigma_plx(G2, True) ** -2)
    d_obs = 1000.0 / (1000.0 / d + splx * rng.standard_normal(N))
    dkpc = d / 1000.0
    pmx = vx / (4.74e3 * dkpc) + spm * rng.standard_normal(N)
    pmy = vy / (4.74e3 * dkpc) + spm * rng.standard_normal(N)
    vp = np.hypot(pmx, pmy) * 4.74e3 * (d_obs / 1000.0)        # m/s
    s_obs = s_proj * (d_obs / d)
    fm = 1 + 0.05 * rng.standard_normal(N)
    M_obs = Mvis * fm
    sel = ((np.maximum(G1, G2) < 17.0) & (d_obs > 0) & (M_obs > 0.2)
           & (s_obs > 0.2 * KAU) & (s_obs < 30.0 * KAU))
    vt = vp / np.sqrt(G * M_obs * MSUN / s_obs)
    return dict(s_au=(s_obs / AU)[sel], vt=vt[sel], vp_kms=(vp / 1e3)[sel], M1=(M1 * fm)[sel], M2=(M2 * fm)[sel],
                d_obs=d_obs[sel], hid=hid[sel], n_draw=N)


# ---------------------------------------------------------------- his statistic (criteria section 2)
def core_med(s_au, vt, lo, hi):
    m = (s_au >= lo) & (s_au < hi) & (vt < 1.5)
    return (float(np.median(vt[m])) if m.sum() else float("nan")), int(m.sum())


def his_stat(s_au, vt, ref=None, boot=0, rng=None):
    """Per-bin core medians, tail fractions, and (with a reference) the calibrated ratios."""
    keep = vt < 3.0
    s, v = s_au[keep], vt[keep]
    out = {"bins": []}
    for i in range(len(EDGES_AU) - 1):
        lo, hi = EDGES_AU[i], EDGES_AU[i + 1]
        inb = (s >= lo) & (s < hi)
        med, n15 = core_med(s, v, lo, hi)
        n3 = int(inb.sum())
        out["bins"].append({"lo": lo, "hi": hi, "N_vt3": n3, "N_vt1p5": n15, "med": med,
                            "f_tail": (n3 - n15) / n3 if n3 else float("nan")})
    out["med_ctrl"], out["N_ctrl"] = core_med(s, v, *CTRL)
    out["med_wide"], out["N_wide"] = core_med(s, v, *WIDE)
    if ref is not None:
        rc = out["med_ctrl"] / ref["med_ctrl"]
        for b, rb in zip(out["bins"], ref["bins"]):
            b["C"] = (b["med"] / rb["med"]) / rc
        out["C_wide"] = (out["med_wide"] / ref["med_wide"]) / rc
        if boot:
            cm = (s >= CTRL[0]) & (s < CTRL[1]) & (v < 1.5); vc = v[cm]
            wm = (s >= WIDE[0]) & (s < WIDE[1]) & (v < 1.5); vw = v[wm]
            bc = np.array([np.median(vc[rng.integers(0, len(vc), len(vc))]) for _ in range(boot)])
            bw = np.array([np.median(vw[rng.integers(0, len(vw), len(vw))]) for _ in range(boot)])
            out["C_wide_err"] = float(np.std((bw / ref["med_wide"]) / (bc / ref["med_ctrl"]), ddof=1))
            for b, rb in zip(out["bins"], ref["bins"]):
                bm = (s >= b["lo"]) & (s < b["hi"]) & (v < 1.5); vb = v[bm]
                bb = np.array([np.median(vb[rng.integers(0, len(vb), len(vb))]) for _ in range(boot)])
                b["C_err"] = float(np.std((bb / rb["med"]) / (bc / ref["med_ctrl"]), ddof=1))
    return out


def tail_score(st):
    return float(np.sum(np.abs(np.array([b["f_tail"] for b in st["bins"][6:10]]) - TAIL_T1)))


# ---------------------------------------------------------------- rows for our estimator
def write_row(name, mock, vt_cut=None):
    ROWS.mkdir(exist_ok=True)
    m = (mock["s_au"] > 2000.0) & (mock["s_au"] < 30000.0)
    mt = mock["M1"] + mock["M2"]
    m &= (mt > 0.464) & (mt < 4.31)
    if vt_cut is not None: m &= mock["vt"] < vt_cut
    p = ROWS / f"{name}.csv"
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(COLS)
        for i in np.flatnonzero(m):
            w.writerow([repr(float(mock["s_au"][i] / 1e3)), repr(float(mock["vp_kms"][i])), repr(float(mock["M1"][i])),
                        repr(float(mock["M2"][i])), repr(float(mock["d_obs"][i]))])
    return int(m.sum())


def fit_one(name):
    p = ROWS / f"{name}.csv"; out = Path(str(p) + ".fit.json"); log = Path(str(p) + ".pipeline.log")
    if out.exists(): return name, "cached", 0.0
    t0 = time.time()
    with open(log, "w") as fh:
        r = subprocess.run(["nice", "-n", "15", sys.executable, "-B", str(VET1), "--_child-fit", str(p),
                            "--_child-out", str(out)], stdout=fh, stderr=subprocess.STDOUT,
                           env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
                                    OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"))
    return name, r.returncode, time.time() - t0


def read_fit(name):
    d = json.load(open(ROWS / f"{name}.csv.fit.json"))
    if "error" in d: return {"error": d["error"]}
    txt = open(ROWS / f"{name}.csv.pipeline.log").read()
    res = {}
    for f, lab in FOOT:
        g, s, n = d["fits"][lab][0][:3]
        mk = re.search(re.escape(lab) + r"\s+gamma_inf = [0-9.]+ \+- [0-9.]+\s+\(chi2/bin=([0-9.]+), bins=(\d+), kappa=([0-9.]+)\)", txt)
        res[f] = {"g": round(g, 6), "s": round(s, 6), "N": n,
                  "kappa": float(mk.group(3)) if mk else None, "chi2_bin": float(mk.group(1)) if mk else None}
    return res


# ---------------------------------------------------------------- cells
def cell_name(truth, fh): return f"{truth}_fh{int(round(fh * 100)):02d}"


def seed_of(truth, fh): return 1000 + 100 * list(PLANT).index(truth) + int(round(fh * 100))


INFO = {  # name: (truth, f_h, kwargs)
    "I2_a300_fh00": ("N", 0.0, dict(a_hi_kAU=300.0)), "I2_a300_fh20": ("N", 0.20, dict(a_hi_kAU=300.0)),
    "I3_ecc1p3_fh00": ("N", 0.0, dict(ecc_alpha=1.3)),
    "I4_soft_fh20": ("N", 0.20, dict(ain_lo_au=30.0, res_arcsec=1.0)),
    "K3_seed2_N_fh00": ("N", 0.0, dict()),
}
INFO_SEED = {"I2_a300_fh00": 2001, "I2_a300_fh20": 2002, "I3_ecc1p3_fh00": 2003, "I4_soft_fh20": 2004,
             "K3_seed2_N_fh00": 9001}
REF_SEED = 7


def k0(P):
    """His statistic on his own Tier 1 pairs against his published table."""
    if sha(HIS_CAT) != HIS_CAT_SHA or sha(HIS_BINS) != HIS_BINS_SHA:
        return {"word": "FAIL", "why": "sha256 of his tables differs"}, None
    rows = list(csv.DictReader(open(HIS_CAT, newline="")))
    t1 = np.array([str(r["tier1"]).strip().lower() in ("1", "true", "t", "yes") for r in rows])
    f = lambda k: np.array([float(r[k]) for r in rows])
    s_au, v2d, mt, vt_his = f("s_au"), f("v_2d_kms"), f("mass_tot_msun"), f("v_tilde")
    vt = v2d * 1e3 / np.sqrt(P.G * mt * P.MSUN / (s_au * P.AU))
    tab = [r for r in csv.DictReader(open(HIS_BINS, newline="")) if r["tier"] == "Tier1_DR4_NSS_AltNSS"]
    assert len(tab) == 10
    ref = {"bins": [{"med": float(r["med_vt_mc_newt_1p5"])} for r in tab]}
    n15 = np.array([float(r["N_vt1p5"]) for r in tab])
    mref = np.array([b["med"] for b in ref["bins"]])
    ref["med_ctrl"] = float(np.sum(n15[:3] * mref[:3]) / np.sum(n15[:3]))
    ref["med_wide"] = float(np.sum(n15[7:10] * mref[7:10]) / np.sum(n15[7:10]))
    st = his_stat(s_au[t1], vt[t1], ref=ref, boot=NBOOT, rng=np.random.default_rng(424242))
    okmed, okcal, lines = 0, 0, []
    for i, (b, r) in enumerate(zip(st["bins"], tab)):
        dn = abs(b["N_vt1p5"] / float(r["N_vt1p5"]) - 1)
        dm = abs(b["med"] - float(r["med_vt_obs_1p5"]))
        dc = abs(b["C"] - float(r["gamma_eff_cal_1p5"]))
        a = dn <= 0.01 and dm <= 0.005
        okmed += a
        if i >= 3: okcal += dc <= 0.015
        lines.append({"bin": [b["lo"], b["hi"]], "N": b["N_vt1p5"], "N_his": float(r["N_vt1p5"]), "med": round(b["med"], 4),
                      "med_his": float(r["med_vt_obs_1p5"]), "C": round(b["C"], 4), "C_his": float(r["gamma_eff_cal_1p5"]),
                      "f_tail": round(b["f_tail"], 4), "f_tail_his": float(r["f_tail_gt_1p5"])})
    word = "PASS" if (okmed >= 9 and okcal == 7) else "FAIL"
    return {"word": word, "bins_median_ok": int(okmed), "bins_cal_ok_above_850": int(okcal),
            "median_abs_frac_vt_vs_his_column": float(np.median(np.abs(vt[t1] / vt_his[t1] - 1))),
            "N_tier1": int(t1.sum()), "rows": lines}, st


def do_mocks(smoke=False):
    P = pipe()
    out = {"cells": {}, "info": {}, "row_counts": {}}
    if smoke:
        mk = make_mock(P, 31337, "N", 0.0, n_draw=60_000)
        ROWS.mkdir(exist_ok=True)
        n = write_row("SMOKE_not_graded", mk)
        print("smoke rows in domain", n, "| pairs 0.2-30 kAU", len(mk["vt"]))
        nm, rc, dt = fit_one("SMOKE_not_graded")
        print("smoke fit", rc, f"{dt:.0f} s")
        return
    ref_mock = make_mock(P, REF_SEED, "N", 0.0)
    ref = his_stat(ref_mock["s_au"], ref_mock["vt"])
    out["ref"] = {"seed": REF_SEED, "med_ctrl": ref["med_ctrl"], "med_wide": ref["med_wide"],
                  "bins": [{k: b[k] for k in ("lo", "hi", "N_vt1p5", "med", "f_tail")} for b in ref["bins"]]}
    brng = np.random.default_rng(555)
    for truth in PLANT:
        for fh in FH:
            nm = cell_name(truth, fh)
            mk = make_mock(P, seed_of(truth, fh), truth, fh)
            st = his_stat(mk["s_au"], mk["vt"], ref=ref, boot=NBOOT, rng=brng)
            st["tail_score"] = tail_score(st)
            st["hidden_fraction_in_domain"] = float(np.mean(mk["hid"][(mk["s_au"] > 2000) & (mk["s_au"] < 30000)]))
            out["cells"][nm] = st
            out["row_counts"][nm] = write_row(nm, mk)
            if truth == "N":
                out["row_counts"]["I5_vt3_" + nm] = write_row("I5_vt3_" + nm, mk, vt_cut=3.0)
            print(nm, "N_domain", out["row_counts"][nm], "C_wide %.4f +- %.4f" % (st["C_wide"], st["C_wide_err"]),
                  "tail", [round(b["f_tail"], 4) for b in st["bins"][6:10]], "score %.4f" % st["tail_score"], flush=True)
    for nm, (truth, fh, kw) in INFO.items():
        mk = make_mock(P, INFO_SEED[nm], truth, fh, **kw)
        # same baseline reference as the graded cells: a variant is a mismatch test for both estimators
        st = his_stat(mk["s_au"], mk["vt"], ref=ref, boot=NBOOT, rng=brng)
        st["tail_score"] = tail_score(st)
        out["info"][nm] = st
        out["row_counts"][nm] = write_row(nm, mk)
        print(nm, "N_domain", out["row_counts"][nm], "C_wide %.4f +- %.4f" % (st["C_wide"], st["C_wide_err"]), flush=True)
    # K2: his statistic, Newton, no companions, reference from a second seed
    c0 = out["cells"]["N_fh00"]
    out["K2"] = {"word": "PASS" if all(abs(b["C"] - 1) <= 2 * b["C_err"] for b in c0["bins"][3:]) else "FAIL",
                 "C": [round(b["C"], 4) for b in c0["bins"][3:]], "C_err": [round(b["C_err"], 4) for b in c0["bins"][3:]]}
    k, st_real = k0(P)
    out["K0"] = k
    if st_real is not None:
        out["I1_his_real_tier1"] = {"C_wide": st_real["C_wide"], "C_wide_err": st_real["C_wide_err"],
                                    "N_ctrl": st_real["N_ctrl"], "N_wide": st_real["N_wide"]}
    json.dump(out, open(HERE / "ebm1_mocks.json", "w"), indent=1)
    print("K0", k["word"], "| K2", out["K2"]["word"])


def all_rows():
    names = [cell_name(t, f) for t in PLANT for f in FH] + list(INFO)
    names += ["I5_vt3_" + cell_name("N", f) for f in FH]
    return names


def do_fit():
    if sha(PIPE) != PIPE_SHA: raise SystemExit("pipeline sha256 differs")
    names = all_rows()
    first = None
    for nm in names:
        if nm.startswith("I5_vt3_") and first is not None and first > 240 and nm[-2:] in ("10", "30"):
            print(nm, "skipped (criteria section 7: one fit took more than 4 minutes)", flush=True); continue
        nm_, rc, dt = fit_one(nm)
        if first is None and rc != "cached": first = dt
        print(nm, rc, f"{dt:.0f} s", flush=True)


def I5(x): return int(round(x * 1e5))


def word(g, s, p):
    """Decided on integer twins (x 1e5), so that a value sitting exactly on a line reads the same here and in Lean."""
    G_, S_, P_ = I5(g), I5(s), I5(p)
    if abs(G_ - P_) <= max(2 * S_, I5(TOL)): return "RECOVERS"
    return "BIASED HIGH" if G_ > P_ else "BIASED LOW"


def primary(wn, wb):
    if wn == "RECOVERS" and wb == "RECOVERS": return "RECOVERS BOTH TRUTHS"
    if wn != "RECOVERS" and wb != "RECOVERS": return f"BIASED ON BOTH (Newton {wn[7:]}, boost {wb[7:]})"
    if wn != "RECOVERS": return f"BIASED ON NEWTON ({wn[7:]})"
    return f"BIASED ON THE BOOST ({wb[7:]})"


def do_words(mutate_lean=False):
    mk = json.load(open(HERE / "ebm1_mocks.json"))
    ours = {}
    for nm in all_rows():
        if (ROWS / f"{nm}.csv.fit.json").exists(): ours[nm] = read_fit(nm)
    C = mk["cells"]
    out = {"K0": mk["K0"]["word"], "K2": mk["K2"]["word"], "row_counts": mk["row_counts"], "footings": {}, "ours": ours,
           "lean": {}}
    fmatch = {}
    for truth in PLANT:
        sc = [C[cell_name(truth, f)]["tail_score"] for f in FH]
        i = int(np.argmin(sc))
        fmatch[truth] = {"f_match": FH[i], "scores": [round(x, 4) for x in sc],
                         "flag": "AT THE EDGE OF THE SCAN" if i == len(FH) - 1 else ("AT ZERO" if i == 0 else "")}
    out["f_match"] = fmatch
    C_N0 = C["N_fh00"]["C_wide"]
    for f, _ in FOOT:
        tb = TRUTH_OF[f]; pb = PLANT[tb]
        S = (C[cell_name(tb, 0.0)]["C_wide"] - C_N0) / (pb - 1)
        tab = {}
        for truth, p in (("N", 1.0), (tb, pb)):
            for fh in FH:
                nm = cell_name(truth, fh)
                o = ours.get(nm, {}).get(f)
                gh = round(1 + (C[nm]["C_wide"] - C_N0) / S, 5); sh = round(C[nm]["C_wide_err"] / S, 5)
                tab[nm] = {"planted": p, "ours": o, "ours_word": word(o["g"], o["s"], p) if o else None,
                           "his_g": gh, "his_s": sh, "his_word": word(gh, sh, p),
                           "C_wide": round(C[nm]["C_wide"], 4), "tail": [round(b["f_tail"], 4) for b in C[nm]["bins"][6:10]]}
        k1 = all(tab[cell_name(t, 0.0)]["ours_word"] == "RECOVERS" for t in ("N", tb))
        nN, nB = cell_name("N", fmatch["N"]["f_match"]), cell_name(tb, fmatch[tb]["f_match"])
        on, ob = tab[nN], tab[nB]
        lo, hi = REG[f][0] - REG[f][1], REG[f][0] + REG[f][1]
        res = {"S": round(S, 4), "C_N0": round(C_N0, 4), "table": tab, "K1": "PASS" if k1 else "FAIL",
               "cells_read": [nN, nB],
               "OURS": primary(on["ours_word"], ob["ours_word"]) if k1 else "NOT EVALUABLE (K1)",
               "OURS_as_computed": primary(on["ours_word"], ob["ours_word"]),
               "HIS": primary(on["his_word"], ob["his_word"]) if mk["K0"]["word"] == "PASS" else "NOT EVALUABLE (K0)",
               "HIS_as_computed": primary(on["his_word"], ob["his_word"]),
               "MIMIC": "MIMICS THE REGISTERED EXCESS" if I5(lo) <= I5(on["ours"]["g"]) <= I5(hi) else "DOES NOT MIMIC",
               "MASK": "MASKS A PLANTED BOOST" if I5(ob["his_g"]) <= 100000 + 2 * I5(ob["his_s"]) else "DOES NOT MASK"}
        k3a, k3b = ours.get("N_fh00", {}).get(f), ours.get("K3_seed2_N_fh00", {}).get(f)
        if k3a and k3b:
            res["K3"] = "PASS" if abs(k3a["g"] - k3b["g"]) <= 3 * max(k3a["s"], k3b["s"]) else "FAIL"
        if "I1_his_real_tier1" in mk:
            r = mk["I1_his_real_tier1"]
            res["I1"] = {"his_g_real": round(1 + (r["C_wide"] - C_N0) / S, 4), "his_s_real": round(r["C_wide_err"] / S, 4),
                         "ours_on_D1": D1[f][0], "ours_s_on_D1": D1[f][1]}
        res["info"] = {}
        for nm in list(INFO) + ["I5_vt3_" + cell_name("N", x) for x in FH]:
            o = ours.get(nm, {}).get(f)
            hs = mk["info"].get(nm)
            res["info"][nm] = {"ours": o, "his_g": round(1 + (hs["C_wide"] - C_N0) / S, 4) if hs else None,
                               "his_s": round(hs["C_wide_err"] / S, 4) if hs else None}
        out["footings"][f] = res
        I = I5
        out["lean"][f] = {"gN": I(on["ours"]["g"]), "sN": I(on["ours"]["s"]), "gB": I(ob["ours"]["g"]), "sB": I(ob["ours"]["s"]),
                          "pB": I(pb), "hN": I(on["his_g"]), "hsN": I(on["his_s"]), "hB": I(ob["his_g"]), "hsB": I(ob["his_s"]),
                          "lo": I(lo), "hi": I(hi)}
    json.dump(out, open(HERE / "ebm1.json", "w"), indent=1)
    for f, _ in FOOT:
        r = out["footings"][f]
        print(f"== {f}: K1 {r['K1']}  K3 {r.get('K3')}  S {r['S']}  cells read {r['cells_read']}")
        print("   OURS:", r["OURS"], "|", r["MIMIC"]); print("   HIS: ", r["HIS"], "|", r["MASK"])
        for nm, t in r["table"].items():
            o = t["ours"]
            print(f"   {nm:12s} planted {t['planted']:.4f}  ours {o['g']:.4f} +- {o['s']:.4f} kappa {o['kappa']} {t['ours_word']:12s}"
                  f"  his {t['his_g']:.4f} +- {t['his_s']:.4f} {t['his_word']:12s} tail {t['tail']}" if o else f"   {nm} (no fit)")
        for nm, t in r["info"].items():
            o = t["ours"]
            print(f"   info {nm:22s} ours " + (f"{o['g']:.4f} +- {o['s']:.4f} kappa {o['kappa']}" if o else "-")
                  + (f"  his {t['his_g']:.4f} +- {t['his_s']:.4f}" if t["his_g"] is not None else ""))
        if "I1" in r: print("   I1", r["I1"])
    print("f_match", json.dumps(out["f_match"])); print("K0", out["K0"], "K2", out["K2"])


def do_mutate():
    """Kick amplitude 0 at f_match; f_h keeps its label (criteria section 6)."""
    P = pipe()
    base = json.load(open(HERE / "ebm1.json")); mk0 = json.load(open(HERE / "ebm1_mocks.json"))
    ref_mock = make_mock(P, REF_SEED, "N", 0.0); ref = his_stat(ref_mock["s_au"], ref_mock["vt"])
    brng = np.random.default_rng(556)
    C_N0 = mk0["cells"]["N_fh00"]["C_wide"]
    out = {"footings": {}, "cells": {}}
    for truth in PLANT:
        fh = base["f_match"][truth]["f_match"]; nm = "MUTATE_" + cell_name(truth, fh)
        mk = make_mock(P, seed_of(truth, fh), truth, fh, kick_amp=0.0)
        st = his_stat(mk["s_au"], mk["vt"], ref=ref, boot=NBOOT, rng=brng)
        write_row(nm, mk); print(nm, fit_one(nm), flush=True)
        out["cells"][nm] = {"C_wide": st["C_wide"], "C_wide_err": st["C_wide_err"], "ours": read_fit(nm)}
    for f, _ in FOOT:
        tb = TRUTH_OF[f]; S = base["footings"][f]["S"]
        w = {}
        for truth, p in (("N", 1.0), (tb, PLANT[tb])):
            c = out["cells"]["MUTATE_" + cell_name(truth, base["f_match"][truth]["f_match"])]
            o = c["ours"][f]; gh = 1 + (c["C_wide"] - C_N0) / S; sh = c["C_wide_err"] / S
            w[truth] = {"ours": o, "ours_word": word(o["g"], o["s"], p), "his_g": round(gh, 4), "his_s": round(sh, 4),
                        "his_word": word(gh, sh, p)}
        out["footings"][f] = {"cells": w, "OURS": primary(w["N"]["ours_word"], w[tb]["ours_word"]),
                              "HIS": primary(w["N"]["his_word"], w[tb]["his_word"]),
                              "base_OURS": base["footings"][f]["OURS_as_computed"], "base_HIS": base["footings"][f]["HIS_as_computed"]}
        r = out["footings"][f]
        print(f"== MUTATE {f}: OURS {r['OURS']} (base {r['base_OURS']}) | HIS {r['HIS']} (base {r['base_HIS']})")
    json.dump(out, open(HERE / "ebm1_MUTATE.json", "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("smoke", "mocks", "fit", "words", "mutate"): ap.add_argument("--" + k, action="store_true")
    a = ap.parse_args()
    if a.smoke: do_mocks(smoke=True)
    if a.mocks: do_mocks()
    if a.fit: do_fit()
    if a.words: do_words()
    if a.mutate: do_mutate()
