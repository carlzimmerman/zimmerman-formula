#!/usr/bin/env python3
"""ODS1: is Zhang+23's distance scale beyond R = 13 kpc consistent with Gaia DR4's corrected parallaxes once selection on
noisy parallaxes is removed? (FROZEN_CRITERIA.md, committed alone first.)

Steps (each writes ods1_<step>.out / .json here; bulky inputs stay outside the repo, only basenames are printed):
  --twins    T-null, T-inject and MUTATE on synthetic parallaxes (criteria 5); D7's statistic on the synthetic null
  --stage1   the real test: primary K1 and brackets K0 / E1 / E2; zone and lane words (criteria 2-4)
  --stage2   POST HOC information: MWD1's curve rebuilt with Zhang parallaxes rescaled to stage 1's DR4 anchor, scored by
             LFL1 and MWB1 unchanged (criteria 6); code-path twin with f = 0

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Self-built only. Adopts nothing.
"""
import argparse, hashlib, importlib.util, json, math, os, sys, time, types
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT = os.environ.get("MWD1_EXT") or os.path.normpath(os.path.join(REPO, "..", "_external_data"))
WORK = os.path.join(EXT, "mwd1_work")
CRIT = os.path.join(HERE, "FROZEN_CRITERIA.md")
CRIT_SHA = "d0558b0ba7aba7e8b4448679a41373c81f708177bedae8a2833a11df72c8578b"   # FROZEN_CRITERIA.md as committed in ca74c80f91
MWD1_RUN = os.path.join(REPO, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_run.py")
MWD1_OUT = os.path.dirname(MWD1_RUN)
XM_PREFIX = "4318dcaae1864c8e"                    # MWD1's printed sha256 prefix of mwd1_xmatch.npz

SEED_BOOT, SEED_SYN, NBOOT = 20261207, 20261208, 200
SNR_C, NMIN_ZONE, BRACKET = 5.0, 50, 0.02
ZONES = {"Z0": (6.0, 13.0), "Z1": (13.0, 17.0), "Z2": (17.0, 22.0), "Z3": (22.0, 27.5)}
RHO_CAP, K1_FRAC = 0.95, 34.0 / 66.0
INJ_FACTOR, INJ_RMIN, INJ_LO, INJ_HI = 1.10, 13.0, 0.07, 0.13

spec = importlib.util.spec_from_file_location("mwd1_run", MWD1_RUN)
M = importlib.util.module_from_spec(spec); _argv = sys.argv; sys.argv = [_argv[0]]; spec.loader.exec_module(M); sys.argv = _argv


def sha(p, n=None):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""):
            h.update(c)
    return h.hexdigest() if n is None else h.hexdigest()[:n]


class Log:
    def __init__(self, tag):
        self.tag, self.lines = tag, []

    def __call__(self, *a):
        s = " ".join(str(x) for x in a); print(s, flush=True); self.lines.append(s)

    def write(self, data=None):
        open(os.path.join(HERE, self.tag + ".out"), "w").write("\n".join(self.lines) + "\n")
        if data is not None:
            json.dump(M.clean(data), open(os.path.join(HERE, self.tag + ".json"), "w"), indent=1)


def header(P, what):
    cs = sha(CRIT)
    if CRIT_SHA is not None and cs != CRIT_SHA:
        raise SystemExit("REFUSED: FROZEN_CRITERIA.md is not the frozen file")
    P(f"ODS1: {what}")
    P(f"criteria FROZEN_CRITERIA.md sha256 {cs[:8]}...{cs[-4:]}" + (" (matches)" if CRIT_SHA else " (not pinned)") + f"; ods1.py sha256 {sha(os.path.abspath(__file__), 16)}; mwd1_run.py sha256 {sha(MWD1_RUN, 16)}")
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing. The test compares Zhang's scale with DR4's"
      " tentatively corrected parallaxes; it cannot say which is right.")
    free = M.shutil.disk_usage(EXT).free / 1e9
    if free < 150:
        raise SystemExit(f"STOP: free disk {free:.0f} GB < 150 GB")


# ------------------------------------------------------------------ inputs (criteria 3)
def load_base(P):
    xp = os.path.join(WORK, "mwd1_xmatch.npz"); vp = os.path.join(WORK, "mwd1_vel.npz")
    h = sha(xp, 16); P(f"input mwd1_xmatch.npz sha256 {h}" + (" (= MWD1's printed prefix)" if h == XM_PREFIX else " (DIFFERS from MWD1's printed prefix)"))
    Z = np.load(xp)
    keys = ("source_id", "ra", "dec", "parallax", "parallax_error", "tentative_parallax_bias", "bp", "rp", "logg", "z_w", "z_werr", "z_feh", "z_qf")
    X = {k: Z[k] for k in keys}
    n0 = X["source_id"].size
    with np.errstate(invalid="ignore"):
        m = (X["z_qf"] < M.QF_MAX) & np.isfinite(X["logg"]) & (X["logg"] >= M.LOGG_LO) & (X["logg"] <= M.LOGG_HI) & ((X["bp"] - X["rp"]) >= M.BPRP_MIN)
        seq = [("cross-matched", n0), ("quality_flags < 8, DR4 logg 0-2.2, BP-RP >= 1.0", int(m.sum()))]
        wD = X["parallax"] - X["tentative_parallax_bias"]
        m &= np.isfinite(wD) & np.isfinite(X["parallax_error"]) & (X["parallax_error"] > 0) & np.isfinite(X["z_w"]) & (X["z_w"] > 0) & np.isfinite(X["z_werr"]) & (X["z_werr"] > 0)
    seq.append(("finite w_D, sigma_D; w_Z > 0, sigma_Z (no Zhang S/N cut)", int(m.sum())))
    B = {k: v[m] for k, v in X.items()}; B["wD"] = wD[m]; B["sD"] = B["parallax_error"].astype(float); B["wZ"] = B["z_w"].astype(float); B["sZ"] = B["z_werr"].astype(float)
    V = np.load(vp); vs = V["source_id"]; o = np.argsort(vs); vs_s = vs[o]
    j = np.searchsorted(vs_s, B["source_id"]); j = np.clip(j, 0, vs_s.size - 1); hit = vs_s[j] == B["source_id"]
    for k in ("pmra", "pmdec", "radial_velocity"):
        col = V[k][o][j].astype(float); col[~hit] = np.nan; B[k] = col
    P(f"input mwd1_vel.npz sha256 {sha(vp, 16)}; velocities joined for {int(hit.sum())} of {hit.size}")
    B["chem"] = B["z_feh"] >= M.FEH_MIN
    return B, seq


def combo(B, model, wD=None, wZ=None):
    """criteria 2: the combination whose noise is uncorrelated with d = w_D - w_Z."""
    sD = B["sD"] * (1.2 if model == "E1" else 1.0); sZ = B["sZ"] * (1.2 if model == "E2" else 1.0)
    c = np.zeros_like(sD) if model == "K0" else np.minimum(K1_FRAC * sZ ** 2, RHO_CAP * sZ * sD)
    a = (sZ ** 2 - c) / (sD ** 2 + sZ ** 2 - 2 * c)
    wD = B["wD"] if wD is None else wD; wZ = B["wZ"] if wZ is None else wZ
    wC = a * wD + (1 - a) * wZ
    sC = np.sqrt(np.clip(a ** 2 * sD ** 2 + (1 - a) ** 2 * sZ ** 2 + 2 * a * (1 - a) * c, 0, None))
    return wC, sC, a, c, sD, sZ


def geometry(B, plx):
    fr = M.frame()
    with np.errstate(invalid="ignore", divide="ignore"):
        R, phi, z, vR, vphi, vz = M.to_cyl(B["ra"], B["dec"], plx, B["pmra"], B["pmdec"], B["radial_velocity"], fr)
    return R, phi, z, vz


def disc_mask(B, R, phi, z, vz):
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
    with np.errstate(invalid="ignore"):
        return B["chem"] & (np.abs(vz) < M.VZ_MAX) & ((np.abs(z) < M.ZMAX) | (np.abs(z) / R < M.TAN6)) & (dphi < M.WEDGE) & (R > M.RMIN)


def zone_word(f, s, n):
    if n < NMIN_ZONE:
        return "NOT EVALUABLE"
    if abs(f) + 2 * s <= BRACKET:
        return "WITHIN BRACKET"
    if f - 2 * s > BRACKET:
        return "ZHANG LONG"
    if f + 2 * s < -BRACKET:
        return "ZHANG SHORT"
    return "UNRESOLVED"


def lane_word(zw):
    if zw["Z1"] == "NOT EVALUABLE" or zw["Z2"] == "NOT EVALUABLE":
        return "NOT EVALUABLE"
    use = [zw[k] for k in ("Z1", "Z2", "Z3") if zw[k] != "NOT EVALUABLE"]
    L, S = "ZHANG LONG" in use, "ZHANG SHORT" in use
    if L and S:
        return "MIXED"
    if L:
        return "ZHANG LONG BEYOND 13 KPC"
    if S:
        return "ZHANG SHORT BEYOND 13 KPC"
    if all(w == "WITHIN BRACKET" for w in use):
        return "ZHANG SCALE HOLDS BEYOND 13 KPC"
    return "UNRESOLVED"


def stage1_core(B, model, P, label, wD=None, wZ=None):
    """criteria 3-4 on (possibly synthetic) parallaxes. ODS1_MUTATE=1 bins and cuts on w_Z instead of w_C (criteria 5)."""
    wD = B["wD"] if wD is None else wD; wZ = B["wZ"] if wZ is None else wZ
    mut = os.environ.get("ODS1_MUTATE") == "1"
    if mut:
        wB, sB = wZ, B["sZ"]
    else:
        wB, sB = combo(B, model, wD, wZ)[:2]
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = np.isfinite(wB) & (wB > 0) & (wB / sB >= SNR_C)
    R, phi, z, vz = geometry(B, np.where(ok, wB, np.nan))
    m = ok & disc_mask(B, R, phi, z, vz)
    d = (wD - wZ)[m]; f = d / wB[m]; Rm = R[m]; w = wB[m]
    g = np.random.default_rng(SEED_BOOT)
    zones, zw = {}, {}
    for k, (lo, hi) in ZONES.items():
        s = (Rm >= lo) & (Rm < hi); n = int(s.sum()); fz = f[s]
        if n:
            med = float(np.median(fz)); bs = np.array([np.median(fz[g.integers(0, n, n)]) for _ in range(NBOOT)]); sig = float(np.std(bs, ddof=1))
            dmed = float(np.median(d[s]) * 1e3)
        else:
            med = sig = dmed = float("nan")
        zw[k] = zone_word(med, sig, n) if k != "Z0" else ("NOT EVALUABLE" if n < NMIN_ZONE else ("WITHIN BRACKET" if abs(med) + 2 * sig <= BRACKET else "outside bracket (reference zone, no word)"))
        zones[k] = dict(R=[lo, hi], n=n, f=med, sigma_f=sig, d_uas=dmed, word=zw[k])
        P(f"  [{label}] {k} R {lo:4.1f}-{hi:4.1f} kpc  n {n:8d}  f {med:+.4f} +- {sig:.4f}  median d {dmed:+6.2f} uas  -> {zw[k]}")
    bins = []
    for lo in np.arange(6.0, 27.5, 1.0):
        s = (Rm >= lo) & (Rm < lo + 1.0); n = int(s.sum())
        if n >= NMIN_ZONE:
            bins.append(dict(R_lo=float(lo), R_hi=float(lo + 1), n=n, f=float(np.median(f[s])), d_uas=float(np.median(d[s]) * 1e3), w_med=float(np.median(w[s]))))
    lw = lane_word(zw)
    P(f"  [{label}] sample: S/N cut {int(ok.sum())}, disc {int(m.sum())}" + ("  (MUTATE: binning and S/N on w_Z)" if mut else "") + f"  -> lane word {lw}")
    return dict(zones=zones, bins=bins, lane_word=lw, n_snr=int(ok.sum()), n_disc=int(m.sum()), mutate=mut, model=model)


def d7_statistic(B, wD, wZ):
    """MWD1's D7 reading on given parallaxes: MWD1's selection (Zhang S/N >= 5, R from 1 / w_Z), median w_D / w_Z by 1 kpc R bin."""
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = (wZ > 0) & (wZ / B["sZ"] >= M.SNR_MIN)
    R, phi, z, vz = geometry(B, np.where(ok, wZ, np.nan))
    m = ok & disc_mask(B, R, phi, z, vz) & np.isfinite(wD)
    out = []
    for lo in range(6, 26):
        s = m & (R >= lo) & (R < lo + 1)
        if s.sum() >= 20:
            out.append(dict(R_lo=lo, n=int(s.sum()), ratio=float(np.median(wD[s] / wZ[s]))))
    return out


def synth(B, inject=False):
    """criteria 5: truth = each star's own K1 w_C (> 0); w_D, w_Z drawn with the K1 correlated Gaussian errors."""
    wC, sC, a, c, sD, sZ = combo(B, "K1")
    keep = np.isfinite(wC) & (wC > 0)
    g = np.random.default_rng(SEED_SYN)
    n = wC.size; e1 = g.standard_normal(n); e2 = g.standard_normal(n)
    tru = np.where(keep, wC, np.nan)
    nD = sD * e1; nZ = (c / sD) * e1 + np.sqrt(np.clip(sZ ** 2 - (c / sD) ** 2, 0, None)) * e2
    wZt = tru.copy()
    if inject:
        Rt = geometry(B, tru)[0]
        far = np.isfinite(Rt) & (Rt > INJ_RMIN); wZt = np.where(far, tru / INJ_FACTOR, tru)
    return tru + nD, wZt + nZ, keep


def step_twins(a):
    P = Log("ods1_twins"); header(P, "twins and MUTATE on SYNTHETIC parallaxes (criteria 5); no real d is read here")
    B, seq = load_base(P); [P(f"  {k:60s} {v}") for k, v in seq]
    out = {}
    os.environ.pop("ODS1_MUTATE", None)
    wDs, wZs, keep = synth(B)
    r = stage1_core(B, "K1", P, "T-null", wDs, wZs)
    ok_null = all(abs(r["zones"][k]["f"]) <= 2 * r["zones"][k]["sigma_f"] + 0.002 for k in ("Z0", "Z1", "Z2", "Z3") if r["zones"][k]["n"] >= NMIN_ZONE)
    P(f"T-null: every counted zone |f| <= 2 sigma_f + 0.002: {'PASS' if ok_null else 'FAIL'}"); out["T_null"] = dict(PASS=ok_null, **r)
    d7 = d7_statistic(B, wDs, wZs)
    P("  [information] MWD1's D7 statistic on the synthetic null (no offset anywhere): median w_D / w_Z by R from 1 / w_Z: "
      + ", ".join(f"{b['R_lo']}-{b['R_lo'] + 1}: {b['ratio']:.3f}" for b in d7))
    out["D7_on_null"] = d7
    wDi, wZi, _ = synth(B, inject=True)
    r = stage1_core(B, "K1", P, "T-inject", wDi, wZi)
    z2 = r["zones"]["Z2"]; ok_inj = z2["word"] == "ZHANG LONG" and INJ_LO <= z2["f"] <= INJ_HI
    P(f"T-inject (Zhang 10 % long beyond true R 13 kpc): Z2 {z2['word']}, f {z2['f']:+.4f} in [{INJ_LO}, {INJ_HI}]: {'PASS' if ok_inj else 'FAIL'}")
    out["T_inject"] = dict(PASS=ok_inj, **r)
    os.environ["ODS1_MUTATE"] = "1"
    try:
        r = stage1_core(B, "K1", P, "MUTATE on T-null", wDs, wZs)
    finally:
        os.environ.pop("ODS1_MUTATE", None)
    bites = any(r["zones"][k]["word"] in ("ZHANG LONG", "ZHANG SHORT") for k in ("Z1", "Z2"))
    P(f"MUTATE (bin and cut on w_Z, MWD1's selection) on the synthetic null: bites (Z1 / Z2 read LONG or SHORT): {'YES' if bites else 'NO'}")
    out["MUTATE"] = dict(bites=bites, **r)
    allp = ok_null and ok_inj and bites
    P(f"TWINS: T-null {'PASS' if ok_null else 'FAIL'}, T-inject {'PASS' if ok_inj else 'FAIL'}, MUTATE bites {'YES' if bites else 'NO'} -> {'ALL PASS' if allp else 'NOT ALL PASS'}")
    out["ALL_PASS"] = allp
    P.write(out); return 0


def step_stage1(a):
    P = Log("ods1_stage1"); header(P, "stage 1, the real test (criteria 2-4)")
    tw = os.path.join(HERE, "ods1_twins.json")
    if not os.path.exists(tw):
        P("REFUSED: run --twins first (criteria 7 order)"); P.write(dict(refused=True)); return 2
    T = json.load(open(tw)); P(f"twins: {'ALL PASS' if T['ALL_PASS'] else 'NOT ALL PASS'} (ods1_twins.json sha256 {sha(tw, 16)})")
    B, seq = load_base(P); [P(f"  {k:60s} {v}") for k, v in seq]
    os.environ.pop("ODS1_MUTATE", None)
    runs = {mdl: stage1_core(B, mdl, P, mdl) for mdl in ("K1", "K0", "E1", "E2")}
    prim = runs["K1"]["lane_word"]; changed = [k for k in ("K0", "E1", "E2") if runs[k]["lane_word"] != prim]
    word = prim + (" FRAGILE (changed by " + ", ".join(changed) + ")" if changed else " (not FRAGILE)")
    if not T["ALL_PASS"]:
        word = f"NO VERDICT (TWIN); as computed: {word}"
    # information: scale vs zero point over 1 kpc bins of the primary run
    bb = runs["K1"]["bins"]; xs = np.array([b["w_med"] for b in bb]) * 1e3; ys = np.array([b["d_uas"] for b in bb])
    sl, zp = np.polyfit(xs, ys, 1)
    P("primary K1 per 1 kpc bin (R from 1 / w_C): " + "; ".join(f"{b['R_lo']:.0f}-{b['R_hi']:.0f}: f {b['f']:+.3f} (n {b['n']}, d {b['d_uas']:+.1f} uas, w {b['w_med']:.3f} mas)" for b in bb))
    P(f"[information] straight line through the bin medians, d = s x w_C + z: s {sl:+.4f} (attenuated by w_C's noise), z {zp:+.2f} uas (a reading, not a fit)")
    d7 = d7_statistic(B, B["wD"], B["wZ"])
    P("[information] MWD1's D7 statistic recomputed (selection on w_Z): " + ", ".join(f"{b['R_lo']}-{b['R_lo'] + 1}: {b['ratio']:.3f}" for b in d7))
    P(f"STAGE 1 LANE WORD (the same for both footings; no model curve enters): {word}")
    P("Stated: the test compares Zhang's scale with DR4's tentatively corrected parallaxes; it cannot say which is right.")
    P.write(dict(word=word, primary=prim, fragile=changed, runs=runs, line=dict(s=sl, z_uas=zp), d7=d7, twins_all_pass=T["ALL_PASS"]))
    return 0


def fR_from(bins):
    Rc = np.array([0.5 * (b["R_lo"] + b["R_hi"]) for b in bins]); fv = np.array([b["f"] for b in bins])
    return lambda R: np.interp(R, Rc, fv)       # linear between bin centres, flat beyond both ends


def step_stage2(a):
    P = Log("ods1_stage2"); header(P, "stage 2, POST HOC information: MWD1's curve on stage 1's DR4-anchored outer scale (criteria 6)")
    S1 = json.load(open(os.path.join(HERE, "ods1_stage1.json"))); fR = fR_from(S1["runs"]["K1"]["bins"])
    P(f"stage 1 word: {S1['word']}; f(R) from the primary K1 bins ({len(S1['runs']['K1']['bins'])} bins with >= {NMIN_ZONE} stars)")
    aa = types.SimpleNamespace(work_dir=WORK)
    X, p = M.load_xmatch(aa); P(f"input {M.tagf(p)}")
    Ms = M.Log("_ods1_tmp")
    T, seq = M.build_star_table(aa, Ms, X)
    cur = json.load(open(os.path.join(MWD1_OUT, "curve.json"))); E = [tuple(e) for e in cur["edges"]]
    # code-path twin: f = 0 reproduces MWD1's curve
    P0 = M.run_pipeline(T, M.CFG, edges=E, boot=False)
    dv0 = float(np.nanmax(np.abs(P0["V"] - np.array([np.nan if v is None else v for v in cur["V"]], float))))
    tw_ok = dv0 <= 1e-9; P(f"code-path twin (f = 0): max |V - MWD1 curve.json V| = {dv0:.3g} km/s -> {'PASS' if tw_ok else 'FAIL'}")
    Bt = dict(sD=T["parallax_error"].astype(float), sZ=T["eplx"].astype(float), wD=(T["parallax"] - T["tentative_parallax_bias"]).astype(float), wZ=T["plx"].astype(float))
    wC = combo(Bt, "K1")[0]
    okc = np.isfinite(wC) & (wC > 0)
    fr = M.frame()
    RC = M.to_cyl(T["ra"], T["dec"], np.where(okc, wC, T["plx"]), T["pmra"], T["pmdec"], T["rv"], fr)[0]
    fac = 1.0 + fR(RC)
    P(f"stars {T['plx'].size}; with a finite positive w_C {int(okc.sum())} (others take f at their Zhang R); factor (1 + f) median {np.median(fac):.4f}, "
      f"5/95 % {np.percentile(fac, 5):.4f} / {np.percentile(fac, 95):.4f}")
    T2 = dict(T); T2["plx"] = T["plx"] * fac; T2["eplx"] = T["eplx"] * fac
    P("eplx is scaled with plx, so each star keeps its fractional distance error.")
    P2 = M.run_pipeline(T2, M.CFG, edges=E, keep=False)
    Bk = json.load(open(os.path.join(MWD1_OUT, "brackets.json"))); g2 = json.load(open(os.path.join(MWD1_OUT, "g2_dr4.json")))
    sysv = np.array([np.nan if v is None else v for v in Bk["sys"]], float); look = M.smock_lookup(g2["sigma_mock"])
    half = np.maximum(P2["half"], look(E, P2["R"]) * P2["V"]); sig = np.hypot(half, sysv)
    for i in range(len(E)):
        P(f"  R {P2['R'][i]:6.2f} (MWD1 {cur['R'][i]:6.2f})  V {P2['V'][i]:7.2f} (MWD1 {cur['V'][i]:7.2f}; dV {P2['V'][i] - cur['V'][i]:+6.2f})  sigma {sig[i]:5.2f}  N {int(P2['N'][i])}")
    A = M.measurement_file(P2["R"], P2["V"], sig, Bk["norm_frac"], M.R0, "ODS1 stage 2: MWD1 design B curve, Zhang parallaxes rescaled to the DR4-anchored outer scale (POST HOC, information)",
                           dict(stage1_word=S1["word"], note="MWD1 brackets not rerun; their bin-to-bin systematic and norm_frac are reused"))
    fp = os.path.join(HERE, "ods1_stage2_mwb1.json"); json.dump(A, open(fp, "w"), indent=1)
    L = M.run_scorer("LFL1", fp); W = M.run_scorer("MWB1", fp)
    S0 = json.load(open(os.path.join(MWD1_OUT, "score.json")))
    for ln in L["stdout"].splitlines():
        if ln.startswith("  ["):
            P("  LFL1 " + ln.strip())
    words = {}
    for foot in ("canonical", "alt"):
        w = L["words"][foot]; words[foot] = dict(word=w, delta=L["delta"].get(foot))
        P(f"[{foot}] STAGE 2 WORD: POST HOC, information: {w} (Delta {L['delta'].get(foot):+.2f}); MWD1's word unchanged: {S0['words'][foot]['final']}")
    P(f"  MWB1 rows: {json.dumps(W['common'])}")
    P("POST HOC: MWD1's velocities were read on 2026-12-04; this rebuild changes only the distance scale. Information; adopts nothing.")
    P.write(dict(code_path_twin=dict(max_dV=dv0, PASS=tw_ok), words=words, lfl1=dict(words=L["words"], delta=L["delta"], chi2=L["chi2"]), mwb1=W["common"],
                 R=P2["R"], V=P2["V"], sigma=sig, N=P2["N"], file=os.path.basename(fp), file_sha16=sha(fp, 16)))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for s in ("twins", "stage1", "stage2"):
        ap.add_argument("--" + s, action="store_true")
    a = ap.parse_args(); rc = 0; ran = False
    for k, fn in (("twins", step_twins), ("stage1", step_stage1), ("stage2", step_stage2)):
        if getattr(a, k):
            ran = True; rc = max(rc, fn(a) or 0)
    if not ran:
        ap.print_help(); return 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
