#!/usr/bin/env python3
"""DR4ZX1: does the rise of the DR4 wide-binary excess go to zero together with its level across strata of astrometric
cleanliness? (criteria FROZEN_CRITERIA.md, 928386769a)

POST HOC, not blind, information only, no weight for any registered label.  Samples U (DR4SX1) and V (DR4UX1's shell),
read through ASX1's load_sample (imported, unchanged); per-star astrometric columns and the 64 Newton skies from the input
copies under _external_data/dr4zx1_inputs/.  No network.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B zx1_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings, zlib
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "ASX1_angle_vs_au_excess"))
import asx1_run as A  # noqa: E402  (imports sx1_run / cs1_mocks: socket guard and pipeline hash checks)
sys.path.pop(0)
from astropy.table import Table  # noqa: E402

EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
NB, NCL = 12, 5          # bins, close bins
R_SKY, NBOOT, NQ = 64, 200, 5
CAL_SKY = 63
NTW = 10
SEED_BOOT, SEED_TW = 20261240000, 20261241000
SIG_LO = 0.03
GRID_HI = [0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 20.0]
C_FROZEN = {"C": (0.265, 0.124)}
C_RANGE_FROZEN = {"U": (0.208, 0.351), "V": (0.054, 0.195)}
POPS = ["C", "F_lo", "F_hi", "P_lo", "P_hi", "Q_lo", "Q_hi", "E_lo", "E_hi", "HI", "LO"]
DATA_POOL_ERR = {"U": (0.0063, 0.0090), "V": (0.0081, 0.0073)}
UX1_POOLS = {"U": (0.0377, 0.0545), "V": (0.0606, 0.1071)}
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
TAGS = ["U", "V"]
REL = lambda p: os.path.relpath(p, ROOT)

lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


# ---------------------------------------------------------------- c from DR4TR1 (model only)
def companion_c():
    d = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model/tr1_results.json")))
    out = {}
    for k in POPS:
        rb = [x["mean"] for x in d["pops"][k]["rb"]]
        cc = []
        for i, t in enumerate(TAGS):
            c_, m_ = rb[2 * i], rb[2 * i + 1]
            wc, wm = 1 / DATA_POOL_ERR[t][0] ** 2, 1 / DATA_POOL_ERR[t][1] ** 2
            L = (wc * c_ + wm * m_) / (wc + wm)
            cc.append((m_ - c_) / L)
        out[k] = tuple(cc)
    return out


# ---------------------------------------------------------------- binning machinery
def bin_of(s):
    return np.searchsorted(EDGES, s, "right") - 1


def rb_cells(s, vt, lab, nlab, modmed):
    """r_b[label, bin] = median(vt < VTCAP) / model median - 1; NaN for < 2 pairs."""
    jb = bin_of(s)
    ok = (vt < A.wbp.VTCAP) & (jb >= 0) & (jb < NB) & (lab >= 0)
    out = np.full((nlab, NB), np.nan)
    key = lab[ok] * NB + jb[ok]
    v = vt[ok]
    o = np.argsort(key, kind="stable")
    key, v = key[o], v[o]
    u, st = np.unique(key, return_index=True)
    en = np.append(st[1:], len(key))
    for kk, a, b in zip(u, st, en):
        if b - a >= 2:
            out[kk // NB, kk % NB] = np.median(v[a:b]) / modmed[kk % NB] - 1
    return out


def boot_cells(s, vt, lab, nlab, modmed, seedtag):
    jb = bin_of(s)
    ok = (vt < A.wbp.VTCAP) & (jb >= 0) & (jb < NB) & (lab >= 0)
    e = np.full((nlab, NB), np.nan); n = np.zeros((nlab, NB), int)
    for k in range(nlab):
        for j in range(NB):
            v = vt[ok & (lab == k) & (jb == j)]
            n[k, j] = len(v)
            if len(v) >= 2:
                rng = np.random.default_rng([SEED_BOOT] + [zlib.crc32(x.encode()) if isinstance(x, str) else int(x) for x in seedtag] + [k, j])
                idx = rng.integers(0, len(v), (NBOOT, len(v)))
                e[k, j] = np.median(v[idx], axis=1).std(ddof=1) / modmed[j]
    return e, n


def newton_stack(sky, lab, nlab, modmed):
    ss, vv = sky
    return np.array([rb_cells(ss[k], vv[k], lab, nlab, modmed) for k in range(R_SKY)])  # (64, nlab, NB)


def pools(D, S):
    """D, S: (NB,) Delta and sigma.  Returns dict of C, W, L, R and the coefficient vectors."""
    ok = np.isfinite(D) & np.isfinite(S) & (S > 0)
    w = np.where(ok, 1 / np.where(ok, S, 1) ** 2, 0.0)
    cl = np.arange(NB) < NCL
    aC = np.where(cl, w, 0) / np.sum(w[cl]); aW = np.where(~cl, w, 0) / np.sum(w[~cl]); aL = w / np.sum(w)
    Dz = np.where(ok, D, 0.0); Sz = np.where(ok, S, 0.0)
    C, W, L = aC @ Dz, aW @ Dz, aL @ Dz
    aR = aW - aC
    return dict(C=C, W=W, L=L, R=W - C, sC=math.sqrt(aC ** 2 @ Sz ** 2), sW=math.sqrt(aW ** 2 @ Sz ** 2),
                sL=math.sqrt(aL ** 2 @ Sz ** 2), sR=math.sqrt(aR ** 2 @ Sz ** 2), covRL=float((aR * aL) @ Sz ** 2),
                aR=aR, aL=aL, var=Sz ** 2)


def y_of(p, c):
    a = p["aR"] - c * p["aL"]
    return float(p["R"] - c * p["L"]), float(math.sqrt(a ** 2 @ p["var"]))


def combine(vals):
    v = np.array([x[0] for x in vals]); s = np.array([x[1] for x in vals])
    w = 1 / s ** 2
    return float(np.sum(w * v) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def r0_of(cells, cdict, cpop, pops_c):
    """cells: list of (tag, pool dict).  R0 at central c with weights at central c; sys over populations."""
    ys = [y_of(p, cdict[t]) for t, p in cells]
    w = np.array([1 / s ** 2 for _, s in ys])
    R0 = float(np.sum(w * np.array([y for y, _ in ys])) / np.sum(w)); st = float(1 / math.sqrt(np.sum(w)))
    alt = {}
    for k, cc in pops_c.items():
        ck = dict(zip(TAGS, cc))
        yk = np.array([p["R"] - ck[t] * p["L"] for t, p in cells])
        alt[k] = float(np.sum(w * yk) / np.sum(w))
    sys_ = max(abs(v - R0) for v in alt.values())
    return dict(R0=R0, stat=st, sys=float(sys_), tot=float(math.hypot(st, sys_)), by_pop=alt)


def r0_template(cells, cdict, shape):
    """R0 of a template shape (NB,) in place of Delta, with each cell's data weights."""
    ys, w = [], []
    for t, p in cells:
        R = p["aR"] @ shape; L = p["aL"] @ shape
        y, s = y_of(p, cdict[t])
        ys.append(R - cdict[t] * L); w.append(1 / s ** 2)
    w = np.array(w)
    return float(np.sum(w * np.array(ys)) / np.sum(w))


def word(r, ref):
    if r["R0"] / r["tot"] >= 3:
        return "RISE EXCEEDS THE LEVEL'S SHARE"
    if abs(r["R0"]) < 2 * r["tot"] and r["R0"] + 1.645 * r["tot"] < ref:
        return "RISE TRACKS THE LEVEL"
    return "UNDECIDED"


def free_line(cells):
    """R = a + b L, effective variance var R + b^2 var L - 2 b cov."""
    R = np.array([p["R"] for _, p in cells]); L = np.array([p["L"] for _, p in cells])
    vR = np.array([p["sR"] ** 2 for _, p in cells]); vL = np.array([p["sL"] ** 2 for _, p in cells])
    cv = np.array([p["covRL"] for _, p in cells])
    b = 0.0
    for _ in range(50):
        ve = vR + b ** 2 * vL - 2 * b * cv
        w = 1 / ve
        X = np.column_stack([np.ones_like(L), L])
        Acov = np.linalg.inv(X.T @ (X * w[:, None]))
        a_, b_new = Acov @ (X.T @ (w * R))
        if abs(b_new - b) < 1e-9:
            b = b_new; break
        b = b_new
    ve = vR + b ** 2 * vL - 2 * b * cv
    w = 1 / ve
    Acov = np.linalg.inv(X.T @ (X * w[:, None]))
    a_, b = Acov @ (X.T @ (w * R))
    chi2 = float(np.sum(w * (R - a_ - b * L) ** 2)); dof = len(R) - 2
    inf = math.sqrt(max(1.0, chi2 / dof)) if dof > 0 else 1.0
    return dict(R0_free=float(a_), s_R0_free=float(math.sqrt(Acov[0, 0]) * inf), c_free=float(b),
                s_c_free=float(math.sqrt(Acov[1, 1]) * inf), chi2=chi2, dof=dof, corr=float(Acov[0, 1] / math.sqrt(Acov[0, 0] * Acov[1, 1])))


# ---------------------------------------------------------------- strata
def ranks01(x):
    o = np.argsort(x, kind="stable")
    r = np.empty(len(x)); r[o] = np.arange(len(x))
    # average ties
    xs = x[o]
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = 0.5 * (i + j)
        i = j + 1
    return r / max(1, len(x) - 1)


def quintile_labels(score, s):
    """quintiles of score inside each separation bin; -1 outside 0.3-30 kAU or missing."""
    jb = bin_of(s); lab = np.full(len(s), -1)
    for j in range(NB):
        ib = np.flatnonzero((jb == j) & np.isfinite(score))
        if len(ib) < NQ:
            continue
        o = np.argsort(score[ib], kind="stable")
        ordn = np.empty(len(ib), int); ordn[o] = np.arange(len(ib))
        lab[ib] = np.minimum(ordn * NQ // len(ib), NQ - 1)
    return lab


def Q_score(var3, s):
    jb = bin_of(s); Q = np.full(len(s), np.nan)
    allok = np.all([np.isfinite(v) for v in var3], axis=0)
    for j in range(NB):
        ib = np.flatnonzero((jb == j) & allok)
        if len(ib) < 2:
            continue
        Q[ib] = np.mean([ranks01(v[ib]) for v in var3], axis=0)
    return Q, int(np.sum(~allok & (jb >= 0) & (jb < NB)))


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    RES = {"criteria_commit": "928386769a"}
    P("DR4ZX1: rise versus contamination level across strata of astrometric cleanliness. " + HDR)
    # inputs
    shas = {}
    for f in sorted(os.listdir(INP)):
        shas[f] = A.sha256(os.path.join(INP, f))
    exp = {}
    for ln in open(os.path.join(HERE, "INPUTS_SHA256.txt")):
        if ln.startswith("#") or not ln.strip():
            continue
        h, p = ln.split()[:2]; exp[os.path.basename(p)] = h
    assert all(shas[k] == exp[k] for k in exp), "input copy hash mismatch"
    P(f"  input copies: {len(exp)} files under {REL(INP)}, sha256 equal to INPUTS_SHA256.txt")
    cpops = companion_c()
    cdict = dict(zip(TAGS, cpops["C"]))
    k3 = abs(cdict["U"] - C_FROZEN["C"][0]) < 0.001 and abs(cdict["V"] - C_FROZEN["C"][1]) < 0.001
    k3 &= abs(min(v[0] for v in cpops.values()) - C_RANGE_FROZEN["U"][0]) < 0.001 and abs(max(v[0] for v in cpops.values()) - C_RANGE_FROZEN["U"][1]) < 0.001
    k3 &= abs(min(v[1] for v in cpops.values()) - C_RANGE_FROZEN["V"][0]) < 0.001 and abs(max(v[1] for v in cpops.values()) - C_RANGE_FROZEN["V"][1]) < 0.001
    P(f"  K3 c (DR4TR1 model only): central c_U {cdict['U']:.3f}, c_V {cdict['V']:.3f}; ranges U {min(v[0] for v in cpops.values()):.3f}-"
      f"{max(v[0] for v in cpops.values()):.3f}, V {min(v[1] for v in cpops.values()):.3f}-{max(v[1] for v in cpops.values()):.3f}: {'PASS' if k3 else 'FAIL'}")
    RES["c"] = dict(central=cdict, pops={k: dict(zip(TAGS, v)) for k, v in cpops.items()}, K3=bool(k3))
    if not k3:
        raise SystemExit("K3 failed")
    # samples
    smp = {"U": A.load_sample("U", A.CAT_U, A.EXT_U),
           "V": A.load_sample("V", os.path.join(INP, "asx1_sample_V_copy.csv"), A.EXT_V)}
    cats = {"U": A.CAT_U, "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
    asa = Table.read(os.path.join(INP, "asx1_t2b_asa.fits"))
    sid = np.asarray(asa["source_id"], np.int64); o = np.argsort(sid)
    col = {k: np.ma.filled(np.ma.asarray(asa[k]).astype(float), np.nan) for k in ("astrometric_excess_noise", "ipd_gof_harmonic_amplitude")}

    def look(x, k):
        j = o[np.clip(np.searchsorted(sid[o], x), 0, len(sid) - 1)]
        return np.where(sid[j] == x, col[k][j], np.nan)
    for t in TAGS:
        rows = list(csv.DictReader(open(cats[t])))
        i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
        sm = smp[t]
        sm["ruwe_max"] = np.array([float(r["ruwe_max"]) for r in rows])
        sm["M"] = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
        for k in col:
            a1, a2 = look(i1, k), look(i2, k)
            sm[k + "_1"], sm[k + "_2"] = a1, a2
            sm[k] = np.where(np.isfinite(a1) & np.isfinite(a2), np.maximum(a1, a2), np.nan)
        dr = np.nanmax(np.abs(sm["ruwe_max"] - sm["var"]["ruwe_max"]))
        P(f"  sample {t}: {sm['n']:,d} pairs ({int(np.sum((sm['s'] >= 0.3) & (sm['s'] < 30))):,d} at 0.3-30 kAU); catalogue ruwe_max vs stage-A max |diff| {dr:.2e}; "
          f"AEN missing {int(np.isnan(sm['astrometric_excess_noise']).sum())}, ipd_gof missing {int(np.isnan(sm['ipd_gof_harmonic_amplitude']).sum())}")
    skX, vtX, _ = A.SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < A.wbp.VTCAP)]) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    del skX, vtX
    sky = {}
    for t in TAGS:
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        sky[t] = (z["H0_s"].astype(float), z["H0_v"].astype(float))
        assert sky[t][0].shape == (R_SKY, smp[t]["n"])
    P(f"  Newton skies: 64 per sample (H0 arrays of {REL(INP)}/asx1_skies_[UV].npz)")

    # ---------------- measurement on a labelling
    def measure(t, lab, nlab, tag, vt=None, s=None, sky_excl=None):
        sm = smp[t]
        s_ = sm["s"] if s is None else s; v_ = sm["vt"] if vt is None else vt
        r = rb_cells(s_, v_, lab, nlab, modmed)
        e, n = boot_cells(s_, v_, lab, nlab, modmed, tag)
        NS_ = NEWTON_CACHE.get((t, tag[0]))
        if NS_ is None:
            NS_ = newton_stack(sky[t], lab, nlab, modmed); NEWTON_CACHE[(t, tag[0])] = NS_
        if sky_excl is None:
            mN, sdN, Rn = np.nanmean(NS_, 0), np.nanstd(NS_, 0, ddof=1), R_SKY
        else:
            keep = np.arange(R_SKY) != sky_excl
            mN, sdN, Rn = np.nanmean(NS_[keep], 0), np.nanstd(NS_[keep], 0, ddof=1), R_SKY - 1
        D = r - mN; S = np.sqrt(e ** 2 + sdN ** 2 / Rn)
        return [pools(D[k], S[k]) for k in range(nlab)], D, S, n, mN

    NEWTON_CACHE = {}
    # ---------------- K1: unstratified pools
    k1 = True; base = {}; S_all = {}
    for t in TAGS:
        lab0 = np.where((smp[t]["s"] >= 0.3) & (smp[t]["s"] < 30), 0, -1)
        pl, D, S, n, _ = measure(t, lab0, 1, ("all", 0, TAGS.index(t)))
        base[t] = pl[0]; S_all[t] = S
        ok = abs(pl[0]["C"] - UX1_POOLS[t][0]) < 0.004 and abs(pl[0]["W"] - UX1_POOLS[t][1]) < 0.004
        k1 &= ok
        P(f"  K1 {t} all pairs: close {pl[0]['C']:+.4f} +- {pl[0]['sC']:.4f}, wide {pl[0]['W']:+.4f} +- {pl[0]['sW']:.4f}, level {pl[0]['L']:+.4f} +- "
          f"{pl[0]['sL']:.4f}, rise {pl[0]['R']:+.4f} +- {pl[0]['sR']:.4f} (DR4UX1 close {UX1_POOLS[t][0]:+.4f}, mid {UX1_POOLS[t][1]:+.4f}): {'PASS' if ok else 'FAIL'}")
    RES["K1"] = dict(passed=bool(k1), pools={t: {k: base[t][k] for k in ("C", "W", "L", "R", "sC", "sW", "sL", "sR")} for t in TAGS})
    r_all = r0_of([(t, base[t]) for t in TAGS], cdict, None, cpops)
    P(f"  all pairs (no strata), R - c L pooled over U, V: {r_all['R0']:+.4f} +- {r_all['stat']:.4f} (sys {r_all['sys']:.4f})")
    RES["all_pairs_R0"] = r_all

    # ---------------- Q strata
    labQ, nmiss = {}, {}
    for t in TAGS:
        sm = smp[t]
        Q, nm = Q_score([sm["astrometric_excess_noise"], sm["ipd_gof_harmonic_amplitude"], sm["ruwe_max"]], sm["s"])
        sm["Q"] = Q; nmiss[t] = nm
        labQ[t] = quintile_labels(Q, sm["s"])
    k2 = True; fr_rng = []
    for t in TAGS:
        jb = bin_of(smp[t]["s"])
        for j in range(NB):
            m = jb == j
            f = np.array([np.mean(labQ[t][m & (labQ[t] >= 0)] == k) for k in range(NQ)])
            fr_rng += [f.min(), f.max()]
            k2 &= bool(np.all(np.abs(f - 0.2) <= 0.01))
    P(f"  K2 strata fractions per bin {min(fr_rng):.4f}-{max(fr_rng):.4f}: {'PASS' if k2 else 'FAIL'}; pairs without Q: U {nmiss['U']}, V {nmiss['V']}")
    RES["K2"] = dict(passed=bool(k2), min=float(min(fr_rng)), max=float(max(fr_rng)), n_missing=nmiss)
    strat, Dst, Sst, Nst, mNst = {}, {}, {}, {}, {}
    for t in TAGS:
        strat[t], Dst[t], Sst[t], Nst[t], mNst[t] = measure(t, labQ[t], NQ, ("Q", 1, TAGS.index(t)))
    cells = [(t, strat[t][k]) for t in TAGS for k in range(NQ)]
    prim = r0_of(cells, cdict, None, cpops)
    shapes = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation/ux1_results.json")))["shapes_V"]
    tp6 = {f: np.array(shapes[f"TP6_{f}"][:NB]) for f in ("canonical", "alt")}
    ref = {f: r0_template(cells, cdict, tp6[f]) for f in tp6}
    raw_tp6 = {f: float(np.mean([p["aR"] @ tp6[f] for _, p in cells])) for f in tp6}
    per_sample = {t: r0_of([(t, strat[t][k]) for k in range(NQ)], cdict, None, cpops) for t in TAGS}
    fl = {"U+V": free_line(cells), "U": free_line([(t, p) for t, p in cells if t == "U"]), "V": free_line([(t, p) for t, p in cells if t == "V"])}
    # per-stratum table and clean end
    tab = {}
    for k in range(NQ):
        row = {}
        for t in TAGS:
            p = strat[t][k]; row[t] = {x: p[x] for x in ("C", "W", "L", "R", "sC", "sW", "sL", "sR")}
            row[t]["n"] = int(Nst[t][k].sum())
        row["U+V"] = {x: combine([(strat[t][k][x], strat[t][k]["s" + x]) for t in TAGS]) for x in ("L", "R", "C", "W")}
        tab[k + 1] = row
    clean = {}
    for name, ks in (("stratum 1", [0]), ("strata 1+2", [0, 1])):
        labc = {t: np.where(np.isin(labQ[t], ks), 0, -1) for t in TAGS}
        cl_ = {}
        for t in TAGS:
            pl, *_ = measure(t, labc[t], 1, ("clean" + str(len(ks)), 2 + len(ks), TAGS.index(t)))
            cl_[t] = {x: pl[0][x] for x in ("C", "W", "L", "R", "sC", "sW", "sL", "sR")}
        cl_["U+V"] = {x: combine([(cl_[t][x], cl_[t]["s" + x]) for t in TAGS]) for x in ("L", "R", "C", "W")}
        clean[name] = cl_
    RES.update(strata=tab, clean_end=clean, primary=prim, tp6_ref_R0=ref, tp6_raw_rise=raw_tp6, per_sample=per_sample, free_line=fl)

    # ---------------- twins
    def plant_kick(t, vt, s, frac_per_pair, sig_hi, rng):
        n = len(vt)
        comp = rng.random(n) < frac_per_pair
        sig = np.exp(rng.uniform(math.log(SIG_LO), math.log(sig_hi), n))
        vk = 29.785 * np.sqrt(smp[t]["M"] / (1000.0 * np.maximum(s, 1e-6)))
        dx = np.where(comp, sig * rng.standard_normal(n) / vk, 0.0); dy = np.where(comp, sig * rng.standard_normal(n) / vk, 0.0)
        return np.sqrt((vt + dx) ** 2 + dy ** 2)

    def tp6_factor(s):
        jb = bin_of(s)
        return np.where((jb >= 0) & (jb < NB), 1 + tp6["canonical"][np.clip(jb, 0, NB - 1)], 1.0)

    def paired_LR(t, lab, nlab, s, v0, v1, wsig):
        r0_ = rb_cells(s, v0, lab, nlab, modmed); r1_ = rb_cells(s, v1, lab, nlab, modmed)
        return [pools(r1_[k] - r0_[k], wsig[k]) for k in range(nlab)]

    cal = {}
    for t in TAGS:
        s63, v63 = sky[t][0][CAL_SKY], sky[t][1][CAL_SKY]
        lab0 = np.where((smp[t]["s"] >= 0.3) & (smp[t]["s"] < 30), 0, -1)
        wsig0 = S_all[t]
        best = None; grid = []
        for sh in GRID_HI:
            v1 = plant_kick(t, v63, s63, np.full(smp[t]["n"], 0.3), sh, np.random.default_rng([SEED_TW, 999, TAGS.index(t)]))
            p = paired_LR(t, lab0, 1, s63, v63, v1, wsig0)[0]
            c_pl = p["R"] / p["L"] if p["L"] > 0 else float("nan")
            grid.append((sh, p["L"], p["R"], c_pl))
            if np.isfinite(c_pl) and (best is None or abs(c_pl - cdict[t]) < abs(best[3] - cdict[t])):
                best = (sh, p["L"], p["R"], c_pl)
        v1 = plant_kick(t, v63, s63, np.full(smp[t]["n"], 0.3), best[0], np.random.default_rng([SEED_TW, 999, TAGS.index(t)]))
        pk = paired_LR(t, labQ[t], NQ, s63, v63, v1, Sst[t])
        Ldata = np.array([strat[t][k]["L"] for k in range(NQ)])
        Lpl = np.array([pk[k]["L"] for k in range(NQ)])
        f = np.clip(0.3 * Ldata / Lpl, 0, 1)
        rN = np.array([pools(mNst[t][k], Sst[t][k])["L"] for k in range(NQ)])
        g = Ldata / (1 + rN)
        cal[t] = dict(sig_hi=best[0], c_achieved=best[3], L_at_03=best[1], R_at_03=best[2], grid=grid, frac=f.tolist(), L_planted_03=Lpl.tolist(), g=g.tolist())
        P(f"  twin calibration {t}: sigma_hi {best[0]} km/s gives planted c {best[3]:.3f} (target {cdict[t]:.3f}; L {best[1]:+.4f}, R {best[2]:+.4f} at fraction 0.3); "
          f"fractions per stratum {', '.join(f'{x:.3f}' for x in f)}; TZd g {', '.join(f'{x:+.4f}' for x in g)}")
    RES["twin_calibration"] = cal

    def twin_read(j, i, kind):
        cl = []
        for t in TAGS:
            s_i, v_i = sky[t][0][i], sky[t][1][i].copy()
            rng = np.random.default_rng(SEED_TW + 1000 * j + i + 100 * TAGS.index(t))
            fpp = np.array(cal[t]["frac"])[np.clip(labQ[t], 0, NQ - 1)] * (labQ[t] >= 0)
            if kind == "TZb":
                v_i = v_i * tp6_factor(s_i)
            if kind in ("TZa", "TZb"):
                v_i = plant_kick(t, v_i, s_i, fpp, cal[t]["sig_hi"], rng)
            if kind == "TZd":
                v_i = v_i * (1 + np.array(cal[t]["g"])[np.clip(labQ[t], 0, NQ - 1)] * (labQ[t] >= 0))
            pl, *_ = measure(t, labQ[t], NQ, ("Q", 1, TAGS.index(t), 50 + j, i), vt=v_i, s=s_i, sky_excl=i)
            cl += [(t, pl[k]) for k in range(NQ)]
        r = r0_of(cl, cdict, None, cpops)
        Lall = combine([(p["L"], p["sL"]) for _, p in cl])
        r["L_all"], r["sL_all"] = Lall
        r["words"] = {f: word(r, ref[f]) for f in ref}
        return r
    tw = {}
    for j, kind in enumerate(["TZa", "TZb", "TZc", "TZd"]):
        tw[kind] = [twin_read(j, i, kind) for i in range(NTW)]
        P(f"  twin {kind}: R0 " + " ".join(f"{x['R0']:+.4f}" for x in tw[kind]) + " | words (can) " + "; ".join(x["words"]["canonical"] for x in tw[kind]))
    TR = "RISE TRACKS THE LEVEL"
    za = sum(x["words"]["canonical"] == TR for x in tw["TZa"])
    zb_nt = sum(x["words"]["canonical"] != TR for x in tw["TZb"])
    mb = float(np.mean([x["R0"] for x in tw["TZb"]])); msb = float(np.mean([x["stat"] for x in tw["TZb"]]))
    zb_2s = sum(abs(x["R0"] - ref["canonical"]) < 2 * x["stat"] for x in tw["TZb"])
    zc_L = sum(abs(x["L_all"]) < 2 * x["sL_all"] for x in tw["TZc"]); zc_R = sum(abs(x["R0"]) < 2 * x["stat"] for x in tw["TZc"])
    pass_ = dict(TZa=za >= 8, TZb=(zb_nt >= 8 and abs(mb - ref["canonical"]) < msb and zb_2s >= 8), TZc=(zc_L >= 8 and zc_R >= 8))
    RES["twins"] = dict(reads=tw, TZa_tracks=za, TZb_not_tracks=zb_nt, TZb_mean_R0=mb, TZb_mean_stat=msb, TZb_within_2s=zb_2s,
                        TZc_L_ok=zc_L, TZc_R0_ok=zc_R, passed=pass_,
                        TZd_words={f: [x["words"][f] for x in tw["TZd"]] for f in ref}, TZd_mean_R0=float(np.mean([x["R0"] for x in tw["TZd"]])))
    # ---- information only (DEPARTURES D-ZX1-01): TZa with sigma_hi tuned finely to the central c_s (the frozen grid's
    # closest point gave c_U 0.193 against 0.265); does not replace the frozen TZa.
    fine = {}
    for t in TAGS:
        s63, v63 = sky[t][0][CAL_SKY], sky[t][1][CAL_SKY]
        lab0 = np.where((smp[t]["s"] >= 0.3) & (smp[t]["s"] < 30), 0, -1)
        def c_at(sh):
            v1 = plant_kick(t, v63, s63, np.full(smp[t]["n"], 0.3), sh, np.random.default_rng([SEED_TW, 999, TAGS.index(t)]))
            p = paired_LR(t, lab0, 1, s63, v63, v1, S_all[t])[0]
            return p["R"] / p["L"], v1
        lo, hi = 2.0, 10.0
        for _ in range(25):
            mid = math.sqrt(lo * hi); cm, _ = c_at(mid)
            if abs(cm - cdict[t]) < 0.005:
                break
            if cm > cdict[t]:
                lo = mid
            else:
                hi = mid
        cm, v1 = c_at(mid)
        pk = paired_LR(t, labQ[t], NQ, s63, v63, v1, Sst[t])
        Ldata = np.array([strat[t][k]["L"] for k in range(NQ)])
        f = np.clip(0.3 * Ldata / np.array([pk[k]["L"] for k in range(NQ)]), 0, 1)
        fine[t] = dict(sig_hi=mid, c_achieved=cm, frac=f.tolist())
    keep_cal = {t: dict(cal[t]) for t in TAGS}
    for t in TAGS:
        cal[t]["sig_hi"], cal[t]["frac"] = fine[t]["sig_hi"], fine[t]["frac"]
    tza_f = [twin_read(4, i, "TZa") for i in range(NTW)]
    for t in TAGS:
        cal[t].update(sig_hi=keep_cal[t]["sig_hi"], frac=keep_cal[t]["frac"])
    RES["TZa_fine_information"] = dict(calibration=fine, R0=[x["R0"] for x in tza_f], words={f: [x["words"][f] for x in tza_f] for f in ("canonical", "alt")})
    P(f"  TZa fine (information, D-ZX1-01): sigma_hi U {fine['U']['sig_hi']:.2f} km/s (c {fine['U']['c_achieved']:.3f}), V {fine['V']['sig_hi']:.2f} km/s "
      f"(c {fine['V']['c_achieved']:.3f}); R0 " + " ".join(f"{x['R0']:+.4f}" for x in tza_f) +
      f"; TRACKS (can) {sum(x['words']['canonical'] == TR for x in tza_f)}/10, (alt) {sum(x['words']['alt'] == TR for x in tza_f)}/10")
    allpass = all(pass_.values())
    words = {}
    for f in ref:
        w_ = word(prim, ref[f])
        words[f] = w_ if allpass else f"NO WORD (twin failed: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in pass_.items()) + f"); the rule alone gives {w_}"
    RES["words"] = words

    # ---------------- secondary
    sec = {}
    for name, getter in (("astrometric_excess_noise", lambda sm: sm["astrometric_excess_noise"]),
                         ("ipd_gof_harmonic_amplitude", lambda sm: sm["ipd_gof_harmonic_amplitude"]),
                         ("ruwe_max", lambda sm: sm["ruwe_max"]), ("G_faint", lambda sm: sm["var"]["G_faint"])):
        cl = []; Ls = []
        for t in TAGS:
            lab = quintile_labels(getter(smp[t]), smp[t]["s"])
            pl, *_ = measure(t, lab, NQ, ("sec_" + name, 10 + len(sec), TAGS.index(t)))
            cl += [(t, pl[k]) for k in range(NQ)]
        r = r0_of(cl, cdict, None, cpops)
        r["strata_UV"] = [dict(L=combine([(p["L"], p["sL"]) for t, p in cl[k::NQ]]), R=combine([(p["R"], p["sR"]) for t, p in cl[k::NQ]])) for k in range(NQ)]
        r["free_line"] = free_line(cl)
        sec[name] = r
    i2 = {}
    for t in TAGS:
        sm = smp[t]
        a1, a2 = sm["ipd_gof_harmonic_amplitude_1"], sm["ipd_gof_harmonic_amplitude_2"]
        both = np.isfinite(a1) & np.isfinite(a2)
        lab = np.where(both, np.where((a1 < 0.15) & (a2 < 0.15), 0, 1), -1)
        pl, _, _, n, _ = measure(t, lab, 2, ("I2", 30, TAGS.index(t)))
        i2[t] = {nm: dict(n=int(n[k].sum()), **{x: pl[k][x] for x in ("C", "W", "L", "R", "sC", "sW", "sL", "sR")}) for k, nm in enumerate(("kept", "removed"))}
    i2["U+V"] = {nm: {x: combine([(i2[t][nm][x], i2[t][nm]["s" + x]) for t in TAGS]) for x in ("L", "R")} for nm in ("kept", "removed")}
    RES["secondary"] = dict(single_proxy=sec, I2=i2)

    # ---------------- print
    P("")
    for f in ref:
        P(f"WORD ({f} footing): {words[f]}")
    P(f"  R0 (U + V, central c) = {prim['R0']:+.4f} +- {prim['tot']:.4f} (stat {prim['stat']:.4f}, sys from c range {prim['sys']:.4f}); "
      f"z {prim['R0'] / prim['tot']:+.2f}; 95 % upper bound {prim['R0'] + 1.645 * prim['tot']:+.4f}")
    P("  R0 by companion population: " + ", ".join(f"{k} {v:+.4f}" for k, v in prim["by_pop"].items()))
    P(f"  TP6 reference R0 (what a TP6 boost leaves after c L): canonical {ref['canonical']:+.4f}, alt {ref['alt']:+.4f}; raw TP6 rise (cell mean) "
      f"{raw_tp6['canonical']:+.4f} / {raw_tp6['alt']:+.4f}")
    for t in TAGS:
        x = per_sample[t]
        P(f"  {t} alone (information): R0 {x['R0']:+.4f} +- {x['tot']:.4f} (stat {x['stat']:.4f}, sys {x['sys']:.4f})")
    for k_, x in fl.items():
        P(f"  free line {k_}: R0_free {x['R0_free']:+.4f} +- {x['s_R0_free']:.4f}, c_free {x['c_free']:+.3f} +- {x['s_c_free']:.3f}, chi2 {x['chi2']:.1f} / {x['dof']}, corr {x['corr']:+.2f}")
    P("  strata (Q quintile 1 = cleanest): L +- s | R +- s, per sample and U + V; n pairs")
    for k, row in tab.items():
        P(f"   Q{k}: U L {row['U']['L']:+.4f}+-{row['U']['sL']:.4f} R {row['U']['R']:+.4f}+-{row['U']['sR']:.4f} [{row['U']['n']}] | "
          f"V L {row['V']['L']:+.4f}+-{row['V']['sL']:.4f} R {row['V']['R']:+.4f}+-{row['V']['sR']:.4f} [{row['V']['n']}] | "
          f"U+V L {row['U+V']['L'][0]:+.4f}+-{row['U+V']['L'][1]:.4f} R {row['U+V']['R'][0]:+.4f}+-{row['U+V']['R'][1]:.4f}")
    for name, cl_ in clean.items():
        P(f"  clean end, {name}: U L {cl_['U']['L']:+.4f}+-{cl_['U']['sL']:.4f} R {cl_['U']['R']:+.4f}+-{cl_['U']['sR']:.4f}; V L {cl_['V']['L']:+.4f}+-"
          f"{cl_['V']['sL']:.4f} R {cl_['V']['R']:+.4f}+-{cl_['V']['sR']:.4f}; U+V L {cl_['U+V']['L'][0]:+.4f}+-{cl_['U+V']['L'][1]:.4f} R "
          f"{cl_['U+V']['R'][0]:+.4f}+-{cl_['U+V']['R'][1]:.4f}")
    P(f"  twins: TZa TRACKS {za}/10 -> {'PASS' if pass_['TZa'] else 'FAIL'}; TZb not TRACKS {zb_nt}/10, mean R0 {mb:+.4f} vs planted {ref['canonical']:+.4f} "
      f"(mean sigma_stat {msb:.4f}), within 2 sigma {zb_2s}/10 -> {'PASS' if pass_['TZb'] else 'FAIL'}; TZc L ok {zc_L}/10, R0 ok {zc_R}/10 -> "
      f"{'PASS' if pass_['TZc'] else 'FAIL'}; TZd (information) mean R0 {RES['twins']['TZd_mean_R0']:+.4f}, words (can) "
      + ", ".join(f"{w}: {RES['twins']['TZd_words']['canonical'].count(w)}" for w in sorted(set(RES['twins']['TZd_words']['canonical']))))
    for kind in tw:
        P(f"    {kind}: mean R0 {np.mean([x['R0'] for x in tw[kind]]):+.4f} (SD {np.std([x['R0'] for x in tw[kind]], ddof=1):.4f}), mean sigma_tot "
          f"{np.mean([x['tot'] for x in tw[kind]]):.4f}, mean L_all {np.mean([x['L_all'] for x in tw[kind]]):+.4f}; alt words "
          + ", ".join(f"{w}: {[x['words']['alt'] for x in tw[kind]].count(w)}" for w in sorted(set(x['words']['alt'] for x in tw[kind]))))
    P("  secondary, single proxies (quintiles at fixed separation; information):")
    for name, r in sec.items():
        P(f"   {name:28s} R0 {r['R0']:+.4f} +- {r['tot']:.4f} (stat {r['stat']:.4f}, sys {r['sys']:.4f}); strata L " +
          " ".join(f"{x['L'][0]:+.3f}" for x in r["strata_UV"]) + " | R " + " ".join(f"{x['R'][0]:+.3f}" for x in r["strata_UV"]) +
          f" | free line R0 {r['free_line']['R0_free']:+.4f} +- {r['free_line']['s_R0_free']:.4f}, c {r['free_line']['c_free']:+.3f}")
    for t in TAGS + ["U+V"]:
        x = i2[t]
        if t == "U+V":
            P(f"   I2 U+V: kept L {x['kept']['L'][0]:+.4f}+-{x['kept']['L'][1]:.4f} R {x['kept']['R'][0]:+.4f}+-{x['kept']['R'][1]:.4f}; removed L "
              f"{x['removed']['L'][0]:+.4f}+-{x['removed']['L'][1]:.4f} R {x['removed']['R'][0]:+.4f}+-{x['removed']['R'][1]:.4f}")
        else:
            P(f"   I2 {t}: kept [{x['kept']['n']}] L {x['kept']['L']:+.4f}+-{x['kept']['sL']:.4f} R {x['kept']['R']:+.4f}+-{x['kept']['sR']:.4f}; removed "
              f"[{x['removed']['n']}] L {x['removed']['L']:+.4f}+-{x['removed']['sL']:.4f} R {x['removed']['R']:+.4f}+-{x['removed']['sR']:.4f}")
    RES["wall_s"] = time.time() - t0
    P(f"wall {RES['wall_s']:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        return float(o)

    def strip(o):
        if isinstance(o, dict):
            return {str(k): strip(v) for k, v in o.items() if k not in ("aR", "aL", "var")}
        if isinstance(o, (list, tuple)):
            return [strip(v) for v in o]
        return o
    json.dump(strip(RES), open(os.path.join(HERE, "zx1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "zx1_results.out"), "w").write("\n".join(lines) + "\n")
    # per-stratum Newton means and Delta for the second path's comparison (small)
    np.savez(os.path.join(HERE, "zx1_strata_cells.npz"), **{f"{t}_Delta": Dst[t] for t in TAGS}, **{f"{t}_sigma": Sst[t] for t in TAGS},
             **{f"{t}_newton": mNst[t] for t in TAGS})


if __name__ == "__main__":
    main()
