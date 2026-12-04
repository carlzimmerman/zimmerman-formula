#!/usr/bin/env python3
"""DR4TD2 library (criteria FROZEN_CRITERIA.md, committed alone first as 263c937920).

The DR4FA2 / DR4TD1 statistic made at one common cell mix across distance slices.
- fa2_lib (DR4FA2) and td1_lib (DR4TD1) imported read-only: samples, 64 conditioned Newton reference skies per sample, the
  wide 6 x 5 cells, the close grid, the companion sky function, cell_delta arithmetic, combine, tp6_factor, q3_word.
- New here: common cells and matched ranges (from pair counts), matched levels, the fits (L1, L2, D, slope, line + step),
  Q4 per g_N bin, Q5 floored close pool, plants, words.
POST HOC, information only.  None of the statistics depends on the footing; a0 enters only a planted template.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4td2_work")
TD1WORK = os.path.join(ROOT, "_external_data", "dr4td1_work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model"))
import td1_lib as D  # noqa: E402  (read-only; imports fa2_lib and tr1_core)
sys.path.pop(0)
L, T, PZ, CM, wbp = D.L, D.T, D.PZ, D.CM, D.wbp
VTCAP = L.VTCAP
HDR = L.HDR
TAGS = L.TAGS
SLICES9 = L.SLICES9
MINN_CELL, MIN_CELLS, MIN_FRAC = 20, 4, 0.15
SEED_BOOT2 = 20261204920
SEED_TD2 = {"U": 20261204650, "V": 20261204850}
TREND_K, LOW_K = 3.56e-4, 7.12e-4
STEP_HALF, STEP_FULL = 1.037, 1.074
MIX_A, MIX_M0 = 0.25, 0.30
BOOST_U = 1.05
FLOORS = (3.0, 2.0, 4.0)
A05 = np.array([-np.inf] + [5.0 + 0.5 * i for i in range(11)] + [np.inf])
TEMPLATES = ("TP6c", "TP6a", "BLc", "BLa")
TEMPL = {"TP6c": ("TP6", "canonical"), "TP6a": ("TP6", "alt"), "BLc": ("BL", "canonical"), "BLa": ("BL", "alt")}
POPS = ("N", "C", "HI", "LO")
# new families (fid), all 26 skies (k 0-15 calibration, 16-25 twins) except the companions-only twins HIt / LOt (10)
NEWFAM = {}
_fid = 20
for _tp in TEMPLATES:
    for _p in ("N", "HI", "LO"):
        NEWFAM[f"{_tp}_{_p}"] = _fid; _fid += 1
NEWFAM["HIt"] = _fid; NEWFAM["LOt"] = _fid + 1
NSKY_NEW = {f: (10 if f in ("HIt", "LOt") else 26) for f in NEWFAM}


def crc(x):
    return L.crc(x)


# ------------------------------------------------------------------ new skies
def new_family_pop(fam):
    if fam in ("HIt", "LOt"):
        return T.pop_of(fam[:2])
    p = fam.split("_")[1]
    return None if p == "N" else T.pop_of(p)


def new_family_tmpl(fam):
    if fam in ("HIt", "LOt"):
        return None
    return TEMPL[fam.split("_")[0]]


def make_sky2(GLs, t, fam, k):
    fid = NEWFAM[fam]
    seed = SEED_TD2[t] + 1000 * fid + k
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 600 + fid])
    return D.sky_cx(GLs, base, srng, *PZ.WIN[t], pop=new_family_pop(fam), crng=crng, sw={}, tmpl=new_family_tmpl(fam))


def family_source(fam, P):
    """(path pattern, calibration ks, twin ks) for a family in the Q2 / twin sense.
    fam names: 'N', 'C', 'HI', 'LO' (DR4TD1), 'HIt', 'LOt' (new), '<T>_<P>' (T + P; T + C is DR4TD1's T family)."""
    if fam in ("N", "C", "HI", "LO"):
        return os.path.join(TD1WORK, "sky_{t}_" + fam + ".npz")
    if fam.endswith("_C"):
        return os.path.join(TD1WORK, "sky_{t}_" + fam.split("_")[0] + ".npz")
    return os.path.join(WORK, "sky_{t}_" + fam + ".npz")


CALK = {"N": range(16), "C": range(32), "HI": range(16), "LO": range(16)}
TWINK = {"N": range(16, 26), "C": range(32, 42), "HI": None, "LO": None}


def cal_ks(fam):
    if fam in CALK:
        return list(CALK[fam])
    return list(range(16))


def twin_ks(fam):
    if fam in ("HI", "LO"):
        return None
    if fam in TWINK:
        return list(TWINK[fam])
    if fam in ("HIt", "LOt"):
        return list(range(10))
    return list(range(16, 26))


def load_fam(fam, ks):
    pat = family_source(fam, None)
    Z = {t: np.load(pat.format(t=t)) for t in TAGS}
    return [{t: np.asarray(Z[t]["VT"][k], float) for t in TAGS} for k in ks], [{t: np.asarray(Z[t]["SK"][k], float) for t in TAGS} for k in ks]


# ------------------------------------------------------------------ context: grids, matched ranges, caches
def build(P):
    S = L.setup(P)
    R0, smp = S["R0"], S["smp"]
    ccells, close = D.close_cells(S)
    q = {t: R0[t]["q"] for t in TAGS}
    Mf, th = {}, {}
    for t in TAGS:
        o = R0[t]["o"]
        Mf[t] = np.where(smp[t]["raw"]["g1"] >= smp[t]["raw"]["g2"], o["M1"], o["M2"])
        th[t] = np.asarray(smp[t]["raw"]["th"], float)
    wide = S["wide"]
    g3 = L.q_edges(np.concatenate([q[t]["lg"][wide[t]] for t in TAGS]), 3)
    mt2 = L.q_edges(np.concatenate([q[t]["M"][wide[t]] for t in TAGS]), 2)
    grids = {"P": ({t: S["cells"][t] for t in TAGS}, 30)}
    cA = {t: np.where(wide[t], L.bin_of(q[t]["lg"], g3) * 12 + L.bin_of(q[t]["Mabs"], A05), -1) for t in TAGS}
    grids["A"] = (cA, 36)
    grids["M"] = ({t: np.where(wide[t], cA[t] * 2 + L.bin_of(q[t]["M"], mt2), -1) for t in TAGS}, 72)
    for fl in FLOORS:
        grids[f"C{fl:.0f}"] = ({t: np.where(close[t] & (th[t] >= fl), ccells[t], -1) for t in TAGS}, 30)
    ctx = dict(S=S, R0=R0, smp=smp, q=q, Mf=Mf, th=th, wide=wide, close=close, ccells=ccells, grids=grids,
               edges=dict(g3=g3, mt2=mt2))
    ctx["runs"] = {}
    for gk in grids:
        ctx["runs"][(gk, "main")] = matched_run(ctx, gk, near=False)
        ctx["runs"][(gk, "near")] = matched_run(ctx, gk, near=True)
    ctx["cache"] = {}
    for key, run in ctx["runs"].items():
        if run is not None:
            ctx["cache"][key] = build_cache(ctx, key[0], run)
    ctx["GR"] = D.Groups(S, ccells)
    ctx["slx"] = D.slice_x(S, close)
    return ctx


def slice_counts(ctx, gk):
    cells, nc = ctx["grids"][gk]
    cnt = np.zeros((9, nc), int); npool = np.zeros(9, int)
    for j, (t, msk) in ctx["S"]["slc9"].items():
        c = cells[t][msk]
        c = c[c >= 0]
        cnt[j] = np.bincount(c, minlength=nc); npool[j] = len(c)
    return cnt, npool


def matched_run(ctx, gk, near=False):
    """the matched range (or the near run) of a grid by section 2's rule; None if no valid run."""
    cnt, npool = slice_counts(ctx, gk)
    best = None
    for i in range(9):
        if near and i != 0:
            continue
        for k in range(i + 1, 9):
            common = np.all(cnt[i:k + 1] >= MINN_CELL, axis=0)
            if common.sum() < MIN_CELLS:
                continue
            kept = cnt[i:k + 1][:, common].sum(1)
            frac = kept / np.maximum(npool[i:k + 1], 1)
            if frac.min() < MIN_FRAC:
                continue
            key = (k - i + 1, int(kept.sum()))
            if best is None or key > best[0]:
                best = (key, i, k, common, kept, frac)
    if best is None:
        return None
    _, i, k, common, kept, frac = best
    p = cnt[i:k + 1][:, common].sum(0).astype(float)
    p = p / p.sum()
    reasons = {}
    for j in range(9):
        if i <= j <= k:
            continue
        lo, hi = min(i, j), max(k, j)
        cm = np.all(cnt[lo:hi + 1] >= MINN_CELL, axis=0)
        kp = cnt[lo:hi + 1][:, cm].sum(1)
        fr = kp / np.maximum(npool[lo:hi + 1], 1)
        reasons[j] = f"adding it leaves {int(cm.sum())} common cells, smallest kept fraction {fr.min() if len(fr) else 0:.2f}"
    return dict(i0=i, i1=k, js=list(range(i, k + 1)), cells=np.flatnonzero(common), p=p, kept=kept, npool=npool[i:k + 1],
                frac=frac, reasons=reasons, cnt=cnt)


def build_cache(ctx, gk, run):
    """per slice of the run and per common cell: pair indices, pooled reference median and sigma_mock of the 64 skies."""
    cells, _ = ctx["grids"][gk]
    out = []
    xs, mfs = [], []
    for j in run["js"]:
        t, msk = ctx["S"]["slc9"][j]
        VT = ctx["R0"][t]["VT"]
        ent = []
        allidx = []
        for c in run["cells"]:
            idx = np.flatnonzero(msk & (cells[t] == c))
            allidx.append(idx)
            Y = VT[:, idx]
            Ym = np.where(Y < VTCAP, Y, np.nan)
            pooled = Ym[np.isfinite(Ym)]
            ref = float(np.median(pooled))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                per = np.nanmedian(Ym, axis=1)
            sm = float(np.nanstd(per / ref, ddof=1) / math.sqrt(np.sum(np.isfinite(per))))
            ent.append((idx, ref, sm))
        ai = np.concatenate(allidx)
        xs.append(float(np.median(ctx["q"][t]["d"][ai])))
        mfs.append(float(np.median(ctx["Mf"][t][ai])))
        out.append(dict(t=t, j=j, ent=ent))
    return dict(slices=out, x=np.array(xs), mf=np.array(mfs))


def cell_stat(x, ref, sm, boot, key):
    x = x[x < VTCAP]
    n = len(x)
    if n < 2:
        return np.nan, np.nan, n
    Dv = np.median(x) / ref - 1
    if boot:
        rng = np.random.default_rng([SEED_BOOT2] + [crc(k) for k in key])
        bi = rng.integers(0, n, (L.NBOOT, n))
        sb = np.median(x[bi], axis=1).std(ddof=1) / ref
    else:
        sb = 0.0
    return float(Dv), float(math.sqrt(sb ** 2 + sm ** 2)), n


def matched_profile(ctx, key, vt, boot, tag):
    """matched levels l_j +- sigma_j on a run; vt dict by sample."""
    run, cache = ctx["runs"][key], ctx["cache"][key]
    lv, sg, ndrop = [], [], 0
    for sl in cache["slices"]:
        t = sl["t"]
        Dv = np.full(len(run["cells"]), np.nan); Sv = np.full(len(run["cells"]), np.nan)
        for i, (idx, ref, sm) in enumerate(sl["ent"]):
            Dv[i], Sv[i], _ = cell_stat(vt[t][idx], ref, sm, boot, ("TD2", tag, key[0], key[1], sl["j"], int(run["cells"][i])))
        ok = np.isfinite(Dv)
        ndrop += int((~ok).sum())
        p = run["p"][ok] / run["p"][ok].sum()
        lv.append(float(np.sum(p * Dv[ok])))
        sg.append(float(math.sqrt(np.sum(p ** 2 * Sv[ok] ** 2))) if boot else np.nan)
    return dict(l=np.array(lv), s=np.array(sg), x=cache["x"], ndrop=ndrop)


# ------------------------------------------------------------------ fits
def wls(X, y, s):
    W = 1 / s ** 2
    A = X.T @ (X * W[:, None])
    cov = np.linalg.inv(A)
    return cov @ (X.T @ (W * y)), cov


def fits(prof, js):
    """slope B (per 100 pc), L1 limit, L2 limit (40 pc), D (nearest slice), line + step S (if both sides hold >= 2 slices)."""
    x, l, s = prof["x"], prof["l"], prof["s"]
    out = {}
    if len(x) >= 2:
        b, c = wls(np.stack([np.ones(len(x)), x], 1), l, s)
        out["B"] = (float(b[1] * 100), float(math.sqrt(c[1, 1]) * 100))
        out["L1"] = (float(b[0]), float(math.sqrt(c[0, 0])))
        b2, c2 = wls(np.stack([np.ones(len(x)), np.log(x / 100.0)], 1), l, s)
        v = np.array([1.0, math.log(40.0 / 100.0)])
        out["L2"] = (float(v @ b2), float(math.sqrt(v @ c2 @ v)))
    out["D"] = (float(l[0]), float(s[0]))
    inV = np.array([SLICES9[j][0] >= 250 for j in js])
    if inV.sum() >= 2 and (~inV).sum() >= 2:
        b3, c3 = wls(np.stack([np.ones(len(x)), x, inV.astype(float)], 1), l, s)
        out["S"] = (float(b3[2]), float(math.sqrt(c3[2, 2])))
        jj = list(js)
        if all(j in jj for j in (2, 3, 4, 5)):
            a = {j: (l[jj.index(j)], s[jj.index(j)]) for j in (2, 3, 4, 5)}
            C4 = (a[4][0] - a[3][0]) - 0.5 * ((a[3][0] - a[2][0]) + (a[5][0] - a[4][0]))
            sC4 = math.sqrt(0.25 * a[2][1] ** 2 + 2.25 * a[3][1] ** 2 + 2.25 * a[4][1] ** 2 + 0.25 * a[5][1] ** 2)
            out["C4"] = (float(C4), float(sC4))
    return out


# ------------------------------------------------------------------ Q4 per g_N bin
def q4(ctx, vt, boot, tag, bkeys=None):
    GR = ctx["GR"]
    kA = bkeys[0] if bkeys else ("U", "TD2", tag, "allU")
    kB = bkeys[1] if bkeys else ("V", "TD2", tag, "allV")
    A = GR.stats(("wide", "allU"), vt["U"], boot, kA)
    B = GR.stats(("wide", "allV"), vt["V"], boot, kB)
    allr = L.combine(A, B)
    out = dict(DUV=(allr["val"], allr["sig"], allr["ncell"]), bins=[])

    def part(gbins):
        m = np.isin(np.arange(30) // 5, gbins)
        A2 = dict(D=A["D"], S=A["S"], N=np.where(m, A["N"], 0)); B2 = dict(D=B["D"], S=B["S"], N=np.where(m, B["N"], 0))
        r = L.combine(A2, B2)
        return (r["val"], r["sig"], r["ncell"])
    for i in range(6):
        out["bins"].append(part([i]))
    out["low"] = part([0, 1, 2]); out["high"] = part([3, 4, 5])
    out["LH"] = (out["low"][0] - out["high"][0], math.hypot(out["low"][1], out["high"][1]))
    return out


# ------------------------------------------------------------------ own-mix nine-slice slope (DR4FA2 style, information)
def ownmix(ctx, vt, boot, tag):
    GR = ctx["GR"]
    lv, sg = [], []
    for j in range(9):
        t = GR.g[("wide", j)]["t"]
        st = GR.stats(("wide", j), vt[t], boot, (t, "TD2own", tag, j))
        a, s, _ = D.level_w(st)
        lv.append(a); sg.append(s)
    x = ctx["slx"]["wide"]
    l, s = np.array(lv), np.array(sg)
    b, c = wls(np.stack([np.ones(9), x], 1), l, s)
    return dict(l=l, s=s, B=(float(b[1] * 100), float(math.sqrt(c[1, 1]) * 100)), L1=(float(b[0]), float(math.sqrt(c[0, 0]))))


# ------------------------------------------------------------------ one sky (or the data) analysed in full
RUNKEYS = [("P", "main"), ("P", "near"), ("A", "main"), ("M", "main"), ("C3", "main"), ("C2", "main"), ("C4", "main"),
           ("C3", "near")]


def evaluate(ctx, vt, tag, boot=True, q4keys=None, own=False):
    ev = {"prof": {}, "fit": {}}
    for key in RUNKEYS:
        if ctx["runs"].get(key) is None:
            continue
        pr = matched_profile(ctx, key, vt, boot, tag)
        ev["prof"][key] = pr
        ev["fit"][key] = fits(pr, ctx["runs"][key]["js"])
    # rise: primary wide matched minus floored close matched, on slices in both ranges
    for ck in ("C3", "C2", "C4"):
        if ("P", "main") in ev["prof"] and (ck, "main") in ev["prof"]:
            jw, jc = ctx["runs"][("P", "main")]["js"], ctx["runs"][(ck, "main")]["js"]
            js = [j for j in jw if j in jc]
            if len(js) >= 2:
                pw, pc = ev["prof"][("P", "main")], ev["prof"][(ck, "main")]
                l = np.array([pw["l"][jw.index(j)] - pc["l"][jc.index(j)] for j in js])
                s = np.array([math.hypot(pw["s"][jw.index(j)], pc["s"][jc.index(j)]) for j in js])
                x = np.array([pw["x"][jw.index(j)] for j in js])
                pr = dict(l=l, s=s, x=x)
                ev["prof"][("rise", ck)] = pr
                ev["fit"][("rise", ck)] = fits(pr, js)
                ev[("rise_js", ck)] = js
    ev["q4"] = q4(ctx, vt, boot, tag, q4keys)
    if own:
        ev["own"] = ownmix(ctx, vt, boot, tag)
    return ev


# ------------------------------------------------------------------ plants
def plant(ctx, vt, kind, sk=None, foot=None):
    out = {}
    for t in TAGS:
        v = np.array(vt[t], float)
        d = ctx["q"][t]["d"]
        if kind == "trend":
            v = v * (1 + TREND_K * d)
        elif kind == "trendW":
            v = np.where(ctx["wide"][t], v * (1 + TREND_K * d), v)
        elif kind == "low":
            gb = np.where(ctx["wide"][t], ctx["S"]["cells"][t] // 5, -1)
            v = np.where((gb >= 0) & (gb <= 2), v * (1 + LOW_K * d), v)
        elif kind == "tp6":
            v = v * L.tp6_factor(ctx["q"][t]["M"], sk[t], foot)
        elif kind == "boost":
            v = v * BOOST_U
        elif kind == "step":
            v = v * (STEP_HALF if t == "V" else 1.0)
        elif kind == "stepfull":
            v = v * (STEP_FULL if t == "V" else 1.0)
        elif kind == "mix":
            v = v * (1 + MIX_A * np.maximum(0.0, ctx["Mf"][t] - MIX_M0))
        else:
            raise ValueError(kind)
        out[t] = v
    return out


# ------------------------------------------------------------------ words
def slope_word(B, sB, sd_null, B_ref, nsl, labels=("RISES", "IS FLAT")):
    se = max(sB, sd_null)
    if nsl < 3 or not np.isfinite(B):
        return "NOT DECIDABLE", se
    if B / se >= 2:
        return labels[0], se
    if abs(B) / se < 2 and B + 2 * se < 0.5 * B_ref:
        return labels[1], se
    return "NOT DECIDABLE", se


def step_word(S, sS, sd_null, power):
    se = max(sS, sd_null)
    if not np.isfinite(S):
        return "NOT DECIDABLE (no common mix across the boundary)", se
    if abs(S) / se >= 2:
        return "A STEP IS SEEN", se
    if power >= 0.8:
        return "NO STEP SEEN", se
    return "NOT DECIDABLE", se


def q4_word(q, sd):
    """sd: dict of Newton SDs: 'bins' (6), 'low', 'high', 'LH', 'DUV'."""
    from scipy.stats import chi2 as _chi2
    Dv, sD, _ = q["DUV"]
    if not (np.isfinite(Dv) and Dv / max(sD, sd["DUV"]) >= 2):
        return "NOT DECIDABLE (no difference)", {}
    sl, sh, slh = max(q["low"][1], sd["low"]), max(q["high"][1], sd["high"]), max(q["LH"][1], sd["LH"])
    zl, zh, zlh = q["low"][0] / sl, q["high"][0] / sh, q["LH"][0] / slh
    b = np.array([x[0] for x in q["bins"]]); sb = np.array([max(x[1], s) for x, s in zip(q["bins"], sd["bins"])])
    ok = np.isfinite(b) & np.isfinite(sb)
    w = 1 / sb[ok] ** 2
    m = np.sum(w * b[ok]) / w.sum()
    ch = float(np.sum(w * (b[ok] - m) ** 2)); dof = int(ok.sum()) - 1
    p = float(_chi2.sf(ch, dof)) if dof > 0 else np.nan
    info = dict(zlow=zl, zhigh=zh, zLH=zlh, chi2=ch, dof=dof, p=p)
    if zlh >= 2 and zh < 2:
        return "ONLY AT LOW ACCELERATION", info
    if abs(zlh) < 2 and zl >= 2 and zh >= 2 and p >= 0.01:
        return "SAME AT EVERY ACCELERATION", info
    return "NOT DECIDABLE", info


def q3_word(l, sig_eff, muP, semP, muT, semT):
    return D.q3_word(l, sig_eff, muP, semP, muT, semT)


def kstr(key):
    return "_".join(key)


Q1KEYS = [("P", "main"), ("P", "near"), ("A", "main"), ("M", "main")]


def readings(ev, C, ctx):
    """every word of Q1, Q3, Q4, Q5 for one analysed sky (or the data). C: calibration dict from td2_twins.json with
    'sd' (Newton SDs), 'bref' (trend-plant slopes), 'pow' (powers; absent while the twins themselves are being made).
    Returns words and the raw numbers behind them."""
    out = {}
    pw = C.get("pow", {})
    for key in Q1KEYS + [("C3", "main"), ("C2", "main"), ("C4", "main"), ("rise", "C3"), ("rise", "C2"), ("rise", "C4")]:
        ks = kstr(key)
        f = ev["fit"].get(key)
        if f is None or "B" not in f:
            out[ks] = dict(word="NOT DECIDABLE (no matched range)", B=np.nan, se=np.nan, raw="none")
            continue
        n = len(ctx["runs"][key]["js"]) if key[0] != "rise" else len(ev[("rise_js", key[1])])
        lab = ("RISES", "IS FLAT") if key in Q1KEYS else (("CLOSE POOL CLIMBS", "CLOSE POOL DOES NOT CLIMB") if key[0] != "rise"
                                                         else ("THE RISE CLIMBS", "THE RISE DOES NOT CLIMB"))
        w, se = slope_word(f["B"][0], f["B"][1], C["sd"][ks]["B"], C["bref"].get(ks, np.nan), n, lab)
        raw = w
        if key[0] != "rise" and ks in pw and pw[ks] < 0.8 and w != "NOT DECIDABLE":
            w = "NOT DECIDABLE (no power)"
        out[ks] = dict(word=w, raw=raw, B=f["B"][0], sB=f["B"][1], se=se, z=f["B"][0] / se)
    f = ev["fit"].get(("P", "main"), {})
    if "S" in f:
        w, se = step_word(f["S"][0], f["S"][1], C["sd"]["P_main"]["S"], pw.get("step", 1.0))
        out["step"] = dict(word=w, S=f["S"][0], sS=f["S"][1], se=se, z=f["S"][0] / se, seen=abs(f["S"][0]) / se >= 2)
    else:
        out["step"] = dict(word="NOT DECIDABLE (no common mix across the boundary)", S=np.nan, se=np.nan, z=np.nan, seen=False)
    w, info = q4_word(ev["q4"], C["sd"]["q4"])
    out["q4"] = dict(word=w, **info)
    return out


def jdump(o):
    if isinstance(o, tuple):
        return list(o)
    return L.jdump(o)
