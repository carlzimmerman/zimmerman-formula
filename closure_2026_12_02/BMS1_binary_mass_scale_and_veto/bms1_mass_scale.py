#!/usr/bin/env python3
"""BMS1 Part A (FROZEN_CRITERIA.md A2-A4, A6): mass-scale ratio r(M_G) = M_dyn / M_chain.

  python3 -B bms1_mass_scale.py --fits FILE.fits --label dr4|dr3 --out OUT.json [--twin]

M_chain uses the frozen pipeline's own mass_of_MG / MG_of_mass (file loaded by path, sha256 checked).
--twin replaces the magnitudes by a planted r_plant(M_G) = 0.90 + 0.02 (M_G - 6) (+0.05 mag noise) and checks recovery.
BMS1_MUTATE=1 flips the sign of ln r (the twin must then FAIL).
No network. kappa = 1/2 FITTED; this file computes no gamma.
"""
import sys
sys.dont_write_bytecode = True
import socket
def _nonet(*a, **k): raise RuntimeError('BMS1: no network in this script')
socket.create_connection = _nonet
import argparse, hashlib, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026" / "gaia_dr4_prep" / "wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
EDGES = np.array([0.6, 3, 4, 5, 6, 7, 8, 9, 10, 11.1])
PROXY_W = np.array([179, 406, 955, 1239, 1417, 1392, 1382, 1696, 1875, 1796], float)
NMIN = 10
KEYS_BAD = ("isochron", "flame", "mlr", "lumin", "photom", "apsis", "padova", "parsec", "basti")
SEED = 20261202
MUTATE = int(os.environ.get("BMS1_MUTATE", "0") or 0)


def load_pipe():
    if hashlib.sha256(PIPE.read_bytes()).hexdigest() != PIPE_SHA:
        raise SystemExit("pipeline sha256 mismatch")
    sp = importlib.util.spec_from_file_location("wbp_frozen", str(PIPE))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m


P = load_pipe()
MG_of_mass, mass_of_MG = P.MG_of_mass, P.mass_of_MG


def slope(mg):
    """dMG/dlnM of the cubic at M_G (numerical, on the pipeline's own functions)."""
    x = np.log(mass_of_MG(mg)); h = 1e-4
    return (MG_of_mass(np.exp(x + h)) - MG_of_mass(np.exp(x - h))) / (2 * h)


def s(v):
    return "" if v is None else (v.decode() if isinstance(v, bytes) else str(v))


def dynamical(cm, ref):
    c = cm.lower(); r = ref.strip().lower()
    if "sb2" not in c: return False
    toks = c.replace("+", " ").replace("_", " ").replace("-", " ").replace("(", " ").replace(")", " ").split()
    if "m1" in toks: return False
    if r and any(k in r for k in KEYS_BAD): return False
    return True


def select(t):
    """A2 rules. Returns dict of arrays for kept systems and the cut flow."""
    n = len(t)
    cm = np.array([s(v) for v in t["combination_method"]]); ref = np.array([s(v) for v in t["m1_ref"]])
    pairs = {}
    for a, b in zip(cm, ref): pairs[(a, b)] = pairs.get((a, b), 0) + 1
    f = lambda c: np.array(t[c], float) if c in t.colnames else np.full(n, np.nan)
    m1, m1l, m1u, m2, m2l, m2u = (f(c) for c in ("m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper"))
    fr, frl, fru = f("fluxratio"), f("fluxratio_lower"), f("fluxratio_upper")
    plx_g, eplx_g, plx_n, eplx_n = f("parallax"), f("parallax_error"), f("nss_parallax"), f("nss_parallax_error")
    use_n = np.isfinite(plx_n) & np.isfinite(eplx_n) & (eplx_n > 0)
    plx = np.where(use_n, plx_n, plx_g); eplx = np.where(use_n, eplx_n, eplx_g)
    G, bprp, b = f("phot_g_mean_mag"), f("bp_rp"), f("b")
    flow = []
    k = np.array([dynamical(a, r) for a, r in zip(cm, ref)]); flow.append(("dynamical SB2, no imported m1", int(k.sum())))
    with np.errstate(all="ignore"):
        k &= (plx > 4) & (plx / eplx >= 40) & (np.abs(b) > 15) & (G < 17); flow.append(("plx>4, plx/err>=40, |b|>15, G<17", int(k.sum())))
        sl1 = 0.5 * np.log(m1u / m1l); sl2 = 0.5 * np.log(m2u / m2l)
        k &= np.isfinite(m1) & np.isfinite(m2) & (m1 > 0) & (m2 > 0) & np.isfinite(sl1) & np.isfinite(sl2) & (sl1 <= 0.3) & (sl2 <= 0.3)
        flow.append(("m1, m2 finite, sigma_ln m <= 0.3", int(k.sum())))
        k &= (bprp >= 0.4) & (bprp <= 3.6); flow.append(("bp_rp in [0.4, 3.6]", int(k.sum())))
    d = dict(m1=m1[k], m2=m2[k], sl1=sl1[k], sl2=sl2[k], fr=fr[k], frl=frl[k], fru=fru[k], plx=plx[k], eplx=eplx[k],
             G=G[k], sid=np.array(t["source_id"])[k].astype(np.int64))
    return d, flow, {f"{a} | {b}": c for (a, b), c in sorted(pairs.items(), key=lambda z: -z[1])}


def per_component(d):
    """PRIMARY: per-component ln r with fluxratio. Returns arrays (MG, lnr, sig, sys_index)."""
    ok = np.isfinite(d["fr"]) & (d["fr"] > 0) & (d["fr"] <= 1.5)
    MG, LR, SG, IX = [], [], [], []
    dm = 5 * np.log10(d["plx"] / 100.0)
    sdm = 5 / np.log(10) * d["eplx"] / d["plx"]
    for i in np.where(ok)[0]:
        f = d["fr"][i]
        G1 = d["G"][i] + 2.5 * np.log10(1 + f); G2 = G1 - 2.5 * np.log10(f)
        sf = 0.5 * (d["fru"][i] - d["frl"][i]) if np.isfinite(d["fru"][i]) and np.isfinite(d["frl"][i]) else 0.0
        sg1 = 2.5 / np.log(10) * sf / (1 + f); sg2 = np.hypot(sg1, 2.5 / np.log(10) * sf / f)
        for Gi, mi, sli, sgi in ((G1, d["m1"][i], d["sl1"][i], sg1), (G2, d["m2"][i], d["sl2"][i], sg2)):
            mg = Gi + dm[i]
            if not (0.6 <= mg <= 11.1): continue
            lr = np.log(mi / mass_of_MG(mg))
            sig = np.hypot(sli, np.hypot(sgi, sdm[i]) / abs(slope(mg)))
            MG.append(mg); LR.append(lr); SG.append(sig); IX.append(i)
    lr = np.array(LR)
    if MUTATE == 1: lr = -lr
    return np.array(MG), lr, np.array(SG), np.array(IX)


def system_light(d):
    """SECONDARY: scalar r from combined light. Returns (MG of primary, lnr, sig, sys_index)."""
    MG, LR, SG, IX = [], [], [], []
    for i in range(len(d["m1"])):
        target = d["G"][i] + 5 * np.log10(d["plx"][i] / 100.0)
        def comb(lr):
            r = np.exp(lr)
            return -2.5 * np.log10(10 ** (-0.4 * MG_of_mass(d["m1"][i] / r)) + 10 ** (-0.4 * MG_of_mass(d["m2"][i] / r)))
        lo, hi = -2.0, 2.0
        flo, fhi = comb(lo) - target, comb(hi) - target
        if not (np.isfinite(flo) and np.isfinite(fhi)) or flo * fhi > 0: continue
        for _ in range(60):
            mid = 0.5 * (lo + hi); fm = comb(mid) - target
            if fm * flo > 0: lo, flo = mid, fm
            else: hi = mid
        lr = 0.5 * (lo + hi)
        mg1 = MG_of_mass(d["m1"][i] / np.exp(lr))
        if not (0.6 <= mg1 <= 11.1): continue
        sdm = 5 / np.log(10) * d["eplx"][i] / d["plx"][i]
        sig = np.hypot(np.hypot(d["sl1"][i], d["sl2"][i]) / np.sqrt(2), sdm / abs(slope(mg1)))
        MG.append(mg1); LR.append(lr); SG.append(sig); IX.append(i)
    lr = np.array(LR)
    if MUTATE == 1: lr = -lr
    return np.array(MG), lr, np.array(SG), np.array(IX)


def ml_mean(x, sig):
    """ML mean with intrinsic scatter s (grid on s, mean analytic)."""
    best = None
    for sc in np.concatenate([[0.0], np.geomspace(1e-3, 1.0, 200)]):
        w = 1 / (sig ** 2 + sc ** 2); mu = (w * x).sum() / w.sum()
        ll = -0.5 * (w * (x - mu) ** 2).sum() + 0.5 * np.log(w).sum()
        if best is None or ll > best[0]: best = (ll, mu, sc)
    return best[1], best[2]


def bins(MG, lr, sig, ix, boot=1000, seed=SEED):
    rng = np.random.default_rng(seed)
    out = []
    sys_ids = np.unique(ix)
    for b in range(len(EDGES) - 1):
        m = (MG >= EDGES[b]) & (MG < EDGES[b + 1]) if b < len(EDGES) - 2 else (MG >= EDGES[b]) & (MG <= EDGES[b + 1])
        row = {"lo": float(EDGES[b]), "hi": float(EDGES[b + 1]), "N": int(m.sum())}
        if m.sum() < NMIN:
            row["word"] = f"NOT EVALUABLE (N = {int(m.sum())})"; out.append(row); continue
        mu, sc = ml_mean(lr[m], sig[m])
        bix = ix[m]; us = np.unique(bix)
        groups = {u: np.where(bix == u)[0] for u in us}
        xs, ss = lr[m], sig[m]
        bs = []
        for _ in range(boot):
            pick = rng.choice(us, len(us))
            sel = np.concatenate([groups[u] for u in pick])
            w = 1 / (ss[sel] ** 2 + sc ** 2); bs.append((w * xs[sel]).sum() / w.sum())
        row.update(mu=float(mu), sigma_mu=float(np.std(bs, ddof=1)), scatter_intrinsic=float(sc),
                   median=float(np.median(xs)), scatter_raw=float(np.std(xs, ddof=1)), MG_mean=float(MG[m].mean()),
                   n_systems=int(len(us)), r=float(np.exp(mu)))
        out.append(row)
    ev = [i for i, r in enumerate(out) if "mu" in r]
    if ev:
        w = PROXY_W[ev] / PROXY_W[ev].sum()
        mu = float(sum(w[j] * out[i]["mu"] for j, i in enumerate(ev)))
        smu = float(np.sqrt(sum((w[j] * out[i]["sigma_mu"]) ** 2 for j, i in enumerate(ev))))
        tot = {"lnr_sample": mu, "sigma": smu, "r_sample": float(np.exp(mu)), "bins_used": len(ev),
               "proxy_weight_covered": float(PROXY_W[ev].sum() / PROXY_W.sum())}
    else:
        tot = {"word": "NOT EVALUABLE (no bin)"}
    return out, tot


def plant(d, seed=SEED):
    """Twin A: magnitudes from MG(m / r_plant), r_plant(M_G) = 0.90 + 0.02 (M_G - 6), 0.05 mag noise."""
    rng = np.random.default_rng(seed + 1)
    lo, hi = np.exp(-1.46), np.exp(0.99)  # the cubic's own mass domain (outside it MG_of_mass saturates)
    keep = (d["m1"] / 0.85 > lo) & (d["m2"] / 0.85 > lo) & (d["m1"] / 1.0 < hi) & (d["m2"] / 1.0 < hi)
    d = {k: v[keep].copy() for k, v in d.items()}
    dm = 5 * np.log10(d["plx"] / 100.0)
    def mg_planted(m):
        mg = MG_of_mass(m)
        for _ in range(30):  # fixed point: r depends on the star's own (observed) M_G
            mg = MG_of_mass(m / (0.90 + 0.02 * (mg - 6)))
        return mg
    g1 = mg_planted(d["m1"]) + 0.05 * rng.standard_normal(len(dm))
    g2 = mg_planted(d["m2"]) + 0.05 * rng.standard_normal(len(dm))
    f1, f2 = 10 ** (-0.4 * g1), 10 ** (-0.4 * g2)
    d["G"] = -2.5 * np.log10(f1 + f2) - dm
    d["fr"] = f2 / f1; d["frl"] = d["fr"] * 0.98; d["fru"] = d["fr"] * 1.02
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fits", required=True); ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--twin", action="store_true")
    a = ap.parse_args()
    from astropy.table import Table
    t = Table.read(a.fits)
    d, flow, cmref = select(t)
    res = {"label": a.label, "rows_in": len(t), "cut_flow": flow, "combination_method | m1_ref counts": cmref,
           "pipeline_sha256": PIPE_SHA, "mutate": MUTATE}
    print(f"[{a.label}] rows {len(t)}; flow {flow}")
    if a.twin:
        d = plant(d); res["twin"] = "planted r = 0.90 + 0.02 (M_G - 6)"
    for name, fn in (("primary_per_component", per_component), ("secondary_system_light", system_light)):
        MG, lr, sg, ix = fn(d)
        b, tot = bins(MG, lr, sg, ix)
        res[name] = {"n_points": int(len(lr)), "n_systems": int(len(np.unique(ix))) if len(ix) else 0, "bins": b, "sample": tot}
        print(f"  {name}: points {len(lr)}; sample {tot}")
        for r in b:
            print(f"    M_G [{r['lo']:.1f},{r['hi']:.1f}) N={r['N']:4d} " + (f"ln r = {r['mu']:+.4f} +- {r['sigma_mu']:.4f} (r {r['r']:.4f}, s_int {r['scatter_intrinsic']:.3f}, median {r['median']:+.4f})" if "mu" in r else r["word"]))
    if a.twin:
        ok = True; chk = []
        for r in res["primary_per_component"]["bins"]:
            if "mu" not in r: continue
            want = np.log(0.90 + 0.02 * (r["MG_mean"] - 6))
            z = (r["mu"] - want) / max(r["sigma_mu"], 1e-4)
            chk.append({"MG_mean": r["MG_mean"], "mu": r["mu"], "want": float(want), "z": float(z)})
            ok &= abs(z) <= 2
        res["twin_checks"] = chk; res["twin_pass"] = bool(ok and len(chk) > 0)
        print(f"  TWIN A {'PASS' if res['twin_pass'] else 'FAIL'}: {chk}")
    json.dump(res, open(a.out, "w"), indent=1, default=float)
    return 0 if (not a.twin or res["twin_pass"]) else 1


if __name__ == "__main__":
    sys.exit(main())
