#!/usr/bin/env python3
"""DLC2 (FROZEN_CRITERIA.md, commit 2aba91b1be): Devine's DR4 Tier 1 pairs below 2 kAU through our estimator, with the
model population's lower separation limit extended from 2 to 0.2 kAU (the only change; the frozen pipeline's functions
are imported unchanged after a sha256 check).

  nice -n 15 python3 -I -B dlc2.py                 -> dlc2.json, dlc2.out
  DLC2_MUTATE=1 nice -n 15 python3 -I -B dlc2.py   -> dlc2_MUTATE.json (E1 fitted with the frozen smin 2 model)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import csv, hashlib, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
HIS = REPO / "closure_2026_12_08/DLC1_devine_catalogue_like_for_like/data/unpacked/catalogs/wave7A_dr4_wide_binaries_catalog.csv"
HIS_SHA = "ecd530b4e2adf43e2f10bbbedd4468d1dccb27d62c19e062d188451037fa8e56"
OURS = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
D1 = {"canonical": (1.1700, 0.0500), "alt": (1.1625, 0.0525)}       # DLC1 D1 (origin 13f824920d, dlc1.json)
REF = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.04875)}     # registered
MUTATE = os.environ.get("DLC2_MUTATE") == "1"
SEED, CHUNK, NCHUNK, SMIN = 20261216, 3_200_000, 4, 0.2


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def pipe():
    if sha(PIPE) != PIPE_SHA: raise SystemExit("pipeline sha256 differs from the frozen one")
    sp = importlib.util.spec_from_file_location("wbp_frozen", str(PIPE))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


P = pipe()
A0 = {"canonical": P.A0_CAN, "alt": P.A0_ALT}
out_lines = []
def say(s): print(s, flush=True); out_lines.append(s)


def master(rng, smin, nchunk, chunk):
    parts = [P.make_population(chunk, rng, dr4=True, smin_kAU=smin) for _ in range(nchunk)]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def his_rows():
    if sha(HIS) != HIS_SHA: raise SystemExit("his catalogue sha256 differs from DLC1's")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rows = list(csv.DictReader(open(HIS, newline="")))
    f = lambda k: np.array([float(r[k]) for r in rows])
    p1, p2 = f("parallax_1"), f("parallax_2")
    d = 1000.0 / (0.5 * (p1 + p2)); sep = f("theta_arcsec") * d / 1000.0; vp = f("v_2d_kms")
    g1, g2 = f("phot_g_1"), f("phot_g_2")
    mt = P.mass_of_MG(g1 + 5 * np.log10(p1 / 100.0)) + P.mass_of_MG(g2 + 5 * np.log10(p2 / 100.0))
    b = SkyCoord(ra=f("ra_1") * u.deg, dec=f("dec_1") * u.deg, frame="icrs").galactic.b.deg
    snr = np.minimum(p1 / f("parallax_error_1"), p2 / f("parallax_error_2"))
    t1 = np.array([r["tier1"].strip().lower() in ("1", "true", "t", "yes") for r in rows])
    base = t1 & (d < 250) & (mt > 0.464) & (mt < 4.31) & (np.abs(b) > 15) & (g1 < 17) & (g2 < 17) & (snr >= 40)
    gN = P.G * mt * P.MSUN / (sep * P.KAU) ** 2
    vt = vp * 1e3 / np.sqrt(P.G * mt * P.MSUN / (sep * P.KAU))
    return dict(sep=sep, gN=gN, vt=vt, base=base)


def ours_rows():
    rows = list(csv.DictReader(open(OURS, newline="")))
    sep = np.array([float(r["sep_kAU"]) for r in rows]); vp = np.array([float(r["v_perp_kms"]) for r in rows])
    mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    gN = P.G * mt * P.MSUN / (sep * P.KAU) ** 2
    return gN, vp * 1e3 / np.sqrt(P.G * mt * P.MSUN / (sep * P.KAU))


def fit(gN, vt, mod, a0, rng):
    logy = np.log10(gN / a0)
    med, sig, cnt = P.bin_medians(logy, vt, boot=200, rng=rng)
    g, sg, chi2, nb, kap = P.fit_gamma(med, sig, mod, P.GRID)
    return dict(g=float(g), s=float(sg), chi2=float(chi2), bins=int(nb), kappa=float(kap), n=int(len(vt)),
                counts=[int(c) for c in cnt], kappa_in_window=bool(P.KAPPA_WINDOW[0] <= kap <= P.KAPPA_WINDOW[1]))


def anchor_ratio(gN, vt, mod, a0):
    """E2: data / Newton-model median in each anchor bin (gamma grid point 1.00)."""
    med, _, cnt = P.bin_medians(np.log10(gN / a0), vt)
    i1 = int(np.argmin(np.abs(P.GRID - 1.0)))
    return [dict(bin=[float(P.EDGES[i]), float(P.EDGES[i + 1])], n=int(cnt[i]),
                 ratio=(float(med[i] / mod[0][i1, i]) if np.isfinite(med[i]) else None)) for i in np.flatnonzero(P.ANCHOR)]


def word(g, s, g0):
    carry = abs(g - 1) <= 2 * s and (g0 - g) >= 2 * s
    still = abs(g - g0) < 2 * s and (g - 1) >= 2 * s
    if carry and not still: return "SHORT PAIRS CARRY HIS READING"
    if still and not carry: return "SHORT PAIRS DO NOT MOVE IT"
    return "CANNOT TELL"


def main():
    rng = np.random.default_rng(SEED)
    say(f"DLC2 {'MUTATE (E1 with the frozen smin 2 model)' if MUTATE else ''}; pipeline sha OK; seed {SEED}")
    mext = master(rng, SMIN, NCHUNK, CHUNK)
    mfrz = master(rng, 2.0, 1, 3_000_000)
    say(f"extended master (smin {SMIN} kAU, {NCHUNK} x {CHUNK}): {len(mext['s_obs'])} selected; "
        f"of them 2-30 kAU: {int(((mext['s_obs'] > 2 * P.KAU)).sum())}; frozen master (smin 2, 3e6): {len(mfrz['s_obs'])}")
    mod = {f: {"ext": P.model_medians(mext, A0[f], P.GRID, rng), "frz": P.model_medians(mfrz, A0[f], P.GRID, rng)} for f in A0}
    H = his_rows()
    sel = {"E1": H["base"] & (H["sep"] > 0.2) & (H["sep"] < 30), "E0": H["base"] & (H["sep"] > 2) & (H["sep"] < 30),
           "E2": H["base"] & (H["sep"] > 0.2) & (H["sep"] <= 2)}
    say("rows: " + ", ".join(f"{k} {int(v.sum())}" for k, v in sel.items()))
    R = {"rows_n": {k: int(v.sum()) for k, v in sel.items()}, "fits": {}, "E2_anchor": {}, "controls": {}, "words": {}, "lean_ints": {}}
    gO, vO = ours_rows()
    for f in A0:
        R["fits"][f] = {}
        for row in ("E1", "E0"):
            m = sel[row]
            R["fits"][f][row] = fit(H["gN"][m], H["vt"][m], mod[f]["frz" if (MUTATE and row == "E1") else "ext"], A0[f], rng)
        m = sel["E1"]; R["fits"][f]["E1f"] = fit(H["gN"][m], H["vt"][m], mod[f]["frz"], A0[f], rng)
        R["fits"][f]["C2_ours_ext"] = fit(gO, vO, mod[f]["ext"], A0[f], rng)
        R["fits"][f]["C2_ours_frz"] = fit(gO, vO, mod[f]["frz"], A0[f], rng)
        m = sel["E2"]; R["E2_anchor"][f] = anchor_ratio(H["gN"][m], H["vt"][m], mod[f]["ext"], A0[f])
        R["E2_anchor"][f + "_E0"] = anchor_ratio(H["gN"][sel["E0"]], H["vt"][sel["E0"]], mod[f]["ext"], A0[f])
        for row in ("E1", "E0", "E1f", "C2_ours_ext", "C2_ours_frz"):
            x = R["fits"][f][row]
            say(f"  [{f:9s}] {row:12s} N {x['n']:6d}  gamma-hat {x['g']:.4f} +- {x['s']:.4f}  kappa {x['kappa']:.4f}  bins {x['bins']}  counts {x['counts']}")
        say(f"  [{f:9s}] E2 anchor-bin data/Newton-model medians: {R['E2_anchor'][f]}")
        say(f"  [{f:9s}] E0 anchor-bin data/Newton-model medians: {R['E2_anchor'][f + '_E0']}")
    # C3 injection gate (canonical a0, E1's N, independent extended population)
    pop = master(rng, SMIN, 2, CHUNK); N = R["rows_n"]["E1"]
    R["controls"]["C3"] = {}
    for ginj in (1.00, 1.1375):
        keep = rng.permutation(len(pop["s_obs"]))[:N]; pk = {k: v[keep] for k, v in pop.items()}
        vt = P.vtilde_of(pk, ginj, P.A0_CAN)
        x = fit(pk["g_proj"], vt, mod["canonical"]["ext"], P.A0_CAN, rng)
        tol = max(2 * x["s"], 0.02)
        R["controls"]["C3"][str(ginj)] = dict(fit=x, tol=tol, ok=bool(abs(x["g"] - ginj) < tol))
        say(f"  C3 inject {ginj:.4f}: recovered {x['g']:.4f} +- {x['s']:.4f} (tol {tol:.4f}) -> {'PASS' if abs(x['g'] - ginj) < tol else 'FAIL'}")
    c3 = all(v["ok"] for v in R["controls"]["C3"].values())
    for f in A0:
        e0, e1, c2 = R["fits"][f]["E0"], R["fits"][f]["E1"], R["fits"][f]["C2_ours_ext"]
        c1 = abs(e0["g"] - D1[f][0]) <= e0["s"]; c2ok = abs(c2["g"] - REF[f][0]) <= c2["s"]
        R["controls"][f] = dict(C1=bool(c1), C2=bool(c2ok), C3=bool(c3), C4_kappa_in_window=e1["kappa_in_window"])
        ok = c1 and c2ok and c3 and e1["n"] >= 1000
        R["words"][f] = word(e1["g"], e1["s"], e0["g"]) if ok else "NOT EVALUABLE"
        R["lean_ints"][f] = {"g": round(e1["g"] * 1e4), "s": round(e1["s"] * 1e4), "g0": round(e0["g"] * 1e4)}
        say(f"  [{f:9s}] C1 {'PASS' if c1 else 'FAIL'}  C2 {'PASS' if c2ok else 'FAIL'}  C3 {'PASS' if c3 else 'FAIL'}  "
            f"C4 kappa {'inside' if e1['kappa_in_window'] else 'OUTSIDE (SYSTEMATIC-LIMITED)'}  -> WORD {R['words'][f]}")
    name = "dlc2_MUTATE" if MUTATE else "dlc2"
    json.dump(R, open(HERE / f"{name}.json", "w"), indent=1)
    open(HERE / f"{name}.out", "w").write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
