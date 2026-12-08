#!/usr/bin/env python3
"""DLC3 (FROZEN_CRITERIA.md, commit 336a88b9a0): Devine's DR4 Tier 1 pairs at low Galactic latitude through our estimator.
No model change (the frozen population has no latitude dependence). Reuses DLC2's standalone fit path (dlc2.py, imported).

  nice -n 15 python3 -I -B dlc3.py                 -> dlc3.json, dlc3.out
  DLC3_MUTATE=1 nice -n 15 python3 -I -B dlc3.py   -> dlc3_MUTATE.json (low-latitude pairs' v-tilde x 0.90 in L1)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import csv, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("dlc2", str(HERE.parent / "DLC2_devine_short_pairs" / "dlc2.py"))
D2 = importlib.util.module_from_spec(sp); sp.loader.exec_module(D2)       # sha checks pipeline + catalogue
P = D2.P
MUTATE = os.environ.get("DLC3_MUTATE") == "1"
D1 = D2.D1
out_lines = []
def say(s): print(s, flush=True); out_lines.append(s)


def rows():
    if D2.sha(D2.HIS) != D2.HIS_SHA: raise SystemExit("his catalogue sha256 differs")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    R = list(csv.DictReader(open(D2.HIS, newline="")))
    f = lambda k: np.array([float(r[k]) for r in R])
    p1, p2 = f("parallax_1"), f("parallax_2")
    d = 1000.0 / (0.5 * (p1 + p2)); sep = f("theta_arcsec") * d / 1000.0; vp = f("v_2d_kms")
    g1, g2 = f("phot_g_1"), f("phot_g_2")
    mt = P.mass_of_MG(g1 + 5 * np.log10(p1 / 100.0)) + P.mass_of_MG(g2 + 5 * np.log10(p2 / 100.0))
    b = SkyCoord(ra=f("ra_1") * u.deg, dec=f("dec_1") * u.deg, frame="icrs").galactic.b.deg
    snr = np.minimum(p1 / f("parallax_error_1"), p2 / f("parallax_error_2"))
    t1 = np.array([r["tier1"].strip().lower() in ("1", "true", "t", "yes") for r in R])
    base = t1 & (d < 250) & (mt > 0.464) & (mt < 4.31) & (g1 < 17) & (g2 < 17) & (snr >= 40)
    gN = P.G * mt * P.MSUN / (sep * P.KAU) ** 2
    vt = vp * 1e3 / np.sqrt(P.G * mt * P.MSUN / (sep * P.KAU))
    return dict(sep=sep, gN=gN, vt=vt, base=base, low=np.abs(b) <= 15)


def word(g, s, g0):
    carry = abs(g - 1) <= 2 * s and (g0 - g) >= 2 * s
    still = abs(g - g0) < 2 * s and (g - 1) >= 2 * s
    if carry and not still: return "LOW-LATITUDE PAIRS CARRY HIS READING"
    if still and not carry: return "LOW-LATITUDE PAIRS DO NOT MOVE IT"
    return "CANNOT TELL"


def main():
    rng = np.random.default_rng(D2.SEED)
    say(f"DLC3 {'MUTATE (low-latitude v-tilde x 0.90 in L1)' if MUTATE else ''}; pipeline sha OK; seed {D2.SEED}")
    mfrz = D2.master(rng, 2.0, 1, 3_000_000)
    mod = {f: P.model_medians(mfrz, D2.A0[f], P.GRID, rng) for f in D2.A0}
    c2 = json.load(open(HERE.parent / "DLC2_devine_short_pairs" / "dlc2.json"))["controls"]
    l3_ok = all(c2[f]["C1"] and c2[f]["C2"] and c2[f]["C3"] for f in D2.A0)
    say(f"DLC2 controls C1-C3 {'all PASS -> L3 quoted' if l3_ok else 'not all pass -> L3 not quoted'}")
    if l3_ok:
        mext = D2.master(rng, D2.SMIN, D2.NCHUNK, D2.CHUNK)
        modx = {f: P.model_medians(mext, D2.A0[f], P.GRID, rng) for f in D2.A0}
    H = rows()
    in_s = (H["sep"] > 2) & (H["sep"] < 30)
    sel = {"L1": H["base"] & in_s, "L0": H["base"] & in_s & ~H["low"], "L2": H["base"] & in_s & H["low"],
           "L3": H["base"] & (H["sep"] > 0.2) & (H["sep"] < 30)}
    say("rows: " + ", ".join(f"{k} {int(v.sum())}" for k, v in sel.items()))
    vt_l1 = H["vt"] * np.where(H["low"] & MUTATE, 0.90, 1.0)
    R = {"rows_n": {k: int(v.sum()) for k, v in sel.items()}, "fits": {}, "L2_anchor": {}, "controls": {}, "words": {}, "lean_ints": {}}
    for f in D2.A0:
        R["fits"][f] = {}
        R["fits"][f]["L1"] = D2.fit(H["gN"][sel["L1"]], vt_l1[sel["L1"]], mod[f], D2.A0[f], rng)
        R["fits"][f]["L0"] = D2.fit(H["gN"][sel["L0"]], H["vt"][sel["L0"]], mod[f], D2.A0[f], rng)
        if R["rows_n"]["L2"] >= 1000:
            R["fits"][f]["L2"] = D2.fit(H["gN"][sel["L2"]], H["vt"][sel["L2"]], mod[f], D2.A0[f], rng)
        if l3_ok:
            R["fits"][f]["L3"] = D2.fit(H["gN"][sel["L3"]], H["vt"][sel["L3"]], modx[f], D2.A0[f], rng)
        R["L2_anchor"][f] = D2.anchor_ratio(H["gN"][sel["L2"]], H["vt"][sel["L2"]], mod[f], D2.A0[f])
        for row, x in R["fits"][f].items():
            say(f"  [{f:9s}] {row:3s} N {x['n']:5d}  gamma-hat {x['g']:.4f} +- {x['s']:.4f}  kappa {x['kappa']:.4f}  counts {x['counts']}")
        if R["rows_n"]["L2"] < 1000: say(f"  [{f:9s}] L2 NOT EVALUABLE (N = {R['rows_n']['L2']} < 1000)")
        say(f"  [{f:9s}] L2 anchor-bin data/Newton-model medians: {R['L2_anchor'][f]}")
        l1, l0 = R["fits"][f]["L1"], R["fits"][f]["L0"]
        k1 = abs(l0["g"] - D1[f][0]) <= l0["s"]
        R["controls"][f] = dict(K1=bool(k1), K2_kappa_in_window=l1["kappa_in_window"])
        R["words"][f] = word(l1["g"], l1["s"], l0["g"]) if (k1 and l1["n"] >= 1000) else "NOT EVALUABLE"
        R["lean_ints"][f] = {"g": round(l1["g"] * 1e4), "s": round(l1["s"] * 1e4), "g0": round(l0["g"] * 1e4)}
        say(f"  [{f:9s}] K1 {'PASS' if k1 else 'FAIL'}  K2 kappa {'inside' if l1['kappa_in_window'] else 'OUTSIDE (SYSTEMATIC-LIMITED)'}  -> WORD {R['words'][f]}")
    name = "dlc3_MUTATE" if MUTATE else "dlc3"
    json.dump(R, open(HERE / f"{name}.json", "w"), indent=1)
    open(HERE / f"{name}.out", "w").write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
