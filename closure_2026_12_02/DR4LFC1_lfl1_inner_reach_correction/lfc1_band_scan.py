#!/usr/bin/env python3
"""DR4LFC1 band scan (2026-12-18): where in the registered baryon band can the like-for-like Milky Way test read
FORM B PREFERRED inside 27 kpc?

Synthetic curves only: no Gaia data, no network, no frozen file edited. The scorer is lane LFL1's own function `one`
(lfl1_score.py, pinned below by sha256), unchanged. LFL1's precision calculation (lfl1_score.py --checks) took its
form B truth at the central baryon scale s = 1 only. This repeats that calculation at every s of the sealed band, on
each footing with that footing's own form B curve, at the same 37 radii (6.27 to 27.31 kpc).

  python3 -B lfc1_band_scan.py                       writes lfc1_band_scan.out
  LFC1_BAND_MUTATE=1 python3 -B lfc1_band_scan.py    the scan restricted to s = 1, as in the original calculation;
                                                     checks 2 and 3 must fail (DETECTED); writes lfc1_band_scan_MUTATE.out
kappa = 1/2 FITTED; footings never pooled. Nothing here is a measurement; nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LANE = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way")
MUT = os.environ.get("LFC1_BAND_MUTATE", "0")
PIN = "32ca3d1f9f3f0f907067975c29e6f97ec588add7e0739e96eb5cd5069ceb1411"
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


if hashlib.sha256(open(os.path.join(LANE, "lfl1_score.py"), "rb").read()).hexdigest() != PIN:
    raise SystemExit("REFUSED: lfl1_score.py is not the pinned file")
_spec = importlib.util.spec_from_file_location("lfl1_score", os.path.join(LANE, "lfl1_score.py"))
lfl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(lfl)
MW = lfl.MW
S = MW.Sealed(MW.load_sealed()); H = lfl.Halo(S)
ou = json.load(open(os.path.join(ROOT, "closure_2026_11_25", "SB1_self_built_dr4_curve", "ou24_table1.json")))["rows"]
R = np.array([r["R"] for r in ou])                      # LFL1's own radii for its precision calculation
MID = len(S.sg) // 2
assert abs(S.sg[MID] - 1.0) < 1e-12
IDX = [MID] if MUT == "1" else list(range(len(S.sg)))   # MUTATE: only s = 1 is ever looked at
FS = np.geomspace(0.20, 1e-4, 40)                       # LFL1's own error ladder
ZERO = 1e-4                                             # its smallest step: "as the error goes to zero"


def run(truth, foot, frac, norm=0.0, r0=8.122):
    A = {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(truth), "sigma_stat": list(np.asarray(frac) * truth), "norm_frac": norm}}
    return lfl.one(S, H, A, foot, r0, lite=True)


def need(truth, foot):
    for f in FS:
        if run(truth, foot, f)["delta"] >= lfl.GAP:
            return f"{100 * f:.2f} %"
    return "NOT SEPARABLE"


def main():
    P(f"DR4LFC1 band scan, 2026-12-18. Scorer lfl1_score.py {PIN[:12]}; sealed CFG553 {MW.SEALED_SHA[:12]}. Synthetic curves only.")
    P("kappa = 1/2 FITTED; footings never pooled. Nothing here is a measurement; nothing here says the data favour the framework.")
    if MUT != "0":
        P(f"LFC1_BAND_MUTATE = {MUT}: the scan is restricted to s = 1")
    P(f"radii: {len(R)} from {R.min():.2f} to {R.max():.2f} kpc; baryon scale s: {len(IDX)} of {len(S.sg)} grid values, "
      f"band {S.sg[0]:.4f} to {S.sg[-1]:.4f}; gap = best predicted-halo chi2 minus form B chi2; FORM B PREFERRED at gap >= {lfl.GAP:g}")
    ok = True
    lim = {}
    for foot in MW.FOOTS:
        C = S.curve("RMv", foot, R)
        lim[foot] = {k: run(C[k], foot, ZERO)["delta"] for k in IDX}
        P(f"\n[{foot}] truth = form B on this footing at baryon scale s; uniform fractional error per point, no common term, R0 8.122")
        P("      s   error at which the gap reaches 9   gap at 1 %   at 2 %   at 3 %   as error -> 0   best halo")
        rows = IDX if MUT == "1" else list(range(0, len(S.sg), 25))
        for k in rows:
            d1, d2, d3 = (run(C[k], foot, x) for x in (0.01, 0.02, 0.03))
            assert d1["chi2_F"] < 1e-9
            P(f"  {S.sg[k]:.4f}   {need(C[k], foot):>28s}   {d1['delta']:+9.2f} {d2['delta']:+8.2f} {d3['delta']:+8.2f} {lim[foot][k]:+13.2f}   {d1['best_mass'] / 1e12:.2f}e12")
        reach = [k for k in IDX if lim[foot][k] >= lfl.GAP]
        if reach:
            top = max(reach); share = (S.sg[top] - S.sg[0]) / (S.sg[-1] - S.sg[0])
            P(f"  FORM B PREFERRED is reachable (gap >= 9 as the error goes to zero) for s from {S.sg[min(reach)]:.4f} to {S.sg[top]:.4f}: "
              f"{len(reach)} of {len(IDX)} grid values, the lower {100 * share:.0f} % of the band")
        else:
            P("  FORM B PREFERRED is not reachable at any s scanned")
    # check 1: the original numbers at s = 1
    a, b = lim["canonical"][MID], lim["alt"][MID]
    c1 = a < lfl.GAP and b < lfl.GAP; ok &= c1
    P(f"\nCHECK 1 (the original calculation, s = 1): gap as the error goes to zero {a:.2f} canonical, {b:.2f} alt "
      f"(RESULT.md of LFL1: 6.6 and 2.6); both below 9 -> {'PASS' if c1 else 'FAIL'}")
    # check 2: somewhere in the band the gap reaches 9, on each footing
    best = {f: max(lim[f].values()) for f in MW.FOOTS}
    c2 = all(v >= lfl.GAP for v in best.values()); ok &= c2
    P(f"CHECK 2 (the correction): largest gap over the s scanned, as the error goes to zero: {best['canonical']:.2f} canonical, "
      f"{best['alt']:.2f} alt; both at least 9 -> {'PASS' if c2 else 'FAIL'}")
    # check 3: the lowest s scanned, 2 % per point and 0.5 % common, every registered solar radius
    c3 = True
    for foot in MW.FOOTS:
        truth = S.curve("RMv", foot, R)[IDX[0]]
        ds = [run(truth, foot, 0.02, norm=0.005, r0=r0) for r0 in MW.R0_SET]
        labs = {d["label"] for d in ds}; c3 &= labs == {"FORM B PREFERRED"}
        P(f"  [{foot}] s = {S.sg[IDX[0]]:.4f}, 2 % per point + 0.5 % common: gap " + ", ".join(f"{d['delta']:+.2f}" for d in ds)
          + f" at R0 {', '.join(str(r) for r in MW.R0_SET)}; largest radius {max(R * 8.122 / min(MW.R0_SET)):.2f} kpc -> " + " / ".join(sorted(labs)))
    ok &= c3
    P(f"CHECK 3 (lowest s scanned, 2 % + 0.5 %, the label at all four solar radii is FORM B PREFERRED on both footings) -> {'PASS' if c3 else 'FAIL'}")
    # check 4: the errors MWB1 gives an Ou-type analysis leave every s LEVEL
    c4 = True; worst = {}
    for foot in MW.FOOTS:
        C = S.curve("RMv", foot, R); big = -1e9
        for k in (IDX if MUT == "1" else range(0, len(S.sg), 5)):
            d = run(C[k], foot, np.where(R <= 22.0, 0.03, 0.15), norm=0.03)
            c4 &= d["label"] == "LEVEL"; big = max(big, d["delta"])
        worst[foot] = big
    ok &= c4
    P(f"CHECK 4 (3 % per point, 15 % beyond 22 kpc, 3 % common, as MWB1 encodes an Ou-type analysis): largest gap over the band "
      f"{worst['canonical']:+.2f} canonical, {worst['alt']:+.2f} alt; every s scanned reads LEVEL -> {'PASS' if c4 else 'FAIL'}")
    P("\nCHECKS " + ("ALL PASS" if ok else "FAILED") + (" (a MUTATE run: FAILED means DETECTED)" if MUT != "0" else ""))
    open(os.path.join(HERE, "lfc1_band_scan" + ("_MUTATE" if MUT != "0" else "") + ".out"), "w").write("\n".join(LOG) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
