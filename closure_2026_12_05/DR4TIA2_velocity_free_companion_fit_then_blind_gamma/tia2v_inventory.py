#!/usr/bin/env python3
"""DR4TIA2 inventory (velocity-free): the real candidates rebuilt from per-star columns, the check against the registered
flow through cut 6, and the real values of every stage-1 observable on the full set and on each half (nothing fitted).
  cd <repo> && caffeinate -i nice -n 17 python3 -I -B <lane folder>/tia2v_inventory.py
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import numpy as np
import tia2v_lib as L


def main():
    t0 = time.time()
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA2 inventory (velocity-free). " + L.HDR)
    st = L.build_real(cache=False)
    reg = [["|b|>15", 268288], ["G<17 both", 124347], ["d<250", 104007], ["plx S/N>=40 both", 94624], ["plx consistency", 82920],
           ["2<s<30 kAU", 13141]]
    ok = all(int(a) == r[1] for a, r in zip(st["flow"], reg))
    P("rebuilt flow (cuts 1-6) vs the registered build: " + ", ".join(f"{nm} {int(a):,} ({r[1]:,})" for nm, a, r in
                                                                     zip(st["flow_names"], st["flow"], reg)) + f": {'REPRODUCED' if ok else 'DIFFERS'}")
    n = int(st["n_mass"])
    P(f"candidates after the mass range: {n:,} pairs ({2 * n:,} stars); fit half {int((st['half'] == 0).sum()):,}, held-out half "
      f"{int((st['half'] == 1).sum()):,} (sha256 of the smaller source id, last hex digit parity)")
    X = L.stars(st)
    fin = np.isfinite(X["ruwe"])
    f1, f2 = fin[:n], fin[n:]
    both = f1 & f2
    r1, r2 = np.where(f1, X["ruwe"][:n], 9), np.where(f2, X["ruwe"][n:], 9)
    pr = both & (r1 < 1.4) & (r2 < 1.4)
    pi = pr & (X["ipd"][:n] <= 2) & (X["ipd"][n:] <= 2)
    P(f"pair flow on the {n:,}: a star lacking RUWE {int((~both).sum()):,}; RUWE < 1.4 both (finite) {int(pr.sum()):,}; "
      f"ipd <= 2 both {int(pi.sum()):,} (registered order: RUWE 9,963 of 13,141, ipd 9,822, mass 9,816)")
    P(f"angle to the partner: min {X['theta'].min():.2f} arcsec, stars with a partner < 10 arcsec: {int((X['theta'] < 10).sum())} "
      f"(< 4 arcsec: {int((X['theta'] < 4).sum())}); DR4RW1's core and blend are NOT REPRODUCED below 3 arcsec: no candidate there")
    P(f"NSS id coverage (G5 queried ids): {X['cov'].mean():.4f} of stars; astrometric-listed {int(X['astro'].sum())}, "
      f"spectroscopic-only listed {int((X['spec'] & ~X['astro']).sum())}, any table {int(X['any'].sum())}, resolved-pair tables "
      f"{int(X['resolved_tab'].sum())}")
    la = X["astro"] & X["cov"]
    P(f"missing RUWE among astrometric-listed components {np.mean(~fin[la]):.3f} (n {int(la.sum())}); among unlisted covered "
      f"{np.mean(~fin[X['cov'] & ~X['astro']]):.4f} (DR4RW1: 0.68 vs 0.069 inside 250 pc)")
    ms = np.isfinite(X["S"])
    P(f"DR4PMA1 S present for {int(ms.sum()):,} of {2 * n:,} stars; S > 3: {int((X['S'][ms] > 3).sum())} ({np.mean(X['S'][ms] > 3):.4f}); "
      f"noise-only expectation exp(-4.5) = {np.exp(-4.5):.4f} ({np.exp(-4.5) * ms.sum():.0f} stars); S > 5: "
      f"{int((X['S'][ms] > 5).sum())} (noise {np.exp(-12.5) * ms.sum():.2f})")
    res = {"flow_rebuilt": [[str(a), int(b)] for a, b in zip(st["flow_names"], st["flow"])], "reproduced": ok, "n_pairs": n,
           "halves": {}}
    R_all = None
    for h, lab in ((None, "full"), (0, "fit half"), (1, "held-out half")):
        (v, c, fl, fc), Xh, R = L.real_observables(st, h)
        if h is None:
            R_all = R
        P(f"\n[{lab}] {Xh['n']:,} pairs")
        for nm, vv, cc in zip(L.OBS_NAMES, v, c):
            P(f"  {nm:12s} {vv:.4f}  (n {cc:,}; binomial sd {np.sqrt(max(vv, 1 / cc) * (1 - vv) / cc):.4f})")
        for nm, vv, cc in zip(L.FLOW_NAMES, fl, fc):
            P(f"  {nm:22s} {vv:.4f}  (n {cc:,})")
        res["halves"][lab] = dict(obs=dict(zip(L.OBS_NAMES, v.tolist())), n=dict(zip(L.OBS_NAMES, c.tolist())),
                                  flow=dict(zip(L.FLOW_NAMES, fl.tolist())), flow_n=dict(zip(L.FLOW_NAMES, fc.tolist())))
    cen, wid = R_all
    P("\nridge (full set; information): BP-RP bin centre, ridge M_G, faint-side width")
    for i in range(0, len(cen), 3):
        P(f"  {L.RIDGE_C[i] + 0.05:.2f}  {cen[i]:.3f}  {wid[i]:.3f}")
    reg8 = json.load(open(os.path.join(L.ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G8_primary_build.json")))["cut_flow"]
    P("\nregistered build's later stages (counts read only): " + ", ".join(f"{a} {b:,}" for a, b in reg8[6:12]))
    P("  the RV screen compares the two stars' radial velocities (a pair velocity): NOT an observable of this lane; its count is "
      "information only. The triple search compares a third star's motion with the primary's: its count (19) is information only.")
    res["registered_later_stages"] = reg8[6:12]
    P(f"\ndone ({time.time() - t0:.0f} s, max RSS {L.maxrss_gb():.2f} GB). " + L.HDR)
    L.jdump(res, os.path.join(L.HERE, "tia2v_inventory.json"))
    open(os.path.join(L.HERE, "tia2v_inventory.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
