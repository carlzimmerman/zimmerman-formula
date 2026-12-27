"""DFB1: do measured discs reach past the edge R_3 of form B's rule 6? Inside it form B gives a lone disc the law's own pull, so the discs that test the law test form B too.
nice python3 -W ignore -B dfb1.py edge canonical|alt <log mass> ...     R_3 of a lone galaxy today, one line of JSON per mass (slow, about 10 to 30 s each)
nice python3 -W ignore -B dfb1.py discs                                  sets the last ring of SMD3's 506 discs against the lines kept in dfb1_edge.jsonl
nice python3 -W ignore -B dfb1.py diffuse                                the same for the radii of the gas-rich ultra-diffuse galaxies (three half-light radii; RAW10's and ZUD1's tables, from which HBM5's 143 are drawn)
Reads RGE1's layout module, SMD3's own list and the two tables, all unchanged. No speed is read. Not graded; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "..", ".."); KPC = 3.0856775814913673e19; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]; import numpy as np
if ARG[0] == "edge":
    sys.path.insert(0, os.path.join(R, "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule")); import rge1_layout as L
    for m in ARG[2:]: Y = L.layout(ARG[1], float(m), 0.01); print(json.dumps(dict(footing=ARG[1], log_M_b=float(m), R_3_kpc=round(float(Y["xset"]) * float(Y["rM"]) / KPC, 2))), flush=True)
elif ARG[0] == "discs":
    sys.path.insert(0, os.path.join(R, "closure_2026_12_26", "SMD3_the_pilot_discs_left")); import smd3 as T
    E = T.sample("A", T.new(False), T.first(False)); m, r = E["log_m"], E["r_last"]; G = [json.loads(x) for x in open(os.path.join(H, "dfb1_edge.jsonl"))]; ok = True
    print("%d discs; log mass %.2f to %.2f; last ring %.1f to %.1f kpc" % (len(m), m.min(), m.max(), r.min(), r.max()))
    for f in ("canonical", "alt"):
        g = np.array(sorted((x["log_M_b"], np.log10(x["R_3_kpc"])) for x in G if x["footing"] == f)); s = np.diff(g[:, 1]) / np.diff(g[:, 0]); lo = g[0, 1] + s[0] * (m - g[0, 0]); q = r / 10 ** np.where(m < g[0, 0], lo, np.interp(m, g[:, 0], g[:, 1]))
        print("%s: R_3 grows as mass to the power %.3f to %.3f; last ring over R_3: largest %.2f, median %.2f; discs past the edge: %d of %d" % (f, s.min(), s.max(), q.max(), np.median(q), (q > 1).sum(), len(q))); ok &= bool((q < 1).all() and m.max() <= g[-1, 0])
    # sabotage: an edge half as far out must catch some discs
    b = int((2 * q > 1).sum()); print("with the edge put half as far out: %d discs past it (must be above 0)" % b); print("CHECKS PASS" if ok and b > 0 else "CHECKS FAIL"); sys.exit(0 if ok and b > 0 else 1)
elif ARG[0] == "diffuse":
    import csv; G = [json.loads(x) for x in open(os.path.join(H, "dfb1_edge.jsonl"))]; rd = lambda *p: list(csv.DictReader(open(os.path.join(R, *p)))); ok = True; bite = 0
    A = [(np.log10(float(x["Mb"])), float(x["R_kpc"])) for x in rd("closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv")]; B = [(float(x["log_Mb"]), float(x["R_out_kpc"])) for x in rd("closure_2026_12_18", "ZUD1_zhou_udg_independent_sample", "zud1_table.csv")]
    for name, S in (("RAW10", A), ("ZUD1", B)):
        m, r = np.array(S).T
        for f in ("canonical", "alt"):
            g = np.array(sorted((x["log_M_b"], np.log10(x["R_3_kpc"])) for x in G if x["footing"] == f)); q = r / 10 ** np.interp(m, g[:, 0], g[:, 1]); ok &= bool((q < 1).all() and m.min() >= g[0, 0] and m.max() <= g[-1, 0]); bite += int((2 * q > 1).sum())
            print("%s, %s: %d galaxies, log mass %.2f to %.2f, radius %.1f to %.1f kpc; radius over R_3: largest %.2f, median %.2f; past the edge: %d" % (name, f, len(m), m.min(), m.max(), r.min(), r.max(), q.max(), np.median(q), (q > 1).sum()))
    print("with the edge put half as far out: %d past it (must be above 0)" % bite); print("CHECKS PASS" if ok and bite > 0 else "CHECKS FAIL"); sys.exit(0 if ok and bite > 0 else 1)
