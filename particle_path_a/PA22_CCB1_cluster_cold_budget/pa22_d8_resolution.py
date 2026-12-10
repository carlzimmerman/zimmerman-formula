# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA22 (CCB1) D8 (POST-RESULT, information only): the primary G-OUT-M3 (and mid / inner M3 bands) on a medium basis with
doubled lambda nodes (321 against the run's 161), all 109 M3 clusters, both footings.  Executes pa22.py up to its K1 (ii)
block with outputs tagged _D8 (pa22.json is not touched).
    nice -n 15 python3 -I -B pa22_d8_resolution.py  -> pa22_D8.json / pa22_D8.out
Information only: sets no word. kappa = 1/2 and 5.41 FITTED."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "pa22.py")).read()
cut = src[:src.index("# ---- K1 (ii) planted")]
old = 'TAG = "_MUTATE" if MUT else ""'; assert cut.count(old) == 1
cut = cut.replace(old, 'TAG = "_D8"')
ns = {"__file__": os.path.join(HERE, "pa22.py"), "__name__": "pa22_d8"}
sys.argv = [ns["__file__"]]
exec(compile(cut, ns["__file__"], "exec"), ns)
np, P, save, RES = ns["np"], ns["P"], ns["save"], ns["RES"]
LAMMAX, PROF, E_of, CL, SETS, FOOT, ds_shells, Zcell = ns["LAMMAX"], ns["PROF"], ns["E_of"], ns["CL"], ns["SETS"], ns["FOOT"], ns["ds_shells"], ns["Zcell"]
CHG, BAS, LAM, shell_masses = ns["CHG"], ns["BAS"], ns["LAM"], ns["shell_masses"]
LAM2 = np.unique(np.r_[np.geomspace(1e-3, 60.0, 321), [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 1.0, 30.0]])
Ep = E_of(PROF["primary"]["m"]); ev = Ep(LAM2); dmm = np.diff(np.r_[0.0, ev]); dmm[LAM2 > LAMMAX + 1e-12] = 0.0
dm_p = shell_masses(Ep)
RES["d8"] = {}
for f, hk in FOOT.items():
    rows = CL[hk]; m3 = SETS["M3"]; S1o = BAS[hk][1]; out = {}
    D161 = {}; D321 = {}
    for n_, i in enumerate(m3):
        rw = rows[i]; a = rw["rta"] * LAM2
        D321[i] = CHG * rw["Mb"] * (dmm @ ds_shells(np.r_[0.0, a[:-1]], a, rw["d"], kind="r2")) - CHG * S1o[i]
        D161[i] = CHG * rw["Mb"] * (BAS[hk][0][i] @ dm_p) - CHG * S1o[i]
        if n_ % 20 == 0: P(f"  [{f}] {n_}/{len(m3)}")
    for nm, D in (("161", D161), ("321", D321)):
        for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5]), ("inner", [0, 1, 2])):
            r = float(sum((rows[i]["W"][jj] * D[i][jj]).sum() for i in m3) / sum((rows[i]["W"][jj] * rows[i]["S1"][jj]).sum() for i in m3))
            out[f"{nm}|{band}_rel"] = r
        out[f"{nm}|Z_out"] = Zcell(hk, "G-OUT-M3", out[f"{nm}|outer_rel"], 1.0)
    RES["d8"][f] = out
    P(f"  [{f}] G-OUT-M3 Z_out: 161 nodes {out['161|Z_out']:+.4f}, 321 nodes {out['321|Z_out']:+.4f}; "
      f"mid rel {out['161|mid_rel']:+.4f} / {out['321|mid_rel']:+.4f}; inner rel {out['161|inner_rel']:+.4f} / {out['321|inner_rel']:+.4f}")
    save()
P("D8 done. Information only; sets no word.")
save()
