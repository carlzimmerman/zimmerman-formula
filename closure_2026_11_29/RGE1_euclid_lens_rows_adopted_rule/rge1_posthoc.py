#!/usr/bin/env python3
"""RGE1 POST HOC (written after rge1_run.out was printed; sets no label of the frozen reading): G7, LNJ1's class
"above the band", after the frozen bound's own column check failed. The column logM_law_* of EUC20's LNJ1 rerun is the
law on the stars at 1 x M_star, not the band at 1.78 x M_star, so the frozen bound read the wrong column. Here the band
is rebuilt: law S on the stars at 1.78 x M_star (LNJ1's common-scale mass, its z_l, its a0 1.1312e-10 on alt) through
EUC1's engine; a check that it returns the file's above_band flags comes first; then the adopted layout's change is
added for the slow lenses and the fractions above the band below and above v* are recomputed.
  nice -n 19 python3 -I -B rge1_posthoc.py -> rge1_posthoc.json / .out
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, csv, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rge1_layout as RL
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
E = RL.import_euc1(); RL.install(E); RL.CFG["tables"] = RL.tables(cache=os.path.join(HERE, "rge1_tables.npz")); RL.CFG["fast_ids"] = RL.membership()
rows = list(csv.DictReader(open(RL.MEMB_CSV, newline="")))
DATA = os.path.join(RL.REPO, "_external_data", "euclid_dr1_eclipse"); cat, _ = E.load(DATA); E.OUT.clear(); by = {r["id"]: r for r in cat}
smp = [dict(by[r["unique_identifier"]]) for r in rows]
z = np.array([float(r["z_l"]) for r in rows]); lmc = np.array([float(r["log_Mstar_common"]) for r in rows]); obs = np.array([float(r["logM_obs_inf"]) for r in rows])
A0L = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RES = dict(lane="RGE1", part="POST HOC G7", note="sets no label")
P("RGE1 POST HOC G7: LNJ1's band rebuilt (law S at 1.78 x M_star, EUC1's engine), then the adopted layout's change for slow lenses.")
for nm, sk, ak in (("canonical", "s_model_can", "above_band_can"), ("alt", "s_model_alt", "above_band_alt")):
    s = np.array([float(r[sk]) for r in rows]); ab = np.array([int(r[ak]) for r in rows], bool)
    eng, zz, RE, Re, n, lm = E.build(smp, z=z, lm=lmc); E.FOOT_SAVE = dict(E.FOOT)
    E.FOOT[nm] = A0L[nm]                                     # LNJ1's own a0; the wrapped engine maps it to the footing
    RL.CFG.update(mode="law"); band = np.log10(eng.M2D(1.78, A0L[nm], "S") / E.MSUN)
    chk = float(np.mean((obs > band) == ab))
    out = dict(check_fraction_reproduced=chk)
    for md, sh, fast in (("adopted", 0.0, False), ("Mm", -0.3, False), ("Mp", 0.3, False)):
        RL.CFG.update(mode="adopted", shift=sh, fast=fast); bandn = np.log10(eng.M2D(1.78, A0L[nm], "S") / E.MSUN)
        slow = s < 1.0; abn = np.where(slow, obs > bandn, ab); lo, hi = slow, ~slow
        fb = lambda a, m: float(a[m].mean()) if m.any() else float("nan")
        out[md] = dict(flips=int((abn != ab).sum()), f_below=(fb(ab, lo), fb(abn, lo)), f_above=(fb(ab, hi), fb(abn, hi)),
                       d_band_median=float(np.median((bandn - band)[slow])), d_band_max=float(np.max((bandn - band)[slow])))
        P(f"  [{nm}] {md}: band check {chk:.4f} of {len(rows)} flags reproduced; slow lenses' band moves median {out[md]['d_band_median']:+.4f}, largest {out[md]['d_band_max']:+.4f} dex; "
          f"lenses that change class {out[md]['flips']}; fraction above the band below v* {out[md]['f_below'][0]:.4f} -> {out[md]['f_below'][1]:.4f}, above v* {out[md]['f_above'][0]:.4f} (unchanged; fast lenses not re-read)")
    E.FOOT.update(E.FOOT_SAVE); RL.CFG.update(mode="law", shift=0.0, fast=True); RES[nm] = out
P("POST HOC: sets no label. kappa = 1/2 and 5.41 FITTED.")
json.dump(RES, open(os.path.join(HERE, "rge1_posthoc.json"), "w"), indent=1)
open(os.path.join(HERE, "rge1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
