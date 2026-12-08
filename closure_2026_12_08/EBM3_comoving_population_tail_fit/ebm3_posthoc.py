#!/usr/bin/env python3
"""EBM3 post hoc (written after the graded numbers were seen; information only; no word).
The case EBM3's family could not reach: a cold co-moving population confined to the 14-30 kAU bin. Scan its
velocity dispersion and its share of that bin; print the shift of his C in that bin and the bin's tail fraction;
take the grid point nearest his two numbers (C 1.0882 +- 0.0351, tail 27 of 719) and run our frozen estimator on it.
python3 -I -B ebm3_posthoc.py > ebm3_posthoc.out"""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, math
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("ebm3", HERE / "ebm3.py"); X = importlib.util.module_from_spec(sp); sp.loader.exec_module(X)
M, E = X.load(); P = E.pipe()
z = json.load(open(X.EBM2 / "ebm2_mocks.json"))["cells"]; zf = json.load(open(X.EBM2 / "ebm2.json"))["fits"]
ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
bases = {s: E.make_mock(P, s, "N", 0.0) for s in X.SEEDS}
SIGS, SHARES = [0.15, 0.20, 0.26, 0.32, 0.40], [0.08, 0.12, 0.16, 0.20, 0.25]
def par_of(sig, share):
    return {"sigma_v": sig, "K": share * 1000.0, "f0": 0.0, "N_his": [1000.0] * 10, "w": [0.0] * 9 + [1.0], "p_kept": [1.0] * 10}
def cells(sig, share):
    out = []
    for s in X.SEEDS:
        u = X.add_pop(E, bases[s], par_of(sig, share), None, s); c = M.stat_cell(E, u, ref)
        add = u["vt"][len(bases[s]["vt"]):]
        out.append((c["C"][9] - z[M.name("N", "S1", 0.0, s)]["C"][9], c["f_tail"][9], c["C_wide"] - z[M.name("N", "S1", 0.0, s)]["C_wide"],
                    [float(np.mean((add >= a) & (add < b))) for a, b in X.BANDS], u))
    return out
best = None
print("sigma_v  share  C_4(=1+shift)  tail_14-30  d C_wide  tail bands of the members (1.5-2, 2-2.5, 2.5-3)  distance")
for sig in SIGS:
    for sh in SHARES:
        c = cells(sig, sh); c4 = 1 + np.mean([x[0] for x in c]); tl = np.mean([x[1] for x in c]); dw = np.mean([x[2] for x in c])
        bands = np.mean([x[3] for x in c], axis=0); d = ((c4 - 1.0882) / 0.0351) ** 2 + ((tl - 27 / 719) / (math.sqrt(27) / 719)) ** 2
        print(f"{sig:.2f}  {sh:.2f}  {c4:.4f}  {tl:.4f}  {dw:+.4f}  {[round(float(b), 3) for b in bands]}  {d:.2f}")
        if best is None or d < best[0]: best = (d, sig, sh, c)
d, sig, sh, c = best
print(f"nearest his two numbers: sigma_v {sig} km/s, share {sh} (distance {d:.2f}); v_c at 20 kAU for 1.5 Msun is 0.26 km/s")
for s, x in zip(X.SEEDS, c):
    nm = f"PH_cold_s{s}"; E.write_row(nm, x[4], vt_cut=3.0); _, rc, dt = E.fit_one(nm); print(nm, rc, f"{dt:.0f} s", flush=True)
for f in ("canonical", "alt"):
    g0 = [zf[M.name("N", "S1", 0.0, s)][f]["g"] for s in X.SEEDS]; r = [E.read_fit(f"PH_cold_s{s}")[f] for s in X.SEEDS]
    Do, sDo, dl = M.paired(g0, [q["g"] for q in r], 0.0025)
    print(f"ours, {f}: T_o {1 + Do:.4f} +- {sDo:.4f} (pairs {dl}, abs {np.mean([q['g'] for q in r]):.4f}, kappa {np.mean([q['kappa'] for q in r]):.4f},"
          f" sigma_fit {np.mean([q['s'] for q in r]):.4f}); real pairs {X.R_O[f][0]} +- {X.R_O[f][1]}")
pm = np.mean([[M.stat_cell(E, x[4], ref)["C"][b] - z[M.name("N", "S1", 0.0, s)]["C"][b] for b in (6, 7, 8, 9)] for s, x in zip(X.SEEDS, c)], axis=0)
print("his four widest bins at that point (1 + shift):", [round(float(1 + v), 4) for v in pm], "real 1.0019, 1.0044, 1.0093, 1.0882")
print("his pooled statistic (canonical slope): T_h %.4f" % (1 + np.mean([x[2] for x in c]) / 0.5969), "real 1.0188 +- 0.0334")
