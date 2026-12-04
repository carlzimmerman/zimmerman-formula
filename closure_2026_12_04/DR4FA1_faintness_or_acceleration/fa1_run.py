#!/usr/bin/env python3
"""DR4FA1 data run (criteria e08b30c962): every row of section 2 on the data, gate G0, the U - V comparison.

Run once, after fa1_power.py's output is committed.  Words are formed by fa1_words.py (after fa1_check.py).
POST HOC, information only.  Matching on g_N does not depend on the footing; no a0 enters this script.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B fa1_run.py
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa1_common as C  # noqa: E402
sys.path.pop(0)

lines = []
RS1_ROW = {"U": (0.05435, 0.01722), "V": (0.08364, 0.01343)}     # DR4RS1 rs1_results.json, G_faint half row


def P_(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    OUT = {"criteria_commit": "e08b30c962"}
    P_("DR4FA1 data run. " + C.HDR)
    P_("  matching on g_N does not depend on the footing; no a0 enters any data row.")
    pools = {t: C.load_pool(t, with_data_vt=True) for t in C.TAGS}
    specs = {t: C.build_specs(pools[t]) for t in C.TAGS}

    P_("")
    P_("G0: F_s against DR4RS1's G_faint row (value within 0.001, sigma within 10 %)")
    g0 = {}
    rows = {}
    for t in C.TAGS:
        rows[t] = {r: specs[t][r].data() for r in C.ROWS}
        f = rows[t]["F_s"]; rv, rsg = RS1_ROW[t]
        ok = abs(f["val"] - rv) <= 0.001 and abs(f["sig"] / rsg - 1) <= 0.10
        g0[t] = dict(val=f["val"], sig=f["sig"], rs1=rv, rs1_sig=rsg, ok=bool(ok))
        P_(f"  {t}: F_s {f['val']:+.5f} +- {f['sig']:.5f} (DR4RS1 {rv:+.5f} +- {rsg:.5f}) -> {'PASS' if ok else 'FAIL'}")
    OUT["G0"] = g0

    P_("")
    P_("1. Rows (matched differences of halves; 14 matching cells; z = value / sigma)")
    R = {}
    for t in C.TAGS:
        R[t] = {}
        for r in C.ROWS:
            x = rows[t][r]
            R[t][r] = dict(val=x["val"], sig=x["sig"], z=x["z"], ncell=x["ncell"], D=x["D"], S=x["S"], n=x["n"])
            P_(f"  {t} {r:5s} {x['val']:+.4f} +- {x['sig']:.4f} (z {x['z']:+.2f}, {x['ncell']} cells)  {C.ROW_TEXT[r]}")
        for r in ("C1", "G_m"):
            x = rows[t][r]
            P_(f"    {r} per cell half1 - half0: " + " ".join(f"{a - b:+.3f}" for a, b in zip(x["D"][:, 1], x["D"][:, 0])))
    OUT["rows"] = R

    # descriptive: how far apart the halves are in g_N and m
    P_("")
    P_("   Descriptive: median log10 g_N and m of the halves (C1: faint / bright at matched g_N; F_s: at matched s)")
    desc = {}
    for t in C.TAGS:
        Pl = pools[t]; desc[t] = {}
        for r in ("F_s", "C1", "G_m"):
            g = specs[t][r].grp
            desc[t][r] = dict(lg_hi=float(np.median(np.log10(Pl.gN[g == 1]))), lg_lo=float(np.median(np.log10(Pl.gN[g == 0]))),
                              m_hi=float(np.median(Pl.m[g == 1])), m_lo=float(np.median(Pl.m[g == 0])),
                              M_hi=float(np.median(Pl.M[g == 1])), M_lo=float(np.median(Pl.M[g == 0])),
                              s_hi=float(np.median(Pl.s[g == 1])), s_lo=float(np.median(Pl.s[g == 0])))
            d = desc[t][r]
            P_(f"  {t} {r:4s}: half1 / half0 median log g_N {d['lg_hi']:+.3f} / {d['lg_lo']:+.3f}, m {d['m_hi']:.2f} / {d['m_lo']:.2f}, "
               f"M {d['M_hi']:.3f} / {d['M_lo']:.3f}, s {d['s_hi']:.2f} / {d['s_lo']:.2f} kAU")
    OUT["descriptive"] = desc

    P_("")
    P_("2. U vs V: D_UV = Delta_V - Delta_U at matched g_N x M_abs (6 x 5 cells, >= 20 pairs each sample); information variants")
    eg, ea = C.uv_edges(pools["U"], pools["V"])
    UV = {}
    for which, mn in (("2d", C.MINN_UV), ("g", C.MINN_UV), ("a", C.MINN_UV), ("all", C.MINN_UV)):
        sU, sV = C.uv_spec(pools["U"], eg, ea, which), C.uv_spec(pools["V"], eg, ea, which)
        x = C.uv_diff(sU, sV, pools["U"].vt, sU.cell_d, pools["V"].vt, sV.cell_d, bkey=("uvdata", which), minn=mn)
        UV[which] = dict(val=x["val"], sig=x["sig"], z=x["z"], ncell=x["ncell"], DU=x["DU"], DV=x["DV"], SU=x["SU"], SV=x["SV"],
                         nU=x["nU"], nV=x["nV"])
        P_(f"  {which:3s}: D_UV {x['val']:+.4f} +- {x['sig']:.4f} (z {x['z']:+.2f}, {x['ncell']} cells)")
    x = UV["2d"]
    P_("    2-D cells (g_N bin, M_abs bin): Delta_U / Delta_V / n_U / n_V")
    for c in range(30):
        P_(f"     ({c // 5},{c % 5}) {x['DU'][c]:+.3f} +- {x['SU'][c]:.3f} / {x['DV'][c]:+.3f} +- {x['SV'][c]:.3f} / {x['nU'][c]} / {x['nV'][c]}")
    OUT["UV"] = UV
    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(C.HERE, "fa1_results.json"), "w"), indent=1, default=C.jdump)
    P_(f"wall {OUT['wall_s']:.0f} s. Words: fa1_words.py. " + C.HDR)
    open(os.path.join(C.HERE, "fa1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
