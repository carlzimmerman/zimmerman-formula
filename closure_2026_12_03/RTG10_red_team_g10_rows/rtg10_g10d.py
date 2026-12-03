#!/usr/bin/env python3
"""RTG10 row G10d: the a0 law on the 7 Humphrey+2006 X-ray ellipticals at 2, 4, 8 Re (QX18), red team of the IMF.
Criteria: FROZEN_CRITERIA.md (this folder). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

  OMP_NUM_THREADS=1 nice -n 17 python3 -B closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.py

Decisions fixed BEFORE the first run:
- Carrier: the stellar mass-to-light ratio M*/L_K (IMF). Source: Humphrey et al. 2006, ApJ 646, 899, table "Stellar
  mass-to-light ratios", transcribed in real_research/data/humphrey2006_ellipticals.tsv (ups_krou, ups_salp). The
  stated systematic range is Kroupa -> Salpeter: QX18's FROZEN_CRITERIA.md names Salpeter "the IMF systematic".
- Carried across that range: Upsilon = ups_krou + t (ups_salp - ups_krou), t in [0, 1] step 0.05, every galaxy at
  once, through QX18's own offsets() (QX18's source executed up to its grading block; nothing of QX18 is written).
- Statistic and line: QX18's D = mean of the seven d_i, line |D| <= 0.15. NOT DECIDED (RED TEAM) if |D| <= 0.15 at
  some t in [0, 1]; FAILS otherwise. Never PASSES.
- Twin: t = 0 must reproduce QX18's D (+0.210 / +0.189 to 5e-4 of its printed value, and qx18.json to 1e-12);
  t in [0, 10] (planted 10x range) must cross if the full range moves D by more than a tenth of its distance to the line.
- SI check: an independent NFW + Hernquist + law evaluation in kg, m, s written here.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.dont_write_bytecode = True
QX18 = os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")
src = open(QX18).read(); cut = src.index("RES = dict(")
NS = {"__file__": QX18, "__name__": "qx18_exec"}
sys.argv = [QX18]
exec(compile(src[:cut], QX18, "exec"), NS)
GAL, offsets, A0, LINE = NS["GAL"], NS["offsets"], NS["A0"], NS["LINE"]
QJ = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.json")))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def D_at(a0, t):
    for g in GAL: g["ut"] = g["uk"] + t * (g["us"] - g["uk"])
    per, _ = offsets(a0, "ut"); return float(np.mean(per))


def si_D(a0):
    """Second route in SI: own parser, NFW (M_vir includes stars) + Hernquist stars, law g = gN/2 + sqrt(gN^2/4 + a0 gN)."""
    Gsi, Msun, kpc = 6.67430e-11, 1.98847e30, 3.085677581e19
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPO, "real_research", "data", "humphrey2006_ellipticals.tsv"))
            if not l.startswith("#")]
    h = rows[0]; ds = []
    for r in rows[1:]:
        d = dict(zip(h, r)); LK = float(d["LK_1e11"]) * 1e11 * Msun
        Re = float(d["Re_kpc"]) * kpc; a = Re / 1.8153; Mv = float(d["Mvir_1e12"]) * 1e12 * Msun; Rv = float(d["Rvir_kpc"]) * kpc
        c = float(d["c"]); rs = Rv / c; Mst_fit = float(d["ups_fit"]) * LK; Mh = Mv - Mst_fit
        m = lambda x: math.log(1 + x) - x / (1 + x)
        di = []
        for k in (2.0, 4.0, 8.0):
            r_ = k * Re; hern = r_ ** 2 / (r_ + a) ** 2
            Mobs = Mh * m(r_ / rs) / m(c) + Mst_fit * hern
            Mb = float(d["ups_krou"]) * LK * hern; gN = Gsi * Mb / r_ ** 2
            g = 0.5 * gN + math.sqrt(0.25 * gN * gN + a0 * gN)
            di.append(math.log10(Mobs / (g * r_ ** 2 / Gsi)))
        ds.append(sum(di) / 3)
    return sum(ds) / len(ds)


RES = dict(lane="RTG10", row="G10d", line=LINE, footings={})
P("RTG10 G10d: QX18's D across the stated IMF range (Kroupa -> Salpeter), every galaxy at once. "
  "kappa = 1/2 and 5.41 FITTED; footings never pooled.")
ts = [round(x, 2) for x in np.arange(0.0, 1.0001, 0.05)]
for f, a0 in A0.items():
    scan = [(t, D_at(a0, t)) for t in ts]
    D0 = scan[0][1]; Dk_json = QJ["foot"][f]["D_kroupa"]; Ds_json = QJ["foot"][f]["D_salpeter"]
    tw0 = abs(D0 - Dk_json) <= 1e-12 and abs(D0 - {"canonical": 0.210, "alt": 0.189}[f]) <= 5e-4
    cross = any(abs(d) <= LINE for _, d in scan)
    tstar = next((t for t, d in scan if abs(d) <= LINE), None)
    # finer crossing point (reported)
    lo, hi = 0.0, 1.0
    if cross:
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if D_at(a0, mid) > LINE: lo = mid
            else: hi = mid
    tc = 0.5 * (lo + hi) if cross else None
    span = scan[-1][1] - D0
    tw10 = [(t, D_at(a0, t)) for t in np.arange(0.0, 10.0001, 0.5)]
    within = abs(span) * 10 >= (abs(D0) - LINE)
    tw10_cross = any(abs(d) <= LINE for _, d in tw10)
    si = si_D(a0)
    word = "NOT DECIDED (RED TEAM)" if cross else "FAILS"
    F = dict(D_kroupa=D0, D_salpeter=scan[-1][1], D_mid=dict(scan)[0.5], scan=[dict(t=t, D=d) for t, d in scan], crosses=cross,
             t_cross=tc, ups_factor_at_cross={g["name"]: (g["uk"] + tc * (g["us"] - g["uk"])) / g["uk"] for g in GAL} if tc else None,
             twin_zero=dict(D=D0, qx18_json=Dk_json, ok=tw0), qx18_json_salpeter=Ds_json,
             twin_10x=dict(D_at_10=tw10[-1][1], within_10=within, crosses=tw10_cross, ok=(tw10_cross if within else True)),
             si_check=dict(D=si, agrees=abs(si - D0) <= 2e-3), word=word)
    RES["footings"][f] = F
    P(f"\n[{f}] a0 {a0:.4e}")
    P(f"  D at Kroupa (t 0) {D0:+.4f}; mid (t 0.5) {F['D_mid']:+.4f}; Salpeter (t 1) {scan[-1][1]:+.4f} (qx18.json {Ds_json:+.4f})")
    P("  scan: " + ", ".join(f"{t:.2f}: {d:+.3f}" for t, d in scan))
    P(f"  crosses |D| <= {LINE} inside the stated range: {cross}" + (f" first at t = {tc:.3f} (M*/L x {np.median(list(F['ups_factor_at_cross'].values())):.2f} median over the 7)" if cross else ""))
    P(f"  twin zero: D {D0:+.4f} vs qx18.json {Dk_json:+.4f} -> {'REPRODUCED' if tw0 else 'NOT REPRODUCED'} (label {'FAIL' if abs(D0) > LINE else 'PASS'})")
    P(f"  twin 10x (t to 10): D {tw10[-1][1]:+.3f}; within 10 {within}; crosses {tw10_cross} -> {'OK' if F['twin_10x']['ok'] else 'TWIN FAILS'}")
    P(f"  SI second route: D {si:+.4f} vs {D0:+.4f} -> {'AGREES' if F['si_check']['agrees'] else 'DIFFERS'}")
    P(f"  WORD [{f}]: {word}")
P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "rtg10_g10d.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rtg10_g10d.out"), "w").write("\n".join(OUT) + "\n")
