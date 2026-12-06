#!/usr/bin/env python3
"""DR4PG6 THE ONE DATA RUN per CALIBRATED cell (criteria section 5), carried over from DR4PG4's pg4_data.py with this
lane's rows (planted companion densities, 16,384-sky tables) and errors x lambda.  Refuses unless pg6_stageA.json and
pg6_cal_<cell>.json (committed before this runs) say the cell passed every line, and unless work/coordinator_answered exists
(written only after the coordinating session has answered the calibration table); refuses a second run of any cell.  Two steps, because the record's loader alone takes a process to about 2.5 GB:
  --step extract  ONE loader process (DEPARTURES C1 conditions): writes the data's ln vtilde of the U+V row to work/data_x.npy
                  (the first moment a data velocity enters this lane); refuses if no cell passed.
  --step fit      per passing cell: LC with the frozen tau, K and c, the rungs L0-L2 (information), goodness of fit, second path.
POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
  caffeinate -i nice -n 17 python3 -I -B pg6_data.py --step extract|fit
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
import pg6_lib as G6  # noqa: E402
import pg6_run as RN  # noqa: E402
import pg6_second as S6  # noqa: E402
sys.path.pop(0)
R, Q = L.R, L.Q
TAGP = "  [POST HOC; information only; registered label UNDECIDED]"
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def passing():
    sa = json.load(open(os.path.join(L.HERE, "pg6_stageA.json")))
    out_ = []
    for tm in ("BLc", "BLa"):
        f = os.path.join(L.HERE, f"pg6_cal_{tm}.json")
        if os.path.exists(f) and sa.get(tm, {}).get("pass_") and json.load(open(f))["cells"][tm]["pass_"]:
            out_.append(tm)
    if out_ and not os.path.exists(os.path.join(L.WORK, "coordinator_answered")):
        raise SystemExit("the calibration table has not been answered by the coordinating session yet")
    return out_


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--step", required=True)
    a = ap.parse_args()
    cells = passing()
    if not cells:
        raise SystemExit("frozen rule: no cell passed every mock-sky line, so there is no data run")
    xf = os.path.join(L.WORK, "data_x.npy")
    if a.step == "extract":
        if os.path.exists(xf):
            raise SystemExit("the data extraction has already run")
        smp, cfg, edges = L.setup()
        x = np.concatenate([L.data_x(smp, t, cfg[t]["idx"]) for t in L.TAGS])
        np.save(xf, x)
        print(f"data ln vtilde of the U+V row written ({np.isfinite(x).sum():,d} pairs with vtilde < 6); peak resident "
              f"{L.rss_gb():.2f} GB. POST HOC.", flush=True)
        return
    lamj = json.load(open(os.path.join(L.HERE, "pg6_stageC.json")))
    cfg = L.light_cfg()
    base = Q.Row(cfg)
    x = np.load(xf)
    bins = Q.ruwe_bin(base.ruwe)
    out("DR4PG6 data run. POST HOC (the data velocities were seen by DR4PG1). " + L.HDR)
    lam_s = ", ".join(f"{c} {lamj[c]['lam']:.4f}" for c in cells)
    out(f"tau = {G6.TAU:g}, 16,384-sky tables, planted companion densities; lambda {lam_s}; CALIBRATED cells: {cells}")
    Rr = {"words": {}, "fits": {}}
    t0 = time.time()
    for tm in [c for c in ("BLc", "BLa", "TP6c", "TP6a") if c in cells]:
        mark = os.path.join(L.WORK, f"data_run_started_{tm}")
        if os.path.exists(mark):
            out(f"  {tm}: the one data run of this cell has already started; skipped")
            continue
        open(mark, "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
        foot = L.TEMPL[tm][1]
        row = G6.Row6(cfg, tm, base, 16384)
        lm = lamj[tm]["lam"]
        res = {}
        for rung in (0, 1, 2, "LC"):
            r = G6.fit(row, x, bins, rung)
            r["sA"] = r["sA"] * lm
            g = G6.gof(row, x, r)
            res[f"L{rung}"] = dict(A=r["A"], sA=r["sA"], f=r["f"], conv=r["conv"], p=g["p"], chi2=g["chi2"], outside=r["outside"],
                                   cfrac=r.get("comp_frac"), sf=r.get("sf"), hist=g["hist"])
            out(f"  {tm:5s} L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f}; f {r['f']:.3f}"
                + (f" +- {r['sf']:.3f}, companion share {r['comp_frac']:.3f}" if rung == "LC" else "")
                + f"; GOF chi2 {g['chi2']:.1f} / 54, p {g['p']:.3g}; converged {r['conv']}; outside grid {r['outside']}" + TAGP)
        tb = S6.Tabs6(row)
        s2 = S6.second_fit(row, x, bins, tb)
        s2["sA"] = s2["sA"] * lm
        res["S2"] = s2
        lc = res["LLC"]
        d12 = (lc["A"] - s2["A"]) / lc["sA"]
        out(f"  {tm:5s} second path: A {s2['A']:+.4f} +- {s2['sA']:.4f}, f {s2['f']:.3f}; (A1 - A2) / sigma_1 {d12:+.3f} (mark 0.3)" + TAGP)
        fails = []
        if abs(d12) > 0.3:
            fails.append("second path on the data")
        if lc["p"] < 0.01:
            fails.append(f"data goodness of fit p {lc['p']:.2g}")
        if lc["outside"]:
            fails.append("A-hat outside the grid")
        word = "READ (POST HOC)" if not fails else "NO WORD (" + "; ".join(fails) + ")"
        gscale = (L.TP6G[foot] - 1) if tm.startswith("TP6") else (L.FLOOR[foot] - 1)
        g_ = 1 + gscale * lc["A"]; sg = gscale * lc["sA"]
        w = dict(word=word, A=lc["A"], sA=lc["sA"], gamma=g_, s_gamma=sg, f=lc["f"], sf=lc["sf"], cfrac=lc["cfrac"], p=lc["p"])
        if not fails:
            if tm.startswith("TP6"):
                w.update(z_newton=(g_ - 1) / sg, z_tp6=(g_ - L.TP6G[foot]) / sg, z_floor=(g_ - L.FLOOR[foot]) / sg)
            else:
                w.update(z_zero=lc["A"] / lc["sA"], z_one=(lc["A"] - 1) / lc["sA"])
        Rr["words"][tm] = w; Rr["fits"][tm] = res
        out(f"  {tm:5s} WORD: {word}; A {lc['A']:+.4f} +- {lc['sA']:.4f}; gamma {g_:.4f} +- {sg:.4f}; fitted f {lc['f']:.3f}, "
            f"companion share {lc['cfrac']:.3f}; GOF p {lc['p']:.3g}"
            + (f"; z Newton {w['z_newton']:+.2f}, z TP6 {w['z_tp6']:+.2f}, z floor {w['z_floor']:+.2f}" if "z_newton" in w else "")
            + (f"; z(0) {w['z_zero']:+.2f}, z(1) {w['z_one']:+.2f}" if "z_zero" in w else "") + TAGP)
        del row, tb
    out("Two readings at equal strength for any excess: a real boost; contamination the forward model does not contain (DR4TR1 / DR4TD1: it misses real close pairs). "
        "Not a measurement of gravity.")
    out(f"wall {time.time() - t0:.0f} s; peak resident {L.rss_gb():.2f} GB. " + L.HDR)
    tag = "_".join(Rr["words"]) or "none"
    json.dump(Rr, open(os.path.join(L.HERE, f"pg6_data_{tag}.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, f"pg6_data_{tag}.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
