#!/usr/bin/env python3
"""DR4PG2 THE ONE DATA RUN (criteria section 9).  Refuses to run unless pg2_cal.json says every mock-sky line passed, and
refuses a second run (marker work/data_run_started).  POST HOC: the data velocities were seen by DR4PG1.
  caffeinate -i nice -n 17 python3 -I -B pg2_data.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg2_lib as Q  # noqa: E402
import pg2_second as S2  # noqa: E402
sys.path.pop(0)
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def main():
    cal = json.load(open(os.path.join(Q.HERE, "pg2_cal.json")))
    if not cal.get("all_pass"):
        raise SystemExit("frozen rule: a mock-sky line failed, so there is no data run: " + ", ".join(cal.get("fails", [])))
    mark = os.path.join(Q.WORK, "data_run_started")
    if os.path.exists(mark):
        raise SystemExit("the one data run has already started")
    open(mark, "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    t0 = time.time()
    out("DR4PG2 data run. POST HOC (the data velocities were seen by DR4PG1). " + Q.HDR)
    smp, cfg, edges = Q.setup()
    row = Q.Row(cfg)
    tb = S2.Tabs(row, Q.X0, Q.DX, Q.NG, Q.NB, Q.EPS, Q.HK)
    x = np.concatenate([Q.data_x(smp, t, cfg[t]["idx"]) for t in Q.TAGS])
    bins = Q.ruwe_bin(row.ruwe)
    R = {"fits": {}, "words": {}}
    for tm in Q.TM:
        foot = Q.TEMPL[tm][1]
        res = {}
        for rung in (0, 1, 2, "LC"):
            r = Q.fit(row, x, bins, tm, rung)
            g = Q.gof(row, x, r)
            res[f"L{rung}"] = dict(A=r["A"], sA=r["sA"], f=r["f"], conv=r["conv"], p=g["p"], chi2=g["chi2"],
                                   cfrac=r.get("comp_frac"), sf=r.get("sf"))
            out(f"  {tm:5s} L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f}; f {r['f']:.3f}"
                + (f" +- {r['sf']:.3f}, companion share {r['comp_frac']:.3f}" if rung == "LC" else "")
                + f"; GOF chi2 {g['chi2']:.1f} / 54, p {g['p']:.3g}; converged {r['conv']}  [POST HOC]")
            if rung == "LC":
                lc_pi = r["pi"]
        s2 = S2.second_fit(row, x, bins, tm, tb)
        res["S2"] = s2
        lc = res["LLC"]
        d12 = (lc["A"] - s2["A"]) / lc["sA"]
        out(f"  {tm:5s} second path: A {s2['A']:+.4f} +- {s2['sA']:.4f}, f {s2['f']:.3f}; (A1 - A2) / sigma_1 {d12:+.3f} "
            f"(mark 0.3)  [POST HOC]")
        okK = all(cal["K"][tm][k] for k in ("K1", "K2", "K3", "K4", "K5", "K6"))
        okT = all(cal["twins"][tm][k] for k in ("a", "b", "c", "d")) and cal["S2"][tm]["pass_"]
        ok2 = abs(d12) <= 0.3
        okg = lc["p"] >= 0.01
        fails = [] if okK and okT else ["calibration"]
        if not ok2:
            fails.append("second path on the data")
        if not okg:
            fails.append(f"data goodness of fit p {lc['p']:.2g}")
        word = "MEASURED" if not fails else "NO WORD (" + "; ".join(fails) + ")"
        w = dict(word=word, A=lc["A"], sA=lc["sA"])
        gscale = (Q.TP6G[foot] - 1) if tm.startswith("TP6") else (Q.FLOOR[foot] - 1)
        g_ = 1 + gscale * lc["A"]; sg = gscale * lc["sA"]
        w.update(gamma=g_, s_gamma=sg)
        if word == "MEASURED":
            if tm.startswith("TP6"):
                w.update(z_newton=(g_ - 1) / sg, z_tp6=(g_ - Q.TP6G[foot]) / sg, z_floor=(g_ - Q.FLOOR[foot]) / sg)
            else:
                w.update(z_zero=lc["A"] / lc["sA"], z_one=(lc["A"] - 1) / lc["sA"])
        R["words"][tm] = w
        R["fits"][tm] = res
        out(f"  {tm:5s} WORD: {word}; A {lc['A']:+.4f} +- {lc['sA']:.4f}; gamma {g_:.4f} +- {sg:.4f}"
            + (f"; z Newton {w['z_newton']:+.2f}, z TP6 {w['z_tp6']:+.2f}, z floor {w['z_floor']:+.2f}" if "z_newton" in w else "")
            + (f"; z(0) {w['z_zero']:+.2f}, z(1) {w['z_one']:+.2f}" if "z_zero" in w else "") + "  [POST HOC]")
    out(f"wall {time.time() - t0:.0f} s. " + Q.HDR)
    json.dump(R, open(os.path.join(Q.HERE, "pg2_data.json"), "w"), indent=1, default=Q.jdump)
    open(os.path.join(Q.HERE, "pg2_data.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
