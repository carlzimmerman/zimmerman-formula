#!/usr/bin/env python3
"""DR4PG3 THE ONE DATA RUN (criteria section 9).  Refuses to run unless pg3_cal.json says every mock-sky line passed (all
four templates), and refuses a second run (marker work/data_run_started).
POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
  caffeinate -i nice -n 17 python3 -I -B pg3_data.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
import pg3_second as S2  # noqa: E402
sys.path.pop(0)
Q = R.Q
lines = []
TAGP = "  [POST HOC; information only; registered label UNDECIDED]"


def out(s=""):
    print(s, flush=True); lines.append(s)


def main():
    cal = json.load(open(os.path.join(R.HERE, "pg3_cal.json")))
    if not cal.get("all_pass") or sorted(cal.get("K", {})) != sorted(R.TM):
        raise SystemExit("frozen rule: a mock-sky line failed (or a template is missing), so there is no data run: "
                         + ", ".join(cal.get("fails", [])))
    mark = os.path.join(R.WORK, "data_run_started")
    if os.path.exists(mark):
        raise SystemExit("the one data run has already started")
    open(mark, "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    t0 = time.time()
    out("DR4PG3 data run. POST HOC (the data velocities were seen by DR4PG1). " + R.HDR)
    smp, cfg, edges = R.setup()
    base = Q.Row(cfg)
    x = np.concatenate([R.data_x(smp, t, cfg[t]["idx"]) for t in R.TAGS])
    bins = Q.ruwe_bin(base.ruwe)
    Rr = {"fits": {}, "words": {}}
    for tm in R.TM:
        row = R.Row3(cfg, tm, base=base)
        foot = R.TEMPL[tm][1]
        res = {}
        for rung in (0, 1, 2, "LC"):
            r = R.fit(row, x, bins, rung)
            g = R.gof(row, x, r)
            res[f"L{rung}"] = dict(A=r["A"], sA=r["sA"], f=r["f"], conv=r["conv"], p=g["p"], chi2=g["chi2"], outside=r["outside"],
                                   cfrac=r.get("comp_frac"), sf=r.get("sf"), hist=g["hist"])
            out(f"  {tm:5s} L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f}; f {r['f']:.3f}"
                + (f" +- {r['sf']:.3f}, companion share {r['comp_frac']:.3f}" if rung == "LC" else "")
                + f"; GOF chi2 {g['chi2']:.1f} / 54, p {g['p']:.3g}; converged {r['conv']}; outside grid {r['outside']}" + TAGP)
        tb = S2.Tabs(row, R.X0, R.DX, R.NG, R.NB, R.EPS, R.HK)
        s2 = S2.second_fit(row, x, bins, tb)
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
        gscale = (R.TP6G[foot] - 1) if tm.startswith("TP6") else (R.FLOOR[foot] - 1)
        g_ = 1 + gscale * lc["A"]; sg = gscale * lc["sA"]
        w = dict(word=word, A=lc["A"], sA=lc["sA"], gamma=g_, s_gamma=sg, f=lc["f"], sf=lc["sf"], cfrac=lc["cfrac"], p=lc["p"])
        if not fails:
            if tm.startswith("TP6"):
                w.update(z_newton=(g_ - 1) / sg, z_tp6=(g_ - R.TP6G[foot]) / sg, z_floor=(g_ - R.FLOOR[foot]) / sg)
            else:
                w.update(z_zero=lc["A"] / lc["sA"], z_one=(lc["A"] - 1) / lc["sA"])
        Rr["words"][tm] = w
        Rr["fits"][tm] = res
        out(f"  {tm:5s} WORD: {word}; A {lc['A']:+.4f} +- {lc['sA']:.4f}; gamma {g_:.4f} +- {sg:.4f}; fitted f {lc['f']:.3f}, "
            f"companion share {lc['cfrac']:.3f}; GOF p {lc['p']:.3g}"
            + (f"; z Newton {w['z_newton']:+.2f}, z TP6 {w['z_tp6']:+.2f}, z floor {w['z_floor']:+.2f}" if "z_newton" in w else "")
            + (f"; z(0) {w['z_zero']:+.2f}, z(1) {w['z_one']:+.2f}" if "z_zero" in w else "") + TAGP)
        del row, tb
    out("Two readings at equal strength for any excess: a real boost; contamination the forward model does not contain. "
        "Not a measurement of gravity.")
    out(f"wall {time.time() - t0:.0f} s. " + R.HDR)
    json.dump(Rr, open(os.path.join(R.HERE, "pg3_data.json"), "w"), indent=1, default=R.jdump)
    open(os.path.join(R.HERE, "pg3_data.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
