#!/usr/bin/env python3
"""DR4PG4 THE ONE DATA RUN per passing cell (criteria section 4), carried over from DR4PG3's pg3_data.py.
Refuses unless pg4_cal.json (committed before this runs) says the cell passed every mock-sky line; refuses a second run of
any cell (markers under work/).  Two steps, because the record's loader alone takes a process to about 2.5 GB:
  --step extract  ONE loader process (DEPARTURES C1 conditions): writes the data's ln vtilde of the U+V row to work/data_x.npy
                  (the first moment a data velocity enters this lane); refuses if no cell passed.
  --step fit      per passing cell: LC with the frozen tau, K and c, the rungs L0-L2 (information), goodness of fit, second path.
POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
  caffeinate -i nice -n 17 python3 -I -B pg4_data.py --step extract|fit
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)
R, Q = L.R, L.Q
TAGP = "  [POST HOC; information only; registered label UNDECIDED]"
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def passing():
    cal = json.load(open(os.path.join(L.HERE, "pg4_cal.json")))
    return [tm for tm, c in cal["cells"].items() if c["pass_"]]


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
    import pg4_second as S2
    fz = L.frozen()
    cfg = L.light_cfg()
    base = Q.Row(cfg)
    x = np.load(xf)
    bins = Q.ruwe_bin(base.ruwe)
    out("DR4PG4 data run. POST HOC (the data velocities were seen by DR4PG1). " + L.HDR)
    out(f"tau = {fz['tau']:g}, K* = {fz.get('Kstar')}, c = {fz.get('cfac', 1.0):g}; cells that passed every mock-sky line: {cells}")
    Rr = {"words": {}, "fits": {}}
    t0 = time.time()
    for tm in [c for c in ("BLc", "BLa", "TP6c", "TP6a") if c in cells]:
        mark = os.path.join(L.WORK, f"data_run_started_{tm}")
        if os.path.exists(mark):
            out(f"  {tm}: the one data run of this cell has already started; skipped")
            continue
        open(mark, "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
        foot = L.TEMPL[tm][1]
        K = fz["Kstar"] if tm.startswith("TP6") else 2048
        row = L.Row4(cfg, tm, base, fz["tau"], K, fz.get("cfac", 1.0))
        res = {}
        for rung in (0, 1, 2, "LC"):
            r = L.fit(row, x, bins, rung)
            g = L.gof(row, x, r)
            res[f"L{rung}"] = dict(A=r["A"], sA=r["sA"], f=r["f"], conv=r["conv"], p=g["p"], chi2=g["chi2"], outside=r["outside"],
                                   cfrac=r.get("comp_frac"), sf=r.get("sf"), hist=g["hist"])
            out(f"  {tm:5s} L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f}; f {r['f']:.3f}"
                + (f" +- {r['sf']:.3f}, companion share {r['comp_frac']:.3f}" if rung == "LC" else "")
                + f"; GOF chi2 {g['chi2']:.1f} / 54, p {g['p']:.3g}; converged {r['conv']}; outside grid {r['outside']}" + TAGP)
        tb = S2.Tabs4(row)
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
    out("Two readings at equal strength for any excess: a real boost; contamination the forward model does not contain. "
        "Not a measurement of gravity.")
    out(f"wall {time.time() - t0:.0f} s; peak resident {L.rss_gb():.2f} GB. " + L.HDR)
    tag = "_".join(Rr["words"]) or "none"
    json.dump(Rr, open(os.path.join(L.HERE, f"pg4_data_{tag}.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, f"pg4_data_{tag}.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
