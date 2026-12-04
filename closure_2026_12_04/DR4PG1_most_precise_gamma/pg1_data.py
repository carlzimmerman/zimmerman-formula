#!/usr/bin/env python3
"""DR4PG1 THE ONE DATA RUN (criteria section 10).  Reads pg1_cal.json (calibration, committed before this run), then the
data's vtilde (pg1_lib.data_x) for the first and only time: every row (U, V, U+V), rung (L0-L3) and template; goodness of
fit; the second path; the words per footing.  Writes pg1_data.out / pg1_data.json.  Refuses to run twice.
  nice -n 10 python3 -I -B pg1_data.py
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg1_lib as P  # noqa: E402
import pg1_second as S2  # noqa: E402
sys.path.pop(0)
lines = []
OUT = os.path.join(P.HERE, "pg1_data.out")


def out(s=""):
    print(s, flush=True); lines.append(s)


def main():
    if os.path.exists(OUT) or os.path.exists(os.path.join(P.WORK, "data_run_started")):
        raise SystemExit("the one data run has already been started; see DEPARTURES.md")
    cal = json.load(open(os.path.join(P.HERE, "pg1_cal.json")))
    open(os.path.join(P.WORK, "data_run_started"), "w").write(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()) + "\n")
    t0 = time.time()
    out("DR4PG1 THE ONE DATA RUN. " + P.HDR)
    out("The registered Gaia DR4 label stays UNDECIDED on both footings; this lane changes no registered label.")
    smp, cfg, edges = P.setup()
    rows = {"U": P.Row(("U",), cfg, l3=True), "V": P.Row(("V",), cfg, l3=True), "UV": P.Row(("U", "V"), cfg, l3=True)}
    xd = {t: P.data_x(smp, t, cfg[t]["idx"]) for t in P.TAGS}
    R = {"fits": {}, "second": {}, "words": {}}
    out("")
    out("== Fits on the data (A-hat +- sigma_A; bound; goodness of fit) ==")
    for rk, row in rows.items():
        x = np.concatenate([xd[t] for t in row.tags])
        out(f"-- row {rk}: {np.isfinite(x).sum():,d} pairs with vtilde < 6 (of {row.n:,d})")
        bn = S2.Binned(row, P.X0, P.DX, P.NG)
        for tm in P.TEMPL:
            bd = cal["bounds"][f"{rk}_{tm}"]
            for rung in (0, 1, 2, 3):
                r = P.fit_l3(row, x, tm) if rung == 3 else P.fit(row, x, tm, rung)
                g = P.gof(row, x, r)
                gref = P.GREF[tm]
                rec = dict(A=r["A"], sA=r["sA"], bound=bd.get(f"L{rung}"), gamma=1 + r["A"] * (gref - 1),
                           s_gamma=r["sA"] * (gref - 1), gof_chi2=g["chi2"], gof_p=g["p"], conv=r["conv"],
                           nuis=dict(zip(r["names"][1:], [float(v) for v in r["th"][1:]])), gof_hist=g["hist"].tolist())
                extra = ""
                if rung == 3:
                    rec.update(vc=r["vc"], vc_edge=r["vc_edge"], F=r["F"].tolist())
                    extra = f"; v_c {r['vc']:.2f} km/s{' (EDGE)' if r['vc_edge'] else ''}, f {np.round(r['F'], 3).tolist()}"
                R["fits"][f"{rk}_{tm}_L{rung}"] = rec
                out(f"  {rk:2s} {tm:5s} L{rung}: A {r['A']:+.4f} +- {r['sA']:.4f} (bound {rec['bound']:.4f}); gamma-at-reference "
                    f"{rec['gamma']:.4f} +- {rec['s_gamma']:.4f}; GOF chi2 {g['chi2']:.1f} / 54, p {g['p']:.3g}"
                    f"{'' if r['conv'] else ' (NOT CONVERGED)'}{extra}")
            s2 = S2.second_fit(row, x, tm, bn)
            m = R["fits"][f"{rk}_{tm}_L2"]
            R["second"][f"{rk}_{tm}"] = dict(A=s2["A"], sA=s2["sA"], diff=s2["A"] - m["A"], diff_sig=(s2["A"] - m["A"]) / m["sA"])
            out(f"  {rk:2s} {tm:5s} second path (binned, L2): A {s2['A']:+.4f} +- {s2['sA']:.4f}; difference "
                f"{s2['A'] - m['A']:+.4f} = {(s2['A'] - m['A']) / m['sA']:+.3f} sigma_1")
    out("")
    out("== Words per footing (headline: U+V, L2) ==")
    for foot, tp, bl in (("canonical", "TP6c", "BLc"), ("alt", "TP6a", "BLa")):
        for est, tm in (("gamma (TP6 shape)", tp), ("A_BL", bl)):
            K = cal["K"][f"UV_{tm}"]; tw = cal["twins"][tm]
            f = R["fits"][f"UV_{tm}_L2"]; s2 = R["second"][f"UV_{tm}"]
            fails = [k for k in ("K1", "K2", "K3", "K4") if not K[k]]
            fails += [f"twin {k}" for k in ("a", "b", "c", "d") if not tw[k]["pass_"]]
            if abs(s2["diff_sig"]) > 0.3:
                fails.append(f"second path ({s2['diff_sig']:+.2f} sigma)")
            if f["gof_p"] < 0.01:
                fails.append(f"data goodness of fit p {f['gof_p']:.2g}")
            A, sA = f["A"], f["sA"]
            if est.startswith("gamma"):
                g, sg = 1 + A * (P.TP6G[foot] - 1), sA * (P.TP6G[foot] - 1)
                dist = dict(newton=(g - 1) / sg, tp6=(g - P.TP6G[foot]) / sg, floor=(g - P.FLOOR[foot]) / sg)
                val = f"gamma {g:.4f} +- {sg:.4f} (A_TP6 {A:+.3f} +- {sA:.3f}); from Newton {dist['newton']:+.2f} sigma, from TP6 " \
                      f"{dist['tp6']:+.2f} sigma, from the band floor {dist['floor']:+.2f} sigma"
            else:
                dist = dict(zero=A / sA, one=(A - 1) / sA)
                val = f"A_BL {A:+.4f} +- {sA:.4f} (gamma at the band floor's reference {1 + A * (P.FLOOR[foot] - 1):.4f}); from " \
                      f"Newton (A = 0) {dist['zero']:+.2f} sigma, from the bare law (A = 1) {dist['one']:+.2f} sigma"
            word = "MEASURED" if not fails else "NO WORD (" + "; ".join(fails) + ")"
            R["words"][f"{foot}_{tm}"] = dict(word=word, value=val, dist=dist, fails=fails)
            out(f"  {foot:9s} {est:18s}: {word}")
            out(f"     {val}")
    out("")
    out(f"wall {time.time() - t0:.0f} s. " + P.HDR)
    json.dump(R, open(os.path.join(P.HERE, "pg1_data.json"), "w"), indent=1, default=P.jdump)
    open(OUT, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
