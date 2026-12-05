#!/usr/bin/env python3
"""SHK1 INFORMATION (DEPARTURES D2 b), not graded. At dr 2.5e-4, per row and closure, track the leading shock at every
output (5e-4); with states 8 cells either side and s from the track, integrate over time
  phase-jump rate      d[theta]/dt = s [v] - [B]           (zero under closure B by its jump condition)
  momentum-jump rate   s [Pi v] - [Pi v^2 + p]             (zero under closure A by its jump condition)
  energy-jump rate     s [E] - [(E + p) v]                 (the energy each closure removes at the shock)
Writes info1d.json / info1d.out. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
from ka import ROWS, sph_solver


def run(row, cl, dr=2.5e-4):
    kind, b, tb, Th, tend = ROWS[row]
    s = sph_solver(kind, b, cl, dr)
    P, v, _ = s.prim()
    V = (s.rf[1:] ** 3 - s.rf[:-1] ** 3) / 3.0
    Ek0 = float(np.sum(0.5 * P[:, 0] * v[:, 0] ** 2 * V)); E0 = s.totals()["E"]
    track = []
    for T in np.round(np.arange(5e-4, tend + 1e-12, 5e-4), 10):
        s.advance_to(min(T, tend))
        P, v, _ = s.prim(); P = P[:, 0]; v = v[:, 0]
        fr, _ = S.front_and_transitions(s.rc, P)
        sh = S.shocks(s.rc, v, P, fr, 1.6)
        if not sh: track.append(None); continue
        L = max(sh, key=lambda x: x["dv"])
        i = int(np.argmin(np.abs(s.rc - L["r"])))
        a_, c_ = max(i - 8, 0), min(i + 8, len(P) - 1)
        h, F, p, _ = s.E.all(np.array([P[a_], P[c_]]))
        st = dict(t=s.t, r=L["r"], PL=P[a_], PR=P[c_], vL=v[a_], vR=v[c_], hL=h[0], hR=h[1], pL=p[0], pR=p[1],
                  EL=0.5 * P[a_] * v[a_] ** 2 + F[0], ER=0.5 * P[c_] * v[c_] ** 2 + F[1], rr=s.rc[a_], rR=s.rc[c_])
        track.append(st)
    acc = dict(phase=0.0, mom=0.0, en=0.0); rates = []
    for k in range(1, len(track) - 1):
        a, m, c = track[k - 1], track[k], track[k + 1]
        if a is None or m is None or c is None or abs(c["r"] - a["r"]) > 0.02: continue
        sp = (c["r"] - a["r"]) / (c["t"] - a["t"])
        BL = 0.5 * m["vL"] ** 2 + m["hL"]; BR = 0.5 * m["vR"] ** 2 + m["hR"]
        ph = sp * (m["vR"] - m["vL"]) - (BR - BL)
        mo = sp * (m["PR"] * m["vR"] - m["PL"] * m["vL"]) - ((m["PR"] * m["vR"] ** 2 + m["pR"]) - (m["PL"] * m["vL"] ** 2 + m["pL"]))
        en = sp * (m["ER"] - m["EL"]) - ((m["ER"] + m["pR"]) * m["vR"] - (m["EL"] + m["pL"]) * m["vL"])
        dt = 5e-4
        acc["phase"] += ph * dt; acc["mom"] += mo * dt * m["r"] ** 2; acc["en"] += en * dt * m["r"] ** 2
        rates.append((round(m["t"], 5), round(m["r"], 5), round(sp, 4), ph, mo, en))
    return dict(row=row, cl=cl, dr=dr, E0=E0, Ek0=Ek0, phase_jump=acc["phase"], mom_made_per_sr=acc["mom"],
                energy_removed_per_sr=acc["en"], energy_removed_over_Ek0=acc["en"] / Ek0,
                rates=rates[::10], v_scale=float(np.max(np.abs(v))))


if __name__ == "__main__":
    out = []
    for row in ROWS:
        for cl in ("A", "B"):
            o = run(row, cl); out.append(o)
            print(json.dumps({k: o[k] for k in o if k != "rates"}), flush=True)
    json.dump(out, open(os.path.join(HERE, "info1d.json"), "w"), indent=1)
    lines = ["INFORMATION (DEPARTURES D2 b), not graded; leading shock only; rates from states 8 cells either side"]
    for o in out:
        lines.append(f"{o['row']} {o['cl']}: phase jump [theta] at t_end {o['phase_jump']:+.4e}; momentum made at the shock (per sr) "
                     f"{o['mom_made_per_sr']:+.4e}; energy change at the shock (per sr) {o['energy_removed_per_sr']:+.4e} "
                     f"= {100 * o['energy_removed_over_Ek0']:+.3f} % of the initial kinetic energy {o['Ek0']:.4f} (E0 {o['E0']:.4f})")
    open(os.path.join(HERE, "info1d.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
