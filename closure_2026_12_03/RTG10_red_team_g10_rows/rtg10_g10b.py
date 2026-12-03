#!/usr/bin/env python3
"""RTG10 row G10b: FG1 Upsilon-tilt on the action's exact field (QX11), red team of the SPARC data assumptions.
Criteria: FROZEN_CRITERIA.md (this folder). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

Run from the repo root (no bytecode written outside this folder):
  OMP_NUM_THREADS=1 nice -n 17 python3 -B closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b.py

Decisions fixed in this header BEFORE the first run (no number of this lane seen):
- Carriers: the SPARC per-galaxy inclination (column Inc, stated error e_Inc "Mean error on Inc") and distance (column
  D, stated error e_D "Mean error on D"), Lelli, McGaugh & Schombert 2016 (AJ 152, 157), file
  real_research/data/SPARC_Lelli2016c.mrt. Each is carried ALONE (one stated uncertainty at a time).
- Shift: every galaxy at once by k times its own stated error (coherent), k scanned over [-1, +1] in steps of 0.25.
  Inclination: Vobs and eV scale by sin(i)/sin(i + k e_Inc), i clipped to [1, 90] deg; g_obs scales by the square.
  Distance: D -> D + k e_D (clipped at 0.05 D); R and V_bar^2 scale by f = D'/D, so g_bar per point is unchanged and
  g_obs = Vobs^2 / R scales by 1/f. The exact-field correction T per point is unchanged under both (AQUAL is
  homologous under a distance rescale at fixed g; the inclination does not enter the baryons).
- Sample and speed groups stay the catalogue's (Q <= 2, Inc >= 30; Vflat from the table): the frozen statistic's
  sample. A variant with Vflat rescaled by the inclination change is reported, not graded.
- Statistic: QX11's t = median U(0 < Vflat < 100) - median U(Vflat > 150), U the best-fit grid Upsilon on the exact
  field (QX8 fit_one), line |t| <= 0.15. Word per footing: NOT DECIDED (RED TEAM) if, for either carrier alone,
  |t| <= 0.15 at some k in [-1, 1]; FAILS otherwise. Never PASSES. Alt (committed PASS) is reported only.
- Twin: k = 0 must reproduce QX11's t (+0.170 / +0.090) to 1e-9; k = +-10 (planted 10x) must cross the line for any
  carrier whose |slope| x 10 exceeds the distance to the line.
- SI check: an independent re-fit of U per galaxy written here (no QX8 / QX11 function), same data, SI units.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact"))
import qx11 as Q11                                                   # noqa: E402  read-only import (main not run)
Q8 = Q11.Q8
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

A0 = Q11.A0; UPS = Q8.UPS; lU, lN = np.log(UPS), np.log(Q8.NODES)
KS = [round(x, 2) for x in np.arange(-1.0, 1.0001, 0.25)]
QX11J = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))


def scale_go(q, carrier, k):
    m = q["meta"]
    if carrier == "inc":
        i0 = m["Inc"]; i1 = min(90.0, max(1.0, i0 + k * m["eInc"]))
        s = math.sin(math.radians(i0)) / math.sin(math.radians(i1))
        return s * s, s
    if carrier == "dist":
        D0 = m["D"]; D1 = max(0.05 * D0, D0 + k * m["eD"])
        return D0 / D1, 1.0
    return 1.0, 1.0


def tilt_at(GALS, LGE, carrier, k, vflat_rescale=False):
    U, VF, GOOD = [], [], []
    for q, lge in zip(GALS, LGE):
        fgo, sv = scale_go(q, carrier, k)
        qq = dict(q, GO=q["GO"] * fgo)                               # W uses eV/Vobs: invariant under both shifts
        U.append(float(UPS[Q8.fit_one(qq, lge)[2]]))
        m = q["meta"]; VF.append(m["Vflat"] * (sv if vflat_rescale else 1.0)); GOOD.append(m["Q"] <= 2 and m["Inc"] >= 30)
    U, VF, GOOD = map(np.array, (U, VF, GOOD))
    lo = U[GOOD & (VF > 0) & (VF < 100)]; hi = U[GOOD & (VF > 150)]
    return float(np.median(lo) - np.median(hi)), len(lo), len(hi)


# ---------------------------------------------------------------- independent SI route (no QX8/QX11 function)
def si_refit(foot, a0):
    G_KPC = 3.0857e19
    tab = {}
    for line in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        t = line.split()
        if len(t) == 19:
            try: tab[t[0]] = [float(x) for x in t[1:18]]
            except ValueError: pass
    names = sorted(f[:-11] for f in os.listdir(os.path.join(REPO, "real_research", "data", "sparc_data")) if f.endswith("_rotmod.dat"))
    ups = np.round(np.arange(0.30, 1.2001, 0.01), 2); lo, hi = [], []
    gi = 0
    for nm in names:
        try: d = np.genfromtxt(os.path.join(REPO, "real_research", "data", "sparc_data", nm + "_rotmod.dat"), comments="#")
        except Exception: continue
        if d.ndim != 2 or d.shape[1] < 6: continue
        T_, D_, eD, fD, inc, einc, L, eL, Re, SBe, Rd, SBd, MHI, RHI, Vf, eVf, Qf = tab[nm]
        R = d[:, 0] * G_KPC; Vo = d[:, 1] * 1e3; eV = d[:, 2]; Vg, Vd, Vb = d[:, 3] * 1e3, d[:, 4] * 1e3, d[:, 5] * 1e3
        part = np.load(os.path.join(Q8.PARTS, foot, f"{gi:03d}.npz")); gi += 1
        best, bu = np.inf, None
        Tg = np.array([np.interp(np.log(ups), np.log(Q8.NODES), part["T"][:, j]) for j in range(part["T"].shape[1])])
        w = 1.0 / (np.clip(eV, 1, None) / np.clip(d[:, 1], 1, None)) ** 2
        for iu, u in enumerate(ups):
            gb = (np.sign(Vg) * Vg ** 2 + u * Vd ** 2 + 1.4 * u * Vb ** 2) / R          # m/s^2
            go = Vo ** 2 / R
            ok = (gb > 0) & (go > 0) & np.isfinite(gb) & (Vo > 0)
            if not ok.any(): continue
            y = gb[ok] / a0; glaw = gb[ok] * (0.5 + np.sqrt(0.25 + 1.0 / y))
            r = np.log10(go[ok]) - (np.log10(glaw) + Tg[ok, iu])
            c = np.sum(w[ok] * r * r) / np.sum(w[ok])
            if c < best: best, bu = c, u
        if Qf <= 2 and inc >= 30:
            if 0 < Vf < 100: lo.append(bu)
            elif Vf > 150: hi.append(bu)
    return float(np.median(lo) - np.median(hi)), len(lo), len(hi)


def main():
    GALS = Q8.load_sparc(); n = len(GALS)
    P(f"RTG10 G10b: QX11 tilt under SPARC inclination / distance at +-1 stated sigma (coherent). n {n}. "
      "kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    RES = dict(lane="RTG10", row="G10b", ks=KS, footings={})
    for foot, a0 in A0.items():
        parts = [dict(np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)) for i in range(n)]
        LGE = []
        for q, pt in zip(GALS, parts):
            lgl = np.log10(np.maximum(Q11.nu(q["GB"], a0) * q["GB"], 1e-300))
            Tf = np.array([np.interp(lU, lN, pt["T"][:, j]) for j in range(pt["T"].shape[1])])
            LGE.append(lgl + Tf)
        F = dict(committed=QX11J["footings"][foot]["tilt_exact"])
        t0, nlo, nhi = tilt_at(GALS, LGE, "none", 0.0)
        F["twin_zero"] = t0; F["twin_zero_ok"] = abs(t0 - F["committed"]) <= 1e-9
        P(f"\n[{foot}] a0 {a0:.4e}: k = 0 t {t0:+.3f} (n lo {nlo}, hi {nhi}); committed {F['committed']:+.3f} -> "
          f"twin zero {'REPRODUCED' if F['twin_zero_ok'] else 'NOT REPRODUCED'}; label at k=0: {'FAIL' if abs(t0) > 0.15 else 'PASS'}")
        crossed_any = False
        for car in ("inc", "dist"):
            scan = [(k,) + tilt_at(GALS, LGE, car, k) for k in KS]
            var = [(k, tilt_at(GALS, LGE, car, k, vflat_rescale=True)[0]) for k in KS] if car == "inc" else None
            ts = np.array([s[1] for s in scan]); cross = bool(np.any(np.abs(ts) <= 0.15))
            slope = (tilt_at(GALS, LGE, car, 1.0)[0] - tilt_at(GALS, LGE, car, -1.0)[0]) / 2.0
            tw = {k: tilt_at(GALS, LGE, car, k)[0] for k in (-10.0, 10.0)}
            tw_cross = any(abs(v) <= 0.15 for v in tw.values())
            dist_line = abs(t0) - 0.15
            within10 = abs(slope) * 10 >= dist_line if dist_line > 0 else True
            F[car] = dict(scan=[dict(k=s[0], t=s[1], n_lo=s[2], n_hi=s[3]) for s in scan], crosses=cross,
                          t_minus1=float(ts[0]), t_0=float(ts[len(KS) // 2]), t_plus1=float(ts[-1]), mean_slope_per_sigma=slope,
                          twin10=dict(t_minus10=tw[-10.0], t_plus10=tw[10.0], crosses=tw_cross, within_10_sigma=within10,
                                      ok=(tw_cross if within10 else True)),
                          vflat_rescaled_variant=[dict(k=k, t=v) for k, v in var] if var else None)
            crossed_any |= cross
            P(f"  [{car}] t at k = " + ", ".join(f"{s[0]:+.2f}: {s[1]:+.3f}" for s in scan))
            P(f"  [{car}] -1 / 0 / +1 sigma: {ts[0]:+.3f} / {ts[len(KS)//2]:+.3f} / {ts[-1]:+.3f}; crosses |t| <= 0.15 inside: {cross}; "
              f"mean slope per sigma {slope:+.4f}")
            P(f"  [{car}] twin 10x: t(-10) {tw[-10.0]:+.3f}, t(+10) {tw[10.0]:+.3f}; within 10 sigma {within10}; crosses {tw_cross} -> "
              f"{'OK' if F[car]['twin10']['ok'] else 'TWIN FAILS'}")
            if var:
                P(f"  [{car}] variant (Vflat rescaled with i, reported): " + ", ".join(f"{k:+.2f}: {v:+.3f}" for k, v in var))
        if abs(t0) > 0.15:
            F["word"] = "NOT DECIDED (RED TEAM)" if crossed_any else "FAILS"
        else:
            F["word"] = "PASSES (committed; not red-teamed; never moved)"
        ts_si, nlo_si, nhi_si = si_refit(foot, a0)
        F["si_check"] = dict(t=ts_si, n_lo=nlo_si, n_hi=nhi_si, agrees=abs(ts_si - t0) <= 0.0051)
        P(f"  SI second route (own loader, own grid fit): t {ts_si:+.3f} (n {nlo_si}/{nhi_si}) vs {t0:+.3f} -> "
          f"{'AGREES' if F['si_check']['agrees'] else 'DIFFERS'}")
        P(f"  WORD [{foot}]: {F['word']}")
        RES["footings"][foot] = F
    P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, "rtg10_g10b.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rtg10_g10b.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
