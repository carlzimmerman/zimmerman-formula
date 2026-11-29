#!/usr/bin/env python3
"""PMX1 Part A numbers (FROZEN_CRITERIA.md section 2): f_osc,max per cell from the A3 balance with dispersion support,
families F1 (sigma^2 = f v_c^2(r)) and F2 (isothermal sigma^2 = f v_c^2(x_k)), first order on the law layout;
the A7 mixing clock; a self-consistent check (reported).
    nice -n 19 python3 -I -B pmx1_tolerance.py   -> pmx1_tolerance.out / .json
Units G = a0 = M_b = 1, Plummer b = 0.3. Footings never pooled. Cold dark energy is a gravitating field component,
never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; LINE = 0.054
GSI = 6.6743e-11; MSUN = 1.98841e30; GYR = 3.15576e16
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
def gb(r): return r / (r * r + B * B) ** 1.5
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
def sroot(c):                                       # A3 root of s^2/(1 - s) = c (c >= 0); nan where c < 0 (unheld)
    c = np.asarray(c, float); out = np.full(c.shape, np.nan); ok = c >= 0
    out[ok] = (-c[ok] + np.sqrt(c[ok] ** 2 + 4 * c[ok])) / 2; return out
def Qlaw(r): r = np.asarray(r, float); return r**2 * slaw(gb(r))
def glaw(r): y = gb(r); return y + slaw(y)
def t_unit_gyr(fo, lM):
    GM = GSI * 10.0**lM * MSUN; a0 = A0[fo]; return math.sqrt(GM / a0) / (GM * a0) ** 0.25 / GYR
def r_lo_of():
    lo, hi = 0.05, 20.0
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(Qlaw(mid)) < 1.0: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)
RLO = r_lo_of()
def omega_cont(X, r):
    def F(rr):
        s = X / rr**2; return s / (1 - s) - (Mb(rr) + X) / rr**2
    h = 1e-5 * r; k = -(F(r + h) - F(r - h)) / (2 * h); return np.sqrt(np.maximum(k, 0.0))

T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
P(f"PMX1 tolerance (first order on the law layout). G60 from r_lo = {RLO:.4f} r_M (Q_law = 1) to x_k; line {LINE} dex; "
  f"regimes: transition y >= 0.1, deep y < 0.1. kappa = 1/2 FITTED; not theory closed.")
cells = []
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45):
        for k in (2, 3):
            rw = rrg["%s|z0.0|k%d|%g" % (fo, k, lM)]; xk = rw["x_k"]; xta = rw["x_ta"]; Xs = rw["X_s"]
            t0 = math.pi * math.sqrt(xta**3 / (8 * (1 + Xs))); tu = t_unit_gyr(fo, lM)
            rf = np.geomspace(0.05, 1.5 * xk, 2000); lnr = np.log(rf)
            Q = Qlaw(rf); lam = np.gradient(Q, rf); g = glaw(rf); y = gb(rf); vc2 = g * rf
            vc2k = float(glaw(xk) * xk)
            Pi1 = lam * g * rf; Pi2 = lam * vc2k                       # per unit f
            d1 = -np.gradient(Pi1, rf) / lam; d2 = -np.gradient(Pi2, rf) / lam
            G = np.geomspace(RLO, xk, 60); yG = gb(G); gG = glaw(G); tr = yG >= 0.1
            d1G = np.interp(np.log(G), lnr, d1); d2G = np.interp(np.log(G), lnr, d2)
            m = rf <= xk
            I_lam = np.trapz(lam[m], rf[m]); I_lgr = np.trapz((lam * g * rf)[m], rf[m])
            feq_per_f = {"F1": 1.0, "F2": vc2k * I_lam / I_lgr}
            def Delta(fam, f):                                         # f = family parameter
                dG = (d1G if fam == "F1" else d2G) * f
                sd = sroot(yG - dG)
                D = np.log10((yG + sd) / gG)
                return np.where(np.isfinite(D), D, np.inf * np.sign(-1.0))
            def med(fam, f, sel=None):
                D = np.abs(Delta(fam, f)); D = D if sel is None else D[sel]
                return float(np.median(D)) if D.size else float("nan")
            res = dict(footing=fo, logMb=lM, k=k, x_k=xk, t0=t0, t_unit_Gyr=tu, vc2_xk=vc2k, feq_per_f=feq_per_f, n_tr=int(tr.sum()), n_deep=int((~tr).sum()))
            for fam in ("F1", "F2"):
                for lab, sel in (("all", None), ("tr", tr), ("deep", ~tr)):
                    if sel is not None and not sel.any():
                        res[f"fmax_{fam}_{lab}"] = float("nan"); continue
                    lo, hi = math.log(1e-6), math.log(3.0 / feq_per_f[fam])
                    if med(fam, math.exp(lo), sel) > LINE:
                        res[f"fmax_{fam}_{lab}"] = 0.0; continue
                    if med(fam, math.exp(hi), sel) <= LINE:
                        res[f"fmax_{fam}_{lab}"] = 3.0; continue
                    for _ in range(80):
                        mid = 0.5 * (lo + hi)
                        if med(fam, math.exp(mid), sel) <= LINE: lo = mid
                        else: hi = mid
                    res[f"fmax_{fam}_{lab}"] = math.exp(lo) * feq_per_f[fam]     # in measured f_osc units
                # sign and the deep n at f_max
                fpar = res[f"fmax_{fam}_all"] / feq_per_f[fam]
                Dm = Delta(fam, fpar); res[f"Delta_at_fmax_{fam}"] = dict(min=float(np.min(Dm)), max=float(np.max(Dm)), median_signed=float(np.median(Dm)))
            res["fmax"] = max(res["fmax_F1_all"], res["fmax_F2_all"])
            # A7 mixing clock on the law
            om = omega_cont(Q, rf); T = 2 * math.pi / np.maximum(om, 1e-300)
            dom = np.abs(np.gradient(om, lnr)); tmix = 2 * math.pi / np.maximum(dom * 0.2, 1e-300)
            mm = m & (tmix <= t0)
            res["M_mix"] = float(np.trapz(np.where(mm, lam, 0.0)[m], rf[m]) / Qlaw(xk))
            res["T_osc_xk_Gyr"] = float(np.interp(math.log(xk), lnr, T) * tu); res["t0_Gyr"] = t0 * tu
            res["n_osc_xk"] = float(t0 / np.interp(math.log(xk), lnr, T))
            res["r_mix_edge_over_xk"] = float(rf[m][mm[m]].max() / xk) if mm[m].any() else 0.0
            # self-consistent check at f = f_max (reported)
            sc = {}
            for fam in ("F1", "F2"):
                fpar = res[f"fmax_{fam}_all"] / feq_per_f[fam]; Qn = Q.copy(); conv = False
                for it in range(300):
                    lamn = np.maximum(np.gradient(Qn, rf), 1e-12); gn = (Mb(rf) + Qn) / rf**2
                    Pin = fpar * lamn * (gn * rf if fam == "F1" else vc2k)
                    dn = -np.gradient(Pin, rf) / lamn
                    sn = sroot(y - dn)
                    if not np.all(np.isfinite(sn)):
                        break
                    Qnew = rf**2 * sn; err = float(np.max(np.abs(np.log(Qnew / Qn))))
                    Qn = 0.7 * Qn + 0.3 * Qnew
                    if err < 1e-6:
                        conv = True; break
                QG = np.interp(np.log(G), lnr, Qn)
                Lsc = float(np.median(np.abs(np.log10((Mb(G) + QG) / (G**2 * gG))))) if conv else float("nan")
                sc[fam] = dict(converged=conv, iterations=it + 1, L_selfconsistent=Lsc)
            res["selfconsistent"] = sc
            cells.append(res)
            P(f"[{fo}] log M_b {lM:5.2f} k {k}: x_k {xk:6.2f} | f_osc,max F1 {res['fmax_F1_all']:.4f} (tr {res['fmax_F1_tr']:.4f}, deep {res['fmax_F1_deep']:.4f}) "
              f"F2 {res['fmax_F2_all']:.4f} (tr {res['fmax_F2_tr']:.4f}, deep {res['fmax_F2_deep']:.4f}) -> graded {res['fmax']:.4f} | "
              f"F2 f_eq per f {feq_per_f['F2']:.3f} | M_mix {res['M_mix']:.3f}, T_osc(x_k) {res['T_osc_xk_Gyr']:.2f} Gyr, t0 {res['t0_Gyr']:.2f} Gyr "
              f"({res['n_osc_xk']:.2f} periods), mixed out to {res['r_mix_edge_over_xk']:.2f} x_k | self-consistent L at f_max: "
              f"F1 {sc['F1']['L_selfconsistent']:.4f} ({'conv' if sc['F1']['converged'] else 'not conv'}), F2 {sc['F2']['L_selfconsistent']:.4f} ({'conv' if sc['F2']['converged'] else 'not conv'})")
for fo in ("canonical", "alt"):
    cs = [c for c in cells if c["footing"] == fo]
    P(f"[{fo}] graded f_osc,max {min(c['fmax'] for c in cs):.4f}-{max(c['fmax'] for c in cs):.4f}; dwarf end (9.4) "
      f"{min(c['fmax'] for c in cs if c['logMb'] == 9.4):.4f}-{max(c['fmax'] for c in cs if c['logMb'] == 9.4):.4f}; M_mix {min(c['M_mix'] for c in cs):.3f}-{max(c['M_mix'] for c in cs):.3f}")
P(f"runtime {time.time() - T0:.1f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(dict(cells=cells, r_lo=RLO, line=LINE, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]),
          open(os.path.join(HERE, "pmx1_tolerance.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "pmx1_tolerance.out"), "w").write("\n".join(OUT) + "\n")
