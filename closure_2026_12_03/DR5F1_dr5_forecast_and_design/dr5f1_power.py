#!/usr/bin/env python3
"""DR5F1 power forecast (criteria FROZEN_CRITERIA.md, committed alone first as 7824e80964).  FORECAST from mock skies only.

Gate (DR4CP1's 18 / 2 / 54 on its own skies and on this lane's regenerated skies, plus bit-identity), twins (planted boost
with a perfect screen; zero boost equals the false alarm), scenarios (a)-(d) for the ladder R0 (S1), the all-pairs rise (S2),
the clean-set rise (S3) and its > 2 arcsec variant (S3b), the best design, and the ground-screen pair numbers.
DR4CP1's cp1_run is imported unchanged (prep, cell_stats, lr_of, fit_line, word, hess); its data bootstrap enters only as the
per-cell DR4 error scale.  No data level or rise is formed or printed by this lane.
  CP1_SCR=<DR4CP1 scratch> DR5F1_SCR=<this lane's sky dir> caffeinate -i nice -n 17 python3 -I -B dr5f1_power.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
import cp1_run as CR  # noqa: E402  (reads CP1_SCR at import)
sys.path.pop(0)
K = CR.K
SCR = os.environ["DR5F1_SCR"]
FOOTS = ("canonical", "alt")
PLANT = {"canonical": "BCMP", "alt": "BCMPa"}
TP6 = {"canonical": "TP6_canonical", "alt": "TP6_alt"}
ELEV = (0.0, 0.5, 0.8, 0.95, 1.0)
GROW = {"none": (1.0, 1.0), "low": (1.0, 1.0), "central": (1.05, 1.20), "high": (1.10, 1.40)}
TAUS = (0.0, 0.009, 0.018)
STATS = ("S1", "S2", "S3", "S3b")
SNAME = {"S1": "ladder R0 (DR4CP1)", "S2": "all-pairs rise", "S3": "clean-set rise (> 4 arcsec)", "S3b": "clean-set rise (> 2 arcsec)"}
HYPS_TW = ["H0", "TP6_canonical", "TP6_alt", "CMP", "BCMP", "BCMPa", "BCMP0", "CMPx"]
N_TW, R_MAIN = 100, 64
HDR = ("FORECAST from mock skies; reads no new data; changes no registered word. kappa = 1/2 and 5.41 FITTED; footings never pooled; "
       "Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support, rule out or close anything.")
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def rel(p):
    return os.path.relpath(p, ROOT) if p.startswith(ROOT) else "<session scratch>/" + os.path.basename(p)


def load_sky(kind, smp, err):
    z = np.load(os.path.join(SCR, f"sky_{kind}_{smp}_{err}.npz"))
    d = {}
    for k in z.files:
        if k.startswith("ncomp|"):
            continue
        sn, h, e = k.split("|")
        d.setdefault(sn, {}).setdefault(h, {})[float(e[1:])] = z[k]
    nc = {k.split("|")[1]: z[k] for k in z.files if k.startswith("ncomp|")}
    return d, nc


def lrcov(A, w):
    L, _, R = CR.lr_of(A, w)
    return np.cov(np.vstack([L, R]))


def scale_cov(V0, r):
    """V0 2x2 scaled by diagonal ratios r (2,), off-diagonal by sqrt(r0 r1)."""
    V = V0.copy()
    V[0, 0] *= r[0]; V[1, 1] *= r[1]; V[0, 1] *= math.sqrt(r[0] * r[1]); V[1, 0] = V[0, 1]
    return V


def fit_tau(L, R, V, grp, tau):
    """DR4TS1's random-effects ladder (block covariance tau^2 within a sample), errors x sqrt(chi2/dof) if > 1."""
    same = (grp[:, None] == grp[None, :]).astype(float)

    def f(p):
        R0, s = p
        e = R - R0 - s * L
        C = np.diag(V[:, 1, 1] - 2 * s * V[:, 0, 1] + s ** 2 * V[:, 0, 0]) + tau ** 2 * same
        return float(e @ np.linalg.solve(C, e))
    r = minimize(f, [0.0, 0.0], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=20000, maxfev=40000))
    r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12, maxiter=20000, maxfev=40000))
    x = r.x; c2 = f(x)
    Cov = np.linalg.pinv(CR.hess(f, x, h=1e-3) / 2.0)
    err = np.sqrt(np.abs(np.diag(Cov)))
    dof = len(L) - 2
    infl = max(1.0, math.sqrt(c2 / dof)) if dof > 0 else 1.0
    return x, err * infl


def main():
    t0 = time.time()
    P("DR5F1: Gaia DR5 forecast for the rise test in clean pairs. " + HDR)
    # ------------------------------------------------------------ DR4CP1's per-subset DR4 error scale and weights
    S, NAMES = {}, {}
    for smp in ("U", "V"):
        S[smp], NAMES[smp], _ = CR.prep(smp)
    cells = [(smp, f"cell{i}") for smp in ("U", "V") for i in range(len(NAMES[smp]))]
    grp = np.array([0 if smp == "U" else 1 for smp, _ in cells])
    P(f"  cells {[a + NAMES[a][int(b[4:])] for a, b in cells]} ({time.time() - t0:.0f} s)")
    V4 = {}
    for smp in ("U", "V"):
        for sn in list(S[smp].keys()):
            V4[(smp, sn)] = CR.cell_stats(S[smp][sn])[0]

    # ------------------------------------------------------------ GATE part 1: DR4CP1's power on its own skies
    Varr4 = np.array([V4[c] for c in cells])
    ref4 = {}
    wR = 1 / Varr4[:, 1, 1]
    for f in FOOTS:
        tp = [CR.lr_of(np.nanmean(S[a][b]["main"][TP6[f]], 0) - S[a][b]["Nm"], S[a][b]["w"])[2] for a, b in cells]
        ref4[f] = float(np.sum(wR * np.array(tp)) / wR.sum())
    gate1 = {}
    for hyp in ("BCMP", "CMP", "TP6_canonical"):
        n_ = 0
        for k in range(N_TW):
            L = np.array([float(CR.lr_of(S[a][b]["tw"][hyp][k] - S[a][b]["Nm"], S[a][b]["w"])[0]) for a, b in cells])
            R = np.array([float(CR.lr_of(S[a][b]["tw"][hyp][k] - S[a][b]["Nm"], S[a][b]["w"])[2]) for a, b in cells])
            ft = CR.fit_line(L, R, Varr4)
            n_ += int(CR.word(ft["par"][0], ft["err"][0], ref4["canonical"]) == "RISE SURVIVES IN CLEAN PAIRS")
        gate1[hyp] = n_
    g1 = (gate1["BCMP"], gate1["CMP"], gate1["TP6_canonical"]) == (18, 2, 54)
    P(f"GATE 1 (DR4CP1's own saved skies through cp1_run): RISE SURVIVES BCMP {gate1['BCMP']}, CMP {gate1['CMP']}, TP6 {gate1['TP6_canonical']} "
      f"of 100 (DR4CP1: 18 / 2 / 54) -> {'PASS' if g1 else 'FAIL'}")

    # ------------------------------------------------------------ load this lane's skies
    TW, MN, NC = {}, {}, {}
    for err in ("E4", "E5c", "E5w"):
        for smp in ("U", "V"):
            TW[(err, smp)], NC[(err, smp)] = load_sky("twins", smp, err)
            MN[(err, smp)], _ = load_sky("main", smp, err)
    # GATE part 2: bit identity of the e = 0 DR4 skies
    same = True
    for smp in ("U", "V"):
        for sn in S[smp]:
            for h in ("H0", "TP6_canonical", "CMP", "BCMP"):
                same &= bool(np.array_equal(TW[("E4", smp)][sn][h][0.0], S[smp][sn]["tw"][h], equal_nan=True))
            for h in ("H0", "TP6_canonical", "TP6_alt"):
                same &= bool(np.array_equal(MN[("E4", smp)][sn][h][0.0], S[smp][sn]["main"][h], equal_nan=True))
    P(f"GATE 2 (this lane's regenerated DR4 e = 0 skies equal DR4CP1's saved arrays bit for bit; cells, clean, all; "
      f"twins H0 / TP6_canonical / CMP / BCMP, main H0 / TP6_canonical / TP6_alt): {'PASS' if same else 'FAIL'}")
    comp_frac = {smp: float(np.mean(NC[("E4", smp)]["CMP"]) / S[smp]["all"]["n"]) for smp in ("U", "V")}
    P(f"  companion fraction in the CMP skies: U {comp_frac['U']:.3f}, V {comp_frac['V']:.3f}")

    # clean2 DR4 error scale: the clean set's data-to-sky variance ratio applied to clean2's sky variance; weights from sky SD
    W, V4x = {}, dict(V4)
    for smp in ("U", "V"):
        for sn in S[smp]:
            W[(smp, sn)] = S[smp][sn]["w"]
        H0c2 = MN[("E4", smp)]["clean2"]["H0"][0.0]
        sd2 = np.nanstd(H0c2, 0, ddof=1)
        okb = np.isfinite(sd2) & (sd2 > 0) & np.all(np.isfinite(H0c2), 0)
        W[(smp, "clean2")] = np.where(okb, 1.0 / np.where(okb, sd2, 1) ** 2, 0.0)
        r_ = np.diag(V4[(smp, "clean")]) / np.diag(lrcov(MN[("E4", smp)]["clean"]["H0"][0.0] - np.nanmean(MN[("E4", smp)]["clean"]["H0"][0.0], 0), S[smp]["clean"]["w"]))
        Vs2 = lrcov(H0c2 - np.nanmean(H0c2, 0), W[(smp, "clean2")])
        V4x[(smp, "clean2")] = scale_cov(Vs2, r_)
        P(f"  clean2 ({smp}): bins used {int(okb.sum())}; DR4 data-to-sky variance ratio of the clean set (L, R) {r_[0]:.2f} / {r_[1]:.2f}")

    # ------------------------------------------------------------ scenario engine
    zoff = {smp: np.random.default_rng([20261203, i]).standard_normal(N_TW) for i, smp in enumerate(("U", "V"))}

    def scen_parts(err, e, grow):
        """per (sample, subset): Nm, w, V (scaled), and per-hypothesis per-sky (L, R) with sky deviations / sqrt(g)."""
        out = {}
        for smp in ("U", "V"):
            g = GROW[grow][0 if smp == "U" else 1]
            for sn in list(S[smp].keys()) + ["clean2"]:
                w = W[(smp, sn)]
                H0m = MN[(err, smp)][sn]["H0"][e]
                Nm = np.nanmean(H0m, 0)
                H04 = MN[("E4", smp)][sn]["H0"][0.0]
                ratio = np.diag(lrcov(H0m - Nm, w)) / np.diag(lrcov(H04 - np.nanmean(H04, 0), w))
                V = scale_cov(V4x[(smp, sn)], ratio) / g
                LR = {}
                for h in HYPS_TW:
                    L, _, R = CR.lr_of(TW[(err, smp)][sn][h][e] - Nm, w)
                    L = np.asarray(L, float); R = np.asarray(R, float)
                    if g != 1.0:
                        L = np.nanmean(L) + (L - np.nanmean(L)) / math.sqrt(g)
                        R = np.nanmean(R) + (R - np.nanmean(R)) / math.sqrt(g)
                    LR[h] = (L, R)
                tpl = {f: float(CR.lr_of(np.nanmean(MN[(err, smp)][sn][TP6[f]][e], 0) - Nm, w)[2]) for f in FOOTS}
                out[(smp, sn)] = dict(V=V, LR=LR, tpl=tpl)
        return out

    def run_scen(err, e, grow, tau, stats=STATS):
        parts = scen_parts(err, e, grow)
        res = {}
        Varr = np.array([parts[c]["V"] for c in cells])
        wR_ = 1 / Varr[:, 1, 1]
        for st in stats:
            if st == "S1":
                ref = {f: float(np.sum(wR_ * np.array([parts[c]["tpl"][f] for c in cells])) / wR_.sum()) for f in FOOTS}
            else:
                sn = {"S2": "all", "S3": "clean", "S3b": "clean2"}[st]
                wts = {smp: 1.0 / (parts[(smp, sn)]["V"][1, 1] + tau ** 2) for smp in ("U", "V")}
                ref = {f: sum(wts[smp] * parts[(smp, sn)]["tpl"][f] for smp in ("U", "V")) / sum(wts.values()) for f in FOOTS}
            rr = {}
            for h in HYPS_TW:
                det, vals, sigs = 0, [], []
                for k in range(N_TW):
                    if st == "S1":
                        L = np.array([parts[c]["LR"][h][0][k] for c in cells])
                        R = np.array([parts[c]["LR"][h][1][k] + tau * zoff[c[0]][k] for c in cells])
                        if tau == 0.0:
                            ft = CR.fit_line(L, R, Varr); x0, s0 = ft["par"][0], ft["err"][0]
                        else:
                            x_, e_ = fit_tau(L, R, Varr, grp, tau); x0, s0 = x_[0], e_[0]
                        d_ = x0 >= 3 * s0
                    else:
                        x = {smp: parts[(smp, sn)]["LR"][h][1][k] + tau * zoff[smp][k] for smp in ("U", "V")}
                        s2 = {smp: parts[(smp, sn)]["V"][1, 1] + tau ** 2 for smp in ("U", "V")}
                        if not all(np.isfinite(list(x.values()))):
                            vals.append(np.nan); sigs.append(np.nan); continue
                        x0 = sum(x[smp] / s2[smp] for smp in x) / sum(1 / s2[smp] for smp in x)
                        s0 = 1 / math.sqrt(sum(1 / s2[smp] for smp in x))
                        z = (x["V"] - x["U"]) / math.sqrt(s2["U"] + s2["V"])
                        d_ = (x0 >= 3 * s0) and (abs(z) <= 2.5 or st != "S2")
                    det += int(d_); vals.append(x0); sigs.append(s0)
                rr[h] = dict(det=det, mean=float(np.nanmean(vals)), msig=float(np.nanmean(sigs)), med_sig=float(np.nanmedian(sigs)))
            res[st] = dict(rates=rr, ref=ref)
        return res

    # ------------------------------------------------------------ scenarios
    SC = [("a", "E4", 0.0, "none"), ("b", "E5c", 0.0, "central"), ("b-weak", "E5w", 0.0, "central"),
          ("b-nogrowth", "E5c", 0.0, "low"), ("b-highgrowth", "E5c", 0.0, "high"),
          ("c50", "E5c", 0.5, "central"), ("c80", "E5c", 0.8, "central"), ("c95", "E5c", 0.95, "central"),
          ("c80-weak", "E5w", 0.8, "central"), ("c95-weak", "E5w", 0.95, "central"),
          ("c95-highgrowth", "E5c", 0.95, "high"), ("twinP e=1", "E5c", 1.0, "central"),
          ("DR4 e80 (ground screen)", "E4", 0.8, "none"), ("DR4 e95 (ground screen)", "E4", 0.95, "none"), ("DR4 e=1", "E4", 1.0, "none")]
    ALL = {}
    for tau in TAUS:
        for nm, err, e, grow in SC:
            if tau > 0 and nm in ("b-nogrowth", "b-highgrowth", "c80-weak", "c95-weak", "twinP e=1", "DR4 e=1"):
                continue
            ALL[(nm, tau)] = run_scen(err, e, grow, tau)
        P(f"  scenarios at tau {tau} done ({time.time() - t0:.0f} s)")
    # gate part 3: scenario (a) S1 equals the gate
    a1 = ALL[("a", 0.0)]["S1"]["rates"]
    g3 = (a1["BCMP"]["det"], a1["CMP"]["det"], a1["TP6_canonical"]["det"]) == (18, 2, 54)
    P(f"GATE 3 (scenario (a) through this lane's engine): {a1['BCMP']['det']} / {a1['CMP']['det']} / {a1['TP6_canonical']['det']} -> {'PASS' if g3 else 'FAIL'}")
    GATE = g1 and same and g3

    # ------------------------------------------------------------ twins
    def tol(p):
        return max(3.0, 2 * 100 * math.sqrt(2 * p * (1 - p) / 100))
    P("")
    P("TWINS")
    twP = {}
    for scen in ("twinP e=1", "DR4 e=1"):
        for st in STATS:
            r = ALL[(scen, 0.0)][st]
            for f in FOOTS:
                b, t = r["rates"][PLANT[f]], r["rates"][TP6[f]]
                p_ = (b["det"] + t["det"]) / 200
                ok_rate = abs(b["det"] - t["det"]) <= tol(p_)
                ok_mean = abs(b["mean"] - r["ref"][f]) < b["msig"]
                twP[(scen, st, f)] = ok_rate and ok_mean
                P(f"  twin P [{scen}] {st} {f}: planted+companions {b['det']} vs TP6 alone {t['det']} (tol {tol(p_):.1f}); mean {b['mean']:+.4f} "
                  f"vs planted {r['ref'][f]:+.4f} (mean sigma {b['msig']:.4f}) -> {'PASS' if ok_rate and ok_mean else 'FAIL'}")
    twZ = {}
    for scen in ("a", "c80"):
        for st in STATS:
            r = ALL[(scen, 0.0)][st]["rates"]
            p_ = (r["BCMP0"]["det"] + r["CMP"]["det"]) / 200
            ok = abs(r["BCMP0"]["det"] - r["CMP"]["det"]) <= tol(p_)
            twZ[(scen, st)] = ok
            P(f"  twin Z [{scen}] {st}: zero boost {r['BCMP0']['det']} vs companions alone {r['CMP']['det']} (tol {tol(p_):.1f}) -> {'PASS' if ok else 'FAIL'}")
    TWP_OK = all(v for (sc, st, f), v in twP.items() if sc == "twinP e=1")
    TWZ_OK = all(twZ.values())

    # ------------------------------------------------------------ tables
    flag = "" if GATE else " [GATE FAILED]"
    for tau in TAUS:
        P("")
        P(f"TABLE tau = {tau}{flag}: detections out of 100 skies. det can = TP6_canonical + companions; det alt = TP6_alt + companions; "
          f"FA = companions alone (CMP); FAx = stress companions (CMPx); TP6 = TP6_canonical with no companions; H0 = Newton")
        P("  scenario            | stat | det can | det alt | FA | FAx | TP6 | H0 | median sigma | TP6-size ref can / alt")
        for nm, err, e, grow in SC:
            if (nm, tau) not in ALL:
                continue
            for st in STATS:
                r = ALL[(nm, tau)][st]; q = r["rates"]
                P(f"  {nm:19s} | {st:4s} | {q['BCMP']['det']:7d} | {q['BCMPa']['det']:7d} | {q['CMP']['det']:2d} | {q['CMPx']['det']:3d} | "
                  f"{q['TP6_canonical']['det']:3d} | {q['H0']['det']:2d} | {q['BCMP']['med_sig']:.4f} | {r['ref']['canonical']:+.4f} / {r['ref']['alt']:+.4f}")

    # ------------------------------------------------------------ best design (section 6)
    P("")
    P("BEST DESIGN (highest detection with FA <= 5 of 100; DR5 central errors and growth; screens 0 / 0.5 / 0.8 / 0.95):")
    BEST = {}
    for tau in TAUS:
        for f in FOOTS:
            cand = []
            for nm in ("b", "c50", "c80", "c95"):
                for st in STATS:
                    q = ALL[(nm, tau)][st]["rates"]
                    if q["CMP"]["det"] <= 5:
                        cand.append((q[PLANT[f]]["det"], nm, st, q["CMP"]["det"], q["CMPx"]["det"]))
            cand.sort(key=lambda x: (-x[0], x[3]))
            b = cand[0] if cand else None
            BEST[(tau, f)] = b
            P(f"  tau {tau} {f}: " + (f"{SNAME[b[2]]} at scenario {b[1]}: detection {b[0]}/100, FA {b[3]}/100, stress FA {b[4]}/100" if b else "none"))
    dec = {f: (BEST[(0.018, f)] is not None and BEST[(0.018, f)][0] >= 80) for f in FOOTS}
    P(f"  DR5 CAN DECIDE A SLIGHT BOOST (rule: best design >= 80/100 with FA <= 5/100 at tau 0.018): canonical {'YES' if dec['canonical'] else 'NO'}, "
      f"alt {'YES' if dec['alt'] else 'NO'}")
    for tau in (0.0, 0.009):
        dd = {f: (BEST[(tau, f)] is not None and BEST[(tau, f)][0] >= 80) for f in FOOTS}
        P(f"  conditional on tau shrinking to {tau}: canonical {'YES' if dd['canonical'] else 'NO'}, alt {'YES' if dd['alt'] else 'NO'}")

    # ------------------------------------------------------------ ground-based screen before DR5 (section 7)
    P("")
    P("GROUND SCREEN BEFORE DR5 (DR4 errors; sigma proportional to 1 / sqrt(N) at fixed screen; PROVISIONAL):")
    GS = {}
    nin = {smp: int(S[smp]["all"]["cnt"].sum()) for smp in ("U", "V")}
    ncl = {smp: int(S[smp]["clean"]["cnt"].sum()) for smp in ("U", "V")}
    for e in (0.8, 0.95):
        nm = "DR4 e80 (ground screen)" if e == 0.8 else "DR4 e95 (ground screen)"
        for st, sn, nn in (("S2", "all", nin), ("S3", "clean", ncl)):
            r = ALL[(nm, 0.0)][st]
            sig = r["rates"]["BCMP"]["med_sig"]
            nkept = sum(nn[smp] * (1 - e * comp_frac[smp]) for smp in nn)
            nscr = sum(nn.values())
            for f in FOOTS:
                R_ = r["ref"][f]
                for tau in (0.0, 0.018):
                    out = {}
                    for lab, div in (("50%", 3.0), ("80%", 3.84)):
                        tgt2 = (R_ / div) ** 2 - tau ** 2 / 2
                        out[lab] = (nscr * sig ** 2 / tgt2) if tgt2 > 0 else float("inf")
                    GS[(e, st, f, tau)] = dict(sigma_now=sig, n_screened_now=nscr, n_kept_now=nkept, ref=R_, need=out)
                    P(f"  e {e} {st} ({sn}; {nscr} pairs screened now, about {nkept:.0f} kept, sigma {sig:.4f}) {f} tau {tau}: TP6-size {R_:+.4f}; "
                      f"pairs to screen for 50 % detection {out['50%']:.0f}, for 80 % {out['80%']:.0f}"
                      .replace("inf", "IMPOSSIBLE (tau floor)"))

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    RES = dict(criteria_commit="7824e80964", gate=dict(gate1=gate1, gate1_pass=g1, gate2_bit_identity=same, gate3_pass=g3, all_pass=GATE),
               twins=dict(P={f"{a}|{b}|{c}": v for (a, b, c), v in twP.items()}, Z={f"{a}|{b}": v for (a, b), v in twZ.items()},
                          P_pass=TWP_OK, Z_pass=TWZ_OK),
               companion_fraction=comp_frac, scenarios={f"{nm}|tau{tau}": v for (nm, tau), v in ALL.items()},
               scenario_defs=[dict(name=a, err=b, e=c, growth=d, growth_factors=GROW[d]) for a, b, c, d in SC],
               best={f"tau{t}|{f}": v for (t, f), v in BEST.items()}, dr5_can_decide=dec,
               ground_screen={f"e{a}|{b}|{c}|tau{d}": v for (a, b, c, d), v in GS.items()},
               err_settings=dict(E4=(1.0, 1.0), E5c=(0.72, 0.38), E5w=(0.80, 0.50)), wall_s=time.time() - t0)
    P(f"wall {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "dr5f1_power.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "dr5f1_power.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
