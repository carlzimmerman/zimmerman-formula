#!/usr/bin/env python3
"""HSX3 G13a (CANDIDATES.md section 4): ZN4's G-OUT-M3 via LFX1's injection, driven exactly as DCS1's dcs1_g13a.py drives it
Jobs actually run (DEPARTURES D1-D3): DL (S1 control), PROF (bare law; logs the harness's baryon profiles for hsx3.py's H1 bound),
CAI<v_s> (C-a statics, information only: constant stiffness inside r_ta, no key, no polarization). The keyed mode "ca" below was
run first (cache_g13a/first_runs_D2/) and set aside: the key switches off at every potential minimum and the iteration diverged.
(read-only of both; LFX1's file is exec'd up to its job table; this folder's HERE receives every output).
Modes injected into LCDM's cold-mass function (cluster path only; X-COP keeps ZN1's own):
  dl : S1 control, DCS1's L-all dust (LFX1's LCDM halo inside the law); must give DCS1's Z -19.90 / -22.37
  ca : C-a, a gamma = 2 cold field with stiffness keyed on the clock's |A| (premise b: the clock stands for r < r_ta,
       geodesic outside, where the field is dust and mu = 0). Static equilibrium: n(r) = (Phi(r_ta) - Phi(r)) / s(A(r)),
       s(A) = s_inf y^4/(1 + y^4), y = A/A_s, A = the law's total field g. s_inf = v_s^2 / (100 rho_crit0, h 0.7).
       The law reads all mass and the field's polarization: mu(g) g + 4 pi G n^2 s'(A^2) g = G (M_b + M_c)/r^2 (hsx3.py,
       sympy), mu(x) = x/(1+x). cold = running max(r^2 g/G - M_b, 0).
Scan of v_s FIXED BEFORE THE RUN: 500, 700, 1000, 1400, 2000, 2800, 4000 km/s at A_s = 0.01 a0, f* 0.034; then the
best cell repeated at f* 0.0615 and at A_s = 0.003 / 0.03 a0 (information). A pass is FITTED (v_s tuned on this row).
    nice -n 10 python3 -B hsx3_g13a.py          # jobs (cache_g13a/), then the report -> hsx3_g13a.out / .json
    python3 -B hsx3_g13a.py report               # report from the cache
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g13a.py")
src = open(LFX).read()
_ro = 'REPO = os.path.dirname(os.path.dirname(HERE))'; assert src.count(_ro) == 1; src = src.replace(_ro, f'REPO = {REPO!r}')   # this folder sits one level deeper than LFX1's
cut = src.index('CJ = os.path.join(HERE, "cache_g13a")')
NS = {"__file__": os.path.abspath(__file__), "__name__": "lfx1_g13a_exec"}
exec(compile(src[:cut], LFX, "exec"), NS)
np = NS["np"]; HH = NS["HH"]; FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
ANCHOR = '    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)\n    cold = np.maximum.accumulate(np.maximum(Mt - pp["Mb"], 0.0))\n'
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float)
    if md == "dl":                                                     # DCS1's L-all, verbatim in effect
        Mtot = np.maximum(Mt, Mb_); extra = 0.5 * Mtot + np.sqrt(0.25 * Mtot * Mtot + _a0 * _r ** 2 * Mtot / GE) - Mb_
        cold = np.maximum.accumulate(np.maximum(extra, 0.0))
    elif md == "prof":                                                 # bare law on the baryons; log the baryon profile (hsx3.py's H1 bound)
        extra = 0.5 * Mb_ + np.sqrt(0.25 * Mb_ * Mb_ + _a0 * _r ** 2 * Mb_ / GE) - Mb_; cold = np.maximum.accumulate(np.maximum(extra, 0.0))
        _k = np.unique(np.linspace(0, len(_r) - 1, 400).astype(int))
        HSX3_LOG["%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(z=float(z), r_m=_r[_k].tolist(), Mb_kg=Mb_[_k].tolist(), rta_m=float(pp["rta"]), R500_mpc=float(pp["R500"]))
    elif md == "cai":                                                  # INFORMATION ONLY (D2): constant stiffness s_inf for r < r_ta, no key, no polarization
        rta = float(pp["rta"]); rc0 = 3 * (70e3 / MPCE) ** 2 / (8 * math.pi * GE); sinf = (_LFX1["vs"] * 1e3) ** 2 / (100 * rc0)
        inside = _r < rta; Mc = np.zeros_like(_r); _rq = np.where(_r > 0, _r, np.inf)
        lawg = lambda S: 0.5 * S + np.sqrt(0.25 * S * S + _a0 * np.maximum(S, 0.0))
        for _it in range(200):
            g = lawg(GE * (Mb_ + Mc) / _rq ** 2); seg = 0.5 * (g[1:] + g[:-1]) * np.diff(_r); cum = np.concatenate([[0.0], np.cumsum(seg)])
            n = np.where(inside, float(np.interp(rta, _r, cum)) - cum, 0.0) / sinf
            dm = 4 * math.pi * _r ** 2 * n; Mn = np.concatenate([[0.0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(_r))])
            dif = float(np.max(np.abs(Mn - Mc) / np.maximum(Mb_ + Mn, 1e-30))); Mc = 0.5 * Mc + 0.5 * Mn
            if dif < 1e-8 and _it > 5: break
        g = lawg(GE * (Mb_ + Mc) / _rq ** 2); extra = _r ** 2 * g / GE - Mb_; cold = np.maximum.accumulate(np.maximum(extra, 0.0))
        i5 = min(int(np.searchsorted(_r, float(pp["R500"]) * MPCE)), len(_r) - 1)
        HSX3_LOG["%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(z=float(z), conv=dif, it=_it, Mc_R500_over_Mb=float(Mc[i5] / max(Mb_[i5], 1e-30)), n_R500_rhocrit=float(n[i5] / rc0),
            cs_max_kms=float(np.sqrt(np.max(n) * sinf)) / 1e3, Mc_rta_over_Mb=float(np.interp(rta, _r, Mc) / max(float(np.interp(rta, _r, Mb_)), 1e-30)))
    elif md == "ca":
        rta = float(pp["rta"]); rc0 = 3 * (70e3 / MPCE) ** 2 / (8 * math.pi * GE); sinf = (_LFX1["vs"] * 1e3) ** 2 / (100 * rc0); As = _LFX1["As"] * _a0
        inside = _r < rta; Mc = np.zeros_like(_r); n = np.zeros_like(_r); pol = np.zeros_like(_r); _rq = np.where(_r > 0, _r, np.inf)   # r = 0 node: no field there
        lawg = lambda S: 0.5 * S + np.sqrt(0.25 * S * S + _a0 * np.maximum(S, 0.0))
        for _it in range(200):
            gN = GE * (Mb_ + Mc) / _rq ** 2; g = lawg(np.maximum(gN - pol, 0.0))
            # Phi(r_ta) - Phi(r) = int_r^rta g dr (trapezoid on the grid, rta interpolated)
            seg = 0.5 * (g[1:] + g[:-1]) * np.diff(_r); cum = np.concatenate([[0.0], np.cumsum(seg)])
            Pta = float(np.interp(rta, _r, cum)); dPhi = np.where(inside, Pta - cum, 0.0)
            y4 = (g / As) ** 4; s = sinf * y4 / (1 + y4); sp_ = sinf * 2 * y4 / (1 + y4) ** 2 / np.maximum(g * g, 1e-300)   # ds/d(A^2)
            ncap = 3 * As / (4 * math.pi * GE * _rq)                            # soft core at the field's null: its own field would exceed A_s and stiffen it (DEPARTURES D1)
            n_new = np.where(inside & (_r > 0), np.minimum(dPhi / np.maximum(s, 1e-300), ncap), 0.0)
            pol_new = 4 * math.pi * GE * n_new ** 2 * sp_ * g                    # mu(g) g + 4 pi G n^2 s'(A^2) g = G M / r^2 (hsx3.py, sympy)
            dm = 4 * math.pi * _r ** 2 * n_new; Mc_new = np.concatenate([[0.0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(_r))])
            dif = float(np.max(np.abs(Mc_new - Mc) / np.maximum(Mb_ + Mc_new, 1e-30)))
            Mc = 0.5 * Mc + 0.5 * Mc_new; pol = 0.5 * pol + 0.5 * pol_new; n = n_new
            if dif < 1e-7 and _it > 5: break
        gN = GE * (Mb_ + Mc) / _rq ** 2; g = lawg(np.maximum(gN - pol, 0.0))
        extra = _r ** 2 * g / GE - Mb_; cold = np.maximum.accumulate(np.maximum(extra, 0.0))
        W_ = np.maximum(g / np.maximum(gN, 1e-300) - 1, 1e-6); al = 2 * W_ / (1 + W_)
        y4 = (g / As) ** 4; sp_ = sinf * 2 * y4 / (1 + y4) ** 2 / np.maximum(g * g, 1e-300)
        dsp = 2 * sinf * y4 * (1 - 3 * y4) / ((1 + y4) ** 3 * np.maximum(g ** 4, 1e-300))   # s'' = d^2 s/d(A^2)^2 (hsx3.py, sympy)
        dT = 8 * math.pi * GE * n ** 2 * sp_; dL = 8 * math.pi * GE * n ** 2 * np.maximum(sp_ + 2 * g * g * dsp, 0.0)   # loss of alpha, transverse / longitudinal
        cs = np.sqrt(np.maximum(n * sinf * y4 / (1 + y4), 0.0)); capped = (n >= 0.999 * 3 * As / (4 * math.pi * GE * _rq)) & inside & (_r > 0)
        dmc = 4 * math.pi * _r ** 2 * np.where(capped, n, 0.0); Mcap = float(np.sum(0.5 * (dmc[1:] + dmc[:-1]) * np.diff(_r)))
        i5 = int(np.searchsorted(_r, float(pp["R500"]) * MPCE)); i5 = min(i5, len(_r) - 1)
        HSX3_LOG["%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(z=float(z), rta_mpc=rta / MPCE, R500_mpc=float(pp["R500"]), it=_it, conv=dif,
            Mc_R500_over_Mb=float(Mc[i5] / max(Mb_[i5], 1e-30)), Mc_rta_over_Mb=float(np.interp(rta, _r, Mc) / max(float(np.interp(rta, _r, Mb_)), 1e-30)),
            n_R500_rhocrit=float(n[i5] / rc0), RT_max=float(np.max(np.where(inside, dT / al, 0.0))), RL_max=float(np.max(np.where(inside, dL / al, 0.0))),
            cs_max_kms=float(np.max(cs)) / 1e3, Mcap_over_Mb500=Mcap / max(float(Mb_[i5]), 1e-30), pol_over_gN_max=float(np.max(np.where(inside, pol / np.maximum(gN, 1e-300), 0.0))))
    else:
        cold = np.maximum.accumulate(np.maximum(Mt - pp["Mb"], 0.0))
'''
HDR = 'HSX3_LOG = {}\nimport atexit as _hsx3_ae\n_hsx3_ae.register(lambda: json.dump(HSX3_LOG, open(_LFX1["log"], "w")) if _LFX1.get("log") else None)\n'
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, INJ); d = HDR + d
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
FG = NS["FG"]
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], log="", a0=A0)
VS = (500, 700, 1000, 1400, 2000, 2800, 4000) + (5657, 8000, 11314)   # the last three added after the first seven were seen (DEPARTURES D3)
JOBS = {"DL": (dict(BASE, mode="dl"), ("0.034",)), "PROF": (dict(BASE, mode="prof"), ("0.034",))}
for v in VS: JOBS[f"CAI{v}"] = (dict(BASE, mode="cai", vs=float(v)), ("0.034",))
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
def cellsf(R, foot):                                    # LFX1's cellsf, verbatim
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
def job(name, fs, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    if not run_ok: return None
    lg = os.path.join(CJ, f"log_{name}_{fs}.json"); cfg = dict(JOBS[name][0], log=lg)
    R = NS["run"](fs, "fs", xfile(cfg), NS["SH"])
    O = dict(job=name, fs=fs, cfg={k: v for k, v in cfg.items() if k != "log"}, cells={ft: cellsf(R, ft) for ft in FEET2},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    if os.path.exists(lg): O["clusters"] = json.load(open(lg)); os.remove(lg)
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
def Zof(O, ft): return {h: O["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH}
if __name__ == "__main__":
    if sys.argv[1:] != ["report"]:
        for n, (cfg, fss) in list(JOBS.items()):
            for fs in fss:
                t0 = time.time(); O = job(n, fs); print(f"[job {n} f* {fs}] canonical Z " + " ".join(f"{h} {v:+.3f}" for h, v in Zof(O, 'canonical').items()) + f" [{time.time() - t0:.0f} s]", flush=True)
        # second stage, fixed rule: the v_s of the scan with the smallest max |Z| over both footings and cells, repeated at f* 0.0615
        best = min(VS, key=lambda v: max(abs(z) for ft in FEET2 for z in Zof(job(f"CAI{v}", "0.034", False), ft).values()))
        JOBS[f"CAI{best}"] = (JOBS[f"CAI{best}"][0], ("0.034", "0.0615"))
        t0 = time.time(); O = job(f"CAI{best}", "0.0615"); print(f"[job CAI{best} f* 0.0615] canonical Z " + " ".join(f"{h} {v:+.3f}" for h, v in Zof(O, 'canonical').items()) + f" [{time.time() - t0:.0f} s]", flush=True)
    out = []; say = lambda s="": (print(s), out.append(s)); RES = dict(scan={}, control={}, best=None)
    say("HSX3 G13a: ZN4's G-OUT-M3 via LFX1's injection (DCS1's pattern). Line |Z| <= 2 in both h cells at some f*. Information only; adopts nothing.")
    d = job("DL", "0.034", False); RES["control"] = {ft: Zof(d, ft) for ft in FEET2}
    ref = {"canonical": -19.8982, "alt": -22.366}; okc = all(abs(Zof(d, ft)["h0672"] - ref[ft]) < 2e-3 for ft in FEET2)
    say("S1 control (dust in the law, DCS1's DL): " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in Zof(d, ft).items()) for ft in FEET2) + f" vs DCS1 -19.898 / -22.366 -> {'PASS' if okc else 'FAIL'}")
    RES["control"]["ok"] = okc
    say("C-a statics, INFORMATION ONLY (D2): constant stiffness s_inf = v_s^2/(100 rho_crit0) inside r_ta, n = (Phi(r_ta) - Phi)/s_inf, no key, no polarization (the key's health is graded in hsx3.py)")
    for v in VS:
        O = job(f"CAI{v}", "0.034", False)
        if O is None: continue
        cl = O.get("clusters", {}); row = {}
        for ft in FEET2:
            L = [q for k, q in cl.items() if k.startswith(ft + "|")]
            row[ft] = dict(Z=Zof(O, ft), passes=all(abs(z) <= 2 for z in Zof(O, ft).values()),
                           Mc_R500_over_Mb_median=float(np.median([q["Mc_R500_over_Mb"] for q in L])), n_R500_median=float(np.median([q["n_R500_rhocrit"] for q in L])),
                           cs_max_kms=float(max(q["cs_max_kms"] for q in L)), conv_max=float(max(q["conv"] for q in L)))
            ok_ = all(np.isfinite(z) and abs(z) < 1e3 for z in r["Z"].values()) and r["conv_max"] < 1e-6 if (r := row[ft]) else False
            if ok_: say(f"  v_s {v:5d} km/s [{ft:9s}] Z " + ", ".join(f"{h} {z:+.3f}" for h, z in r["Z"].items()) + f" -> {'PASS' if r['passes'] else 'fail'}; cold/M_b at R500 median {r['Mc_R500_over_Mb_median']:.3f}; "
                             f"n(R500) median {r['n_R500_median']:.1f} rho_crit; c_s max {r['cs_max_kms']:.0f} km/s; conv {r['conv_max']:.0e}")
            else: say(f"  v_s {v:5d} km/s [{ft:9s}] NO STATIC EQUILIBRIUM in some clusters (iteration did not converge, worst {r['conv_max']:.0e}; cold mass runs away); Z not meaningful -> fail")
        RES["scan"][v] = row
    best = [k for k in JOBS if JOBS[k][1] == ("0.034", "0.0615")]
    if best:
        b = best[0]; O = job(b, "0.0615", False); RES["best"] = dict(job=b, f0615={ft: Zof(O, ft) for ft in FEET2})
        say(f"  {b} at f* 0.0615: " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in Zof(O, ft).items()) for ft in FEET2))
    P = job("PROF", "0.034", False); RES["prof_n"] = len(P.get("clusters", {})); RES["prof_Z"] = {ft: Zof(P, ft) for ft in FEET2}
    say(f"PROF (bare law on the harness baryons; profiles logged for hsx3.py): {RES['prof_n']} cluster-cells; Z " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in Zof(P, ft).items()) for ft in FEET2) + " (DCS1 DL0 +4.759 canonical h0672)")
    json.dump(RES, open(os.path.join(HERE, "hsx3_g13a.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "hsx3_g13a.out"), "w").write("\n".join(out) + "\n")
