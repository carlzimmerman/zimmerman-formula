#!/usr/bin/env python3
"""RVL1 G13a (FROZEN_CRITERIA.md section 6): MOG and emergent gravity on LFX1's G13a injection, read-only.
LFX1's lfx1_g13a.py is exec'd up to its job table (its HERE becomes this folder, so nothing is written into LFX1's
folder); its DEF (LCDM's cold-mass function) is reused and two rival modes are added after its 'zero' line:
  mog: cold = running max of max(M_b(<r) [alpha - alpha (1 + mu r) e^(-mu r)], 0)   (alpha 8.89, mu 0.042 / kpc)
  eg : cold = running max of M_D(r), M_D^2 = c H0 r^2 / (6 G) d(M_b r)/dr, H0 = 100 h of the h cell
Jobs: OFF (K0 vs ZN4), PRI at f* 0.034 (K0 vs LFX1's LCDM -1.092), MOG and EG at both f*, MOGA0 (MUTATE: alpha 0).
    nice -n 15 python3 -B rvl1_g13a.py          # jobs (cached in cache_g13a/), then the report
    python3 -B rvl1_g13a.py report               # report from the cache
Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g13a.py")
src = open(LFX).read(); cut = src.index('CJ = os.path.join(HERE, "cache_g13a")')
NS = {"__file__": os.path.abspath(__file__), "__name__": "lfx1_g13a_exec"}   # the grader re-runs this file with --worker
exec(compile(src[:cut], LFX, "exec"), NS)
np = NS["np"]; HH = NS["HH"]; FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")
ZLINE = '    if md == "zero": return lambda r: np.zeros_like(np.asarray(r, float))\n'
RIVAL = ZLINE + r'''    if md in ("mog", "eg", "mognull"):
        Mb = np.asarray(pp["Mb"], float)
        if md == "mognull":                                   # D4: light sees the metric's G = G_N (1 + alpha) at every r; no vector Yukawa
            extra = _LFX1["alpha"] * Mb
        elif md == "mog":
            mu = _LFX1["mu_per_kpc"] / (MPCE / 1e3); al = _LFX1["alpha"]
            extra = Mb * (al - al * (1 + mu * RM) * np.exp(-mu * RM))
        else:
            hh = float(NX["HV"][pp["_hk"]]); H0s = 100 * hh * 1e3 / MPCE; CL = 2.99792458e8
            dX = np.gradient(Mb * RM, RM); extra = np.sqrt(np.maximum(CL * H0s * RM ** 2 / (6 * GE) * dX, 0.0))
        cold = np.maximum.accumulate(np.maximum(extra, 0.0))
        return lambda r: np.interp(np.asarray(r, float), RM, cold)
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ZLINE) == 1; d = d.replace(ZLINE, RIVAL)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
FG = NS["FG"]
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], log="", alpha=8.89, mu_per_kpc=0.042)
def cellsf(R, foot):                                    # LFX1's cellsf, verbatim
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
JOBS = {"OFF": (dict(BASE, mode="off"), FSS), "PRI": (dict(BASE), ("0.034",)),
        "MOG": (dict(BASE, mode="mog"), FSS), "EG": (dict(BASE, mode="eg"), FSS), "MOGA0": (dict(BASE, mode="mog", alpha=0.0), ("0.034",)), "MOGNULL": (dict(BASE, mode="mognull"), FSS)}
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
def job(name, fs, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    if not run_ok: return None
    cfg = JOBS[name][0]; R = NS["run"](fs, "fs", xfile(cfg), NS["SH"])
    O = dict(job=name, fs=fs, cfg=cfg, cells={ft: cellsf(R, ft) for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    import time
    if sys.argv[1:] != ["report"]:
        for n, (cfg, fss) in JOBS.items():
            for fs in fss:
                t0 = time.time(); O = job(n, fs); c = O["cells"]["canonical"]
                print(f"[job {n} f* {fs}] canonical G-OUT-M3 Z " + " ".join(f"{h} {c[h]['G-OUT-M3']['Z']:+.4f}" for h in HH) + f" [{time.time() - t0:.0f} s]", flush=True)
    J = {(n, fs): job(n, fs, run_ok=False) for n, (c, fss) in JOBS.items() for fs in fss}
    if any(v is None for v in J.values()): raise SystemExit("jobs missing")
    out = []; say = lambda s="": (print(s), out.append(s))
    say("RVL1 G13a: ZN4's G-OUT-M3 via LFX1's injection; MOG (alpha 8.89, mu 0.042/kpc) and EG (Verlinde, H0 = 100 h of the h cell). kappa = 1/2 FITTED; adopts nothing.")
    Z4 = json.load(open(os.path.join(NS["ZN4D"], "zn4_results.json")))["runs"]; k0 = 0.0
    for fs in FSS:
        C4 = Z4[f"f* {fs}, gas +0.005"]["cells"]; C = J[("OFF", fs)]["cells"]["canonical"]
        k0 = max(k0, max(abs(C[h]["G-OUT-M3"]["Z"] - C4[h]["G-OUT-M3"]["Z"]) for h in HH))
    lf = json.load(open(os.path.join(os.path.dirname(LFX), "lfx1_g13a.json")))["cells"]["PRI|0.034"]["canonical"]["h0672"]["G-OUT-M3"]["Z"]
    pri = J[("PRI", "0.034")]["cells"]["canonical"]["h0672"]["G-OUT-M3"]["Z"]
    K0 = dict(off_vs_zn4=k0, off_ok=k0 <= 1e-9, lcdm_pri=pri, lfx1_pri=lf, lcdm_ok=abs(pri - lf) <= 1e-3)
    say(f"K0: injection off vs ZN4 max |dZ| {k0:.1e} -> {'PASS' if K0['off_ok'] else 'FAIL'}; LCDM primary {pri:+.4f} vs LFX1 {lf:+.4f} -> {'PASS' if K0['lcdm_ok'] else 'FAIL'}")
    W = {}; Zt = {}
    for n in ("MOG", "MOGNULL", "EG"):
        W[n] = {}; Zt[n] = {}
        for ft in FEET2:
            Zt[n][ft] = {fs: {h: J[(n, fs)]["cells"][ft][h]["G-OUT-M3"] for h in HH} for fs in FSS}
            pas = {fs: all(abs(Zt[n][ft][fs][h]["Z"]) <= 2 for h in HH) for fs in FSS}
            W[n][ft] = "PASSES" if any(pas.values()) else "FAILS"
            say(f"  {n} {ft}: " + "; ".join(f"f* {fs}: " + ", ".join(f"{h} Z {Zt[n][ft][fs][h]['Z']:+.3f} (A {Zt[n][ft][fs][h]['meas']:.4f} pred {Zt[n][ft][fs][h]['pred']:.4f})" for h in HH) for fs in FSS) + f" -> {W[n][ft]}")
            say(f"    other keys f* 0.034 h0672: " + "; ".join(f"{k} {v['Z']:+.2f}" for k, v in J[(n, '0.034')]['cells'][ft]['h0672'].items()))
    m0 = J[("MOGA0", "0.034")]["cells"]["canonical"]["h0672"]["G-OUT-M3"]["pred"]
    z0 = [v["pred"] for v in [json.load(open(os.path.join(os.path.dirname(LFX), "cache_g13a", "ZERO_0.034.json")))["cells"]["canonical"]["h0672"]["G-OUT-M3"]]][0]
    MUT = dict(mog_alpha0_pred=m0, zero_path_pred=z0, ok=abs(m0 / z0 - 1) <= 1e-9)
    say(f"MUTATE: MOG alpha 0 pred {m0:.6f} vs LFX1's zero-mass path {z0:.6f} -> {'PASS' if MUT['ok'] else 'FAIL'}")
    json.dump(dict(K0=K0, words=W, Z=Zt, MUTATE=MUT), open(os.path.join(HERE, "rvl1_g13a.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rvl1_g13a.out"), "w").write("\n".join(out) + "\n")
