#!/usr/bin/env python3
"""EGA1 G13a (FROZEN_CRITERIA.md section 4): ZN4's G-OUT-M3 through LFX1's injection, as RVL1's rvl1_g13a.py drives it,
read-only. Letter: form B's clusters are on the hot branch (rule 5), so members V and VA inherit form B's Z (the OFF
job, = ZN4). Beside (information, not a word for form B): the law acting on the baryons with no cold share:
  blaw : P (P + g_N) = a0 g_N                 (form B's law, no slope term)
  vlaw : P (P + g_N) = a0 X, X = G d(M_b r)/dr / r^2   (member V)
  valaw: P = P_B(g_N) - (k/2) sqrt(a0 g_N) - (r/2) d[k sqrt(a0 X)]/dr, k = -2 sqrt 2   (member VA)
  eg   : RVL1's EG mode, verbatim (K1)
a0 = the record's per footing (9.3603e-11 / 1.1312e-10; D1); EG keeps H0 = 100 h of the h cell. cold = running max of max(r^2 P / G, 0) (RVL1's convention for EG).
    nice -n 15 python3 -B ega1_g13a.py   |   python3 -B ega1_g13a.py report
Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g13a.py")
RVL = os.path.join(REPO, "closure_2026_12_09", "RVL1_rival_theories_card")
src = open(LFX).read(); cut = src.index('CJ = os.path.join(HERE, "cache_g13a")')
NS = {"__file__": os.path.abspath(__file__), "__name__": "lfx1_g13a_exec"}
exec(compile(src[:cut], LFX, "exec"), NS)
np = NS["np"]; HH = NS["HH"]; FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")
ZLINE = '    if md == "zero": return lambda r: np.zeros_like(np.asarray(r, float))\n'
RIVAL = ZLINE + r'''    if md in ("eg", "blaw", "vlaw", "valaw"):
        Mb = np.asarray(pp["Mb"], float)
        hh = float(NX["HV"][pp["_hk"]]); H0s = 100 * hh * 1e3 / MPCE; CL = 2.99792458e8
        if md == "eg":
            dX = np.gradient(Mb * RM, RM); extra = np.sqrt(np.maximum(CL * H0s * RM ** 2 / (6 * GE) * dX, 0.0))
        else:
            a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[foot]; gN = GE * Mb / RM ** 2   # the record's a0 per footing (DEPARTURES D1)
            X = np.maximum(GE * np.gradient(Mb * RM, RM) / RM ** 2, 0.0) if md != "blaw" else gN
            if md == "valaw":
                k = -2 * math.sqrt(2.0); PB = 0.5 * (-gN + np.sqrt(gN * gN + 4 * a0 * gN))
                P = PB - 0.5 * k * np.sqrt(a0 * gN) - 0.5 * RM * np.gradient(k * np.sqrt(a0 * X), RM)
            else:
                P = 0.5 * (-gN + np.sqrt(gN * gN + 4 * a0 * X))
            extra = RM ** 2 * P / GE
        cold = np.maximum.accumulate(np.maximum(extra, 0.0))
        return lambda r: np.interp(np.asarray(r, float), RM, cold)
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ZLINE) == 1; d = d.replace(ZLINE, RIVAL)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
FG = NS["FG"]
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]])
def cellsf(R, foot):                                    # LFX1's cellsf, verbatim
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
JOBS = {"EG": (dict(BASE, mode="eg"), ("0.034",)), "BLAW": (dict(BASE, mode="blaw"), FSS),
        "VLAW": (dict(BASE, mode="vlaw"), FSS), "VALAW": (dict(BASE, mode="valaw"), FSS)}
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
    say("EGA1 G13a: ZN4's G-OUT-M3 via LFX1's injection (RVL1's drive). Letter: V and VA inherit form B's hot-branch Z (rule 5). Beside: the law on baryons, no cold share. kappa = 1/2 FITTED; adopts nothing.")
    RV = {fs: json.load(open(os.path.join(RVL, "cache_g13a", f"{n}_{fs}.json"))) for n, fs in (("EG", "0.034"),)}
    OFF = {fs: json.load(open(os.path.join(RVL, "cache_g13a", f"OFF_{fs}.json"))) for fs in FSS}
    k1 = max(abs(J[("EG", "0.034")]["cells"][ft][h][k]["Z"] - RV["0.034"]["cells"][ft][h][k]["Z"]) for ft in FEET2 for h in HH for k in RV["0.034"]["cells"][ft][h])
    K1 = dict(max_abs_dZ_vs_RVL1=k1, pass_=k1 <= 1e-9)
    say(f"K1: this lane's EG job vs RVL1's cached EG, every key, both footings: max |dZ| {k1:.1e} -> {'PASS' if K1['pass_'] else 'FAIL'}")
    letter = {ft: {fs: {h: OFF[fs]["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH} for fs in FSS} for ft in FEET2}
    for ft in FEET2: say(f"  letter (form B hot branch, = V = VA) {ft}: " + "; ".join(f"f* {fs}: " + ", ".join(f"{h} {letter[ft][fs][h]:+.3f}" for h in HH) for fs in FSS))
    W = {}; Zt = {}
    for n in ("BLAW", "VLAW", "VALAW"):
        W[n] = {}; Zt[n] = {}
        for ft in FEET2:
            Zt[n][ft] = {fs: {h: J[(n, fs)]["cells"][ft][h]["G-OUT-M3"] for h in HH} for fs in FSS}
            pas = {fs: all(abs(Zt[n][ft][fs][h]["Z"]) <= 2 for h in HH) for fs in FSS}
            W[n][ft] = "PASSES" if any(pas.values()) else "FAILS"
            say(f"  {n} {ft}: " + "; ".join(f"f* {fs}: " + ", ".join(f"{h} Z {Zt[n][ft][fs][h]['Z']:+.3f} (A {Zt[n][ft][fs][h]['meas']:.4f} pred {Zt[n][ft][fs][h]['pred']:.4f})" for h in HH) for fs in FSS) + f" -> {W[n][ft]} (beside)")
            say(f"    other keys f* 0.034 h0672: " + "; ".join(f"{k} {v['Z']:+.2f}" for k, v in J[(n, '0.034')]['cells'][ft]['h0672'].items()))
    rat = {ft: J[("VLAW", "0.034")]["cells"][ft]["h0672"]["G-OUT-M3"]["pred"] / J[("BLAW", "0.034")]["cells"][ft]["h0672"]["G-OUT-M3"]["pred"] for ft in FEET2}
    say("  slope term alone (VLAW / BLAW predicted G-OUT-M3 amplitude, f* 0.034 h0672): " + ", ".join(f"{ft} {v:.4f}" for ft, v in rat.items()))
    json.dump(dict(K1=K1, letter=letter, words_beside=W, Z=Zt, slope_ratio=rat), open(os.path.join(HERE, "ega1_g13a.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ega1_g13a.out"), "w").write("\n".join(out) + "\n")
