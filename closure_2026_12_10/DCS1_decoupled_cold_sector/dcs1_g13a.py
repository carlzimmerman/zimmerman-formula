#!/usr/bin/env python3
"""DCS1 G13a (FROZEN_CRITERIA.md section 3): the decoupled cold sector on ZN4's G-OUT-M3 via LFX1's injection, read-only.
LFX1's lfx1_g13a.py is exec'd up to its job table, as RVL1's rvl1_g13a.py does (its HERE becomes this folder, so nothing
is written into LFX1's folder); LFX1's LCDM halo (M_tot) is the dust's total profile, and two modes are added:
  dl : L-all  M_eff = M_tot nu(G M_tot / (r^2 a0)),          cold = running max of max(M_eff - M_b, 0)
  db : L-bar  cold = M_b (nu(G M_b / (r^2 a0)) - 1) + (M_tot - M_b), running max, >= 0
  dl0: MUTATE (dust mass x 0 inside L-all): M_tot -> M_b, i.e. the bare algebraic law on the harness's baryons
nu(y) = 1/2 + sqrt(1/4 + 1/y); a0 per footing (canonical 9.3603e-11, alt 1.1312e-10 m/s^2).
Jobs: PRI (K0 vs LFX1's LCDM -1.092 at f* 0.034, h0672), DL and DB at both f*, DL0 at f* 0.034.
    nice -n 15 python3 -B dcs1_g13a.py        # jobs (cached in cache_g13a/), then the report
    python3 -B dcs1_g13a.py report             # report from the cache
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g13a.py")
src = open(LFX).read(); cut = src.index('CJ = os.path.join(HERE, "cache_g13a")')
NS = {"__file__": os.path.abspath(__file__), "__name__": "lfx1_g13a_exec"}
exec(compile(src[:cut], LFX, "exec"), NS)
np = NS["np"]; HH = NS["HH"]; FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
ANCHOR = '    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)\n    cold = np.maximum.accumulate(np.maximum(Mt - pp["Mb"], 0.0))\n'
DCS = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    if md in ("dl", "db", "dl0", "dlu", "dbu"):
        _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float)
        _law = lambda M_: 0.5 * M_ + np.sqrt(0.25 * M_ * M_ + _a0 * _r ** 2 * M_ / GE)   # M nu(G M/(r^2 a0)), overflow-safe (D5)
        Mtot = np.maximum(Mt, Mb_) if md != "dl0" else Mb_
        if md in ("dl", "dl0", "dlu"): extra = _law(Mtot) - Mb_
        else: extra = (_law(Mb_) - Mb_) + (np.maximum(Mt, Mb_) - Mb_)
        if md in ("dlu", "dbu"):                                   # information: the law flat beyond r_ta (FXG11 Model U convention)
            _ita = int(np.searchsorted(_r, float(pp["rta"]))); _ita = min(max(_ita, 1), len(_r) - 1)
            _Mout = np.maximum(Mt, Mb_) - Mb_ if md == "dbu" else 0.0
            extra = np.where(_r <= _r[_ita], extra, (extra[_ita] - (np.maximum(Mt, Mb_) - Mb_)[_ita] if md == "dbu" else extra[_ita] - (Mtot - Mb_)[_ita]) + (np.maximum(Mt, Mb_) - Mb_))
        cold = np.maximum.accumulate(np.maximum(extra, 0.0))
    else:
        cold = np.maximum.accumulate(np.maximum(Mt - pp["Mb"], 0.0))
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, DCS)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
FG = NS["FG"]
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], log="", a0=A0)
def cellsf(R, foot):                                    # LFX1's cellsf, verbatim
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
JOBS = {"PRI": (dict(BASE), ("0.034",)), "DL": (dict(BASE, mode="dl"), FSS), "DB": (dict(BASE, mode="db"), FSS),
        "DL0": (dict(BASE, mode="dl0"), ("0.034",)), "DLU": (dict(BASE, mode="dlu"), ("0.034",)), "DBU": (dict(BASE, mode="dbu"), ("0.034",))}
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
def job(name, fs, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    if not run_ok: return None
    cfg = JOBS[name][0]; R = NS["run"](fs, "fs", xfile(cfg), NS["SH"])
    O = dict(job=name, fs=fs, cfg={k: v for k, v in cfg.items()}, cells={ft: cellsf(R, ft) for ft in FEET2},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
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
    say("DCS1 G13a: ZN4's G-OUT-M3 via LFX1's injection; dust = LFX1's LCDM halo; the law on top (L-all DL, L-bar DB). Information only; adopts nothing.")
    lf = json.load(open(os.path.join(os.path.dirname(LFX), "lfx1_g13a.json")))["cells"]["PRI|0.034"]["canonical"]["h0672"]["G-OUT-M3"]["Z"]
    pri = J[("PRI", "0.034")]["cells"]["canonical"]["h0672"]["G-OUT-M3"]["Z"]
    K0 = dict(lcdm_pri=pri, lfx1_pri=lf, ok=abs(pri - lf) <= 1e-3)
    say(f"K0: LCDM primary {pri:+.4f} vs LFX1 {lf:+.4f} -> {'PASS' if K0['ok'] else 'FAIL'}")
    W = {}; Zt = {}
    for n in ("DL", "DB"):
        W[n] = {}; Zt[n] = {}
        for ft in FEET2:
            Zt[n][ft] = {fs: {h: J[(n, fs)]["cells"][ft][h]["G-OUT-M3"] for h in HH} for fs in FSS}
            pas = {fs: all(abs(Zt[n][ft][fs][h]["Z"]) <= 2 for h in HH) for fs in FSS}
            W[n][ft] = "PASSES" if any(pas.values()) else "FAILS"
            say(f"  {n} {ft}: " + "; ".join(f"f* {fs}: " + ", ".join(f"{h} Z {Zt[n][ft][fs][h]['Z']:+.3f} (A {Zt[n][ft][fs][h]['meas']:.4f} pred {Zt[n][ft][fs][h]['pred']:.4f})" for h in HH) for fs in FSS) + f" -> {W[n][ft]}")
            say(f"    other keys f* 0.034 h0672: " + "; ".join(f"{k} {v['Z']:+.2f}" for k, v in J[(n, '0.034')]['cells'][ft]['h0672'].items()))
            say(f"    X-COP (f* 0.034): mean {J[(n, '0.034')]['xcop'][ft]['mean']:+.3f} rms {J[(n, '0.034')]['xcop'][ft]['rms']:.3f}")
    # MUTATE: dust x 0 in L-all = the bare algebraic law on the harness's baryons; its prediction must differ from DL
    # and must not depend on the LCDM halo (checked against PRI-independent: DL0 pred vs DL pred, information).
    p0 = J[("DL0", "0.034")]["cells"]["canonical"]["h0672"]["G-OUT-M3"]; pd = J[("DL", "0.034")]["cells"]["canonical"]["h0672"]["G-OUT-M3"]
    MUT = dict(dl0_pred=p0["pred"], dl0_Z=p0["Z"], dl_pred=pd["pred"], dust_moves=abs(pd["pred"] / p0["pred"] - 1) > 1e-3)
    say(f"MUTATE dust x 0 (L-all): pred {p0['pred']:.6f} Z {p0['Z']:+.3f} vs DL pred {pd['pred']:.6f} -> dust moves the prediction: {MUT['dust_moves']}")
    INFO = {}
    for n in ("DLU", "DBU"):
        INFO[n] = {ft: {h: J[(n, "0.034")]["cells"][ft][h]["G-OUT-M3"] for h in HH} for ft in FEET2}
        for ft in FEET2:
            say(f"  info {n} (law flat beyond r_ta) {ft} f* 0.034: " + ", ".join(f"{h} Z {INFO[n][ft][h]['Z']:+.3f} (pred {INFO[n][ft][h]['pred']:.4f})" for h in HH)
                + "; G-IN-Mall " + f"{J[(n, '0.034')]['cells'][ft]['h0672']['G-IN-Mall']['Z']:+.2f}")
    json.dump(dict(K0=K0, words=W, Z=Zt, MUTATE=MUT, INFO=INFO), open(os.path.join(HERE, "dcs1_g13a.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "dcs1_g13a.out"), "w").write("\n".join(out) + "\n")
