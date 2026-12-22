#!/usr/bin/env python3
"""NWT4 G13a: the cold share held at no more than the wall density rho_w, read by the law, in ZN4's G-OUT-M3 grader.
HSX3's hsx3_g13a.py is exec'd read-only up to its injection (its HERE becomes this folder); only the mass profile differs.
Arms: dl (S1 control, DCS1's dust); law (no share); ball<rho_w> (all the share at rho_w); core<rho_w> (min of the dust profile and the
rho_w sphere). rho_w in units of rho_crit0 (h 0.674). cold0 = max(M_NFW, M_b) - M_b, so rho_w -> infinity returns dl exactly.
    nice -n 10 python3 -B nwt4_g13a.py run 0 2     # half of the jobs (index mod 2)
    python3 -B nwt4_g13a.py                        # report -> nwt4_g13a.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3_g13a.py")
h3src = open(H3).read(); a = h3src.index("import json, math, os, sys, time"); b = h3src.index("INJ = r'''")
exec(compile(h3src[a:b], H3, "exec"), globals())
RHOW = (3, 10, 30, 100, 300, 665, 2000)
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float)
    c0_ = np.maximum(Mt, Mb_) - Mb_; sph = 4 * math.pi / 3 * _LFX1["rhow"] * _r ** 3
    Mc_ = {"dl": c0_, "law": 0.0 * c0_, "ball": np.minimum(np.max(c0_), sph), "core": np.minimum(c0_, sph)}[md]
    Mtot = Mb_ + Mc_; extra = 0.5 * Mtot + np.sqrt(0.25 * Mtot * Mtot + _a0 * _r ** 2 * Mtot / GE) - Mb_
    cold = np.maximum.accumulate(np.maximum(extra, 0.0))
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, INJ)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
s2 = h3src[h3src.index("def cellsf(R, foot):"):h3src.index("def job(name, fs")]; exec(compile(s2, H3, "exec"), globals())
FG = NS["FG"]; RC = 3 * (67.4e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * 6.6743e-11)
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, rhow=0.0)
JOBS = {"dl": dict(BASE, mode="dl"), "law": dict(BASE, mode="law")}
for w in RHOW:
    for m in ("ball", "core"): JOBS[f"{m}{w}"] = dict(BASE, mode=m, rhow=w * RC)
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
if sys.argv[1:2] == ["run"]:
    k, n = int(sys.argv[2]), int(sys.argv[3])
    for i, (nm, cfg) in enumerate(JOBS.items()):
        f = os.path.join(CJ, nm + ".json")
        if i % n != k or os.path.exists(f): continue
        t0 = time.time(); R = NS["run"]("0.034", "fs", xfile(cfg), NS["SH"]); O = {ft: {h: cellsf(R, ft)[h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET2}
        json.dump(O, open(f, "w"), default=float); print(nm, O, f"{time.time() - t0:.0f} s", flush=True)
    sys.exit(0)
out = []; say = lambda s="": (print(s), out.append(s)); RES = {}
say("NWT4 G13a: ZN4's G-OUT-M3, |Z| <= 2 in both h cells at f* 0.034. Information only; footings never pooled.")
for nm in JOBS:
    O = json.load(open(os.path.join(CJ, nm + ".json"))); RES[nm] = O
    say(f"  {nm:9s} " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in O[ft].items()) + (" PASS" if all(abs(z) <= 2 for z in O[ft].values()) else " fail") for ft in FEET2))
ref = {"dl": {"canonical": -19.8982, "alt": -22.366}, "law": {"canonical": 4.759, "alt": 3.987}}
ok = all(abs(RES[n][ft]["h0672"] - ref[n][ft]) < 2e-3 for n in ref for ft in FEET2); say(f"controls dl and law equal HSX3's stored values: {'PASS' if ok else 'FAIL'}")
RES["controls_ok"] = ok; json.dump(RES, open(os.path.join(HERE, "nwt4_g13a.json"), "w"), indent=1); open(os.path.join(HERE, "nwt4_g13a.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
