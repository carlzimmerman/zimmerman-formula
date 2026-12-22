#!/usr/bin/env python3
"""NWT14 G13a: is there a cold amount at cluster masses that passes ZN4's G-OUT-M3 (|Z| <= 2, both h cells, f* 0.034)? Loaded as nwt4_g13a.py does.
Layout: a ball of density w rho_crit0 holding at most 5.41 x the baryons inside the fair-share radius (the harness's own rta), nothing beyond it.
Arms: A<w> (the law reads baryons + cold), B<w> (the law reads baryons, cold added as Newton says), law (no cold; control), dl / db (DCS1's dust; control).
    nice -n 10 python3 -B nwt14_g13a.py run    then    python3 -B nwt14_g13a.py   -> nwt14_g13a.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3_g13a.py")
h3src = open(H3).read(); a = h3src.index("import json, math, os, sys, time"); b = h3src.index("INJ = r'''")
exec(compile(h3src[a:b], H3, "exec"), globals())
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float); c0_ = np.maximum(Mt, Mb_) - Mb_
    _law = lambda M_: 0.5 * M_ + np.sqrt(0.25 * M_ * M_ + _a0 * _r ** 2 * M_ / GE)
    Mc_ = np.minimum(5.41 * float(np.interp(float(pp["rta"]), _r, Mb_)), 4 * math.pi / 3 * _LFX1["rhow"] * _r ** 3)
    extra = {"A": _law(Mb_ + Mc_), "B": _law(Mb_) + Mc_, "law": _law(Mb_), "dl": _law(Mb_ + c0_), "db": _law(Mb_) + c0_}[md] - Mb_
    cold = np.maximum.accumulate(np.maximum(extra, 0.0))
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, INJ)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
s2 = h3src[h3src.index("def cellsf(R, foot):"):h3src.index("def job(name, fs")]; exec(compile(s2, H3, "exec"), globals())
FG = NS["FG"]; RC = 3 * (67.4e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * 6.6743e-11)
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, rhow=0.0)
JOBS = {"law": dict(BASE, mode="law"), "dl": dict(BASE, mode="dl"), "db": dict(BASE, mode="db")}
for nm in ("A30", "B30", "B60"): JOBS[nm] = dict(BASE, mode=nm[0], rhow=int(nm[1:]) * RC)      # B60 was added when B30 was seen to be too thin (DEPARTURES D3)
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
if sys.argv[1:2] == ["run"]:
    for nm in (sys.argv[2:] or list(JOBS)):
        f = os.path.join(CJ, nm + ".json")
        if os.path.exists(f): continue
        t0 = time.time(); R = NS["run"]("0.034", "fs", xfile(JOBS[nm]), NS["SH"]); O = {ft: {h: cellsf(R, ft)[h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET2}
        json.dump(O, open(f, "w"), default=float); print(nm, O, f"{time.time() - t0:.0f} s", flush=True)
    sys.exit(0)
out = []; say = lambda s="": (print(s), out.append(s)); RES = {}
say("NWT14 G13a: ZN4's G-OUT-M3, |Z| <= 2 in both h cells at f* 0.034; a ball of w rho_crit0 with at most 5.41 M_b, nothing beyond r_ta. Information only; footings never pooled.")
for nm in JOBS:
    f = os.path.join(CJ, nm + ".json")
    if not os.path.exists(f): continue
    O = json.load(open(f)); RES[nm] = O
    say(f"  {nm:4s} " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in O[ft].items()) + (" PASS" if all(abs(z) <= 2 for z in O[ft].values()) else " fail") for ft in FEET2))
ref = {"dl": (-19.8982, -22.366), "law": (4.759, 3.987), "db": (-8.29, -9.08)}
ok = all(n in RES and abs(RES[n][ft]["h0672"] - ref[n][i]) < 6e-3 for n in ref for i, ft in enumerate(FEET2)); say(f"controls law, dl, db equal the stored values: {'PASS' if ok else 'FAIL'}")
RES["controls_ok"] = ok; json.dump(RES, open(os.path.join(HERE, "nwt14_g13a.json"), "w"), indent=1); open(os.path.join(HERE, "nwt14_g13a.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
