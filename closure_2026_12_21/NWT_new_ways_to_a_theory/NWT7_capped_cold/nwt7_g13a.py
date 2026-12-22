#!/usr/bin/env python3
"""NWT7 G13a: ZN4's G-OUT-M3 (|Z| <= 2 in both h cells at f* 0.034) with M = M_law(M_b) + M_cold, the cold share capped at a wall density
rho_w and not read by the law. Loading exactly as NWT4's nwt4_g13a.py (HSX3's hsx3_g13a.py exec'd read-only up to its injection).
Arms (name[@f*]): db, law, core<w>, ball<w>; "phase<w>", "phaseball<w>": wall w (sigma/sigma_ref)^3 as in nwt7_g11a.py (cause C2);
"x" in front (xcore30) = the share is 5.41 M_b(R200 of the uncapped halo) instead of LFX1's gas-scaled halo (information).
One small JSON per arm in cache_g13a/. If the cache is missing, rebuild it from scratch with (about 40 s to 2 min per arm):
    nice -n 10 python3 -B nwt7_g13a.py run grid 0 2 &  nice -n 10 python3 -B nwt7_g13a.py run grid 1 2     # the frozen arms, in two halves
    nice -n 10 python3 -B nwt7_g13a.py run ARM ARM ...                                                      # scans, breaks, step 2
    python3 -B nwt7_g13a.py                                                                                 # report -> nwt7_g13a.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3_g13a.py")
h3src = open(H3).read(); a = h3src.index("import json, math, os, sys, time"); b = h3src.index("INJ = r'''")
exec(compile(h3src[a:b], H3, "exec"), globals())
RHOW = (3, 10, 30, 100, 300, 665, 2000)
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float)
    c0_ = np.maximum(Mt, Mb_) - Mb_; _law = 0.5 * Mb_ + np.sqrt(0.25 * Mb_ * Mb_ + _a0 * _r ** 2 * Mb_ / GE)
    _V2 = GE * float(np.interp(R200, _r, _law + c0_)) / R200
    if _LFX1["amt"] == "x": c0_ = c0_ * 5.41 * float(np.interp(R200, _r, Mb_)) / float(np.interp(R200, _r, c0_))
    w_ = _LFX1["rhow"] * ((_V2 / _LFX1["V2ref"][foot]) ** 1.5 if md.startswith("phase") else 1.0); sph = 4 * math.pi / 3 * w_ * _r ** 3
    Mc_ = c0_ if md == "db" else 0.0 * c0_ if md == "law" else np.minimum(np.max(c0_) if md.endswith("ball") else c0_, sph)
    cold = np.maximum.accumulate(np.maximum(_law + Mc_ - Mb_, 0.0))
    LFX1_LOG["NWT7|%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(z=float(z), terc=int(T3M[pp["_i"]]), w=w_, V=math.sqrt(_V2) / 1e3, R200=R200 / MPCE, share=float(np.interp(R200, _r, c0_) / np.interp(R200, _r, Mb_)), full=float(np.max(c0_) / MSUNE), rstar=(float(np.max(c0_)) / (4 * math.pi / 3 * w_)) ** (1 / 3) / MPCE if w_ else 0.0)
'''
def xfile(cfg):
    d = NS["DEF"] % dict(cfg=cfg); assert d.count(ANCHOR) == 1, "anchor"; d = d.replace(ANCHOR, INJ)
    return NS["GAS5"] + f"sub({NS['GC']!r}, {d!r} + {NS['GC']!r})\nsub({NS['OLD_CALL']!r}, {NS['NEW_CALL']!r})\n"
s2 = h3src[h3src.index("def cellsf(R, foot):"):h3src.index("def job(name, fs")]; exec(compile(s2, H3, "exec"), globals())
FG = NS["FG"]; GN, MPCm, MS = 6.6743e-11, 3.0856775814913673e22, 1.98847e30; RC = 3 * (67.4e3 / MPCm) ** 2 / (8 * math.pi * GN)
def v2ref(a0, X=5.41, Mb=10 ** 10.75, z=0.3):                              # the galaxy reference of nwt7_g11a.py: V^2 at R200, log M_b 10.75, h 0.7, z 0.3
    rc = 3 * (70e3 / MPCm) ** 2 * (0.315 * (1 + z) ** 3 + 0.685) / (8 * math.pi * GN); R = (3 * (1 + X) * Mb * MS / (800 * math.pi * rc)) ** (1 / 3)
    return GN * MS * (0.5 * Mb + math.sqrt(0.25 * Mb ** 2 + Mb * a0 * R * R / GN / MS) + X * Mb) / R
def cfg_of(nm):
    base = nm.split("@")[0]; amt = "x" if base[0] == "x" else ""; base = base[len(amt):]
    c = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, rhow=0.0, amt=amt, V2ref={f: v2ref(A0[f]) for f in FEET2}, log=os.path.join(CJ, "log_" + nm + ".json"))
    for k in ("phaseball", "phase", "core", "ball"):
        if base.startswith(k): return dict(c, mode=k, rhow=float(base[len(k):]) * RC)
    assert base in ("db", "law"); return dict(c, mode=base)
GRID = ["db", "law"] + [f"{m}{w}" for w in RHOW for m in ("ball", "core")]
CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
if sys.argv[1:2] == ["run"]:
    L = GRID[int(sys.argv[3])::int(sys.argv[4])] if sys.argv[2] == "grid" else sys.argv[2:]
    for nm in L:
        f = os.path.join(CJ, nm + ".json")
        if os.path.exists(f): continue
        t0 = time.time(); cfg = cfg_of(nm); fs = nm.split("@")[1] if "@" in nm else "0.034"; R = NS["run"](fs, "fs", xfile(cfg), NS["SH"]); C_ = {ft: cellsf(R, ft) for ft in FEET2}
        lg = json.load(open(cfg["log"])); os.remove(cfg["log"]); md = {ft: {k: float(np.median([q[k] for n, q in lg.items() if n.startswith("NWT7|" + ft + "|") and q["terc"] == max(p["terc"] for p in lg.values() if "terc" in p)])) for k in ("w", "V", "R200", "share", "full", "rstar", "z")} for ft in FEET2}
        for ft in FEET2: md[ft]["w"] /= RC
        O = dict(Z={ft: {h: C_[ft][h]["G-OUT-M3"]["Z"] for h in HH} for ft in FEET2}, keys={ft: {h: {k: v["Z"] for k, v in C_[ft][h].items()} for h in HH} for ft in FEET2}, top_tercile_median=md)
        json.dump(O, open(f, "w"), indent=0, default=float); print(nm, O["Z"], f"{time.time() - t0:.0f} s", flush=True)
    sys.exit(0)
out = []; say = lambda s="": (print(s), out.append(s)); RES = {}
say("NWT7 G13a: ZN4's G-OUT-M3, |Z| <= 2 in both h cells at f* 0.034; law on baryons only, cold added as Newton. Information only; footings never pooled.")
extra = sorted(f[:-5] for f in os.listdir(CJ) if f.endswith(".json") and not f.startswith("log_") and f[:-5] not in GRID)
for nm in GRID + extra:
    O = json.load(open(os.path.join(CJ, nm + ".json"))); RES[nm] = O; ks = [k for k in O["keys"]["canonical"][HH[0]] if k != "G-OUT-M3"]
    say(f"  {nm:14s} " + "; ".join(f"{ft} " + ", ".join(f"{h} {z:+.3f}" for h, z in O["Z"][ft].items()) + (" PASS" if all(abs(z) <= 2 for z in O["Z"][ft].values()) else " fail") + f" [other keys over 2: {', '.join(f'{k} {O['keys'][ft][HH[0]][k]:+.1f}' for k in ks if abs(O['keys'][ft][HH[0]][k]) > 2) or 'none'}]" for ft in FEET2))
ref = {"db": {"canonical": -8.286, "alt": -9.076}, "law": {"canonical": 4.759, "alt": 3.987}}
ok = all(abs(RES[n]["Z"][ft]["h0672"] - ref[n][ft]) < 2e-3 for n in ref for ft in FEET2); say(f"controls db and law equal DCS1's and HSX3's stored values: {'PASS' if ok else 'FAIL'}")
RES["controls_ok"] = ok; json.dump(RES, open(os.path.join(HERE, "nwt7_g13a.json"), "w"), indent=0); open(os.path.join(HERE, "nwt7_g13a.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
