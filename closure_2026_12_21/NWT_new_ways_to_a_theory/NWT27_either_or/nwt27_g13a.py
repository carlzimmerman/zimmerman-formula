#!/usr/bin/env python3
"""NWT27 step 1, row G13a: ZN4's G-OUT-M3 (|Z| <= 2 in both h cells at f* 0.034) with the step at v_c, cluster by cluster (v_f from the baryons inside the
catalogue R500). NWT7's nwt7_g13a.py is exec'd read-only up to its cfg_of; every output and cache goes to this folder.
Arms <reading>_<v_c index or number>_<cold>[_swap]; reading L = 5.41 M_b(R200) on the harness's halo shape (sets the word), H = LFX1's gas-scaled halo.
    nice -n 10 python3 -B nwt27_g13a.py run ARM ...    (about 40 s to 2 min per arm; one small JSON each in cache/)
    python3 -B nwt27_g13a.py                           -> nwt27_g13a.json / .out (report; exit 0 iff the controls pass)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE0 = os.path.dirname(os.path.abspath(__file__)); S7 = os.path.join(HERE0, "..", "NWT7_capped_cold", "nwt7_g13a.py"); t = open(S7).read()
exec(compile(t[:t.index("def cfg_of(nm):")], S7, "exec"), globals()); assert HERE == HERE0
VC = {"canonical": (250, 300, 353, 425, 500), "alt": (250, 300, 372, 425, 500)}; COLD = ("none", "core30", "core100", "core300")
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float)
    c0_ = np.maximum(Mt, Mb_) - Mb_
    if _LFX1["amt"] == "L": c0_ = c0_ * 5.41 * float(np.interp(R200, _r, Mb_)) / float(np.interp(R200, _r, c0_))
    _v = (GE * float(np.interp(R5c, _r, Mb_)) * _a0) ** 0.25 / 1e3; _on = (_v < _LFX1["vc"][foot]) != _LFX1["swap"]
    sph = 4 * math.pi / 3 * _LFX1["rhow"] * _r ** 3
    _law = 0.5 * Mb_ + np.sqrt(0.25 * Mb_ * Mb_ + _a0 * _r ** 2 * Mb_ / GE)
    cold = np.maximum.accumulate(np.maximum((_law - Mb_ + np.minimum(c0_, sph)) if _on else c0_, 0.0))
    LFX1_LOG["NWT27|%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(v=_v, on=bool(_on), terc=int(T3M[pp["_i"]]), share=float(np.interp(R200, _r, c0_) / np.interp(R200, _r, Mb_)))
'''
def cfg_of(nm):
    rd, vc, cold, *sw = nm.split("_"); v = {f: (float(VC[f][int(vc)]) if len(vc) == 1 else 0.0 if vc == "zero" else 1e9) for f in FEET2}
    return dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, amt=rd, vc=v, swap=bool(sw), rhow=0.0 if cold == "none" else float(cold[4:]) * RC, log=os.path.join(CJ, "log_" + nm + ".json"))
CJ = os.path.join(HERE, "cache"); os.makedirs(CJ, exist_ok=True)
if sys.argv[1:2] == ["run"]:
    for nm in sys.argv[2:]:
        f = os.path.join(CJ, nm + ".json")
        if os.path.exists(f): continue
        t0 = time.time(); cfg = cfg_of(nm); R = NS["run"]("0.034", "fs", xfile(cfg), NS["SH"]); C_ = {ft: cellsf(R, ft) for ft in FEET2}; lg = json.load(open(cfg["log"])); os.remove(cfg["log"]); O = dict(keys={ft: {h: {k: v["Z"] for k, v in C_[ft][h].items()} for h in HH} for ft in FEET2}, clusters={})
        for ft in FEET2:
            q = [v for n, v in lg.items() if n.startswith("NWT27|" + ft + "|" + HH[0] + "|")]; O["clusters"][ft] = dict(n=len(q), on=sum(p["on"] for p in q), on_top=sum(p["on"] for p in q if p["terc"] == 2), v=sorted(round(p["v"], 1) for p in q), vtop=sorted(round(p["v"], 1) for p in q if p["terc"] == 2), share=float(np.median([p["share"] for p in q])))
        json.dump(O, open(f, "w"), default=float); print(nm, {ft: [round(O["keys"][ft][h]["G-OUT-M3"], 3) for h in HH] for ft in FEET2}, {ft: (O["clusters"][ft]["on"], O["clusters"][ft]["on_top"], O["clusters"][ft]["n"]) for ft in FEET2}, f"{time.time()-t0:.0f} s", flush=True)
    sys.exit(0)
out = []; say = lambda s="": (print(s), out.append(s)); RES = {}
say("NWT27 G13a. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Law side = clusters below v_c, (top mass tercile), of all")
for fn in sorted(os.listdir(CJ)):
    nm = fn[:-5]; O = json.load(open(os.path.join(CJ, fn))); RES[nm] = O
    for ft in FEET2:
        k, c = O["keys"][ft], O["clusters"][ft]; z = [k[h]["G-OUT-M3"] for h in HH]; bad = ", ".join(f"{a} {v:+.1f}" for a, v in k[HH[0]].items() if abs(v) > 2 and a != "G-OUT-M3")
        say(f"  {nm:18s} [{ft:9s}] Z " + " / ".join(f"{v:+.3f}" for v in z) + (" PASS" if max(map(abs, z)) <= 2 else " fail") + f"; law side {c['on']} ({c['on_top']}) of {c['n']}; cold share {c['share']:.2f}; other keys over 2: {bad or 'none'}")
ok = all(abs(RES["H_zero_none"]["keys"][ft][HH[0]]["G-OUT-M3"] + 1.0923) < 2e-3 for ft in FEET2) and all(abs(RES["L_inf_none"]["keys"][ft][HH[0]]["G-OUT-M3"] - v) < 2e-3 for ft, v in (("canonical", 4.7588), ("alt", 3.9870)))
v = {ft: np.array(RES["L_zero_none"]["clusters"][ft]["v"]) for ft in FEET2}; tp = {ft: np.array(RES["L_zero_none"]["clusters"][ft]["vtop"]) for ft in FEET2}
for ft in FEET2: say(f"[{ft}] law speeds of {len(v[ft])} clusters: min {v[ft].min():.0f}, 5/50/95 per cent " + " / ".join(f"{q:.0f}" for q in np.percentile(v[ft], (5, 50, 95))) + f"; top tercile from {tp[ft].min():.0f}; within 15 per cent of v_c " + ", ".join(f"{c}: {int((abs(v[ft]/c-1)<=.15).sum())} ({int((abs(tp[ft]/c-1)<=.15).sum())})" for c in VC[ft]))
say(f"controls: v_c = 0 with reading H equals LFX1's -1.0923, v_c = infinity equals the law alone +4.759 / +3.987: {'PASS' if ok else 'FAIL'}"); RES["controls_ok"] = ok
json.dump({k: v for k, v in RES.items()}, open(os.path.join(HERE, "nwt27_g13a.json"), "w"), default=float); open(os.path.join(HERE, "nwt27_g13a.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
