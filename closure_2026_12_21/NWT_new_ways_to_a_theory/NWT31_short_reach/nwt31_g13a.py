#!/usr/bin/env python3
"""NWT31 row G13a (|Z| <= 2 in both h cells at f* 0.034): NWT7's nwt7_g13a.py exec'd read-only up to its cfg_of, as NWT27 does; all caches here.
    nice -n 10 python3 -B nwt31_g13a.py KEY ...    KEY = arm:ruler:val:s:cf:con:hot, e.g. F:kpc:20:0.6:0.8:1:H ; one JSON each in cache/g13a_*.json
The lump keeps the harness's own edge, 2 R200 (DEPARTURES D1). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE0 = os.path.dirname(os.path.abspath(__file__)); S7 = os.path.join(HERE0, "..", "NWT7_capped_cold", "nwt7_g13a.py"); t = open(S7).read()
exec(compile(t[:t.index("def cfg_of(nm):")], S7, "exec"), globals()); assert HERE == HERE0
INJ = r'''    import sys as _s; _s.path.insert(0, _LFX1["here"]); import nwt31_lib as _N
    _S = dict(_LFX1["S"]); _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0) / MSUNE; _r = np.maximum(np.asarray(RM, float) / MPCE * 1e3, 1e-3)
    _c2 = c * _S["cf"]; _R2 = R200 / MPCE * 1e3; _sh = _N.mn(np.minimum(_r, rt / MPCE * 1e3) * _c2 / _R2) / _N.mn(_c2); _tot = _LFX1["mult"] * M200 / MSUNE
    _b = _S["s"] * _sh * (_N.FC * _tot if _LFX1["hot"] == "H" else 5.41 * float(np.interp(_R2, _r, Mb_)))
    _N.lump = lambda r_, Mbr_, M2_, z_, S_, rM_=None: _N.dress(np.interp(r_, _r, _b), r_, Mbr_, _R2 / _c2, S_, rM_)
    _Mt = _N.total(_r, lambda x_: np.interp(x_, _r, Mb_), float(np.interp(R5c / MPCE * 1e3, _r, Mb_)), None, 0.0, _S, foot)
    cold = np.maximum.accumulate(np.maximum(_Mt - Mb_, 0.0)) * MSUNE
    LFX1_LOG["NWT31|%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(share=float(np.interp(_R2, _r, _b) / np.interp(_R2, _r, Mb_)))
'''
CJ = os.path.join(HERE, "cache")
def run_key(k):
    a, ru, v, s, cf, con, hot = k.split(":"); fn = os.path.join(CJ, "g13a_" + k.replace(":", "_") + ("_M" if os.environ.get("NWT31_MUTATE") else "") + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    t0 = time.time(); S = dict(arm=a, ruler=ru, val=float(v), s=float(s), cf=float(cf), con=con == "1"); cfg = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=A0, S=S, hot=hot, here=HERE, log=fn + ".log")
    R = NS["run"]("0.034", "fs", xfile(cfg), NS["SH"]); C_ = {ft: cellsf(R, ft) for ft in FEET2}; lg = json.load(open(cfg["log"])); os.remove(cfg["log"])
    O = dict(Z={ft: [C_[ft][h]["G-OUT-M3"]["Z"] for h in HH] for ft in FEET2}, keys={ft: {q: v["Z"] for q, v in C_[ft][HH[0]].items()} for ft in FEET2}, share=float(np.median([q["share"] for q in lg.values() if "share" in q]))); json.dump(O, open(fn, "w"), default=float); print(k, {ft: [round(z, 2) for z in O["Z"][ft]] for ft in FEET2}, f"share {O['share']:.2f} {time.time() - t0:.0f} s", flush=True); return O
if __name__ == "__main__": [run_key(k) for k in sys.argv[1:]]
