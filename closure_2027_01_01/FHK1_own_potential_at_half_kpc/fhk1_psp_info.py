#!/usr/bin/env python3
"""FHK1 addendum A1: information-only data run of program P (NOT SOUND for this lane by sabotage S1; forms no word).

    python3 -I -B fhk1_psp_info.py DATA_DIR      -> fhk1_psp_info.out, fhk1_psp_info.json

Imports fhk1_psp.py unchanged. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv; sys.argv = [_argv[0], "import"]
s = importlib.util.spec_from_file_location("fhk1_psp", os.path.join(HERE, "fhk1_psp.py")); P = importlib.util.module_from_spec(s)
sys.modules["fhk1_psp"] = P; s.loader.exec_module(P)
sys.argv = _argv
np = P.np
say = P.say
LW, WC = (376.1, 4.6), 437.8
CAND = {"canonical": [448.9, 437.8, 440.5, 443.5], "alt": [455.5, 457.8, 446.7, 449.3]}


def main(data):
    t0 = time.time()
    say("FHK1 addendum A1: program P information run (NOT SOUND by S1; no word)")
    G = json.load(open(os.path.join(HERE, "fhk1_psp_gate.json"))); floor = G["floor"]
    M6 = P.load("mpd6_mod", os.path.join(P.MPD6, "mpd6.py")); K = M6.K
    T, k2, n0 = M6.read_rows(data)
    say(f" K3 (MPD6's file check): {'PASS' if k2 else 'FAIL'}")
    base = dict(zsun=0.0208, bias_mult=1.0)
    z, w, ncyl = P.data_arrays(T, K, base)
    say(f"BASE: stars in the cylinder {ncyl}; with single-star RV {len(z)}")
    B = P.measure(z, w, boot=20, seed=1)
    ev = B["delta"] >= 25 and not B["edge"] and B["nstars"] >= 30000
    say(f"   evaluable by the page's rule: {ev}")
    say("GIANTS")
    zg, wg, _ = P.data_arrays(T, K, base, tracer=True)
    g = P.measure(zg, wg); ng = g["nstars"]
    inwin = (np.abs(z) <= 0.7) & (np.abs(w) <= 45.0); zi, wi = z[inwin], w[inwin]
    subs = []
    for sd in (21, 22, 23, 24, 25):
        rng = np.random.default_rng(sd); idx = rng.choice(len(zi), size=ng, replace=False)
        say(f"SUBSAMPLE seed {sd}")
        subs.append(P.measure(zi[idx], wi[idx]))
    dg = g["phi500"] - B["phi500"]
    s_sub = math.sqrt(np.mean([(q["phi500"] - B["phi500"]) ** 2 for q in subs]))
    ti = math.sqrt(max(0.0, dg * dg - s_sub * s_sub))
    say(f"   (i) giants {g['phi500']:.1f} (edge {g['edge']}): raw shift {dg:+.1f}; subsamples " +
        ", ".join(f"{q['phi500']:.1f}" for q in subs) + f"; s_sub {s_sub:.1f}; shift / s_sub {dg / s_sub:+.2f}; (i) = {ti:.1f}")
    cells = {}
    for h in ("inner", "outer"):
        say(f"CELL {h}")
        zz, ww, _ = P.data_arrays(T, K, base, half=h); cells[h] = P.measure(zz, ww)
    tk = abs(cells["inner"]["phi500"] - cells["outer"]["phi500"]) / 2
    say(f"   (k) cells: inner {cells['inner']['phi500']:.1f} (edge {cells['inner']['edge']}), outer {cells['outer']['phi500']:.1f} "
        f"(edge {cells['outer']['edge']}); (k) = {tk:.1f}")
    fl = floor * B["phi500"]
    part = math.sqrt(B["stat"] ** 2 + B["age_sys"] ** 2 + ti ** 2 + tk ** 2 + fl ** 2)
    M = B["phi500"]
    say(f"PROGRAM P (NOT SOUND, information): Phi500 = {M:.1f} +- {B['stat']:.1f} (stat); PARTIAL total {part:.1f} "
        f"(stat, (a) {B['age_sys']:.1f}, (i) {ti:.1f}, (k) {tk:.1f}, floor {fl:.1f}); Phi400 of the fit {B['phi400']:.1f}")
    nL = (M - LW[0]) / math.hypot(part, LW[1]); nW = (WC - M) / part
    say(f"   information with the PARTIAL total: n_LW {nL:+.2f}, n_WC {nW:+.2f}; stat only: n_LW {(M - LW[0]) / math.hypot(B['stat'], LW[1]):+.2f}, "
        f"n_WC {(WC - M) / B['stat']:+.2f}")
    for f, v in CAND.items():
        say(f"   candidate {f}: n from {(min(v) - M) / part:+.2f} to {(max(v) - M) / part:+.2f} (PARTIAL total)")
    R = dict(k2=bool(k2), base=B, evaluable=bool(ev), giants=g, subs=subs, s_sub=s_sub, term_i=ti, cells=cells, term_k=tk,
             floor=fl, partial_total=part, n_LW=nL, n_WC=nW)
    say(f"run time {time.time() - t0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "fhk1_psp_info.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fhk1_psp_info.out"), "w").write("\n".join(P.LOG) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
