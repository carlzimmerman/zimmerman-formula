#!/usr/bin/env python3
"""STF1B addendum A3 (ADDENDUM_A3.md, 2f7c8d4d60): candidate M (l_MW = 1.0 kpc) on RSV1's 27 layouts with v_c(R0) and
the local surface density held beside Phi400 and KZ0.35.

    STF1B_FEET=canonical|alt python3 -I -B stf1b_a3.py      -> stf1b_a3_<foot>.out, stf1b_a3_<foot>.json

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, itertools, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


B = load("stf1b_ro", os.path.join(HERE, "stf1b.py"))
os.environ.pop("RSV1A_SAB", None); os.environ.pop("RSV1B_SAB", None)
R2 = load("rsv1b_ro", os.path.join(ROOT, "closure_2027_01_01", "RSV1_rest_solution_variants_near_sun", "rsv1_addendum2.py"))
FOOT = os.environ.get("STF1B_FEET", "canonical")
VC = (222.0, 240.0); SIG = (40.3, 53.9); EIL = {12.0: 221.0, 16.0: 212.0}
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def vcs(P):
    return {R: B.vcirc(P, R) for R in (B.R0, 12.0, 16.0)}


def main():
    foot = FOOT; a0 = B.A0F[foot]; B.EPSM_CUR[0] = B.EPSM[foot]
    say(f"STF1B A3 ({foot}); addendum 2f7c8d4d60; candidate M, l_MW {B.LMW} kpc; windows v_c {VC}, Sigma1.1 {SIG}, P {B.PLINE}, K {B.KLINE}")
    R = dict(foot=foot, rows=[])
    rho = R2.layout(2.15, 2.0, True, 1.0, 2.0); Mb = B.GR.cell_mass(rho); P0 = B.S.solve(B.GR, Mb, a0)["P"]
    p0, v0 = B.phi400(P0), B.vcirc(P0, B.R0); ref = {"canonical": (343.5, 232.8), "alt": (359.4, 238.1)}[foot]
    k1 = max(abs(p0 / ref[0] - 1), abs(v0 / ref[1] - 1)) <= 2e-3
    say(f"A3-K1 l = 0 on RSV1's (b 2, Rd1 2.15, s 1): Phi400 {p0:.2f} vs {ref[0]}, v_c(R0) {v0:.2f} vs {ref[1]}: {'PASS' if k1 else 'FAIL'}")
    R["K1"] = bool(k1)
    for Rd1, s, b in itertools.product((2.5, 2.15, 2.0), (0.85, 1.0, 1.15), (1.0, 1.5, 2.0)):
        t = time.time(); rho = R2.layout(Rd1, 2.0, True, s, b); sig = R2.A.sigma11(rho)
        Mb = B.GR.cell_mass(rho); Mbt = 4 * math.pi * Mb.sum(); P0 = B.S.solve(B.GR, Mb, a0)["P"]
        l = B.LMW * math.sqrt(Mbt / B.MMW); o = B.sc_2d(Mb, P0, a0, l=l)
        e = dict(Rd1=Rd1, s=s, b=b, sigma11=sig, Mb=Mbt, l=l, conv=o["conv"],
                 aqual=dict(p=B.phi400(P0), k=B.kz(P0), vc=vcs(P0)), M=dict(p=B.phi400(o["P"]), k=B.kz(o["P"]), vc=vcs(o["P"])))
        m = e["M"]
        e["in"] = dict(vc=VC[0] <= m["vc"][B.R0] <= VC[1], sig=SIG[0] <= sig <= SIG[1], P=B.PLINE[0] <= m["p"] <= B.PLINE[1], K=B.KLINE[0] <= m["k"] <= B.KLINE[1])
        e["all"] = all(e["in"].values()) and o["conv"]
        e["outer"] = all(m["vc"][Rr] >= EIL[Rr] - 10 for Rr in (12.0, 16.0))
        R["rows"].append(e)
        say(f"   Rd1 {Rd1:4.2f} s {s:4.2f} b {b:3.1f} Sigma1.1 {sig:5.1f} l {l:.3f} | AQUAL {e['aqual']['p']:6.1f} {e['aqual']['k']:5.1f} vc {e['aqual']['vc'][B.R0]:5.1f} | "
            f"M {m['p']:6.1f} {m['k']:5.1f} vc {m['vc'][B.R0]:5.1f} / {m['vc'][12.0]:5.1f} / {m['vc'][16.0]:5.1f} ({o['it']}) "
            f"{'ALL WINDOWS' + ('' if e['outer'] else ' (KEEPS R0 ONLY)') if e['all'] else ' '.join(k for k, v in e['in'].items() if not v) + ' out'}  [{time.time() - t:.0f} s]")
    good = [e for e in R["rows"] if e["all"]]
    fz = json.load(open(os.path.join(HERE, f"stf1b_results_{foot}.json")))
    a2p = os.path.join(HERE, f"stf1b_a2_{foot}.json"); k2c = json.load(open(a2p))["K2c"] if os.path.exists(a2p) else None
    lw = "A LAYOUT WORKS WITH THE STIFFNESS" if good else "NO LAYOUT WORKS WITH THE STIFFNESS"
    near = min(R["rows"], key=lambda e: abs(e["M"]["p"] - 301.8) + 10 * (not e["in"]["vc"]) * abs(e["M"]["vc"][B.R0] - 229) + 10 * (not e["in"]["sig"]))
    say(f"\n   {lw}: {len(good)} of 27; keeping the outer speeds too: {sum(e['outer'] for e in good)}")
    for e in good:
        say(f"      Rd1 {e['Rd1']} s {e['s']} b {e['b']}: Sigma1.1 {e['sigma11']:.1f}, Phi400 {e['M']['p']:.1f}, KZ0.35 {e['M']['k']:.1f}, v_c {e['M']['vc'][B.R0]:.1f} / {e['M']['vc'][12.0]:.1f} / {e['M']['vc'][16.0]:.1f}")
    say(f"   nearest (if none): Rd1 {near['Rd1']} s {near['s']} b {near['b']}: Phi400 {near['M']['p']:.1f}, v_c {near['M']['vc'][B.R0]:.1f}, Sigma1.1 {near['sigma11']:.1f}")
    if not (k1 and k2c):
        w = "NOT EVALUABLE" + ("" if k2c is not None else " (A2 not yet run on this footing)")
    elif not good:
        w = "DOES NOT WORK"
    else:
        bad = [n for n, g in (("SPARC", fz["sparc"][foot]["M"]["line"]), ("SMALL GALAXIES", fz["dwarfs"][foot]["M"]["line"]), ("SATELLITES", fz["sats"][foot]["own"]["line"])) if not g]
        w = "WORKS" if not bad else "WORKS EXCEPT " + " / ".join(bad)
    R.update(layout_word=lw, n_good=len(good), word=w + " (A3, l_MW = 1.0 kpc, v_c(R0) held)")
    say(f"   WORD {foot} M-own (A3): {R['word']}; run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, f"stf1b_a3_{foot}.json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else str(x))
    open(os.path.join(HERE, f"stf1b_a3_{foot}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
