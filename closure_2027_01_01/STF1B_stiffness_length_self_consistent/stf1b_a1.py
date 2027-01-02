#!/usr/bin/env python3
"""STF1B addendum A1 (ADDENDUM_A1.md): candidate M with its one number l_MW taken from a preset grid (FITTED), the
Milky Way's circular speed at the Sun reported beside Phi400 and KZ0.35 on every count, and candidate L started on the
thick branch (from the M solution).

    STF1B_FEET=canonical|alt python3 -I -B stf1b_a1.py      -> stf1b_a1_<foot>.out, stf1b_a1_<foot>.json

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("stf1b_ro", os.path.join(HERE, "stf1b.py"))
B = importlib.util.module_from_spec(spec); sys.modules["stf1b_ro"] = B; spec.loader.exec_module(B)
FOOT = os.environ.get("STF1B_FEET", "canonical")
GRID = [float(x) for x in os.environ.get("STF1B_A1_GRID", "").split(",") if x] or None
LOG = []; T0 = time.time()
VC_WIN = (221.0, 237.0)


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sc_L_from(Mb, P0, a0, rho0, omega=0.5, maxit=400):
    """candidate L, same loop as stf1b.sc_2d(local=True) but the first calm density is rho0 (the thick branch)."""
    P = P0.copy(); prev = (B.phi400(P), B.kz(P)); gprev = np.hypot(*B.GR.cell_grads(P)); sel = B.GR.rc < 40.0
    rho = rho0.copy(); l2 = None; conv = False
    for it in range(1, maxit + 1):
        Mph = B.mph_2d(P, a0); l2n = B.l2_local_2d(P, rho, a0)
        l2 = l2n if l2 is None else np.exp(0.5 * (np.log(np.maximum(l2, 1e-30)) + np.log(np.maximum(l2n, 1e-30))))
        Ms = B.smooth_2d(Mph, l2); rho = Ms / B.VOL
        P = (1 - omega) * P + omega * B.newton(Mb + Ms)
        now = (B.phi400(P), B.kz(P)); gnow = np.hypot(*B.GR.cell_grads(P))
        dg = float(np.max(np.abs(gnow - gprev)[sel] / np.maximum(gnow[sel], 1e-300)))
        d = max(abs(now[0] / prev[0] - 1), abs(now[1] / prev[1] - 1)); prev, gprev = now, gnow
        if d < 1e-5 and dg < 1e-4 and it >= 3:
            conv = True; break
    lc = np.sqrt(l2)
    return dict(P=P, it=it, conv=conv, l_plane=float(lc[np.argmin(np.abs(B.GR.rc - B.R0)), 0]))


def passes(rows, key, vc=False):
    ok = [e for e in rows if e[key]["conv"] and B.PLINE[0] <= e[key]["p"] <= B.PLINE[1] and B.KLINE[0] <= e[key]["k"] <= B.KLINE[1]
          and (not vc or VC_WIN[0] <= e[key]["vc"] <= VC_WIN[1])]
    rws = sorted(set(e["case"].split("|")[0] for e in ok))
    return dict(n=len(ok), rows=rws, met=len(ok) >= 11 and len(rws) >= 3, cases=[e["case"] for e in ok])


def main():
    foot = FOOT; a0 = B.A0F[foot]; B.EPSM_CUR[0] = B.EPSM[foot]
    grid = GRID or [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]
    say(f"STF1B A1 ({foot}); addendum fe5401f7bd; eps_M {B.EPSM[foot]:.4f}; grid {grid}; v_c window {VC_WIN}")
    frz = json.load(open(os.path.join(HERE, f"stf1b_results_{foot}.json")))["sun"][foot]["rows"]
    frz = {e["case"]: e for e in frz}
    mods = B.T.models(); rows = []; k1 = []
    for ik, key in enumerate(mods):
        t = time.time(); case = "|".join(key); Mb = B.GR.cell_mass(mods[key]); P0 = B.S.solve(B.GR, Mb, a0)["P"]
        Mbt = 4 * math.pi * Mb.sum(); e = dict(case=case, Mb=Mbt, vc_aqual=B.vcirc(P0, B.R0))
        for lmw in grid:
            l = lmw * math.sqrt(Mbt / B.MMW); o = B.sc_2d(Mb, P0, a0, l=l)
            e[str(lmw)] = dict(p=B.phi400(o["P"]), k=B.kz(o["P"]), vc=B.vcirc(o["P"], B.R0), conv=o["conv"], it=o["it"])
            if lmw == 1.0:
                P1 = o["P"]; fm = frz[case]["M"]
                k1.append(max(abs(e["1.0"]["p"] / fm[0] - 1), abs(e["1.0"]["k"] / fm[1] - 1)))
        Ms1 = B.smooth_2d(B.mph_2d(P1, a0), (1.0 * math.sqrt(Mbt / B.MMW)) ** 2)
        oL = sc_L_from(Mb, P0, a0, Ms1 / B.VOL)
        e["Lthick"] = dict(p=B.phi400(oL["P"]), k=B.kz(oL["P"]), vc=B.vcirc(oL["P"], B.R0), conv=oL["conv"], it=oL["it"], l_plane=oL["l_plane"])
        fl = frz[case]["L"]; e["Lfrozen"] = dict(p=fl[0], k=fl[1], conv=bool(fl[3]))
        e["two_states"] = bool(oL["conv"]) and abs(e["Lthick"]["p"] / fl[0] - 1) > 0.01   # frozen start landed elsewhere (converged or not)
        if ik == 0:
            oA = B.sc_2d(Mb, P0, a0, local=True, omega=0.5); a2 = max(abs(B.phi400(oA["P"]) / fl[0] - 1), abs(B.kz(oA["P"]) / fl[1] - 1))
            say(f"   A1-K2 L from the AQUAL density on {case}: {a2:.2e} (line 1e-3) -> {'PASS' if a2 <= 1e-3 else 'FAIL'}"); e["A1K2"] = a2
        rows.append(e)
        say(f"   {case:26s} vc(AQUAL) {e['vc_aqual']:5.1f} | " + " ".join(f"{lmw}: {e[str(lmw)]['p']:5.1f}/{e[str(lmw)]['k']:4.1f}/{e[str(lmw)]['vc']:5.1f}" for lmw in grid)
            + f" | L thick {e['Lthick']['p']:5.1f}/{e['Lthick']['k']:4.1f}/{e['Lthick']['vc']:5.1f} ({e['Lthick']['it']}{'' if oL['conv'] else ' NC'}, l {oL['l_plane']:.2f}) frozen L {fl[0]:5.1f}{'' if fl[3] else ' NC'}  [{time.time() - t:.0f} s]")
    a1k1 = max(k1) <= 1e-3
    say(f"\n   A1-K1 M at l_MW = 1.0 against the frozen pass: max {max(k1):.2e} (line 1e-3) -> {'PASS' if a1k1 else 'FAIL'}")
    R = dict(foot=foot, grid=grid, rows=rows, A1K1=max(k1), A1K2=rows[0].get("A1K2"))
    best = None
    for lmw in grid:
        t_ = passes(rows, str(lmw)); tv = passes(rows, str(lmw), vc=True); R[f"T_{lmw}"] = t_; R[f"Tvc_{lmw}"] = tv
        say(f"   l_MW {lmw}: both lines {t_['n']}/25, rows {len(t_['rows'])}; with v_c held {tv['n']}/25")
        if len(t_["rows"]) >= 3 and (best is None or t_["n"] > R[f"T_{best}"]["n"]):
            best = lmw
    tL = passes(rows, "Lthick"); tLv = passes(rows, "Lthick", vc=True)
    say(f"   chosen l_MW (A1-1): {best}; T {'MET' if best is not None and R[f'T_{best}']['met'] else 'NOT MET'}; T_vc {'MET' if best is not None and R[f'Tvc_{best}']['met'] else 'NOT MET'}")
    say(f"   L thick: both lines {tL['n']}/25 rows {tL['rows']} T {'MET' if tL['met'] else 'NOT MET'}; with v_c held {tLv['n']} T_vc {'MET' if tLv['met'] else 'NOT MET'}; "
        f"two rest states on {sum(e['two_states'] for e in rows)} counts: {[e['case'] for e in rows if e['two_states']]}")
    R.update(best=best, Lthick=tL, Lthick_vc=tLv)
    if best is not None:
        gals = B.T.sparc_galaxies(); s = B.sparc_run(gals, a0, ("M", best)); s.pop("gm")
        s["line"] = s["frac"] <= 0.10 and s["rms"] - s["rms_law"] <= 0.01
        d = B.dwarf_run(a0, ("M", best)); dline = all(v >= 0.95 for v in d.values())
        LMW0 = B.LMW; B.LMW = best; s0 = B.sat_run(foot, "zero"); so = B.sat_run(foot, "own"); B.LMW = LMW0
        sline = abs(so["31"][0] - s0["31"][0]) <= 0.02 and so["31"][1] <= s0["31"][1]
        say(f"   at l_MW {best}: SPARC frac {s['frac']:.3f}, rms {s['rms_law']:.4f} -> {s['rms']:.4f}: {'HOLDS' if s['line'] else 'FAILS'}; small galaxies "
            + "; ".join(f"{k} {v:.3f}" for k, v in d.items()) + f": {'HOLDS' if dline else 'FAILS'}; satellites own 31 G {so['31'][0]:+.3f} {so['31'][1]} off "
            f"(l = 0: {s0['31'][0]:+.3f} {s0['31'][1]}): {'HOLDS' if sline else 'FAILS'}")
        R.update(sparc=s, dwarfs=d, sats=dict(zero=s0, own=so))
        if not (a1k1 and R["A1K2"] is not None and R["A1K2"] <= 1e-3):
            w = "NOT EVALUABLE"
        elif not R[f"T_{best}"]["met"]:
            w = "DOES NOT WORK"
        else:
            bad = [n for n, g in (("SPARC", s["line"]), ("SMALL GALAXIES", dline), ("SATELLITES", sline)) if not g]
            w = "WORKS" if not bad else "WORKS EXCEPT " + " / ".join(bad)
        R["word_M"] = w + f" (A1, l_MW = {best} kpc FITTED)"; R["word_M_vc"] = "NEAR-SUN WITH v_c HELD: " + ("MET" if R[f"Tvc_{best}"]["met"] else "NOT MET")
        say(f"   WORD {foot} M-own (A1): {R['word_M']}; {R['word_M_vc']}")
    fz = json.load(open(os.path.join(HERE, f"stf1b_results_{foot}.json")))
    if not tL["met"]:
        wL = "DOES NOT WORK"
    else:
        bad = [n for n, g in (("SPARC", fz["sparc"][foot]["L"]["line"]), ("SMALL GALAXIES", fz["dwarfs"][foot]["L"]["line"]), ("SATELLITES", fz["sats"][foot]["local"]["line"])) if not g]
        wL = "WORKS" if not bad else "WORKS EXCEPT " + " / ".join(bad)
    R["word_L"] = wL + " (A1, thick branch)"; R["word_L_vc"] = "NEAR-SUN WITH v_c HELD: " + ("MET" if tLv["met"] else "NOT MET")
    say(f"   WORD {foot} L-thick (A1): {R['word_L']}; {R['word_L_vc']}")
    say(f"run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, f"stf1b_a1_{foot}.json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else str(x))
    open(os.path.join(HERE, f"stf1b_a1_{foot}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
