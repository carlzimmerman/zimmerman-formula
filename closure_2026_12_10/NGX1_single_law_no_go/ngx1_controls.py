#!/usr/bin/env python3
"""NGX1 controls: K0 (form B on every row), K-INV (D2), K1 planted member (D1), K2 shuffled-row null, and the
mutations (MUTATE-U gating, the sign flip as information; D5).

Run:  nice -n 15 python3 -B ngx1_controls.py            -> ngx1_controls.json / .out
      NGX1_MUTATE=U nice -n 15 python3 -B ngx1_controls.py --k1-only   -> ngx1_controls_MUTATE_U.json (K1 must FAIL)
      NGX1_MUTATE=1 nice -n 15 python3 -B ngx1_controls.py --k1-only   -> ngx1_controls_MUTATE_1.json (information)
Needs work/grid_<foot>.json (ngx1_search.py) for K1's M*.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ngx1_core as C

TAG = {"": "", "1": "_MUTATE_1", "U": "_MUTATE_U"}[C.MUT] + ("_pre" if "--no-k1" in sys.argv else "") + ("_K1prime" if "--k1prime" in sys.argv else "")
K1_ONLY = "--k1-only" in sys.argv
PRIME = "--k1prime" in sys.argv                      # D6 (post hoc, information): M* need not pass R2/R3
OUT = {"mutate": C.MUT, "checks": []}
LINES = []

def say(s=""):
    print(s, flush=True); LINES.append(s)

def check(name, ok, measured, line):
    OUT["checks"].append(dict(name=name, ok=bool(ok), measured=str(measured), line=line))
    say(f"  [{'ok' if ok else 'FAIL'}] {name}: {measured} (line {line})")
    return bool(ok)

def k0():
    say("== K0: form B (nu_n n=1, f=1) through every row")
    d7c = json.load(open(os.path.join(C.REPO, "doors_push_2026_10_22/D7c_q2_rar_gate/d7c_q2_rar_gate_results.json")))
    m = C.Member("form B", C.LN_B, 1.0)
    want_alg = {"canonical": 0.054087447879939264, "alt": 0.05371798965550355}
    want_ex = {"canonical": 0.05604648661757261, "alt": 0.055825899993940685}
    want_r5 = {"canonical": -0.507, "alt": -0.545}
    for foot in C.FOOT:
        rms, _ = C.g10a(C.nu_B, foot)
        check(f"K0 R1 algebraic {foot}", abs(rms - C.TCORR[foot] - want_alg[foot]) <= 1e-6, f"{rms - C.TCORR[foot]:.9f}", f"{want_alg[foot]:.6f} +- 1e-6")
        check(f"K0 R1 corrected {foot}", abs(rms - want_ex[foot]) <= 1e-6, f"{rms:.9f}", f"{want_ex[foot]:.6f} +- 1e-6")
        q = C.q2(m, foot); qw = d7c["Q2"]["L"][foot]["Q2"]["E1"]
        check(f"K0 R2 Q2(E1) = D7c n=1 {foot}", abs(q / qw - 1) <= 1e-6, f"{q:.6e} vs {qw:.6e}", "rel 1e-6")
        check(f"K0 R4 = anchor {foot}", abs(C.gamma_m(m, foot) - C.ANCHOR[foot]) <= 1e-12, f"{C.gamma_m(m, foot):.6f}", f"{C.ANCHOR[foot]}")
        g = C.grade(m, foot)
        check(f"K0 R5 median {foot}", abs(g["rows"]["R5"]["v"] - want_r5[foot]) <= 3e-3, f"{g['rows']['R5']['v']:.4f}", f"{want_r5[foot]} +- 3e-3")
        say(f"  (R6 form-B median {foot}: {g['rows']['R6']['v']:+.4f}; R3 Earth/Mars/Saturn {g['rows']['R3']['v']})")
    ga = 1 + (C.ANCHOR["canonical"] - 1) * (C._GB["alt"] - 1) / (C._GB["canonical"] - 1)
    check("K0 R4 transfer predicts the alt anchor", abs(ga - C.ANCHOR["alt"]) <= 0.005, f"{ga:.4f}", "1.1917 +- 0.005")
    w, n7 = C.g10c(m, "canonical", "E0")
    want = dict(hud=-0.6466, all=-0.0031, faint=-0.0685, gasrich=0.0171)
    check("K0 R7 canonical numbers", all(abs(n7[k] - v) <= 1e-3 for k, v in want.items()),
          {k: round(n7[k], 4) for k in want}, "record +- 1e-3")
    check("K0 R7 canonical words 4/5", sum(w.values()) == 4 and not w["line105"], w, "4/5, line105 False")
    p = C.planets(m, "canonical")
    check("K0 R3 Mars / bound ~ 6.7e4 (C3)", abs(p["Mars"][0] / p["Mars"][1] / 6.7e4 - 1) <= 0.10, f"{p['Mars'][0] / p['Mars'][1]:.3e}", "6.7e4 +- 10 %")

def kinv():
    say("\n== K-INV (D2): per-pair identity + the differential under three members")
    mems = [C.Member("nu_n n=2", C.lnnu_fm(2.0), 0.7), C.Member("delta=3", C.lnnu_delta(3.0), 1.4),
            C.Member("spline", C.lnnu_spline(np.linspace(0.5, 1.0, 13)), 1.0)]
    for foot in C.FOOT:
        R = C.sparc_rows(C.nu_B, C.A0F[foot]); kfix = R[:, 3]
        gi0, y0, r0 = C.sparc_points(C.nu_B, foot, kfix=kfix)
        D0 = C.RAW10["hud"]["D"][foot]; yh = C.RAW10["hud"]["gN"] / C.A0F[foot]
        base = C.differential(foot)
        OUT.setdefault("differential", {})[foot] = dict(formB=base, members={})
        worst = 0.0
        for m in mems:
            nf = C.galaxy_nu(m, foot, "E0", "sp")
            gi, y, r = C.sparc_points(nf, foot, kfix=kfix)
            dsp = (r - r0) - np.log10(C.nu_B(y) / nf(y))
            dh = (C.hud_shift(m, foot, "E0", C.RAW10["hud"]["gN"], D0) - D0) - np.log10(C.nu_B(yh) / nf(yh))
            worst = max(worst, float(np.max(np.abs(dsp))), float(np.max(np.abs(dh))))
            dfix = C.differential(foot, nu_fn=nf, kfix=kfix); dref = C.differential(foot, nu_fn=nf)
            OUT["differential"][foot]["members"][m.name] = dict(fixedU=dfix, refitU=dref)
            say(f"  {foot} {m.name:9s} f {m.f}: differential fixed-U {dfix['diff']:+.4f}, refit-U {dref['diff']:+.4f} "
                f"(form B {base['diff']:+.4f} +- {base['sigma']:.4f})")
        check(f"K-INV per-pair identity {foot}", worst <= 1e-12, f"{worst:.1e}", "<= 1e-12")

def k2():
    say("\n== K2: shuffled-row null (HUD rows vs SPARC galaxies at matched y)")
    rng = np.random.default_rng(20261211)
    for foot in C.FOOT:
        gi, ys, rs = C.sparc_points(C.nu_B, foot)
        yh = C.RAW10["hud"]["gN"] / C.A0F[foot]; Dh = C.RAW10["hud"]["D"][foot]
        lo, hi = np.log10(yh.min()), np.log10(yh.max()); inr = (np.log10(ys) >= lo) & (np.log10(ys) <= hi)
        gs = sorted(set(gi[inr].tolist()))
        sv = np.array([np.median(rs[inr & (gi == g)]) for g in gs])
        pool = np.concatenate([Dh, sv]); nh = len(Dh)
        real = float(np.median(Dh) - np.median(sv))
        sig = C.differential(foot)["sigma"]
        hits = 0
        for _ in range(200):
            p = rng.permutation(pool); d = np.median(p[:nh]) - np.median(p[nh:])
            hits += abs(d) < 2 * sig
        OUT.setdefault("K2", {})[foot] = dict(real_galaxy_level=real, frac_within_2sigma=hits / 200, sigma=sig, n_sparc_gal=len(gs))
        say(f"  {foot}: galaxy-level real difference {real:+.3f}; shuffles within 2 sigma ({2 * sig:.3f}): {hits}/200")
        check(f"K2 shuffled null {foot}", hits / 200 >= 0.90, f"{hits / 200:.3f}", ">= 0.90")

def k1():
    say(f"\n== K1: planted member (D1){'  [MUTATE ' + C.MUT + ']' if C.MUT else ''}")
    rng = np.random.default_rng(20261212)
    for foot in C.FOOT:
        G = json.load(open(os.path.join(HERE, "work", f"grid_{foot}.json")))["members"]
        cand = []
        for row in G:
            r = row["var"]["E0"]
            if (PRIME or (row["R2"]["ok"] and row["R3"]["ok"])) and r["R1"]["ok"] and all(v for k, v in r["R7"]["words"].items() if k != "line105"):
                cand.append((r["R1"]["v"], row["name"], row["f"]))
        if not cand:
            check(f"K1 {foot}: an M* exists", False, "none", ">= 1"); continue
        cand.sort(); _, nm, f = cand[0]
        ln = dict(C.PARAMETRIC())[nm]; Ms = C.Member(nm, ln, f)
        say(f"  {foot}: M* = {nm} f {f:.4f} (R1 {cand[0][0]:.5f}; {len(cand)} candidates)")
        a0 = C.A0F[foot]
        def planted(gN):
            yB = gN / a0
            return np.log10(Ms.nu(yB / f) / C.nu_B(yB)) + rng.normal(0, 0.05, len(gN))
        plant = dict(R5=planted(C.RAW10["hud"]["gN"]), R6=planted(C.RES[foot]["gN"]), ghat=C.gamma_m(Ms, foot))
        tab = C.table(foot); keep = tab["D"].copy()
        yBt = tab["yB"][tab["hud"]]
        tab["D"] = keep.copy(); tab["D"][tab["hud"]] = np.log10(Ms.nu(yBt / f) / C.nu_B(yBt)) + rng.normal(0, 0.05, len(yBt))
        npass, names = 0, []
        for name, lnf in C.PARAMETRIC():
            for ff in C.FGRID:
                g = C.grade(C.Member(name, lnf, ff), foot, "E0", plant=plant,
                            rows=("R1", "R4", "R5", "R6", "R7") if PRIME else C.ROWS_P)
                if g["all_ok"]:
                    npass += 1; names.append(f"{name} f {ff:.3f}")
        tab["D"] = keep
        OUT.setdefault("K1", {})[foot] = dict(Mstar=[nm, f], n_pass=npass, passing=names[:20])
        say(f"  {foot}: members passing every row on the planted rows: {npass} {names[:6]}")
        if C.MUT == "U":
            check(f"K1{chr(39) if PRIME else ''} under MUTATE-U {foot} must fail (no member passes)", npass == 0, npass, "== 0")
        elif C.MUT == "1":
            say(f"  (sign-flip MUTATE, information: {npass} members pass; D5 says it has little power here)")
        else:
            check(f"K1{chr(39) if PRIME else ''} planted {foot}", npass >= 1, npass, ">= 1")

if __name__ == "__main__":
    if not K1_ONLY:
        k0(); kinv(); k2()
    if "--no-k1" not in sys.argv:
        k1()
    bad = [c for c in OUT["checks"] if not c["ok"]]
    say(f"\nNGX1 controls{TAG}: {len(OUT['checks']) - len(bad)}/{len(OUT['checks'])} checks PASS")
    C.jdump(os.path.join(HERE, f"ngx1_controls{TAG}.json"), OUT)
    open(os.path.join(HERE, f"ngx1_controls{TAG}.out"), "w").write("\n".join(LINES) + "\n")
    sys.exit(0 if not bad else 1)
