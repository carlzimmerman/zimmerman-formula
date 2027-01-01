#!/usr/bin/env python3
"""MPD2: the potential 400 pc above the plane at the Sun for ODF1's flattened cold shape on every star-and-gas count,
against Widmark et al. 2021 (FROZEN_CRITERIA.md, bddf3f30ad).

    python3 -I -B mpd2.py all                       full run -> mpd2.out, mpd2_results.json
    MPD2_SAB=S1|S2|S3 python3 -I -B mpd2.py checks  sabotage runs (known answers only) -> mpd2_checks_SABOTAGE_*.out

Units inside: kpc, km/s, Msun; densities printed in Msun/pc^3, potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
SAB = os.environ.get("MPD2_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


sys.path.insert(0, ODFDIR)
S = load("odf1_solver", os.path.join(ODFDIR, "odf1_solver.py"))

R0 = S.R0; PC3 = 1e9
FOOT = ("canonical", "alt")
ROWS = [("mcmillan2017", "mcm"), ("low", "R_Lian_F_Lia"), ("middle1", "R_Lian_F_Val"), ("middle2", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
LABEL = {t: l for l, t in ROWS}
RHO = {tag: rho for (lab, tag, rho) in S.baryon_rows()}

# ---------------------------------------------------------------- page section 2 and 3
MEAS = {"W-A": (301.8, 6.0), "W-B": (312.9, 11.2)}            # Widmark+2021 eqs. 29-30; eq. 31
CW = (265.0, 16.0)                                            # Widmark+2021 baryons + eq. 5 correction
CENS = {"C-McKee": 0.084, "C-HF": 0.095}                      # Msun/pc^3
# MPD1's grid f = 2 Phi400 of ODF1 on C-own (RESULT.md section 1), for K1
MPD1_F2 = {("mcm", "canonical"): 460.6, ("mcm", "alt"): 483.5, ("R_Lian_F_Lia", "canonical"): 468.3, ("R_Lian_F_Lia", "alt"): 499.8,
           ("R_Lian_F_Val", "canonical"): 420.8, ("R_Lian_F_Val", "alt"): 446.0, ("R_APO_L_Lia", "canonical"): 485.0,
           ("R_APO_L_Lia", "alt"): 512.4, ("R_APO_L_Val", "canonical"): 465.6, ("R_APO_L_Val", "alt"): 489.8}
MPD1_N_MCM = 308.5
ZTOP = 0.04 if SAB == "S3" else 0.4

GRIDS = {}


def grid(f):
    if f not in GRIDS:
        GRIDS[f] = S.SphGrid(f)
    return GRIDS[f]


def rho0(rho):
    return float(rho(np.array([R0]), np.array([0.0]))[0])


def rescaled(tag, census, way):
    """the row's baryons rescaled so that rho(R0, 0) = census (page section 3)."""
    base = RHO[tag]; s = CENS[census] * PC3 / rho0(base)
    if SAB == "S1":
        s = 1.0
    if way == "glob":
        return (lambda R, z, s=s, base=base: s * base(R, z)), s
    return (lambda R, z, s=s, base=base: (1.0 + (s - 1.0) * np.exp(-(R - R0) ** 2 / 2.0)) * base(R, z)), s


def phi400(F, n=801):
    zs = np.linspace(0.0, ZTOP, n)
    return float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))


def solve_phi(f, rho, foot=None):
    """Phi400 of ODF1 (foot given) or of Newton (foot None) on baryons rho; returns (Phi400, iterations, last change)."""
    gr = grid(f); M = gr.cell_mass(rho)
    a0 = None if foot is None else S.A0[foot] * (2.0 if SAB == "S2" else 1.0)
    sol = S.solve(gr, M, a0)
    return phi400(S.Field(gr, sol["P"])), sol["it"], sol["change"]


def nsig(phi, extra_sig=0.0, count_sig=0.0):
    return {k: (phi - v) / math.sqrt(s * s + extra_sig ** 2 + count_sig ** 2) for k, (v, s) in MEAS.items()}


def tension(n):
    return n["W-A"] > 3 and n["W-B"] > 3


def allowed(n):
    return n["W-A"] < 2 or n["W-B"] < 2


# ---------------------------------------------------------------- known answers
def k2():
    ok = True
    for tag in RHO:
        for c in CENS:
            for way in ("glob", "loc"):
                rho, s = rescaled(tag, c, way)
                v = rho0(rho) / PC3; good = abs(v / CENS[c] - 1) <= 1e-6
                if way == "loc":
                    for dR in (-5.0, 5.0):
                        a = float(rho(np.array([R0 + dR]), np.array([0.0]))[0]); b = float(RHO[tag](np.array([R0 + dR]), np.array([0.0]))[0])
                        good &= abs(a / b - 1) <= 1e-3
                ok &= good
                if not good or (tag == "mcm"):
                    say(f"K2 {LABEL[tag]:12s} {c:8s} {way}: rho_b(R0,0) {v:.6f} vs {CENS[c]} (s = {s:.4f}): {'PASS' if good else 'FAIL'}")
    say(f"K2 all 20 rescaled models: {'PASS' if ok else 'FAIL'}")
    return ok


def checks_only():
    ok = k2()
    for foot in FOOT:
        p, it, ch = solve_phi(1, RHO["mcm"], foot); ref = MPD1_F2[("mcm", foot)]
        g = abs(p / ref - 1) <= 0.01; ok &= g
        say(f"K1 {foot} McMillan f = 1 Phi400 {p:.1f} vs MPD1 f = 2 {ref} (1 %): {p / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
    p, _, _ = solve_phi(1, RHO["mcm"]); g = abs(p / MPD1_N_MCM - 1) <= 0.01; ok &= g
    say(f"K3 Newton McMillan f = 1 Phi400 {p:.1f} vs MPD1 {MPD1_N_MCM} (1 %): {p / MPD1_N_MCM - 1:+.4f} {'PASS' if g else 'FAIL'}")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok


# ---------------------------------------------------------------- main
def main():
    say(f"MPD2 full run; frozen page bddf3f30ad; sabotage {SAB or 'none'}")
    okK2 = k2()
    grid(1)
    R = dict(newton={}, odf={}, wayS={}, wayA={}, K={}, words={})
    # Newton (baryons alone) on every baryon model; footing-free
    models = {}
    for tag in RHO:
        models[(tag, "C-own", "-")] = (RHO[tag], 1.0)
        for c in CENS:
            for way in ("glob", "loc"):
                models[(tag, c, way)] = rescaled(tag, c, way)
    for key, (rho, s) in models.items():
        p, _, _ = solve_phi(1, rho); R["newton"]["|".join(key)] = p
    say("\nBaryons alone (Newton, f = 1), Phi400 km^2/s^2, n against W-A / W-B:")
    for key in models:
        p = R["newton"]["|".join(key)]; n = nsig(p)
        say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} s = {models[key][1]:.4f}  Phi400 {p:6.1f}  n {n['W-A']:+5.1f} / {n['W-B']:+5.1f}")
    # K3
    k3 = abs(R["newton"]["mcm|C-own|-"] / MPD1_N_MCM - 1) <= 0.01
    say(f"K3 Newton McMillan {R['newton']['mcm|C-own|-']:.1f} vs {MPD1_N_MCM}: {'PASS' if k3 else 'FAIL'}")
    R["K"].update(K2=okK2, K3=k3)
    k1 = True
    for foot in FOOT:
        say(f"\n==================== {foot}")
        for key, (rho, s) in models.items():
            p, it, ch = solve_phi(1, rho, foot)
            R["odf"][foot + "|" + "|".join(key)] = dict(Phi400=p, it=it, change=ch)
            if key[1] == "C-own":
                ref = MPD1_F2[(key[0], foot)]; tol = 0.01 if key[0] == "mcm" else 0.015
                g = abs(p / ref - 1) <= tol; k1 &= g
                say(f"   K1 {LABEL[key[0]]:12s} f = 1 {p:.1f} vs MPD1 f = 2 {ref}: {p / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
        # way S
        sc = []
        say(f"   way S (ODF1 solved on each count), Phi400, n against W-A / W-B:")
        for key in models:
            o = R["odf"][foot + "|" + "|".join(key)]; p = o["Phi400"]; n = nsig(p)
            sc.append(dict(case="|".join(key), Phi400=p, nA=n["W-A"], nB=n["W-B"], tension=tension(n), allowed=allowed(n),
                           cold=p - R["newton"]["|".join(key)], it=o["it"], change=o["change"]))
            say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} Phi400 {p:6.1f} (cold share {sc[-1]['cold']:6.1f}; it {o['it']}, change {o['change']:.1e})"
                f"  n {n['W-A']:+5.1f} / {n['W-B']:+5.1f} {'TENSION' if sc[-1]['tension'] else ('allowed' if sc[-1]['allowed'] else '-')}")
        R["wayS"][foot] = sc
        # way A
        counts = [(LABEL[t], R["newton"][t + "|C-own|-"], 0.0) for t in RHO] + [("C-W (Widmark+2021)", CW[0], CW[1])]
        shares = [(LABEL[t], R["odf"][foot + "|" + t + "|C-own|-"]["Phi400"] - R["newton"][t + "|C-own|-"]) for t in RHO]
        sa = []
        for cl, cp, cs in counts:
            for sl, sp in shares:
                n = nsig(cp + sp, 0.0, cs)
                sa.append(dict(count=cl, share=sl, Phi400=cp + sp, nA=n["W-A"], nB=n["W-B"], tension=tension(n), allowed=allowed(n)))
        R["wayA"][foot] = sa
        mA = min(sa, key=lambda d: d["nA"])
        say(f"   way A (30 pairs): in tension {sum(d['tension'] for d in sa)}/30; smallest n vs W-A {mA['nA']:+.1f} (vs W-B {mA['nB']:+.1f}): "
            f"count {mA['count']} + cold share of {mA['share']} = {mA['Phi400']:.1f}")
        for d in sa:
            if d["count"].startswith("C-W"):
                say(f"      C-W + {d['share']:12s} {d['Phi400']:6.1f}  n {d['nA']:+5.1f} / {d['nB']:+5.1f}")
    R["K"]["K1"] = k1
    # K4: smallest way-S n against W-A per footing, re-solved on f = 2
    say("\nK4 convergence (f = 2 on the way-S case with the smallest n against W-A):")
    for foot in FOOT:
        m = min(R["wayS"][foot], key=lambda d: d["nA"]); tag, c, way = m["case"].split("|")
        rho = models[(tag, c, way)][0]
        p2, it2, ch2 = solve_phi(2, rho, foot); d = abs(p2 / m["Phi400"] - 1)
        extra = 0.0 if d <= 0.03 else abs(p2 - m["Phi400"])
        R["K"]["K4_" + foot] = dict(case=m["case"], f1=m["Phi400"], f2=p2, rel=d, it=it2, change=ch2, extra_sigma=extra)
        say(f"   {foot}: {m['case']} f = 1 {m['Phi400']:.1f}, f = 2 {p2:.1f} ({d * 100:.2f} %; it {it2}, change {ch2:.1e}): "
            f"{'PASS' if d <= 0.03 else 'difference added to the model sigma'}")
        if extra:
            for e in R["wayS"][foot]:
                n = nsig(e["Phi400"], extra); e.update(nA=n["W-A"], nB=n["W-B"], tension=tension(n), allowed=allowed(n))
    # words
    say("\nWords (page section 4):")
    for foot in FOOT:
        sS, sA = R["wayS"][foot], R["wayA"][foot]
        if any(e["allowed"] for e in sS):
            w = "NOT EXCLUDED"
        elif all(e["tension"] for e in sS) and all(e["tension"] for e in sA):
            w = "POTENTIAL AT 400 PC EXCLUDES THE FLATTENED SHAPE"
        else:
            w = "CANNOT TELL"
        mS = min(sS, key=lambda d: d["nA"]); mSB = min(sS, key=lambda d: d["nB"])
        mA = min(sA, key=lambda d: d["nA"]); mAB = min(sA, key=lambda d: d["nB"])
        R["words"][foot] = dict(word=w, wayS_tension=sum(e["tension"] for e in sS), wayA_tension=sum(e["tension"] for e in sA),
                                minS_A=mS, minS_B=mSB, minA_A=mA, minA_B=mAB)
        say(f"   {foot}: {w}  (way S in tension {R['words'][foot]['wayS_tension']}/25, way A {R['words'][foot]['wayA_tension']}/30; "
            f"smallest way-S n {mS['nA']:+.1f} vs W-A ({mS['case']}), {mSB['nB']:+.1f} vs W-B ({mSB['case']}); "
            f"smallest way-A n {mA['nA']:+.1f} vs W-A, {mAB['nB']:+.1f} vs W-B)")
    sound = all(R["K"][k] for k in ("K1", "K2", "K3"))
    say(f"\nKnown answers K1 {R['K']['K1']}, K2 {R['K']['K2']}, K3 {R['K']['K3']}: {'all PASS' if sound else 'SOME FAIL'}; "
        f"run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "mpd2_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mpd2.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        checks_only()
        open(os.path.join(HERE, f"mpd2_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
