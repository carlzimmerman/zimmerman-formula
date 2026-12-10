#!/usr/bin/env python3
"""HZR1: gate the candidates found by the 2026-12-09 search against the pre-registered a0(z) target gate
(FROZEN_CRITERIA.md, origin 7e27b8e762), grade any v2-gate pass with the frozen statistic, and run the controls.
Gate inputs are as published (see RESULT.md for sources); a missing input is NOT REPORTED and counts as a fail.
Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, math, subprocess, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.355e-11, "alt": 1.1305e-10}            # the ledger's own footings
FAILS = []
def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else "")); (None if ok else FAILS.append(name))

# ---------------- predictions (Sec. 4) ----------------
CPL = {"Lambda": (-1.0, 0.0), "DESI+Pantheon+": (-0.838, -0.62), "DESI+DESY5": (-0.752, -0.86), "DESI+Union3": (-0.667, -1.09)}
def formB(z, w0, wa): return 0.5*math.log10((1+z)**(3*(1+w0+wa))*math.exp(-3*wa*z/(1+z)))   # log a0(z)/a0(0) = 1/2 log rho_DE ratio
def rival(z, Om=0.315): return math.log10(math.sqrt(Om*(1+z)**3 + 1 - Om))                 # a0 ~ H(z)

# ---------------- gate (Sec. 3) ----------------
def gbar_over_a0(Mb_hi, Rout_kpc, foot):                     # spherical upper bound at the upper mass end
    return G*Mb_hi*MSUN/(Rout_kpc*KPC)**2/A0[foot]
def gate(o, version="v2", invert_deep=False):
    out = {}
    if o.get("Mb_hi") is None or o.get("Rout") is None: out["1 deep"] = "NOT REPORTED"
    else:
        g = max(gbar_over_a0(o["Mb_hi"], o["Rout"], f) for f in A0)
        ok = (g > 0.30) if invert_deep else (g < 0.30)
        out["1 deep"] = f"{'pass' if ok else 'FAIL'} (g_bar/a0 <= {g:.2f} worst footing)"
    vs = o.get("vsig"); fm = o.get("forward_model", False)
    out["2 rot"] = "NOT REPORTED" if vs is None else ("pass" if vs > 1.5 and fm and o.get("regular", False) else f"FAIL (V/sig {vs}, forward model {fm}, regular {o.get('regular')})")
    dl = o.get("dlogmu"); lim = 0.05 if version == "v2" else 0.08
    out["3 lens"] = "NOT REPORTED" if dl is None else ("pass" if dl <= lim and not o.get("alt_model", False) else f"FAIL (dlog mu {dl:.3f} vs {lim}{', alternative models' if o.get('alt_model') else ''})")
    i, nb = o.get("incl"), o.get("nbeam")
    out["4 geom"] = "NOT REPORTED" if i is None or nb is None else ("pass" if 35 < i < 75 and nb >= 5 else f"FAIL (i {i}, beams {nb})")
    z = o["z"]; okz = (z >= 2.0) if version == "v2" else (2.32 < z < 3.12)
    out["5 z"] = "pass" if okz else f"FAIL (z {z})"
    return all(v.startswith("pass") for v in out.values()), out

def grade(o, foot, a0_scale=1.0):
    a0inf = (o["Vf"]*1e3)**4/(G*o["Mb"]*MSUN)
    return math.log10(a0inf/(A0[foot]*a0_scale))

# ---------------- candidates (search log in RESULT.md; inputs as published) ----------------
# Mb_hi: upper end of baryonic mass with measured gas (M* + 1.36 M_gas); Rout: largest radius the kinematics reach;
# dlogmu: published magnification fractional error in dex; None = not reported.
C = json.load(open(os.path.join(HERE, "hzr1_candidates.json")))["candidates"]

if __name__ == "__main__":
    print("=" * 110); print("HZR1 -- new high-z rotator candidates against the frozen a0(z) target gate"); print("=" * 110)
    # K0
    r = subprocess.run([sys.executable, "-I", "highz_target_score_2026.py"], cwd=os.path.join(ROOT, "prep_2026", "a0z_crossscale"), capture_output=True, text=True)
    committed = open(os.path.join(ROOT, "prep_2026", "a0z_crossscale", "highz_target_score_2026.out")).read()
    rows_new = [l for l in r.stdout.splitlines() if l[:8].strip().isdigit()]
    rows_old = [l for l in committed.splitlines() if l[:8].strip().isdigit()]
    check("K0 the 21-object ledger re-scores exactly (both footings, every row) and 0 flagship passes", rows_new == rows_old and len(rows_new) == 21 and "flagship gate is passed by 0 object(s)" in r.stdout, f"{len(rows_new)} rows identical: {rows_new == rows_old}")
    # predictions
    print("\n  predictions Delta = log a0(z)/a0(0) (footing-independent):")
    for z in (2.0, 2.5, 3.0, 4.274):
        print(f"    z {z:5.3f}: flat 0.000 | form B " + " ".join(f"{k} {formB(z, *v):+.3f}" for k, v in CPL.items()) + f" | a0~H(z) {rival(z):+.3f}")
    # gate all candidates
    print("\n  candidate gate table (v2 = record's current gate; v1 = verbatim text):")
    n2 = n1 = 0; passed = []
    for o in C:
        ok2, g2 = gate(o, "v2"); ok1, _ = gate(o, "v1"); n2 += ok2; n1 += ok1
        if ok2: passed.append(o)
        print(f"    {o['name'][:44]:44s} z {o['z']:<6} v2 {'PASS' if ok2 else 'fail'} v1 {'PASS' if ok1 else 'fail'} | " + "; ".join(f"{k}: {v}" for k, v in g2.items()))
    # INJ / MUTATE
    zp = 2.5
    def plant(delta):
        Mb = 2e9; Vf = ((G*Mb*MSUN*A0["canonical"]*10**delta)**0.25)/1e3
        return dict(name="PLANTED", z=zp, Mb=Mb, Mb_hi=Mb*10**0.1, Rout=0.0, Vf=Vf, vsig=3.0, forward_model=True, regular=True, dlogmu=0.04, incl=55, nbeam=7)
    p = plant(formB(zp, -1, 0)); p["Rout"] = math.sqrt(G*p["Mb_hi"]*MSUN/(0.15*A0["canonical"]))/KPC*math.sqrt(A0["canonical"]/A0["alt"])**0  # g_bar 0.15 a0 canonical
    okp, gp = gate(p, "v2"); d = grade(p, "canonical")
    check("INJ planted form-B object passes every v2 gate line and grades within 0.01 dex of its planted Delta", okp and abs(d - formB(zp, -1, 0)) < 0.01, f"gate {okp}; Delta {d:+.4f} vs {formB(zp, -1, 0):+.4f}; {gp['1 deep']}")
    q = plant(rival(zp)); q["Rout"] = p["Rout"]*(q["Mb_hi"]/p["Mb_hi"])**0.5
    check("INJ rival twin grades at the a0 ~ H(z) value", abs(grade(q, "canonical") - rival(zp)) < 0.01, f"{grade(q, 'canonical'):+.4f} vs {rival(zp):+.4f}")
    okm, _ = gate(p, "v2", invert_deep=True); dm = grade(p, "canonical", a0_scale=10.0)
    check("MUTATE inverted deep-MOND line rejects the planted object", not okm)
    check("MUTATE a0(0) x10 moves Delta by -1.00 dex", abs((dm - d) + 1.0) < 1e-9, f"{dm - d:+.4f}")
    # word
    need = 3
    word = "NOT EVALUABLE" if FAILS else ("GATE CLEARED" if n2 >= need else f"STILL DATA-GATED ({n2} clean)")
    for o in passed:
        for f in A0: print(f"    graded {o['name']} {f}: Delta {grade(o, f):+.3f}")
    print(f"\n  v2-gate passes {n2} (v1-only passes {n1 - n2 if n1 > n2 else 0}); decision needs 3 at +-0.10 or 4 at +-0.20")
    print(f"  WORD: {word}")
    json.dump(dict(word=word, n_v2=n2, n_v1=n1, n_candidates=len(C), controls_fail=FAILS,
                   predictions={str(z): dict(formB={k: formB(z, *v) for k, v in CPL.items()}, rival=rival(z)) for z in (2.0, 2.5, 3.0, 4.274)}),
              open(os.path.join(HERE, "hzr1.json"), "w"), indent=1)
    print(f"\nRESULT: {len(FAILS)} control FAIL" + (f" -> {FAILS}" if FAILS else "")); sys.exit(1 if FAILS else 0)
