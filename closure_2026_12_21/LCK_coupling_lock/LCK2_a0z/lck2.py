#!/usr/bin/env python3
"""LCK2: what the lock predicts for a0(z) that a fixed Lambda does not, against data already in the record.
Criteria: ../FROZEN_CRITERIA.md section 2 (committed alone first). Information only; kappa = 1/2 FITTED; footings never pooled.
No new data, no search, no download. The record's samples are rebuilt by executing A0ZB5's own script up to its
power-forecast section (read only); their errors are read from a0zb5.json.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 -B lck2.py        (MUTATE=1: wa sign flipped in the templates; K1 must fail)
"""
import os, sys, json, math, io, contextlib
sys.dont_write_bytecode = True
MUT = os.environ.pop("MUTATE", "").strip() == "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TAG = "lck2" + ("_MUTATE" if MUT else "")
A5DIR = os.path.join(REPO, "closure_2026_12_08", "A0ZB5_a0_tracks_dark_energy")
OM, OL = 0.3153, 0.6847                       # the record's law cosmology (RCR1 / RCZ1, H0 67.4)
CPL = {"DES5": (-0.752, -0.86), "Pan": (-0.838, -0.62), "Uni": (-0.667, -1.09)}   # the record's DESI DR2 CPL rows
OUT, CHECKS = [], []


def P(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)


def check(name, detail, ok):
    CHECKS.append(dict(name=name, detail=detail, ok=bool(ok))); P(("PASS " if ok else "FAIL ") + name + ": " + detail)


def fde(z, c):
    w0, wa = CPL[c]
    if MUT:
        wa = -wa
    z = np.asarray(z, float)
    return (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))


# a0(z)/a0(0) for every case (functions of z)
CASES = {
    "C0 canonical lock, Lambda (= fixed-Lambda law, flat)": lambda z: np.ones_like(np.asarray(z, float)),
    "C1 canonical lock, DES5": lambda z: np.sqrt(fde(z, "DES5")),
    "C2 canonical lock, Pan": lambda z: np.sqrt(fde(z, "Pan")),
    "C3 canonical lock, Uni": lambda z: np.sqrt(fde(z, "Uni")),
    "A0 alt lock, Lambda (a0 ~ H)": lambda z: np.sqrt(OM * (1 + np.asarray(z, float)) ** 3 + OL),
    "A1 alt lock, DES5 (a0 ~ H)": lambda z: np.sqrt(OM * (1 + np.asarray(z, float)) ** 3 + OL * fde(z, "DES5")),
    "A2 alt lock, Pan": lambda z: np.sqrt(OM * (1 + np.asarray(z, float)) ** 3 + OL * fde(z, "Pan")),
    "A3 alt lock, Uni": lambda z: np.sqrt(OM * (1 + np.asarray(z, float)) ** 3 + OL * fde(z, "Uni")),
}
KEY = {k.split()[0]: k for k in CASES}

P(f"LCK2 {'MUTATE TWIN ' if MUT else ''}run. Criteria ../FROZEN_CRITERIA.md section 2. kappa = 1/2 FITTED. Omega_m {OM}, H0 67.4.")
P("")
P("== a0(z)/a0(0), and log10 of it ==")
ZS = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
P("case" + "".join(f" | z {z}" for z in ZS))
for k, fn in CASES.items():
    v = fn(np.array(ZS))
    P(k + "".join(f" | {x:.4f} ({math.log10(x):+.4f})" for x in v))

# K1: DES5 template against A0ZB5's printed T(z)
rec = {0.5: 0.0251, 1.0: 0.0038, 1.5: -0.0292, 2.0: -0.0645, 2.5: -0.0993, 3.0: -0.1325}
dev = max(abs(math.log10(float(CASES[KEY["C1"]](np.array([z]))[0])) - t) for z, t in rec.items())
check("K1 DES5 template reproduces A0ZB5's T(z)", f"largest |difference| {dev:.5f} dex (line 0.002)", dev < 0.002)

# ------------------------------------------------------------------ the record's samples (A0ZB5, read only)
src = open(os.path.join(A5DIR, "a0zb5.py")).read()
cut = src.index("# ------------------------------------------------------------------ power forecast")
ns = {"__file__": os.path.join(A5DIR, "a0zb5.py"), "__name__": "a0zb5_partial"}
os.environ.pop("MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], os.path.join(A5DIR, "a0zb5.py"), "exec"), ns)
SAMPLES, m, D, E_orig = ns["SAMPLES"], ns["m"], ns["D"], ns["E_orig"]
a5 = json.load(open(os.path.join(A5DIR, "a0zb5.json")))
check("K0 A0ZB5 samples rebuilt", f"K0 of A0ZB5 inside: {[c['ok'] for c in ns['CHECKS']]}; samples {sorted(SAMPLES)}",
      all(c["ok"] for c in ns["CHECKS"]) and sorted(SAMPLES) == ["S1", "S2", "S3", "S4"])


def template(sname, f, fn):
    sm = SAMPLES[sname][f]
    if sname == "S1":
        return np.log10(fn(sm["z"]))
    if sname in ("S2", "S4"):
        return np.log(fn(sm["z"]))
    m.E = fn
    try:
        return D.logV("law", f, 1) - lv0[f]
    finally:
        m.E = E_orig


lv0 = {}
for f in ("canonical", "alt"):
    m.E = E_orig
    lv0[f] = D.logV("law", f, 0)

# reproduce A0ZB5's signal S for DES5 on every sample (control)
dmax = 0.0
for s in ("S1", "S2", "S3", "S4"):
    for f in ("canonical", "alt"):
        S = float(SAMPLES[s][f]["est"](template(s, f, CASES[KEY["C1"]])))
        dmax = max(dmax, abs(S - a5["samples"][f"{s}_{f}"]["main"]["S"]) / max(abs(a5["samples"][f"{s}_{f}"]["main"]["S"]), 1e-12))
check("K4 DES5 signal S equals A0ZB5's on every sample and footing", f"largest relative difference {dmax:.2e} (line 1e-6)", dmax < 1e-6)
# RCR1's own E is a0 ~ H: the alt-lock template on S3 must equal p = 1 with E_orig exactly
d3 = max(float(np.max(np.abs(template("S3", f, CASES[KEY["A0"]]) - (D.logV("law", f, 1) - lv0[f])))) for f in ("canonical", "alt"))
check("K5 a0 ~ H template on RC100 equals RCR1's own p = 1 lever", f"largest difference {d3:.2e} (line 1e-9)", d3 < 1e-9)

UNITS = {"S1": "dex/z (Theil-Sen, log10 a0)", "S2": "ln/z (WLS, ln a0)", "S3": "dex in V (D_diff, RC100)", "S4": "ln/z (WLS, ln a0)"}
NAMES = {"S1": "MUSE-DARK per galaxy (A0ZB3)", "S2": "MUSE-DARK bins (MDZ1)", "S3": "RC100 (RCR1)", "S4": "MSA-3D golden (MSA1)"}
RES = {}
P("")
P("== signals S of every case on every sample (sample's own estimator on the noiseless prediction), and the record's errors ==")
for s in ("S1", "S2", "S3", "S4"):
    for f in ("canonical", "alt"):
        a = a5["samples"][f"{s}_{f}"]["main"]
        sst, ssy = a["s_stat"], a["s_sys"]; stot = math.hypot(sst, ssy)
        Ss = {k.split()[0]: float(SAMPLES[s][f]["est"](template(s, f, fn))) for k, fn in CASES.items()}
        RES[f"{s}_{f}"] = dict(S=Ss, s_stat=sst, s_sys=ssy, s_tot=stot, z=[float(min(SAMPLES[s][f]["z"])), float(max(SAMPLES[s][f]["z"]))])
        P(f"{s} {NAMES[s]} [{f}], z {RES[s+'_'+f]['z'][0]:.2f}-{RES[s+'_'+f]['z'][1]:.2f}, {UNITS[s]}: sigma stat {sst:.4f}, sys {ssy:.4f}, tot {stot:.4f}")
        P("   " + ", ".join(f"{k} {v:+.4f}" for k, v in Ss.items()))

# ------------------------------------------------------------------ separability (criteria 2.3, 2.4)
PAIRS = {"canonical": [("C0", "C1"), ("C0", "C2"), ("C0", "C3")], "alt": [("A0", "A1"), ("A0", "A2"), ("A0", "A3")]}
INFO = [("C0", "A0", "footing contrast with Lambda: canonical lock (= fixed-Lambda law, flat) against alt lock (a0 ~ H)"),
        ("C1", "A1", "footing contrast with DES5")]
WORDS = {}
P("")
P("== separability: SEPARABLE if |S_a - S_b| >= 2 sigma_tot of the datum ==")
for foot in ("canonical", "alt"):
    any_sep = False
    for (a, b) in PAIRS[foot]:
        for s in ("S1", "S2", "S3", "S4"):
            r = RES[f"{s}_{foot}"]; d = abs(r["S"][a] - r["S"][b]); x = d / r["s_tot"]; xs = d / r["s_stat"]
            sep = x >= 2.0; any_sep |= sep
            P(f"[{foot}] {a} vs {b} on {s}: |dS| {d:.4f} = {x:.3f} sigma_tot ({xs:.3f} stat only) -> {'SEPARABLE' if sep else 'NOT SEPARABLE'}")
    WORDS[foot] = "EXISTING DATA SEPARATE" if any_sep else "EXISTING DATA DO NOT SEPARATE"
P("")
P("== information (same rule, no word): the footing contrast ==")
for (a, b, txt) in INFO:
    for s in ("S1", "S2", "S3", "S4"):
        for foot in ("canonical", "alt"):
            r = RES[f"{s}_{foot}"]; d = abs(r["S"][a] - r["S"][b])
            P(f"[{foot} errors] {a} vs {b} on {s} ({txt}): |dS| {d:.4f} = {d / r['s_tot']:.3f} sigma_tot ({d / r['s_stat']:.3f} stat only)"
              f" -> {'SEPARABLE' if d / r['s_tot'] >= 2 else 'NOT SEPARABLE'}")

# information: pull of each case against the one slope the record has read (A0ZB3 b_ii, S1; read under its own rules)
b3, lo3, hi3 = -0.238558, -0.656532, 0.205685
s3 = (hi3 - lo3) / 3.92
r1 = RES["S1_canonical"]
P("")
P(f"== information: each case against A0ZB3's read slope b_ii {b3:+.4f} [{lo3:+.4f}, {hi3:+.4f}] (sigma {s3:.4f} from the 95 % interval; with A0ZB5's sys {r1['s_sys']:.4f}) ==")
for k in CASES:
    kk = k.split()[0]; S = r1["S"][kk]
    P(f"   {kk}: S {S:+.4f}, pull {(S - b3) / s3:+.2f} (interval only), {(S - b3) / math.hypot(s3, r1['s_sys']):+.2f} (with sys); "
      f"inside A0ZB3's 95 % interval: {lo3 <= S <= hi3}")

# information: forgetting against lag (L2) for a lock whose target is the canonical DES5 curve
w0 = CPL["DES5"][0]
v_over_H0 = -1.5 * (1 + w0)          # d ln a0_target / d(H0 t) at z = 0
t0H0 = 2 / (3 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM))
P("")
P(f"== information: L2 for a lock that follows the canonical DES5 target: v = d ln a0*/dt today = {v_over_H0:+.4f} H0, t0 = {t0H0:.4f}/H0 (LCDM, Omega_m {OM}) ==")
for mm in (0.5, 0.1, 0.01, 1e-3):
    lag = abs(v_over_H0) * t0H0 / math.log(1 / mm)
    P(f"   start's memory today <= {mm:g}: lag <= {lag:.4f} in ln a0 = {lag / math.log(10):.4f} dex (linear target; information)")

# ------------------------------------------------------------------ K-checks on the case functions
c0 = CASES[KEY["C0"]](np.array(ZS)); a0e = CASES[KEY["A0"]](np.array(ZS))
check("K6 the flat case is 1 and a0 ~ H rises", f"flat max |1-x| {float(np.max(np.abs(c0 - 1))):.1e}; H ratio at z 1 {float(a0e[1]):.4f}",
      float(np.max(np.abs(c0 - 1))) == 0.0 and a0e[1] > 1.5)

P("")
P(f"WORD canonical: {WORDS['canonical']}")
P(f"WORD alt: {WORDS['alt']}")
nfail = sum(not c["ok"] for c in CHECKS)
P(f"{len(CHECKS) - nfail} of {len(CHECKS)} checks pass")
json.dump(dict(mutate=MUT, checks=CHECKS, words=WORDS, results=RES, cases=list(CASES), om=OM),
          open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if nfail == 0 else 1)
