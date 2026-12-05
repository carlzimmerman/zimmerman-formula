# B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory.
"""UQ1 -- one clock-quantum mass against the record's window and the published small-scale bounds.  Criteria FROZEN_CRITERIA.md.
Run: python3 -I -B uq1.py  (-> uq1.out / uq1.json);  python3 -I -B uq1.py --mutate  (P1-P5 x 1e-3).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys, os, math, json

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


hbar, c, eV, pc = 1.054571817e-34, 299792458.0, 1.602176634e-19, 3.0856775814913673e16
FLOOR = {"canonical": 21.68, "alt": 22.85}
PLANETS = {"Mars": (0.173, 24.1e3), "Saturn": (0.035, 9.69e3), "Earth": (0.028, 29.8e3)}
CONV = {"C-hbar": 1.0, "C-h": 2 * math.pi, "C-gran": math.pi}
f = 1e-3 if MUT else 1.0
PB = {"P1 Lya Rogers-Peiris 2021": (2e-20 * f, True), "P2 Lya Irsic 2017 (cons.)": (2.0e-21 * f, True),
      "P3 dwarf heating Dalal-Kravtsov 2022": (3e-19 * f, True), "P4 MW satellites Nadler 2021": (2.9e-21 * f, True),
      "P5 lensing Powell 2023": (4.4e-21 * f, False)}      # True = assumes all of dark matter
CLASSES = [("wide binaries", (0.3e3, 1e3), (0.01, 0.15)), ("ultra-faint dwarfs", (3e3,), (30,)), ("classical dwarfs", (10e3,), (300,)),
           ("outer globulars", (0.8e3,), (20,)), ("LITTLE THINGS dwarfs", (30e3,), (1000,)), ("SPARC spirals", (150e3,), (1e4,))]


def to_eV(m): return m * c * c / eV


R = dict(lane="UQ1", mutate=MUT, footings={})
P("=" * 100); P("UQ1  clock-quantum squeeze" + ("   *** MUTATE: P1-P5 x 1e-3 ***" if MUT else "")); P("=" * 100)
CHK = {}; words = {}; r1_all = {}
for foot in FLOOR:
    P(f"\n--- footing {foot}")
    rowf = {}; r1 = {}
    for cn, fac in CONV.items():
        ups = {p: fac * hbar / (24 * math.sqrt(r) * pc * v) for p, (r, v) in PLANETS.items()}
        ups.update({f"Pal {n}": fac * hbar / (FLOOR[foot] * pc * v) for n, v in (("4", 0.88e3), ("14", 0.71e3))})
        lows = {f"dwarfs {int(v / 1e3)} km/s": fac * hbar / (90 * pc * v) for v in (20e3, 60e3)}
        bind_hi = min(ups, key=ups.get); bind_lo = max(lows, key=lows.get)
        m_hi, m_lo = to_eV(ups[bind_hi]), to_eV(lows[bind_lo])
        ok = m_lo <= m_hi
        strongest1 = max(v for v, _ in PB.values()); strongest2 = max(v for v, a in PB.values() if not a)
        r1w = "EXCLUDED" if m_hi < strongest1 else "ALLOWED"
        r2w = "EXCLUDED" if m_hi < strongest2 else "ALLOWED"
        surv1 = [max(m_lo, strongest1), m_hi] if r1w == "ALLOWED" else None
        surv2 = [max(m_lo, strongest2), m_hi] if r2w == "ALLOWED" else None
        r1[cn] = r1w
        P(f"  {cn:7s}: record window m c^2 [{m_lo:.3e}, {m_hi:.3e}] eV ({'non-empty' if ok else 'EMPTY'}; upper set by {bind_hi}, lower by {bind_lo})")
        P(f"           reading 1 (all of the cold component; strongest bound {strongest1:.1e} eV): {r1w}"
          + (f", surviving [{surv1[0]:.2e}, {surv1[1]:.2e}]" if surv1 else f" (m_hi below it by x{strongest1 / m_hi:.1f})"))
        P(f"           reading 2 (small fraction; P5 only, {strongest2:.1e} eV): {r2w}" + (f", surviving [{surv2[0]:.2e}, {surv2[1]:.2e}]" if surv2 else ""))
        for name, (b, alld) in PB.items():
            P(f"             {name:38s} {b:.1e} eV  {'(all DM)' if alld else '(any fraction)'}  window {'below' if m_hi < b else 'reaches above'}")
        if foot == "canonical":
            preds = {}
            for cl, vs, ss in CLASSES:
                Ls = [fac * hbar / (m * eV / c / c * v) / pc for m in (m_lo, m_hi) for v in vs]
                preds[cl] = [min(Ls), max(Ls)]
                P(f"             predict {cl:21s} L* {min(Ls):10.3g} - {max(Ls):10.3g} pc  (size {'-'.join(str(s) for s in ss)} pc; L*/size {min(Ls) / max(ss):.2g} - {max(Ls) / min(ss):.2g})")
        else:
            preds = None
        rowf[cn] = dict(window_eV=[m_lo, m_hi], nonempty=ok, bind=[bind_lo, bind_hi], reading1=r1w, reading2=r2w, surv1=surv1, surv2=surv2, predictions=preds)
    R["footings"][foot] = rowf
    words[foot] = "B2 EXCLUDED AS THE COLD COMPONENT" if all(w == "EXCLUDED" for w in r1.values()) else \
        "B2 SURVIVES (" + ", ".join(k for k, w in r1.items() if w == "ALLOWED") + ")"
    r1_all[foot] = r1
    w = rowf["C-hbar"]["window_eV"]
    k1 = abs(w[0] / 1.065e-21 - 1) < 1e-3 and abs(w[1] / 7.971e-21 - 1) < 1e-3
    k2 = all(abs(rowf[cn]["window_eV"][i] / (CONV[cn] * w[i]) - 1) < 1e-12 for cn in CONV for i in (0, 1))
    CHK[f"K1_{foot}"] = k1; CHK[f"K2_{foot}"] = k2
    P(f"  [K1_{foot}] {'PASS' if k1 else 'FAIL'} C-hbar window = NIS1's [1.065e-21, 7.971e-21] eV to 0.1 %;  [K2_{foot}] {'PASS' if k2 else 'FAIL'} C-h, C-gran = 2 pi, pi x C-hbar")
    P(f"  UQ1 WORD [{foot}]{' (MUTATE: not a word)' if MUT else ''}: {words[foot]}   | reading 2: " + ", ".join(f"{k} {rowf[k]['reading2']}" for k in CONV))
ok = all(CHK.values())
if MUT:
    bite = all(w == "ALLOWED" for r in r1_all.values() for w in r.values())
    P(f"\n  MUTATE: reading 1 {'ALLOWED under all conventions -> the comparison bites' if bite else 'NOT all ALLOWED -> the comparison does not bite (lane fails)'}")
    code = 0 if (bite and ok) else 1
else:
    P(f"\n  gates: {'ALL PASS' if ok else 'FAIL'}")
    code = 0 if ok else 1
P("  B2 relabels L*; it does not derive it. kappa = 1/2 and 5.41 FITTED; adopts nothing. No line here says the data confirm, support or rule out a theory.")
R.update(checks=CHK, words=words if ok else "NOT EVALUABLE")
open(os.path.join(HERE, f"uq1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"uq1{TAG}.json"), "w"), indent=1)
sys.exit(code)
