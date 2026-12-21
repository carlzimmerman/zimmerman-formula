#!/usr/bin/env python3
"""OCR1C: what the repaired Cepheid bins do to the lanes that quoted OCR1's 240.28 km/s (MWCUR1, G12R1, P3RC, OUT1). Post hoc, information.
  python3 -B ocr1c_corrections.py      reads the ocr1c_*_file.json files; changes no other lane's file or word. Adopts nothing.
"""
import json, os, re, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); LOG = []; bad = 0
def say(s): print(s); LOG.append(s)
MODES = ("frozen", "nofar", "clean5"); F = {m: json.load(open(os.path.join(HERE, f"ocr1c_{m}_file.json"))) for m in MODES}
rec = json.load(open(os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")))["curve"]
b = {}
say("[1] the 8-9 kpc bin, and MWCUR1's comparison with the record's own giant-star curve")
for m in MODES:
    R, V, s = (np.array(F[m]["curve"][k]) for k in ("R", "V", "sigma_stat")); i = int(np.where((R >= 8) & (R < 9))[0][0]); r0 = float(np.interp(R[i], rec["R"], rec["V"])); b[m] = (R[i], V[i], s[i])
    say(f"  {m:<7} R {R[i]:.3f}: {V[i]:.2f} +- {s[i]:.2f}; record {r0:.2f}; difference {V[i] - r0:+.2f} km/s")
say("[2] G12R1's cases C13 / C12 through LFL1 (unedited): vector Delta, canonical / alt; it printed -2.567 / +4.524 and -6.084 / -0.608")
LF = os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"); tmp = tempfile.mkdtemp(); D = {}
for m in MODES:
    for tag, lo in (("C13", 0.0), ("C12", 6.0)):
        A = json.loads(json.dumps(F[m])); c = A["curve"]; k = [i for i, r in enumerate(c["R"]) if r >= lo]
        for q in ("R", "V", "sigma_stat"): c[q] = [c[q][i] for i in k]
        p = os.path.join(tmp, f"{m}_{tag}.json"); json.dump(A, open(p, "w")); o = subprocess.run([sys.executable, "-B", LF, "--score", p], capture_output=True, text=True).stdout
        L = re.findall(r"\[(canonical|alt)\] vector: N (\d+).*?Delta ([+-][\d.]+).*?-> ([A-Z ]+(?:\([^)]*\))?)", o); D[m, tag] = {a: float(d) for a, _, d, _ in L}
        say(f"  {m:<7} {tag}: " + "; ".join(f"[{a}] N {n} Delta {d} {w.strip()}" for a, n, d, w in L))
ok = abs(D["frozen", "C13"]["canonical"] + 2.567) < 0.01 and abs(D["frozen", "C12"]["canonical"] + 6.084) < 0.01; bad += not ok; say(f"  known answer (frozen file reproduces G12R1): {'PASS' if ok else 'FAIL'}")
say("[3] P3RC case C: P3 is linear in X^2; line through its own D and C rows, checked on its R1 and T rows")
k = (0.012488 - 0.007005) / (240.279**2 - 214.9**2); P3 = lambda X: 0.007005 + k * (X * X - 214.9**2)
ok = abs(P3(229.4) - 0.010063) < 3e-6 and abs(P3(243.45) - 0.013215) < 3e-6; bad += not ok; say(f"  known answers: P3(229.4) {P3(229.4):.6f} (0.010063), P3(243.45) {P3(243.45):.6f} (0.013215): {'PASS' if ok else 'FAIL'}")
for m in MODES:
    X = b[m][1]; c, a = (P3(X) - 0.006914) / 0.0008, (P3(X) - 0.007824) / 0.0008; w = "EXCLUDED" if min(c, a) >= 5 else ("CONSISTENT" if max(c, a) <= 2 else "UNDECIDED")
    say(f"  {m:<7} X {X:.2f}: P3 {P3(X):.6f}; {c:.2f} / {a:.2f} sigma above the phantom band (canonical / alt): case word {w}")
say("  P3RC's lane word needs all four cases to agree; D and B2 are CONSISTENT, B1 UNDECIDED, so it stays UNDECIDED either way.")
open(os.path.join(HERE, "ocr1c_corrections.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if bad else 0)
