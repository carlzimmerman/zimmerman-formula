#!/usr/bin/env python3
"""NCC1N: checks, outside Lean, of what push_beats_weight_2026.tex prints. No data, no network.  python3 -I ncc1n_check.py [mutate]
Works in the repository and in the unpacked archive. "mutate" plants half of Blanchet and Le Tiec's W3 and must fail."""
import hashlib, math, os, re, sys
MUT = "mutate" in sys.argv[1:]; bad = 0
here = os.path.dirname(os.path.abspath(__file__))
proof = next(p for p in (os.path.join(here, "..", "proof"), os.path.join(here, "..", "..", "closure_2026_12_25", "NCC1_what_the_law_of_galaxies_takes")) if os.path.isfile(os.path.join(p, "NCC1_Statement.lean")))
def rd(*p): return open(os.path.join(*p), encoding="utf-8").read()
def say(ok, t):
    global bad; bad += not ok; print(("ok    " if ok else "FAILS ") + t)
c, G, sun, pc, a0 = 299792458.0, 6.6743e-11, 1.98841e30, 3.0856776e16, 1.2e-10
# the numbers after Theorems 2 and 3
w = (3e5 / c) ** 2; say(abs(4 * w / 4e-6 - 1) < 0.01, f"bound over pull at v = 300 km/s, w = v^2: 4 w = {4 * w:.3g} (printed: about four parts in a million)")
say(abs(4 * w / (0.01 / 1.01) / 4e-4 - 1) < 0.02, f"the same beside the stars' share at a0/100: {4 * w / (0.01 / 1.01):.3g} (printed: about four parts in ten thousand)")
say(23.5 < c * c / a0 / pc / 1e9 < 24.5, f"c^2/a0 = {c * c / a0 / pc / 1e9:.1f} Gpc (printed: about 24)")
V = 2e5; edge = V * c / (2 * a0); M = lambda r: V ** 4 * r / (a0 * r + V * V) / G / sun
say(7.9 < edge / pc / 1e6 < 8.3, f"flat curve of 200 km/s ends at {edge / pc / 1e6:.2f} Mpc (printed 8)")
top = V ** 4 / G / a0 / sun; say(abs(top / 1e11 - 1) < 0.05 and abs(M(edge) / top - 1) < 0.002, f"stars' mass grows toward {top:.4g} suns; at the edge {M(edge) / top:.5f} of it (printed 1.0e11)")
half = V * V / a0; say(abs(M(half) / top - 0.5) < 1e-12 and 10.5 < half / pc / 1e3 < 11.5, f"half of it inside {half / pc / 1e3:.2f} kpc (printed 11)")
q = lambda s: s / (1 + s)     # Theorem 3's Q in units of a0
say(abs((0.01 - q(0.01)) / 0.01 - 0.01) < 2e-4 and abs(q(0.01) / (0.01 - q(0.01)) - 100) < 1e-9, "at a0/100: push over weight one part in a hundred, fluid over stars 100")
say(all(abs(g - q(g) - g * g / (1 + g)) < 1e-12 * max(1, g) for g in (1e-3, 0.3, 1, 40)), "g - Q(g) = g^2/(a0 + g)")
# the two-line argument: v^4/(G M a0) = g^2/(a0 (g - Q)) goes to 1 for equal strength, not for Q = s/2 nor for the odd tanh
row = lambda Q: [g * g / (g - Q(g)) for g in (1e-2, 1e-3, 1e-4)]
say(abs(row(q)[-1] - 1) < 1e-3 and row(lambda s: s / 2)[-1] < 1e-3 and row(lambda s: s - s ** 3 / 3)[-1] > 1e3, "v^4/(G M a0) at weak pull: 1 for Theorem 3's Q, to 0 for Q = s/2, without end for an odd smooth Q")
# L = (s^2/2 - s^3/3)/(4 pi G) has slope Q = s - s^2
h = 1e-5; L = lambda s: s * s / 2 - s ** 3 / 3; say(all(abs((L(s + h) - L(s - h)) / 2 / h - (s - s * s)) < 1e-9 for s in (0.01, 0.1, 0.3)), "slope of s^2/2 - s^3/(3 a0) is s - s^2/a0")
# ripples: speed^2 = Q/(s Q') from L(X), X = (e^2 - b^2)/2, by second differences of the Lagrangian, not by the formula
def ripple(s, Q):
    n = 2000; Lf = lambda x: sum((0.5 if i in (0, n) else 1) * Q(x * i / n) for i in range(n + 1)) * x / n if x > 0 else 0.0     # integral of Q
    f = lambda e, b: Lf(math.sqrt((s + e) ** 2 - b * b)); d = 2e-3 * s
    ee = (f(d, 0) - 2 * f(0, 0) + f(-d, 0)) / d / d; bb = -(f(0, d) - 2 * f(0, 0) + f(0, d)) / d / d; return bb / ee
for s in (0.01, 0.05):
    x = ripple(s, q); say(abs(x - (1 + s)) < 2e-3 * s + 1e-4 and x > 1, f"ripple across the field, speed^2 = {x:.5f} at s = {s} a0 for Theorem 3's Q (formula 1 + s/a0 = {1 + s})")
# Blanchet and Le Tiec 2008, eq. 4.22: s = W2 P + W3 P^2/2, Q = 4 pi G P, in units G = a0 = 1
W2, W3 = 4 * math.pi, (16 if MUT else 32) * math.pi ** 2
P = 1e-5; s = W2 * P + W3 * P * P / 2; Q = 4 * math.pi * P; say(abs((s - Q) / s ** 2 - 1) < 1e-3, f"their W2, W3 give (s - Q)/s^2 = {(s - Q) / s ** 2:.5f}/a0")
# Bernard and Blanchet 2015, eq. 2.4: L = (a0^2/8 pi G) W(X), X = s^2/a0^2, W = X - (2/3) X^(3/2); Q = 4 pi G dL/ds
Lb = lambda s: (s * s - 2 / 3 * s ** 3) / 2; say(all(abs((Lb(s + h) - Lb(s - h)) / 2 / h - (s - s * s)) < 1e-9 for s in (0.01, 0.1)), "their W(X) gives Q = s - s^2/a0")
# names, files, hygiene
tex = rd(here, "push_beats_weight_2026.tex"); lean = {f: rd(proof, f) for f in sorted(os.listdir(proof)) if re.fullmatch(r"NCC1_\w+\.lean", f)}
names = sorted({n.replace("\\_", "_") for n in re.findall(r"\\lean\{([^}]*)\}", tex)}); thm = [n for n in names if re.fullmatch(r"g\d+|law_iff_equal|equal_slopes|equal_iff_halves|odd_push|Galaxy", n)]; files = [n for n in names if n.startswith("NCC1_")]
say(all(any(re.search(rf"^(theorem|lemma|structure) {n}\b", t, re.M) for t in lean.values()) for n in thm) and len(thm) >= 10, f"{len(thm)} names the note gives are in the Lean files: {' '.join(thm)}")
say(all((n if n.endswith(".lean") else n + ".lean") in lean for n in files), f"{len(files)} file names it gives are there")
for row_, need in ((r"Theorem \ref{th:one}", [("law_iff_equal", "NCC1_Main"), ("g3", "NCC1_Gal")]), (r"Theorem \ref{th:two}", [("g1", "NCC1_Law"), ("g2", "NCC1_Stars")]), (r"Theorem \ref{th:three}", [("g8", "NCC1_Flat")]), (r"Theorem \ref{th:four}", [("g5", "NCC1_Small"), ("g6", "NCC1_Weak"), ("equal_slopes", "NCC1_Main"), ("odd_push", "NCC1_Main")])):
    line = next(l for l in tex.split("\n") if l.startswith(row_ + " &")).replace("\\_", "_"); say(all(n in line and f in line and re.search(rf"^(theorem|lemma) {n}\b", lean[f + ".lean"], re.M) for n, f in need), f"table row {row_[9:-1]}: names stand in the files it names")
log = rd(here, "rebuild.out") if os.path.isfile(os.path.join(here, "rebuild.out")) else rd(here, "..", "rebuild.out")
say("ACCEPTED: whole" in log and "on Lean's three standard axioms alone 25" in log and "18 of 18 files pass" in log and "sorry" not in log, "the compile made for this note: accepted, 25 theorems on the three standard axioms, 18 of 18 files through leanchecker")
sums = dict((n, d) for d, n in re.findall(r"^([0-9a-f]{64})  (\S+)$", log, re.M)); say(len(sums) == 20 and all(hashlib.sha256(open(os.path.join(proof, n), "rb").read()).hexdigest() == d for n, d in sums.items()), f"{len(sums)} files compiled then are the files here, byte for byte")
say(rd(proof, "ncc1_known.out").count("\npass") + rd(proof, "ncc1_known.out").startswith("pass") == 19 and rd(proof, "build.out").count("(wanted ") == 12 and "ACCEPTED: changed" in rd(proof, "build.out"), "19 checks outside Lean pass, 12 changed texts refused, in the logs")
body = tex.split("\\begin{thebibliography}")[0]; cites = {x for g in re.findall(r"\\cite\{([^}]*)\}", tex) for x in g.split(",")}; items = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
say("--" not in body and not re.search("[\u2013\u2014]", tex) and cites == items and "/" + "Users/" not in tex, f"no long dashes, no home path, {len(items)} references all cited and all given")
print("all checks pass" if not bad else f"{bad} checks fail"); sys.exit(1 if bad else 0)
