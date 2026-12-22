"""Starless hydrogen clouds against the law. Usage: python3 -I scl1.py [MUTATE]"""
import math, os, sys
H = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; G, MS, KPC = 6.674e-11, 1.98892e30, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LG = math.log10
def law(gN, a0): return gN * (0.5 + math.sqrt(0.25 + a0 / gN))
def speed(M, R, a0): r = R * KPC; return math.sqrt(law(G * M * MS / r ** 2, a0) * r) / 1e3        # turning, at R
def warm(M, a0): return (4 * G * M * MS * a0 / 81) ** .25 / 1e3                                    # random motion
def mean(D, E):                                                                                   # mean with a fitted extra scatter
    s2 = 0.0
    for _ in range(400):
        w = [1 / (e * e + s2) for e in E]; m = sum(a * b for a, b in zip(w, D)) / sum(w); c = sum(a * (b - m) ** 2 for a, b in zip(w, D)); s2 = max(0, s2 * (c / max(len(D) - 1, 1)) ** .5) if s2 else (0.0 if c <= len(D) - 1 else 1e-3)
    return m, sum(w) ** -.5, math.sqrt(s2)
def word(D, E):
    if len(D) < 4: return "TOO FEW"
    m, s, _ = mean(D, E); return "ON THE LAW" if abs(m) <= 2 * s and abs(m) < .10 else "BELOW THE LAW" if m < -.10 and m < -3 * s else "ABOVE THE LAW" if m > .10 and m > 3 * s else "NOT DECIDED"
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(H, "clouds.tsv")) if not l.startswith("#")]
# known answer: a made-up cloud on the law
for ft, a in A0.items(): assert abs(LG(warm(1.33e6, a) / (4 * G * 1.33e6 * MS * a / 81) ** .25 * 1e3)) < 1e-9 and abs(speed(1e7, 3e4, a) / ((G * 1e7 * MS * a) ** .25 / 1e3) - 1) < .02
print("SCL1", "MUTATED: gas mass x 10" if MUT else "", "\nD = log10(measured / predicted speed); 0 = on the law; +-0.30 = a factor two\n")
for ft, a in A0.items():
    D, E, n = [], [], []; print(f"--- {ft} a0 = {a:.4e}")
    for nm, kind, cnt, mh, eh, ms, d, ed, v, ev, sg, R, rule, src in rows:
        mh, eh, ms, d, ed, v, ev, R = map(float, (mh, eh, ms, d, ed, v, ev, R)); M = (1.33 * mh + ms) * (10 if MUT else 1); p = speed(M, R, a) if kind == "turn" else warm(M, a); N = math.sqrt(G * M * MS / (R * KPC)) / 1e3
        e = math.hypot(ev / v / math.log(10), .25 * math.hypot(eh / mh, 2 * ed / d) / math.log(10)); dd = LG(v / p); extra = ""
        if sg != "-": vp = math.sqrt(v * v + 2 * float(sg) ** 2); extra = f"; with gas pressure {vp:.1f} km/s, D {LG(vp / p):+.2f}"
        if cnt == "bracket": m2 = 1.33 * mh * (5.5 / 25) ** 2 * (10 if MUT else 1); extra = f"; at 5.5 Mpc D {LG(v / warm(m2, a)):+.2f}"
        print(f"{nm:13s} {'COUNTS' if cnt == 'yes' else 'listed'}  measured {v:6.1f} +- {ev:4.1f}  law {p:6.1f}  gas alone under Newton {N:5.1f} km/s  D {dd:+.2f} +- {e:.2f}{extra}")
        if cnt == "yes": D.append(dd); E.append(e); n.append(nm)
        if cnt == "bracket": br = (dd, .16)
    m, s, x = mean(D, E); print(f"  counted: {len(D)} clouds, mean D {m:+.2f} +- {s:.2f}, extra scatter {x:.2f} dex -> {word(D, E)}")
    D4, E4 = D + [br[0]], E + [br[1]]; m, s, x = mean(D4, E4); print(f"  with AGC229384 let in: mean D {m:+.2f} +- {s:.2f}, extra scatter {x:.2f} -> {word(D4, E4)}\n")
