"""CLF1 part D: this lane's bends (clf1_ring_blind_points.out) against the blind reader's table (blind/REPORT.md) at its sixteen points. Line, written after both were seen: 1 per cent. python3 -B clf1_blind_compare.py"""
import os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); m = {(float(x[1]), float(x[2])): float(x[3]) for x in re.finditer(r"lam (\S+) h 0.2 q\s+(\S+): b (\S+);", open(H + "/clf1_ring_blind_points.out").read())}
t = open(H + "/blind/REPORT.md").read(); t = t[t.index("| L | q 0.3 |"):]; L = []; w = 0; n = 0
for l in t.split("\n")[2:6]:
    c = [x.strip() for x in l.strip("| ").split("|")]
    for q, v in zip((0.3, 1.0, 3.0, 10.0), c[1:]): d = m[float(c[0]), q] / float(v) - 1; w = max(w, abs(d)); n += 1; L.append(f"lam {c[0]:>3} q {q:4g}: first {m[float(c[0]), q]:+.5f}, blind {v}, difference {100*d:+.2f} per cent")
L.append(f"{'PASS' if n == 16 and w < 0.01 else 'FAIL'}: {n} points, largest difference {100*w:.2f} per cent"); print("\n".join(L)); open(H + "/clf1_blind_compare.out", "w").write("\n".join(L) + "\n"); sys.exit(not (n == 16 and w < 0.01))
