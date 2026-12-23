"""recount.json against a printed output of addendum2_window.py: python3 compare.py [path of the .out]. Every difference above 0.05. review; information only; adopts nothing"""
import re, sys, os, json, math
H = os.path.dirname(os.path.abspath(__file__)); f = None; T = {}; n = 0
p = sys.argv[1] if len(sys.argv) > 1 else H + "/../addendum2_window.out"
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    src = open(H + "/recount.py").read().split("# ---------------------------------------------------------------- candidate 1")[0]; g = {"__file__": H + "/recount.py", "__name__": "x"}; exec(compile(src, "recount", "exec"), g)
num = lambda s: [float(x) for x in re.findall(r"-?\d+\.\d+", s)]
for l in open(p):
    m = re.match(r"(canonical|alt), without", l)
    if m: f = m[1]
    m = re.match(r"  theta ([\d.]+),\s+([\d.]+) per Mpc: ", l)
    if not m or f is None or "every pass:" in l or "kpc off at" in l: continue
    k = (f, float(m[1]), float(m[2])); c = l[m.end():].split("|")
    if len(c) < 5: continue
    L, cl, r = num(c[0])[0], num(c[1]), num(c[2])[0]; me = g["clus"][k]; row = [("light", L, g["light"][k]), ("clusters 0.2", cl[0], me[0]), ("clusters 0.3", cl[1], me[1]), ("core", cl[2], me[2]), ("rotation", r, g["rot"][k])]
    q0 = num(c[3]); q1 = [math.sqrt(g["light"][k] ** 2 + g["rot"][k] ** 2 + me[i] ** 2) for i in (0, 1, 2)]; row += list(zip(("sum 0.2", "sum 0.3", "sum core"), q0, q1))
    if len(c) > 5 and k in g["BO"]:
        e = num(c[4]); b = g["BO"][k]; row += [("Bullet (0.1 rounding)", e[1], b[0]), ("Bullet and start (0.1 rounding)", e[2], b[1])]
        for j in (0, 1): row += [("all, " + ("misfit", "start")[j] + s, x, math.sqrt(q1[i] ** 2 + b[j] ** 2)) for (i, s), x in zip(enumerate((" 0.2", " 0.3", " core")), num(c[5 + j]))]
    elif ("not run" in c[4]) == (k in g["BO"]): print(k, "one of us has a Bullet reading, the other not")
    for a, x, y in row:
        n += 1
        if abs(x - y) > (.1 if "rounding" in a else .05): print(f"{k}: {a}: theirs {x:.2f}, mine {y:.2f}")
print(n, "numbers compared")
