"""WBM28 C1: all made-up skies together (plant_*.out: the 4 a value that the rules name; more_*.out: 8 more, departure D1)"""
import re, glob, numpy as np
R = {}
for f in glob.glob("plant_*.out") + glob.glob("more_*.out"):
    for l in open(f):
        m = re.match(r"planted tight (\S+) rest (\S+) sky (\d+): phi (\S+) \+- (\S+) .*tight (\S+) \+- (\S+) \(over 0 (\S+), over 1 (\S+)\)", l)
        if m: R.setdefault((m[1], m[2]), {})[int(m[3])] = [float(m[i]) for i in (4, 5, 6, 7)]
for k, v in sorted(R.items()):
    a = np.array([v[i] for i in sorted(v)]); b = a[:4]; s = lambda x: (x.mean(), x.std(ddof=1) / len(x) ** .5, x.std(ddof=1)); print("planted 3 to 100 au %s, rest %s: first 4 phi %.2f T %.2f | all %2d: phi %.2f +- %.2f, sky to sky %.2f (own error %.2f) | T %.2f +- %.2f, sky to sky %.2f (own error %.2f)" % (*k, b[:, 0].mean(), b[:, 2].mean(), len(a), *s(a[:, 0]), a[:, 1].mean(), *s(a[:, 2]), a[:, 3].mean()))
