"""OPR9: pairs + lone galaxies' light (CLF5) + heavy galaxies' curves (OPR6) for one stiffness of form B's clock today.
python3 opr9_joint.py          -> opr9_joint.out
python3 opr9_joint.py turned   -> opr9_turned_round.out (sabotage: the curves' term with its sign turned round), exit 1
Rules: FROZEN_CRITERIA.md. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, re, sys
import numpy as np
from scipy.stats import chi2, norm

HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, "..")
SAB = sys.argv[1:] == ["turned"]; SIGN = -1.0 if SAB else 1.0
OUT = []; BAD = 0
def P(s=""): print(s, flush=True); OUT.append(s)
def ck(ok, s):
    global BAD
    BAD += not ok; P(("PASS " if ok else "FAIL ") + s)

def fair(Q, k):
    """Q as a chi-square with k degrees of freedom -> two-sided number of errors of a normal curve"""
    return norm.isf(chi2.sf(np.maximum(Q, 0), k) / 2)

# --- CLF5: light, pairs, joint (weakest row, milder program)
J = {}
for line in open(os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock", "clf5_joint.out")):
    h = re.match(r"(canonical|alt) \(", line)
    if h: f = h.group(1); J[f] = []
    r = re.match(r"\s+([\d.]+) \| ([\d.]+) ([\d.]+) \| ([\d.]+) \| ([\d.]+) ([\d.]+) \| ([\d.]+) ", line)
    if r: J[f].append([float(x) for x in r.groups()])
J = {f: np.array(v) for f, v in J.items()}      # mu, light main, light second, pairs, joint main, joint second, counts
S = json.load(open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_sparc.json")))
MU = np.round(np.arange(0, 10.001, 0.05), 2)

def D(f, name=None):
    """curves: chi-square of A = 1 less that of A = 0, on MU"""
    ks = sorted(S[f], key=float); v = [0.0]
    for k in ks:
        A, s = (S[f][k]["A"], S[f][k]["s"]) if name is None else S[f][k]["out"][name]
        v.append(SIGN * (1 - 2 * A) / s ** 2)
    return np.interp(MU, [0.0] + [float(k) for k in ks], v)

def spans(mask):
    i = np.where(mask)[0]
    if not len(i): return "nowhere"
    g = np.split(i, np.where(np.diff(i) > 1)[0] + 1)
    return ", ".join(f"{MU[a[0]]:g} to {MU[a[-1]]:g}" for a in g)

def word(z):
    if (z >= 5).all(): return "NOTHING LEFT"
    if (z >= 3).all(): return "ONLY STRAINED LEFT " + spans(z < 5)
    return "WINDOW " + spans(z < 3)

for f in ("canonical", "alt"):
    c = J[f]; Jm = np.interp(MU, c[:, 0], c[:, 6]); Li = np.interp(MU, c[:, 0], np.minimum(c[:, 1], c[:, 2]))
    names = sorted(S[f][next(iter(S[f]))]["out"]); rows = {"all galaxies": D(f)}
    rows.update({n + " out": D(f, n) for n in names})
    P(f"=== {f}: {len(names)} heavy galaxies; {len(c)} stiffnesses from CLF5")
    def score(base2, k):
        Q = {r: base2 + d - d.min() for r, d in rows.items()}; M = np.array(list(Q.values())); w = M.argmin(0)
        return Q["all galaxies"], M.min(0), [list(Q)[i] for i in w], k
    Qa, Qw, wr, _ = score(Jm ** 2, 3)
    P("mu | light+pairs J | curves D, all | usual: all galaxies, weakest | fair (3 degrees of freedom): all, weakest | weakest row")
    for m in (0, 0.5, 1, 1.5, 2, 2.3, 2.6, 3, 3.5, 4.2, 5, 6.3, 8, 10):
        i = int(np.argmin(abs(MU - m)))
        P(f"{MU[i]:5.2f} | {Jm[i]:.2f} | {rows['all galaxies'][i]:+7.2f} | {Qa[i]**.5:.2f} {Qw[i]**.5:.2f} | {fair(Qa[i],3):.2f} {fair(Qw[i],3):.2f} | {wr[i]}")
    u, z = np.sqrt(Qw), fair(Qw, 3); ua, za = np.sqrt(Qa), fair(Qa, 3)
    P(f"lowest: usual {ua.min():.2f} at {MU[ua.argmin()]:g} (all galaxies), {u.min():.2f} at {MU[u.argmin()]:g} (weakest); fair {za.min():.2f} at {MU[za.argmin()]:g}, {z.min():.2f} at {MU[z.argmin()]:g}; chance {chi2.sf(Qw.min(),3):.1e}")
    # DEPARTURES.md D2: at the best shared stiffness itself three data sets leave two degrees of freedom, not three
    P(f"at the best point, 2 degrees of freedom: {fair(Qa.min(),2):.3f} (all galaxies), {fair(Qw.min(),2):.3f} (weakest); CLF5 alone, 1 degree of freedom: {Jm.min():.2f}")
    wu, wf = word(u), word(z)
    P(f"WORD {f}: {wf}" + (" [FRAGILE: the usual score says " + wu + "]" if wu.split(" ")[0] != wf.split(" ")[0] else f" (usual score: {wu})"))
    P(f"  usual score, all galaxies: {word(ua)}")
    J2 = fair(Jm ** 2, 2); P(f"  CLF5 alone, light and pairs, 2 degrees of freedom: lowest {J2.min():.2f} at {MU[J2.argmin()]:g}; {word(J2)}")
    _, Q2, _, _ = score(Li ** 2, 2); l2 = fair(Q2, 2)
    P(f"  without the pairs, light and curves, 2 degrees of freedom: lowest {l2.min():.2f} at {MU[l2.argmin()]:g}; {word(l2)}; ruled out from {MU[np.where(l2 >= 5)[0][0]]:g}, strained from {MU[np.where((l2 >= 3) & (MU > 1))[0][0]]:g}" if (l2 >= 5).any() else f"  without the pairs: {word(l2)}")
    if not SAB:
        known = {"canonical": {2.3: 5.02, 3.5: 5.4, 5: 6.6}, "alt": {2.6: 5.6, 3.5: 6.1, 5: 8.1}}[f]
        got = {m: Qa[int(np.argmin(abs(MU - m)))] ** .5 for m in known}
        ck(all(abs(got[m] - v) <= 0.05 for m, v in known.items()), "sums known by hand: " + ", ".join(f"{m:g}: {got[m]:.2f} against {v}" for m, v in known.items()))
        # added after the line above failed (DEPARTURES.md D1): the curves' term against the column OPR6 itself printed
        T = open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_grade.out")).read().split("=== " + f)[1].split("===")[0]
        t = {float(a): float(b) for a, b in re.findall(r"^\s+([\d.]+) \|[^|]*\|[^|]*\|[^|]*\| [+-][\d.]+, ([+-][\d.]+),", T, re.M)}
        dd = [abs(np.interp(m, MU, D(f)) - v) for m, v in t.items() if abs(m * 20 - round(m * 20)) < 1e-9]
        ck(len(dd) >= 10 and max(dd) < 0.006, f"curves' term against OPR6's printed column at {len(dd)} stiffnesses: largest difference {max(dd):.4f}")
        ck(abs(Qa[0] ** .5 - Jm[0]) < 1e-9, "at mu 0 the curves add nothing")
        ck(abs(fair(9.0, 1) - 3) < 1e-9, "Q = 9 with one degree of freedom is 3 errors")
    P()
P("SABOTAGE" if SAB else ("ALL PASS" if not BAD else f"{BAD} FAIL"))
open(os.path.join(HERE, "opr9_turned_round.out" if SAB else "opr9_joint.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if SAB or BAD else 0)
