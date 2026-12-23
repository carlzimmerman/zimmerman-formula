"""CNL1 blind, after the sky, information only: (a) how often a planted-law practice sky shows a SHORT rung; (b) what word 1 says of ordinary halos when their needs are lowered to the level seen on the sky (0.75). Reads blind_practice.out/.json and blind_sky_main.json. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
from blind_sky import *; import re; from collections import Counter
OUT = []
def Q(s): print(s, flush=True); OUT.append(s)
J = json.load(open(os.path.join(HERE, "blind_practice.json"))); L = open(os.path.join(HERE, "blind_practice.out")).read().splitlines(); M = json.load(open(os.path.join(HERE, "blind_sky_main.json")))["res"]
for f in FT:
    g = [x[6] for x in J[f"{f}|{f}"]]; Q(f"law planted {f}: SHORT rungs per rung in {len(g)} skies: {[sum(a[q] == 'SHORT' for a in g) for q in range(NR)]}"); g = [x[6] for x in J[f"halos|{f}"]]; Q(f"ordinary halos {f}: SHORT rungs per rung in {len(g)} skies: {[sum(a[q] == 'SHORT' for a in g) for q in range(NR)]}")
    N = [np.array([float(t) for t in re.search(r"need ([\d. ]+?) \|", l).group(1).split()]) for l in L if l.startswith(f"halos read on {f}")]
    for arm in ("fresh", "catalogue"):
        r = M[arm]["2"]; e = pick(r, f)[1]; H, G_ = holds(r["stars"], WSTAR[f, 2], GAS["best"]["2"], GAS["upper"]["2"]); shift = np.array(SIM[arm, 2]["halos_" + f]) / np.array(SIM["fresh", 2]["halos_" + f])
        for lev in (1., .75): w = [word1(n * lev * (shift if arm == "catalogue" else 1), e, np.array(SIM[arm, 2][f]), H, G_)[0] for n in N]; Q(f"  ordinary halos x {lev}, errors of the {arm} arm, {f}: {dict(Counter(w))}")
Q("(the catalogue lines reuse the fresh practice needs, whose scatter is wider than the catalogue arm's own)")
open(os.path.join(HERE, "blind_after.out"), "w").write("\n".join(OUT) + "\n")
