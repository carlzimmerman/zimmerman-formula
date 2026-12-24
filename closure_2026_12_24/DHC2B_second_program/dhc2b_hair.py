"""DHC2B, after the vote, no vote: how near the line the groups stand on alt at history 0.4. log10(measured / model) for gas alone and gas doubled; they agree if one body is at -0.1000 or above. python3 -B dhc2b_hair.py -> dhc2b_hair.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
from dhc2b_lib import *; L = []
for f in FO:
    for lab, v in (("without the clause, seeds 1 2 3", ("vote", "seed2", "seed3")), ("with it, seeds 1 2 3", ("h6", "h6s2", "h6s3")), ("settled = below a third", ("h3",))): L.append(f"{f}, history 0.4, {lab}: " + "; ".join("%+.4f %+.4f" % tuple(GP.miss(x, st, f, .4)[0] for st in (1, 2)) for x in v))
L.append(END); print("\n".join(L)); open(HERE + "/dhc2b_hair.out", "w").write("\n".join(L) + "\n")
