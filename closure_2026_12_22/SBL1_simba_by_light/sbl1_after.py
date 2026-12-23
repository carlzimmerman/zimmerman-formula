"""SBL1, after the count, no vote: other random draws; how far Simba's star masses must be off before the word goes. Same functions as sbl1.py. -> sbl1_after.out"""
from sbl1 import *; np.seterr(all="ignore"); J, hist = sky()
for s in (8, 9, 10): show(f"S, random draw {s}", measure(Simba(seed=s), J, hist)[0])
for s in (.03, .05, .07, .15): show(f"S, star masses {s:+.2f} dex", measure(Simba(shift=s), J, hist)[0])
show("N, random draw 8", measure(Simba("N", seed=8), J, hist)[0]); show("N, r4 concentration", measure(Simba("N", halo="relation"), J, hist)[0])
open(os.path.join(HERE, "sbl1_after.out"), "w").write("\n".join(OUT) + "\n")
