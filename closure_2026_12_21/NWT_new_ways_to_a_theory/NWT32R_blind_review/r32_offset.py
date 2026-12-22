#!/usr/bin/env python3
"""NWT32R step 1, second script: lens by lens, how far is the published mass (BEST + flux scale + 0.056) from the gate's
cutting mass (MED + 0.15), and what do the gate's own lenses weigh on the published scale?
  nice -n 10 python3 -B r32_offset.py   -> r32_offset.out      (needs cache/iso.npz from r32_blind.py)
Information only; adopts nothing."""
import contextlib, io, os
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "r32_blind.py")).read()
cut = src.index("# ------------------------------------------------ what the released files say")
NS = {"__file__": os.path.join(HERE, "r32_blind.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "r32_blind.py", "exec"), NS)
np, DEF, KEY, LN, BINS, lmgal, lmean = (NS[k] for k in ("np", "DEF", "KEY", "LN", "BINS", "lmgal", "lmean")); OUT = []


def P(s):
    print(s, flush=True); OUT.append(s)


key = {(a, d): i for i, (a, d) in enumerate(zip(NS["ra"], NS["dec"]))}; ix = np.array([key[(a, d)] for a, d in zip(LN["ra"], LN["dec"])])
pub, gate, ty = DEF[KEY][ix], LN["logM"], LN["typ"]; assert np.allclose(gate, NS["med"][ix] + 0.15)
D = pub - gate
P(f"gate's {len(ix):,} lenses: published mass minus the gate's cutting mass, 16/50/84 = " + "/".join(f"{v:+.3f}" for v in np.percentile(D, [16, 50, 84]))
  + f"; early types {np.median(D[ty == 1]):+.3f}, late {np.median(D[ty == 0]):+.3f}")
E = NS["EDG"]; bp = np.digitize(pub, E) - 1; bg = np.digitize(gate, E) - 1
for i in range(4):
    m = bg == i
    P(f"  gate bin {i + 1}: N {m.sum():,}; median offset {np.median(D[m]):+.3f}; the same lenses on the published scale log<M_gal> {lmean(lmgal(pub[m])):.3f} (published bin: {NS['PUB'][i]:.2f}); "
      f"in the same published bin {np.mean(bp[m] == i):.2f}, in a heavier one or above 1e11 {np.mean(bp[m] > i):.2f}, in a lighter one {np.mean(bp[m] < i):.2f}")
s = NS["ISO"]["bestfs"] & (DEF[KEY] < 11) & (DEF[KEY] >= 8.5); mb = ~np.isfinite(NS["med"])
P(f"list rebuilt with the paper's mass: {np.mean(mb[s]):.3f} have no MASS_MED (the gate's list drops them), per bin "
  + " ".join(f"{np.mean(mb[s & (DEF[KEY] >= a) & (DEF[KEY] < c)]):.2f}" for a, c in BINS) + f"; {np.mean(np.isin(np.nonzero(s)[0], ix)):.2f} of it is also in the gate's list")
open(os.path.join(HERE, "r32_offset.out"), "w").write("\n".join(OUT) + "\n")
