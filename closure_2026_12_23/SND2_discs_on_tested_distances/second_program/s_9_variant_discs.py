"""AFTER THE FACT: disc slopes on the variant map."""
from s_4_slope import *
rng = np.random.default_rng(9); d = load('map_bias.npz')
for foot, a0 in FOOT.items():
    for tag, lo, kw in (('ALL', 0, {}), ('LONE', 1, {}), ('LINE SHAPE AND SIZE OUT', 0, dict(bare=True))):
        P = prepare(d, a0, **kw); print(show(foot + ' ' + tag, run(P, rng, bool(lo)), P), flush=True)
