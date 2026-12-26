"""TID1, the stream: the made-up skies of tid1_flow_mock.py side by side, and where the galaxies' law would put the doors. No real motion. python3 -B -W ignore tid1_flow_known.py"""
from tid1_flow import *
OUT = []
def say(s): print(s, flush=True); OUT.append(s)
c, m = flowload(); C = c.set_index("id"); A = flowasked("fore"); say("made-up skies: stream F and stretch H (1 = as Newton and the tide ask, 0 = none), clusters over 100 million years old, nearer than 2 kpc"); R = {}
for kind in ("tide", "law", "still", "grow", "spin", "lost", "dirt"):
    for f in sorted(glob.glob(os.path.join(BIG, f"flowmock_{kind}_*.npz"))):
        z = np.load(f); U = C.loc[z["id"]]; k = U.distance_50.values < 2000; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / U.distance_50.values; b, d = Stack(z["G"][k], z["E"][k], A.loc[z["id"]][k], r[k]).read(60); R.setdefault(kind, []).append(b); say(f"  {kind:5s} {f[-5]}: F {b[0]:+.2f} +- {d[0]:.2f}  H {b[1]:+.2f} +- {d[1]:.2f}  growth {1e3 * b[2]:+.1f} km/s per kpc")
for k, v in R.items(): v = np.array(v); say(f"{k:5s} mean of {len(v)}: F {v[:, 0].mean():+.2f}, scatter {v[:, 0].std(ddof=1) if len(v) > 1 else np.nan:.2f}; H {v[:, 1].mean():+.2f}, scatter {v[:, 1].std(ddof=1) if len(v) > 1 else np.nan:.2f}")
a0 = A0["canonical"] / (1e6 / 3.0857e16)
for M in (100., 250., 1000.):
    rN = (GN * M / TX) ** (1 / 3); r = rN
    for _ in range(200): g = GN * M / r ** 2; r = .5 * r + .5 * (.5 * (g + np.sqrt(g * g + 4 * a0 * g))) / TX
    say(f"doors of a cluster of {M:.0f} suns: Newton {rN:.1f} pc from its middle, the law {r:.1f} pc")
k = (C.age > 8) & (C.distance_50 < 2000) & C.index.isin(A.index); U = C[k]; a = A.loc[U.index]; f = np.degrees(np.arccos(abs(np.cos(phi(U))))); say(f"{k.sum()} clusters; middle: distance {U.distance_50.median():.0f} pc, mass {U.M.median():.0f} suns, half-star radius over tidal radius {(U.R / U.RJ).median():.2f}, age {10 ** (U.age.median() - 6):.0f} million years, error of the line-of-sight speed {U.radial_velocity_error.median():.2f} km/s; {(~U.seen).sum()} not read by OCL1")
for lo, hi in ((0, 20), (20, 40), (40, 60), (60, 75), (75, 90)): q = (f >= lo) & (f < hi); say(f"  l direction {lo} to {hi} degrees from the line to the Galaxy's centre, {q.sum()} clusters: asked slope along l {1e3 * a.ll[q].mean():+.1f} (stream {1e3 * a.fll[q].mean():+.1f}, stretch {1e3 * (a.ll - a.fll)[q].mean():+.1f}), along b {1e3 * a.bb[q].mean():+.1f} km/s per kpc")
open(os.path.join(HERE, "tid1_flow_known.out"), "w").write("\n".join(OUT) + "\n")
