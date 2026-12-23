"""WLS1 forecasts, reach and null checks; cross shear stands in for the light. python3 -W ignore -B wls1_forecast.py"""
from wls1_lib import *; T0 = time.time(); F = Field(reps=(("main", range(4), True),)); m = F.tm(); nm = ["law canonical", "law alt", "simulated", "halo by spin", "halo by spin, ended"] + [f"law canonical {c:.0f}" for c in CUTS]; B = F.sums(nm, comp=1); OUT_ = open(os.path.join(H, "wls1_forecast.out"), "w")
def P(s): print(s, flush=True); OUT_.write(s + "\n")
P("lenses by set and class: " + "; ".join(f"{n} " + " ".join(str(((F.set == i) & (F.cl == c)).sum()) for c in range(6)) for i, n in enumerate(SETS)))
t = B.sum(0); rr = [(r, r + 1) for r in range(2, NR)]; E1 = lambda i: (m[:, :] * t[i, :, :, 2]).sum(0)[2:] / (m * t[i, :, :, 7]).sum(0)[2:]
for i, n in enumerate(SETS): P(f"{n}: light from the halos around over the law's, rings 45 to 1000 kpc: " + " ".join(f"{v:+.2f}" for v in E1(i)))
def ratio(k, i=0, rg=OUT): return (m * t[i, :, :, 7 + k])[:, slice(*rg)].sum() / (m * t[i, :, :, 7])[:, slice(*rg)].sum()
for k, n in enumerate(nm): P(f"  {n:22s} over the law cut at 1 Mpc, new alone: near {ratio(k, 0, NEAR):.2f} far {ratio(k):.2f} far over near Q {ratio(k) / ratio(k, 0, NEAR):.2f}; by ring " + " ".join(f"{ratio(k, 0, r):.2f}" for r in rr))
for s, n in (((0,), "new alone"), ((1,), "old alone"), ((0, 1), "both"), ((2, 3), "not alone")):
    v, e, _ = jack(lambda x: heights(x, m, s, 0., 0, range(6), (NEAR, OUT)), B); b, eb, _ = jack(lambda x: bfit(x, s), B); w, ew, _ = jack(lambda x: heights(x, m, s, 0., 0, range(6), rr), B); P(f"cross shear, {n}: near {v[0]:+.3f} +- {e[0]:.3f}, far {v[1]:+.3f} +- {e[1]:.3f}; reach for the light around b {b[0]:+.2f} +- {eb[0]:.2f}; by ring errors " + " ".join(f"{x:.2f}" for x in ew) + "; values " + " ".join(f"{x:+.2f}" for x in w))
for sk in SKY: I, O, R = F.Q["main", sk]; P(f"{sk} random points: shear over the law's light, near and far " + " ".join(f"{(m[F.cl[I]][:, slice(*r)] * R[:, 0][:, slice(*r)]).sum() / (m[F.cl[I]][:, slice(*r)] * F.T['law canonical'][I][:, slice(*r)] * R[:, 2][:, slice(*r)]).sum():+.4f}" for r in (NEAR, OUT)) + "; sources round lenses over random, by set and ring " + " | ".join(" ".join(f"{v:.2f}" for v in (O[F.set[I] == i, 2].sum(0) / R[F.set[I] == i, 2].sum(0) * 24)[2:]) for i in range(4)))
P(f"{time.time() - T0:.0f} s")
