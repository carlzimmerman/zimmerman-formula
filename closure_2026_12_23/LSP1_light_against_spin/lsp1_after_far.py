"""LSP1 after the reading (no vote): the light from 300 kpc to 1 Mpc, by survey, star mass, lone rule and source distance; cross shear and random points there"""
from lsp1_grade import *
F = Lenses("field"); T, U = F.T["law canonical"], F.T["simulated"]; r = (7, 10); st = F.d.strict.values
def P(nm, **k): a, b, c = F.amp(T, rg=r, **k), F.amp(U, rg=r, **k), F.amp(T, rg=r, comp=1, **k); print(f"{nm:26s} over the law (cut at 1 Mpc) {a[0]:+.2f} +- {a[1]:.2f}; over simulated halos {b[0]:+.2f} +- {b[1]:.2f}; cross {c[0]:+.2f} +- {c[1]:.2f}")
P("all"); P("KiDS", skies=SKY[:1]); P("DECADE", skies=SKY[1:]); P("DECADE far sources", skies=SKY[1:], tag="far"); P("below 10.6", cl=LOW); P("above 10.6", cl=HIGH); P("lone by WFI7's rule", cut=st); P("not lone by WFI7's rule", cut=~st); P("random points left on", sub=False)
for i in (0, 3, 5): print(f"class {i}: simulated light 300 to 1000 kpc, own halo with surroundings:", U[F.cl == i][:, 7:].mean(0).round(2), "law", T[F.cl == i][:, 7:].mean(0).round(2))
def cut(M, c, foot="canonical"):
    """the law's light, extra mass stopped at c kpc; WFI7's routine is right inside the cut only, so outside it the whole mass over the ring's area is used"""
    o = law(M, foot, RM, c); m = lambda x: M * (1 + np.sqrt(1 + 4 * AK * x * x / (GK * M))) / 2; return np.where(RM > c, m(c) / (np.pi * RM ** 2) / 1e6, o)
AK = sys.modules[law.__module__].A0K["canonical"]
for c in (100., 200., 300., 500., 1000.):
    t = np.array([ring(cut(10 ** m, c)[None])[0] / ring(cut(10 ** m, 1000.)[None])[0] for m in (10.2, 10.6, 11.)]).mean(0); print(f"law's extra mass cut at {c:.0f} kpc, light over that cut at 1000 kpc, rings from 45 to 1000 kpc:", t[2:].round(2))
f = open(os.path.join(E_, "wfi21/store/blocks.txt")).read().split(); u = [q for q in f if N.NEED[int(q[:-4].split("_")[0]):int(q[:-4].split("_")[1]) + 1].any()]; n = {q: max(np.load(os.path.join(N.RAW, q), mmap_mode="r").shape) for q in f}
print(f"DECADE files named {len(f)}, read by the program {len(u)}; shapes {sum(n.values()) / 1e6:.1f} and {sum(n[q] for q in u) / 1e6:.1f} million")
q = [F.amp(T, None, (i, i + 1)) for i in range(2, NR)]; y, e = np.array(q).T; u = np.array([F.over(U, T, None, (i, i + 1)) for i in range(2, NR)]); print("light over the law's by ring from 45 kpc to 1 Mpc", y.round(2), "+-", e.round(2), "; simulated over the law's", u.round(2))
for c in (50., 100., 150., 200., 250., 300., 400., 500., 1000.):
    t = np.array([ring(cut(10 ** m, c)[None])[0] / ring(cut(10 ** m, 1000.)[None])[0] for m in (10.2, 10.6, 11.)]).mean(0)[2:]; print(f"  extra mass stopped at {c:4.0f} kpc: chi-square {(((y - t) / e) ** 2).sum():5.1f} for 8 rings (rings taken as independent, height not fitted)")
b = (y * u / e ** 2).sum() / (u ** 2 / e ** 2).sum(); print(f"  simulated halos, height fitted {b:.2f}: chi-square {(((y - b * u) / e) ** 2).sum():.1f} for 7; as they are {(((y - u) / e) ** 2).sum():.1f} for 8")
