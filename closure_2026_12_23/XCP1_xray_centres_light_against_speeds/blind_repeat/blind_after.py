"""XCP1 blind repeat, looked at AFTER the sky was read; changes neither number nor word.
1. does the jackknife give the true scatter on noisy twins?  2. where does the sky's larger chance error come from?  3. surplus of sources measured against the outer rings"""
from blind_xcp1 import *
Z = json.load(open(os.path.join(HERE, "blind_zero.json")))
rg = rings_of(.2, 1.5)
grp = np.random.default_rng(11).permutation(NC) % NG
l = light()
rng = np.random.default_rng(29)
for nm in ("um", "tng"):
    t = Twins(nm)
    sd = np.where(l["w"] > 0, 1 / np.sqrt(np.maximum(l["w"], 1e-30)), 0)[t.src]
    use = sky_n[t.src] >= 8                                                       # the same clusters as on the sky
    t.g = grp[t.src]
    a = []
    for k in range(12):
        S, W, _ = t.stack(BASE, (np.arange(t.NT) % 30 == k) & use, t.Y + rng.normal(size=t.Y.shape) * sd)
        q, e, _ = jack(S, rg)
        a.append([q["lnS"], np.log(q["m"]), np.log(q["s5"]), e["lnS"], e["m"] / q["m"], e["s5"] / q["s5"]])
    a = np.array(a)
    P(nm, "scatter of 12 noisy skies in ln S, ln mass, ln spread", np.round(a[:, :3].std(0, ddof=1), 3), "mean jackknife errors", np.round(a[:, 3:].mean(0), 3), "largest", np.round(a[:, 3:].max(0), 3), f"{time.time() - T0:.0f} s")
S, W = sky_stack(BASE)
q = read(S.sums(), S.PE, rg, reduced=True)
e = []
for s in range(6):
    S2, _ = sky_stack(BASE, seed=100 + s)
    e.append(list(jack(S2, rg, reduced=True)[1].values()))
P("sky, other draws of the 40 groups: jackknife errors of ln S, mass, spread", np.round(e, 3).tolist())
# light alone: chi2 of single clusters round the stack against shape noise
F = light_model(q["m"], q["c"])[0] * S0REF
ok = W > 0
A = (l["y"] * F * l["w"])[:, rg].sum(1) / np.maximum((F ** 2 * l["w"])[:, rg].sum(1), 1e-30)
sA = 1 / np.sqrt(np.maximum((F ** 2 * l["w"])[:, rg].sum(1), 1e-30))
c2 = ((A - 1) / sA)[ok] ** 2
P(f"single clusters' light over the stack's: chi2 {c2.sum():.0f} for {ok.sum()}; extra scatter asked for {np.sqrt(max(0, np.average((A[ok] - 1) ** 2 - sA[ok] ** 2, weights=W[ok] ** 2))):.2f} of the light")
Zm = np.sqrt(Z["um"]["m"] * Z["tng"]["m"])
for name, k in (("KiDS", kids), ("DECADE", ~kids), ("colour redshifts", photo), ("measured redshifts", ~photo)):
    P(f"  {name}: light amplitude over the stack's {np.average(A[ok & k], weights=W[ok & k]):.2f}, clusters {(ok & k).sum()}")
# surplus of sources, each bin's counts over random divided by the same in the two outer rings
for nm in ("kids", "decade"):
    d = np.load(os.path.join(DATA, f"shear_{nm}.npz")); ix = d["idx"]; O, Or = d["O"][:, :, 3], d["Or"][:, :, 3]
    for b, k in ([(3, z[ix] < 9), (4, z[ix] < 9), (2, z[ix] < .2)] if nm == "kids" else [(3, z[ix] < 9), (2, z[ix] < .2)]):
        k = k & ok[ix]; r = 25 * O[k][:, b].sum(0) / Or[k][:, b].sum(0); P(f"  {nm} bin {b}: counts over random {np.round(r, 2)}; over the outer two rings, mean of rings .2 to 1.5: {np.mean(r[rg]) / np.mean(r[8:]):.3f}")
