"""CGS1: each model planted in Simba's sky: what share of a forecast slope comes through the reading. Made-up skies only.
python3 -W ignore -B cgs1_plant.py -> cgs1_plant.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1_simba import *; r0 = int(np.argmin(abs(RR - 150))); LG.clear(); T = []
z = load(); n = len(z["ms"]); mt, gt = z["ms"], z["hi"] + HE; real = np.sqrt(nfw(10 ** z["m200"])[:, r0] + G * (10 ** mt + 10 ** gt) / RR[r0])
xt = np.zeros(n); H0, _ = sky(z); k = H0["lone"]; c = np.polyfit(H0["mb"][k], (H0["mg"] - H0["ms"])[k], 3); PLANT = [("Simba's own halos", None), ("law, canonical", ("law", dict(ft="canonical"))), ("law, alt", ("law", dict(ft="alt"))), ("lensing", ("lensing", {})), ("moster", ("moster", {})), ("behroozi", ("behroozi", {})), ("calm, eta 2", ("calm", dict(ft="canonical", eta=2., lam=0.))), ("calm, eta 7", ("calm", dict(ft="canonical", eta=7., lam=0.)))]
P("model planted: bound companions' speeds set to the model's own, times 0.10 dex of scatter from host to host; star masses with 0.12 dex and gas with 0.06 dex of error; 8 skies each"); rg = np.random.default_rng(9)
for name, m in PLANT:
    b, t = [], []
    for s in range(8):
        want = real if m is None else np.sqrt(v2(m[0], mt, gt, **m[1])[:, r0]) * 10 ** (.10 * rg.normal(size=n)); H, Q = sky(z, eg=.06, es=.12, seed=s, plant=want / real); x = level(H); i = Q["i"]; b.append(read(H, Q, x)[0]); t.append(lsq(L10(want)[H["row"][i]], x[i], H["mb"][i]))
    T.append((np.mean(t), np.mean(b), np.std(b) / 8 ** .5)); P("  %-20s true slope %+.3f, read %+.3f +- %.3f (one sky %.3f)" % (name, *T[-1], np.std(b)))
T = np.array(T); A_, res = np.polyfit(T[1:, 0], T[1:, 1], 1), None; r = T[1:, 1] - np.polyval(A_, T[1:, 0]); P("read = %.2f x true %+.3f, left over %.3f; Simba's own halos by that line %+.3f, read %+.3f" % (*A_, r.std(), np.polyval(A_, T[0, 0]), T[0, 1])); json.dump(dict(share=A_[0], shift=A_[1], left=r.std()), open(os.path.join(HERE, "cgs1_plant.json"), "w")); P(END); open(os.path.join(HERE, "cgs1_plant.out"), "w").write("\n".join(LG) + "\n")
