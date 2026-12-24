"""LBG1 step 4: slope of log light (45 to 300 kpc, over the law's light on stars + gas) with predicted gas share at equal ordinary mass and equal redshift. python3 -W ignore -B lbg1_light.py made | real. Only real reads the shear towards the lenses.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
from lbg1_train import *; from lbg1_gas import predict, OFFC; import json
Z = np.load(os.path.join(S, "store.npz")); P = json.load(open(os.path.join(H, "lbg1_gas.json"))); C_ = cat(); LG = np.arange(7.5, 12.61, .05); LAW = {f: np.log(np.load(os.path.join(S, f"law_{f}.npy"))) for f in ("canonical", "alt")}; L10 = np.log(10); NP = 40; NC = 6; OUT = []
def say(s): print(s, flush=True); OUT.append(s)
def tab(lm, t): x = np.clip((lm - LG[0]) / .05, 0, len(LG) - 1.001); i = x.astype(int); f = (x - i)[:, None]; return np.exp((1 - f) * t[i] + f * t[i + 1])
def um(lm): u = Z["um"]; t = np.log(np.maximum(Z["uml"], 1e-3)); x = np.clip((lm - u[0]) / .02, 0, len(u) - 1.001); i = x.astype(int); f = (x - i)[:, None]; return np.exp((1 - f) * t[i] + f * t[i + 1])
TILT = .22 / .201        # CIG2: blue too heavy against red by 0.22 dex, over their colour difference in this catalogue
class Set:
    def __init__(s, kind="col", mass="old", foot="canonical", rg=(2, 7), cut=None, skies=(0, 1), tilt=0., nogas=False, shiftm=0.):
        s.par = []
        for n in skies:
            I = Z[f"I{n}"]; k = np.ones(len(I), bool) if cut is None else cut(I); row = Z["row"][I]; k &= np.isfinite(C_["gr"][row]) & (C_["gr"][row] > 0) & (C_["gr"][row] < 1.3) & (np.isfinite(C_["cm"][row]) if mass == "cig" else True) & (np.isfinite(C_["sf"][row]) if kind == "sf" else True); s.par.append((n, I[k], k, row[k]))
        s.I = np.concatenate([p[1] for p in s.par]); s.row = np.concatenate([p[3] for p in s.par]); s.sky = np.concatenate([np.full(len(p[1]), p[0]) for p in s.par]); s.O = np.concatenate([Z[f"O{p[0]}"][p[2]] for p in s.par]).astype(float)[:, :, slice(*rg)]; s.R = np.concatenate([Z[f"R{p[0]}"][p[2]] for p in s.par]).astype(float)[:, :, slice(*rg)]; s.rg = slice(*rg)
        s.lms, s.y = predict(np.array(P[f"{kind}_{mass}"]), C_, s.row, kind, mass); s.z = Z["z"][s.I]; gr = C_["gr"][s.row]; hi = s.lms + s.y                    # log of 1.33 x hydrogen
        lm = s.lms + shiftm + tilt * (gr - np.median(gr)); s.lm = lm; s.M = np.log10(10 ** lm + 10 ** hi); s.g = hi - lm; s.W = s.O[:, 2].sum(1)
        # x: gas share less its middle at that ordinary mass and redshift
        m, z = s.M - 10.6, s.z - .16; B = np.column_stack([np.ones(len(m)), m, m * m, m ** 3, z, z * z, m * z]); w = np.sqrt(s.W + 1e-12); s.x = s.g - B @ np.linalg.lstsq(B * w[:, None], s.g * w, rcond=None)[0]; s.x = np.clip(s.x, -.6, .6)
        s.T = tab(s.lm if nogas else s.M, LAW[foot])[:, s.rg]; s.c = np.clip(np.searchsorted(np.quantile(s.M, np.linspace(0, 1, NC + 1)[1:-1]), s.M), 0, NC - 1); ra = np.where(s.sky == 0, Z["ra"][s.I], (Z["ra"][s.I] + 180) % 360); s.p = np.zeros(len(ra), int)
        for n in skies: k = s.sky == n; s.p[k] = n * NP + np.clip(np.searchsorted(np.quantile(ra[k], np.linspace(0, 1, NP + 1)[1:-1]), ra[k]), 0, NP - 1)
        _, s.p = np.unique(s.p, return_inverse=True); s.kc = s.sky * NC + s.c
    def shear(s, comp, sub=True):
        """weight x light per lens and ring, random points taken off by sky and mass class"""
        v = s.O[:, comp].copy()
        if sub:
            for q in np.unique(s.kc): k = s.kc == q; v[k] -= s.O[k, 2] * s.R[k, comp].sum(0) / np.maximum(s.R[k, 2].sum(0), 1e-9)
        return v
    def fit(s, V, T=None, full=False):
        """free height per mass class and one slope; V = weight x light. Value and error (80 patches of sky left out one by one)"""
        T = s.T if T is None else T; w = s.O[:, 2]; n = s.p.max() + 1; a, b = (V * T).sum(1), (w * T * T).sum(1); g = s.p * NC + s.c; bc = lambda q: np.bincount(g, q, n * NC).reshape(n, NC); S0, S1, D0, D1, D2 = bc(a), bc(a * s.x), bc(b), bc(b * s.x), bc(b * s.x ** 2)
        def sol(k):
            q0, q1, d0, d1, d2 = (q[k].sum(0) for q in (S0, S1, D0, D1, D2)); sl = 0.; A = q0 / np.maximum(d0, 1e-12)
            tot = max(q0.sum() / d0.sum(), 1e-3); A = np.where(A > .2 * tot, A, .2 * tot)
            for _ in range(8):                                                           # linear in the height, slope from what is left
                A = (q0 + L10 * sl * q1) / np.maximum(d0 + 2 * L10 * sl * d1 + (L10 * sl) ** 2 * d2, 1e-12); A = np.where(A > .2 * tot, A, .2 * tot); sl = ((A * q1).sum() - (A * A * d1).sum()) / ((A * A * d2).sum() * L10); sl = float(np.clip(sl, -3, 3))
            return np.r_[sl, tot, A]
        al = np.arange(n); v = sol(al); j = np.array([sol(np.delete(al, i)) for i in al]); e = np.sqrt((n - 1) / n * ((j - j.mean(0)) ** 2).sum(0)); return (v, e) if full else (v[0], e[0])
class Own(Set):
    """discs with measured hydrogen under the maps (LSP1's second sample, radio only): x and masses as measured"""
    def __init__(s, foot="canonical", rg=(2, 7), tilt=0.):
        Q = np.load(os.path.join(S, "own.npz")); s.rg = slice(*rg); s.I = np.concatenate([Q["I0"], Q["I1"]]); s.sky = np.r_[np.zeros(len(Q["I0"]), int), np.ones(len(Q["I1"]), int)]; s.O, s.R = (np.concatenate([Q[a + "0"], Q[a + "1"]]).astype(float)[:, :, s.rg] for a in "OR"); s.lm, s.z = Q["lms"][s.I], Q["z"][s.I]; s.M = np.log10(10 ** s.lm + 1.33 * 10 ** Q["lmhi"][s.I]); s.g = np.log10(1.33) + Q["lmhi"][s.I] - s.lm; s.W = s.O[:, 2].sum(1)
        m, z = s.M - 10.4, s.z - .05; B = np.column_stack([np.ones(len(m)), m, m * m, z]); w = np.sqrt(s.W + 1e-12); s.x = np.clip(s.g - B @ np.linalg.lstsq(B * w[:, None], s.g * w, rcond=None)[0], -1., 1.); s.T = tab(s.M, LAW[foot])[:, s.rg]; s.c = np.clip(np.searchsorted(np.quantile(s.M, [1 / 3, 2 / 3]), s.M), 0, 2); ra = np.where(s.sky == 0, Q["ra"][s.I], (Q["ra"][s.I] + 180) % 360); s.p = np.zeros(len(ra), int)
        for n in (0, 1): k = s.sky == n; s.p[k] = n * 20 + np.clip(np.searchsorted(np.quantile(ra[k], np.linspace(0, 1, 21)[1:-1]), ra[k]), 0, 19)
        s.kc = s.sky * NC + s.c
def rivals(s):
    """slopes the rivals ask for through the same lenses and weights, no noise: light of simulated halos by star mass; speeds of the discs' own trend"""
    w = s.O[:, 2]; return dict(law=s.fit(w * s.T)[0], discs=s.fit(w * s.T * 10 ** (-.12 * s.x)[:, None])[0], starhalo=s.fit(w * um(np.clip(s.lm, 9.5, 11.3))[:, s.rg])[0])
ROWS = {"main: colour and star mass, catalogue masses": {}, "star formation rate added": dict(kind="sf"), "CIGALE masses x 2.4": dict(mass="cig"), "CIGALE, star formation rate added": dict(mass="cig", kind="sf"), "catalogue masses tilted by colour as CIG2 asks": dict(tilt=TILT), "all star masses up by 0.11": dict(shiftm=.11), "LSP1's galaxies only": dict(cut=lambda I: Z["old"][I]), "farther galaxies only": dict(cut=lambda I: ~Z["old"][I]), "strictly alone": dict(cut=lambda I: Z["strict"][I]), "KiDS": dict(skies=(0,)), "DECADE": dict(skies=(1,)), "65 to 300 kpc": dict(rg=(3, 7)), "45 to 205 kpc": dict(rg=(2, 6)), "star mass below 10.4": dict(cut=lambda I: Z["lm"][I] < 10.4), "star mass above 10.4": dict(cut=lambda I: Z["lm"][I] >= 10.4)}
if __name__ == "__main__":
    mode = sys.argv[1]; t = Set(); q = C_["q"][:]; near = (C_["fl"] == 0) & (C_["z"] > .1) & (C_["z"] < .2) & (C_["lm"] > 10.6) & (C_["lm"] < 11.2); say(f"lenses {len(t.x)}; middle colour of blue and red galaxies {np.median(C_['gr'][near & (q == 0)]):.3f} {np.median(C_['gr'][near & (q == 1)]):.3f}")
    if mode == "made":
        rng = np.random.default_rng(24)
        for f in ("canonical", "alt"):
            s = Set(foot=f); w = s.O[:, 2]; wx = np.sqrt(np.average(s.x ** 2, weights=(w * s.T ** 2).sum(1))); r = rivals(s); say(f"{f}: spread of predicted x {wx:.3f}; middle log gas share {np.median(s.g):+.2f}; slopes asked for: law {r['law']:+.3f}, discs' trend {r['discs']:+.3f}, halos by star mass {r['starhalo']:+.3f}")
            for put in (0., -.12, -.5, .5):
                o = []
                for k in range(12): sg = rng.choice([-1., 1.], len(s.x))[:, None]; o.append(s.fit(w * s.T * (10 ** (put * s.x))[:, None] * .75 + s.O[:, 1] * sg + s.O[:, 0] * 0))
                o = np.array(o); say(f"   put {put:+.2f} (noise = cross shear, signs drawn): mean back {o[:, 0].mean():+.3f} +- {o[:, 0].std(ddof=1) / 12 ** .5:.3f}, scatter {o[:, 0].std(ddof=1):.3f}, stated error {o[:, 1].mean():.3f}")
            v = s.fit(w * s.T * .75 + s.shear(1)); say(f"   cross shear as it lies on top of a planted law: {v[0]:+.3f} +- {v[1]:.3f}")
        say("star masses wrong by colour (true masses tilted by 1.10 dex per magnitude, law's light, read with catalogue masses): slope " + f"{(lambda a, b: a.fit(a.O[:, 2] * b.T)[0])(Set(), Set(tilt=TILT)):+.3f}")
        for nm, kw in ROWS.items(): s = Set(**kw); r = rivals(s); v = s.fit(s.O[:, 2] * s.T * .75 + s.shear(1)); say(f"{nm:48s} n {len(s.x):6d} spread {np.sqrt(np.average(s.x ** 2, weights=(s.O[:, 2] * s.T ** 2).sum(1))):.3f} expected error {v[1]:.3f} halos by star mass {r['starhalo']:+.3f}")
        s = Own(); r = rivals(s); w = s.O[:, 2]; o = np.array([s.fit(w * s.T * .75 * (10 ** (q * s.x))[:, None] + s.O[:, 1] * rng.choice([-1., 1.], len(s.x))[:, None]) for q in (0., -.5) for _ in range(12)]); say(f"discs with measured hydrogen: n {len(s.x)}, spread of x {np.sqrt(np.average(s.x ** 2, weights=(w * s.T ** 2).sum(1))):.3f}, rivals " + str({k: round(v, 3) for k, v in r.items()}) + f"; put 0 back {o[:12, 0].mean():+.3f}, put -0.5 back {o[12:, 0].mean():+.3f}, scatter {o[:12, 0].std(ddof=1):.3f}, stated {np.median(o[:12, 1]):.3f}")
        k = np.isfinite(t.lm) & np.isfinite(C_["cm"][t.row]); d = C_["cm"][t.row] - t.lm; B = np.column_stack([np.ones(k.sum()), t.lm[k], C_["gr"][t.row][k]]); say(f"CIGALE less catalogue star mass inside the star-forming lenses, per magnitude of colour at equal mass: {np.linalg.lstsq(B, d[k], rcond=None)[0][2]:+.3f} dex")
    if mode == "real":
        for f in ("canonical", "alt"):
            say(f"== {f}")
            for nm, kw in ROWS.items(): s = Set(foot=f, **kw); v, e = s.fit(s.shear(0), full=True); r = rivals(s); say(f"{nm:48s} slope {v[0]:+.3f} +- {e[0]:.3f} | height {v[1]:.3f} +- {e[1]:.3f} | law {r['law']:+.3f} discs {r['discs']:+.3f} halos by star mass {r['starhalo']:+.3f}")
            s = Own(f); v, e = s.fit(s.shear(0), full=True); say(f"{'discs with measured hydrogen':48s} slope {v[0]:+.3f} +- {e[0]:.3f} | height {v[1]:.3f} +- {e[1]:.3f} | n {len(s.x)}")
            s = Set(foot=f); say(f"{'light of galaxies round them taken off':48s} slope {s.fit(s.shear(0) - s.O[:, 2] * Z['E'][s.I][:, s.rg])[0]:+.3f}"); say(f"{'random points left in':48s} slope {s.fit(s.shear(0, False))[0]:+.3f}"); say(f"{'cross shear (should be 0 with the light put in)':48s} slope {s.fit(s.shear(1) + s.O[:, 2] * s.T * .75)[0]:+.3f}")
            tq = np.quantile(s.x, [1 / 3, 2 / 3])
            for a, b, nm in ((-9, tq[0], "gas-poor third"), (tq[0], tq[1], "middle third"), (tq[1], 9, "gas-rich third")): k = (s.x > a) & (s.x <= b); w = s.O[:, 2]; y = s.shear(0); n = s.p.max() + 1; A, B = np.bincount(s.p[k], (y * s.T).sum(1)[k], n), np.bincount(s.p[k], (w * s.T ** 2).sum(1)[k], n); j = (A.sum() - A) / (B.sum() - B); say(f"   {nm}: mean x {np.average(s.x[k], weights=(w * s.T ** 2).sum(1)[k]):+.3f}, light over law {A.sum() / B.sum():.3f} +- {np.sqrt((n - 1) / n * ((j - j.mean()) ** 2).sum()):.3f}")
    open(os.path.join(H, f"lbg1_{mode}.out"), "w").write("\n".join(OUT) + "\n")
