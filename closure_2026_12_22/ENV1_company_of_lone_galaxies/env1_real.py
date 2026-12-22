#!/usr/bin/env python3
"""ENV1, the real counts (sections 5 and 6) and control 4. Runs only if controls 1 and 2, and control 3 in the real sky, passed (control 3 in made skies: DEPARTURES 19).
nice -n 10 python3 -B env1_real.py -> env1_real_A1.out, .json (with ADDENDUM_A1; the frozen first run is commit 2870c7ea1b's code, env1_real.out). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, multiprocessing as mp
from env1_lib import *
from env1_controls import lent_table
NO = np.zeros(1)
NGC = lambda R: (R[:, 0] > 80) & (R[:, 0] < 300); LN = lambda R: NGC(R) & (R[:, 1] > 32.375)
# name: (counts in FRAGILE, sky options, box options, side options, floor, weight index, box lines of sight)
def rows():
    d = real(); f0 = d["fl"] == 0; n, g = d["north"], d["ngc"]; o = {}
    def R(nm, fr=True, sky=None, box=None, side=None, f="10.0", w=0, ax=(0, 1, 2)): o[nm] = (fr, sky or {}, box or {}, side or {}, f, w, ax)
    R("MAIN", False); R("window 2000 km/s", sky=dict(W=W2), box=dict(W=W2)); R("the other floor, 10.4", f="10.4"); R("plain counts", w=1); R("simulated masses +0.05 dex", side=dict(shift=.05)); R("simulated masses -0.05 dex", side=dict(shift=-.05)); R("no thinning, weights on the sky", sky=dict(weights=d["wt"]), box=dict(lent=None), side=dict(thin=False)); R("only lenses with DESI redshifts", sky=dict(sub=f0)); R("sky north (imaging, north of 32.375)", sky=dict(sub=n, region=LN)); R("sky south (imaging, all the rest)", sky=dict(sub=~n, region=lambda R: ~LN(R))); R("northern galactic cap", sky=dict(sub=g, region=NGC)); R("southern galactic cap", sky=dict(sub=~g, region=lambda R: ~NGC(R)))
    for a in range(3): R(f"line of sight {a + 1} alone", ax=(a,))
    R("the box's velocities left out", side=dict(vel=False))
    R("info: forbidden neighbours counted in the random part", False, sky=dict(allow=False), box=dict(allow=False)); R("info: box at its own redshift 0.186", False, box=dict(zfix=ZB)); R("info: no completeness clause", False, sky=dict(clause=0.), box=dict(lent=None)); R("info: floor 9.6 (z below 0.09)", False, f="9.6"); R("info: floor 10.4, plain", False, f="10.4", w=1)
    R("info: numbers per volume set equal", False, sky=dict(even=1)); R("info: numbers per volume set equal, 10.4", False, sky=dict(even=1), f="10.4"); R("info: all galaxies, numbers set equal", False, sky=dict(rule=False, allow=False, even=1), box=dict(rule=False, allow=False))
    R("control 4: all galaxies, floor 10.0", False, sky=dict(rule=False, allow=False), box=dict(rule=False, allow=False)); R("control 4: all galaxies, floor 10.4", False, sky=dict(rule=False, allow=False), box=dict(rule=False, allow=False), f="10.4"); R("control 4: all galaxies, plain, floor 10.0", False, sky=dict(rule=False, allow=False), box=dict(rule=False, allow=False), w=1); return d, o
def one(nm):
    d, o = rows(); fr, sk, bx, sd, f, w, ax = o[nm]; sk = dict(sk); even = sk.pop("even", 0); S = Sky(d, f, **sk); bx = dict(bx)
    if bx.get("rule", True): bx.setdefault("lent", lent_table(f))
    B = [Box(Side(f, a, Z["F" + f], **sd), d["z"][S.cand], d["lm"][S.cand], **bx) for a in ax]; Es, Eb, Ds, Db = S.E(), boxE(B), S.draws(), boxdraws(B)
    if even: n_ = sum(b.n.sum(1) for b in B); g = np.where(S.X > 0, sum(b.X * b.n.sum(1)[None, :, None] for b in B) / n_[None, :, None] / np.maximum(S.X, 1e-30), 0); Es, Ds = Es * g, Ds * g      # added with ADDENDUM_A1, before its numbers
    r = dict(frag=fr, n=S.n, nbox=sum(b.n.sum(1) for b in B).tolist(), kept=S.kept, keptbox=float(np.mean([b.kept for b in B])), info=S.info, infobox=B[0].info, sat=np.mean([b.sat for b in B], 0).tolist())
    for k, q in (("in", IN_), ("out", OUT_)): A, e, a_, e_ = ratio(Es, Eb, Ds, Db, q, w); r[k] = dict(A=A, e=e, bins=a_.tolist(), ebins=e_.tolist(), word=word(A, e), sky=Es[w][:, q].sum(1).tolist(), esky=Ds[:, w][:, :, q].sum(2).std(0).tolist(), box=Eb[w][:, q].sum(1).tolist(), ebox=Db[:, w][:, :, q].sum(2).std(0).tolist())
    r["rings"] = [ratio(Es, Eb, Ds, Db, [x], w)[:2] for x in range(NR)]; r["Esky"], r["Ebox"], r["ering"] = Es.tolist(), Eb.tolist(), Ds.std(0).tolist()
    if nm == "MAIN": lo, z0, z1 = FLOORS[f]; V = float(Z["AR"]) / 41252.96 * 4 * np.pi / 3 * (chi(z1) ** 3 - chi(z0) ** 3); q = d["ms"] & Z["IN"] & (d["z"] > z0) & (d["z"] < z1); D = Side(f, 0, Z["F" + f]); zz = d["z"][q]; g = np.bincount(np.abs(zz[:, None] - D.zt[None]).argmin(1), minlength=len(D.zt)) / len(zz); r["dens"] = [(a, b, float(((d["lm"][q] >= a) & (d["lm"][q] < b)).sum() / V / (sum(w_ * ((D.lm >= a) & (D.lm < b) & m).sum() for w_, m in zip(g, D.ms)) / LB ** 3))) for a, b in ((10, 10.4), (10.4, 10.8), (10.8, 11.1), (11.1, 11.4), (11.4, 13))]
    return nm, r
if __name__ == "__main__":
    c = open(os.path.join(HERE, "env1_controls_A1.out")).read().split("failed: ")[1]; good = "'S'" not in c and "half" not in c; assert "real" not in c; t0 = time.time(); out = []; P = lambda t="": (print(t, flush=True), out.append(str(t))); o = rows()[1]
    with mp.get_context("spawn").Pool(5) as p: X = dict(p.map(one, list(o), 1))
    m = X["MAIN"]; P("ENV1, company of lone galaxies: sky over simulation. A_in 0.3 to 1 Mpc, A_out 1 to 3 Mpc; neighbours above the floor within 1000 km/s, weighted by the mean halo mass of their star mass, random places taken off. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n"); P(f"lone lenses on the sky {m['n']} (log star mass 10.0-10.5, -11.0, -11.5), kept {m['kept']:.3f} of the candidates, turned down by the rule {m['info']['veto']:.3f} and by the clause {m['info']['clause']:.3f}; box (3 lines of sight) {[int(x) for x in m['nbox']]}, kept {m['keptbox']:.3f}, {m['infobox']['veto']:.3f} and {m['infobox']['clause']:.3f}. Satellites among the box's lone lenses {np.round(m['sat'], 3).tolist()}\n")
    for nm in o:
        r = X[nm]; P(f"{nm:54s} " + " | ".join(f"A_{k} {r[k]['A']:.3f} +- {r[k]['e']:.3f} {r[k]['word']:12s} bins {np.round(r[k]['bins'], 2).tolist()}" for k in ("in", "out")) + f" | lenses {sum(r['n'])}")
    P("\nMAIN, excess per lens in 1e12 suns of halo mass, by lens mass:")
    for k in ("in", "out"): P(f"   {k:3s} sky {np.round(m[k]['sky'], 3).tolist()} +- {np.round(m[k]['esky'], 3).tolist()}; box {np.round(m[k]['box'], 3).tolist()} +- {np.round(m[k]['ebox'], 3).tolist()}; A {np.round(m[k]['bins'], 3).tolist()} +- {np.round(m[k]['ebins'], 3).tolist()}")
    for nm in ("MAIN", "the other floor, 10.4", "plain counts", "control 4: all galaxies, floor 10.0"): P(f"   A ring by ring, {nm}: " + "  ".join(f"{a}-{b}: {x[0]:.2f} +- {x[1]:.2f}" for a, b, x in zip(RE[:-1], RE[1:], X[nm]["rings"])))
    P("   numbers per volume of measured neighbours, sky over box: " + "  ".join(f"{a}-{b}: {x:.3f}" for a, b, x in m["dens"])); c4 = X["control 4: all galaxies, floor 10.0"]; P("\nControl 4: " + "; ".join(f"A_{k} of all galaxies {c4[k]['A']:.3f} +- {c4[k]['e']:.3f}, lone over all {m[k]['A'] / c4[k]['A']:.3f}" for k in ("in", "out")))
    for k in ("in", "out"): fr = [n for n in o if X[n]["frag"] and X[n][k]["word"] != m[k]["word"]]; P(f"{'WORD' if good else 'NO CORRECTED WORD (control 1 failed, ADDENDUM_A1); the lines would read'} A_{k}: {m[k]['word']} ({m[k]['A']:.3f} +- {m[k]['e']:.3f}){' [FRAGILE: ' + '; '.join(f'{n}: ' + X[n][k]['word'] for n in fr) + ']' if fr else ''}"); m[k]["fragile"] = fr
    P(f"[{time.time() - t0:.0f} s]"); json.dump(X, open(os.path.join(HERE, "env1_real_A1.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "env1_real_A1.out"), "w").write("\n".join(out) + "\n")
