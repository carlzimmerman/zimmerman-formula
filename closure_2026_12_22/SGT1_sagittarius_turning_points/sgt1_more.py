#!/usr/bin/env python3
"""SGT1, after the fits (rules: FROZEN_CRITERIA.md and amendments):
  python3 -B sgt1_more.py full TAG SEED [LAG]   the best stream of a field again with every star pulling on every other (A2), started from the far point the best dwarf had
  python3 -B sgt1_more.py desi            speeds of DESI's RR Lyrae labelled Sgr along the arms against the best streams (section 7; printed only)
  python3 -B sgt1_more.py mutate          M1 the dwarf's motion with its sign flipped, M2 the two arms' data swapped
  python3 -B sgt1_more.py quick TAG BASE [Ml=0.9]   v7 (TAG = BASE+disc) and the Cloud at a given mass, from the best points of the round field
  python3 -B sgt1_more.py collect         the words, with every fit's best point offered to every variant it is allowed in -> sgt1.json / .out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, glob, csv, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sgt1 as S, numpy as np
from scipy.stats import chi2 as CHI2
TAGS = ("B_canonical", "B_alt", "NFW2", "TF", "H"); VS = ("main", "v1", "v2", "v3", "v4", "v5", "v6b", "v8"); word = lambda p: "PASSES" if p >= 0.05 else "LEANS AGAINST" if p >= 0.0027 else "FAILS"
def load(tag): return json.load(open(os.path.join(HERE, "runs", f"fit_{tag.replace('+', '_')}.json")))["results"]
def best(tag):
    """for every variant the lowest chi^2 over all best points found for this field that the variant allows (the three numbers of a point do not depend on the variant)"""
    m, kn, names, lo, hi = S.spec(tag); q = [v for v in load(tag).values() if v.get("chi2") is not None]; X = np.array([v["x"] for v in q]); Y = np.array([v["num"] for v in q]); o = {}
    for v in VS:
        ch = S.Chi(names, lo, hi, v); sc = np.arange(0.90, 1.1001, 0.005); b = None
        for x, y in zip(X, Y):
            if np.abs(ch.clean(x[None])[0][:-1] - x[:-1]).max() > 1e-9: continue
            for s in sc:   # the distance scale is a number of the data, so it can be chosen again
                z = x.copy(); z[-1] = s; c = float(ch(z[None], y[None])[0])
                if b is None or c < b[0]: b = (c, z, y, float((((y - ch.obs(s)[0]) / ch.err) ** 2).sum()), ch.obs(s)[0], ch.err)
        o[v] = None if b is None else dict(chi2=b[0], x=b[1].tolist(), num=b[2].tolist(), chi2_data=b[3], obs=b[4].tolist(), err=b[5].tolist(), p=float(CHI2.sf(b[0], 3)), word=word(CHI2.sf(b[0], 3)), names=names + ["scale"])
    return o
def collect():
    say, R = S.Out(), {}; k = json.load(open(os.path.join(HERE, "sgt1_known.json")))["KA2_ok"] and json.load(open(os.path.join(HERE, "sgt1_ka1c.json")))["ok"]; d = json.load(open(os.path.join(HERE, "sgt1_data.json"))); say(f"SGT1: does the Sagittarius stream turn where each field says? Data {np.round(d['obs'], 1)} +- {np.round(d['err'], 1)} (r_L, r_T in kpc, angle in deg); known answers {'passed' if k else 'FAILED'}")
    for tag in TAGS:
        if not os.path.exists(os.path.join(HERE, "runs", f"fit_{tag}.json")): continue
        b = best(tag); a = b["main"]; q = dict(zip(a["names"], a["x"])); mv = [v for v in VS[1:] if b[v] is not None and b[v]["word"] != a["word"]]; none = [v for v in VS[1:] if b[v] is None]; R[tag] = dict(main=a, variants=b, moved=mv, none=none, word=a["word"] if k else "NO VERDICT", graded=tag in ("B_canonical", "B_alt"))
        say(f"\n[{tag}{'' if tag[0] == 'B' else ', comparator'}] {a['word']}{' FRAGILE' if mv else ''}: chi^2 {a['chi2']:.2f} for 3 numbers, p {a['p']:.2g}; stream turns at {a['num'][0]:.1f} and {a['num'][1]:.1f} kpc, {a['num'][2]:.1f} deg apart, against {a['obs'][0]:.1f}, {a['obs'][1]:.1f}, {a['obs'][2]:.1f} +- {np.round(a['err'], 1)}")
        say("   dwarf and Cloud: " + ", ".join(f"{n} {v:.3g}" for n, v in q.items())); say("   " + "; ".join(f"{v} {b[v]['chi2']:.1f} {b[v]['word']}" if b[v] else f"{v} none" for v in VS[1:]))
    f = {t: R[t]["word"] for t in R}
    if "NFW2" in R: say("\nReading rule: " + ("the rival passes too, so the stream does not choose between them" if R["NFW2"]["word"] == "PASSES" and all(R[t]["word"] == "PASSES" for t in ("B_canonical", "B_alt")) else f"rival {f['NFW2']}, form B {f['B_canonical']} / {f['B_alt']}"))
    S.save(R, say, "sgt1")
def quick(tag, base, var="main", rounds=3, n=20, **pin):
    """v7 (discs) and v10 (Cloud as heavy as form B makes it): streams made directly round the best points of the round field, kept if better. Shows whether a point below the line exists; the true lowest chi^2 can only be lower"""
    t0 = time.time(); m, kn, names, lo, hi = S.spec(tag); ch = S.Chi(names, lo, hi, var); b = best(base); rng = np.random.default_rng(8); q = [np.array(v["x"]) for v in b.values() if v is not None]; top_ = (1e9, None, None); ix = {k: names.index(k) for k in pin}; made = 0; wide = 0.12
    def put(x): x = ch.clean(np.asarray(x)[None])[0]; [x.__setitem__(ix[k], v) for k, v in pin.items()]; return x
    def val(x, seeds): y = np.array([S.run_one(S.make_field(m, kn, dict(zip(names, x))), dict(zip(names, x)), n=12000, dt=0.003, seed=20 + s) for s in seeds]); k = np.isfinite(y).all(1); return (y[k].mean(0), int(k.sum())) if k.sum() >= max(1, len(seeds) - 1) else (None, 0)
    P = [put(x) for x in q][:8]
    for r in range(rounds + 1):
        for x in P:
            y, k = val(x, (0,)); made += 1
            if y is not None:
                c = float(ch(x[None], y[None])[0])
                if c < top_[0]: y4, k = val(x, (0, 1, 2, 3)); c = float(ch(x[None], y4[None])[0]) if y4 is not None else 1e9; top_ = (c, x, y4) if c < top_[0] else top_
        if top_[1] is None or top_[0] < 3.0: break
        P = [put(top_[1] + rng.normal(0, wide, len(top_[1])) * np.append(hi - lo, 0.06)) for _ in range(n)]; wide *= 0.7
    c, x, y = top_; o = dict(tag=tag, base=base, var=var, pin=pin, streams=made, chi2=c, p=float(CHI2.sf(c, 3)), word=word(CHI2.sf(c, 3)) if x is not None else "NO TURN FOUND", x=None if x is None else dict(zip(names + ["scale"], x.tolist())), num=None if y is None else y.tolist(), seconds=time.time() - t0); fn = f"quick_{tag.replace('+', '_')}" + "".join(f"_{k}{v}" for k, v in pin.items()); json.dump(o, open(os.path.join(HERE, "runs", fn + ".json"), "w"), indent=1); print(f"{tag} {pin}: lowest chi^2 found {c:.2f}, p {o['p']:.2g}, {o['word']}; stream {None if y is None else y.round(1)} from {made} streams [{o['seconds']:.0f} s]", flush=True)
def mutate():
    say, R, t0 = S.Out(), {}, time.time(); tag = "B_canonical"; m, kn, names, lo, hi = S.spec(tag); X, Y = S.sets(tag); gp = S.Map(X, Y, lo, hi); c0 = best(tag)["main"]["chi2"]; say(f"SGT1 mistakes on purpose, field {tag}, chi^2 {c0:.2f} as it is")
    # M2: arms swapped
    ch = S.Chi(names, lo, hi); ch.T = ch.T[:, [1, 0, 2]]; ch.err = np.hypot(np.array(S.obs_table()[2])[[1, 0, 2]], ch.acc); b = S.search(gp, ch, seeds=2)[0]; R["M2"] = b[0]; say(f"M2 the two arms' data swapped: lowest chi^2 {b[0]:.1f} -> {'BITES' if b[0] - c0 > 9 else 'does not bite'}")
    # M1: proper motion flipped: streams made at the best point and around it
    rng = np.random.default_rng(3); x0 = np.array(best(tag)["main"]["x"][:-1]); ch = S.Chi(names, lo, hi); cs = []
    for i in range(60):
        x = np.clip(x0 + (0 if i == 0 else 1) * rng.normal(0, 0.15, len(x0)) * (hi - lo), lo, hi); q = dict(zip(names, x)); q["pmra"], q["pmdec"] = -q["pmra"], -q["pmdec"]; y = S.run_one(S.make_field(m, kn, q), q, seed=1 + i % 7)
        if np.all(np.isfinite(y)): cs.append(float(ch(np.append(x, 1.0)[None], y[None])[0]))
    R["M1"] = dict(with_turns=len(cs), of=60, lowest=min(cs) if cs else None); say(f"M1 the dwarf's motion flipped: {len(cs)} of 60 streams have both turns, lowest chi^2 {min(cs) if cs else float('nan'):.1f} -> {'BITES' if not cs or min(cs) - c0 > 9 else 'does not bite'}  [{time.time() - t0:.0f} s]"); S.save(R, say, "sgt1_MUTATE")
if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "help"
    if c == "collect": collect()
    elif c == "mutate": mutate()
    elif c == "quick": quick(sys.argv[2], sys.argv[3], **{k: float(v) for k, v in (z.split("=") for z in sys.argv[4:])})
    elif c == "full": import sgt1_full; sgt1_full.main(sys.argv[2], int(sys.argv[3]))
    elif c == "desi": import sgt1_desi; sgt1_desi.main()
    else: print(__doc__)
