"""LAW1 stage (b): exhaustive one-factor grid, two-factor crossing, mutation.  Usage: python3 -B law1_search.py [MUTATE]
Writes law1_search[_MUTATE].json.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, time, itertools
import numpy as np
import law1_core as L

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
T0 = time.time()
def P(s=""): print(s, flush=True)

SHAPES = [("step", {}), ("gk", {})] + [("erf", dict(w=w)) for w in (0.05, 0.1, 0.2, 0.4, 0.8, 1.6)] + \
         [(sh, dict(m=m)) for sh in ("pow", "cedge") for m in (1, 2, 4, 8, 16, 32)] + \
         [("logramp", dict(w=w)) for w in (0.1, 0.2, 0.4, 0.8, 1.6, 3.2)]
NOTCH = [dict(A=A, w=w) for A in (0.3, 0.5, 0.7, 0.9, 1.0) for w in (0.1, 0.2, 0.4, 0.8, 1.6)]
AMAX = (1.0, 1.5, 2.0, 3.0)
KEYS = ("Ky", "KT", "KP", "Ke")

def gas_fraction(r):
    sys.path.insert(0, os.path.join(L.REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))
    import keydata as KD
    fg = {x["name"]: x["Mgas"] / (x["Mgas"] + x["Mstar"]) for x in KD.load_huds()}
    for nm, v in KD.load_sparc_cat().items():
        mg = 1.33 * v["MHI"]; ms = 0.5 * v["L36"]; fg[nm] = mg / max(mg + ms, 1e-12)
    return np.array([fg.get(n, np.nan) for n in r["names"]])

def Xdict(r, foot, ke_mode="primary"):
    X = {k: L.keyval(k, r["g"], r["R"], r["a0"]) for k in ("Ky", "KT", "KT+", "KP")}
    a0 = r["a0"]; top = L.GE_SP[foot][1] * (r["a0"] / L.A0[foot])
    if ke_mode == "primary": ge = np.where(r["hud"], 0.015 * a0, top)
    elif ke_mode == "hud_low_sp_top": ge = np.where(r["hud"], 0.010 * a0, top)
    elif ke_mode == "hud_low_sp_zero": ge = np.where(r["hud"], 0.010 * a0, 1e-6 * a0)
    else: raise ValueError(ke_mode)
    X["Ke"] = ge / a0
    return X

def grid_factors(key, Xv):
    lo = math.floor((np.log10(np.nanmin(Xv)) - 1) * 20) / 20; hi = math.ceil((np.log10(np.nanmax(Xv)) + 1) * 20) / 20
    if key == "Ke": lo, hi = -3.5, -0.5
    xs = 10 ** np.arange(lo, hi + 1e-9, 0.05)
    out = []
    for Xs in xs:
        for A in AMAX:
            for sh, p in SHAPES:
                for sense in ("rising", "falling"):
                    f = dict(key=key, shape=sh, sense=sense, Xs=float(Xs), Amax=A); f.update(p); out.append(f)
            for p in NOTCH:
                f = dict(key=key, shape="notch", sense="na", Xs=float(Xs), Amax=A); f.update(p); out.append(f)
    return out

def batch_words(r, Smat):
    """vectorised five words for many S rows: returns n_words (int array), slack (float array), numbers."""
    nu = r["nu"][None, :]
    with np.errstate(all="ignore"):
        disp = np.log10(nu / (1.0 + Smat * (nu - 1.0)))
    Dp = r["D"][None, :] + disp
    hud = np.median(Dp[:, r["hud"]], axis=1); al = np.median(Dp[:, r["sp"]], axis=1)
    fa = np.median(Dp[:, r["faint"]], axis=1); ga = np.median(Dp[:, r["gasrich"]], axis=1)
    rms = np.sqrt(np.mean(disp[:, r["sp"]] ** 2, axis=1))
    ci = L.G10C["ci"]; w3 = L.G10C["w3"]; ln = L.G10C["line105"]
    sl = [(hud - ln) / 0.1, (w3 - rms) / w3]
    for v, k in ((al, "all"), (fa, "faint"), (ga, "gasrich")):
        lo, hi = ci[k]; hw = 0.5 * (hi - lo); sl.append((hw - np.abs(v - 0.5 * (lo + hi))) / hw)
    sl = np.vstack(sl)
    ok = np.all(np.isfinite(sl), axis=0)
    nw = np.where(ok, (sl >= 0).sum(axis=0), 0); slack = np.where(ok, sl.min(axis=0), -1e9)
    return nw, slack, dict(hud=hud, all=al, faint=fa, gasrich=ga, rms=rms)

def eval_list(r, X, fl):
    S = np.vstack([L.S_member(fs, X) for fs in fl]); nw, sl, num = batch_words(r, S)
    return nw, sl, num

def rank_key(nw, sl, nf): return np.lexsort((nf, -sl, -nw))      # words desc, slack desc, n_fit asc

def search(foot, seed):
    a0m = 10.0 if MUT else 1.0
    r = L.rows(foot, a0_mult=a0m); X = Xdict(r, foot)
    res = dict(foot=foot, keys={}, n_rows=int(len(r["D"])))
    base_nw, base_sl, _ = batch_words(r, np.ones((1, len(r["D"]))))
    res["baseline"] = dict(n_words=int(base_nw[0]))
    pools = {}
    for key in KEYS:
        fl = grid_factors(key, X[key]); nw, sl, num = eval_list(r, X, [[f] for f in fl])
        nf = np.array([L.n_fit([f]) for f in fl]); order = rank_key(nw, sl, nf)
        n5 = int((nw == 5).sum())
        best = int(order[0])
        res["keys"][key] = dict(n_members=len(fl), n_five=n5, max_words=int(nw.max()),
                                best=dict(member=L.describe([fl[best]]), factor=fl[best], n_words=int(nw[best]), slack=float(sl[best]),
                                          n_fit=int(nf[best]), **{k: float(v[best]) for k, v in num.items()}),
                                five_A1=int(((nw == 5) & np.array([f["Amax"] == 1.0 for f in fl])).sum()))
        pools[key] = [fl[i] for i in order[:2000]]
        P(f"  [{foot}] {key}: {len(fl):,} one-factor members, five-word {n5:,}, max words {int(nw.max())}; best {L.describe([fl[best]])} "
          f"words {int(nw[best])} slack {sl[best]:.3f} hud {num['hud'][best]:+.3f} rms {num['rms'][best]:.4f}  ({time.time()-T0:.0f} s)")
    # Kg diagnostic (never carded)
    try:
        fg = gas_fraction(r); okg = np.isfinite(fg); rg = {k: (v[okg] if isinstance(v, np.ndarray) and v.shape == fg.shape else v) for k, v in r.items()}
        Xg = {"Kg": fg[okg]}; flg = grid_factors("Kg", np.clip(fg[okg], 1e-3, 1)) 
        for f in flg: f["key"] = "Kg"
        nw, sl, num = eval_list(rg, Xg, [[f] for f in flg]); o = rank_key(nw, sl, np.zeros(len(flg)))
        res["Kg_diagnostic"] = dict(n_rows=int(okg.sum()), n_members=len(flg), n_five=int((nw == 5).sum()), max_words=int(nw.max()),
                                    best=L.describe([flg[o[0]]]), best_hud=float(num["hud"][o[0]]), best_rms=float(num["rms"][o[0]]))
        P(f"  [{foot}] Kg (diagnostic only): rows {okg.sum()}, five-word {res['Kg_diagnostic']['n_five']:,}, best {res['Kg_diagnostic']['best']}")
    except Exception as e:
        res["Kg_diagnostic"] = dict(error=repr(e)); P(f"  [{foot}] Kg diagnostic error {e!r}")
    # two-factor crossing: top 2000 per key, all pairs (i < j), blocks
    allf = [f for k in KEYS for f in pools[k]]
    Sone = np.vstack([L.S_member([f], X) for f in allf]); nall = len(allf)
    n5_two = 0; best2 = (-1, -1e9, 99, None); five_two = []
    for i in range(nall):
        Sm = Sone[i][None, :] * Sone[i + 1:]
        if Sm.shape[0] == 0: break
        nw, sl, num = batch_words(r, Sm)
        nf = np.array([L.n_fit([allf[i], allf[j]]) for j in range(i + 1, nall)]) if (nw == 5).any() or nw.max() >= best2[0] else None
        k5 = np.where(nw == 5)[0]; n5_two += len(k5)
        for j in k5[:50]:
            if len(five_two) < 3000: five_two.append([allf[i], allf[i + 1 + j]])
        o = int(np.lexsort((-sl, -nw))[0])
        if (nw[o], sl[o]) > (best2[0], best2[1]): best2 = (int(nw[o]), float(sl[o]), L.n_fit([allf[i], allf[i + 1 + o]]), [allf[i], allf[i + 1 + o]])
        if i % 1000 == 0: P(f"  [{foot}] two-factor row {i:,}/{nall:,}: five-word so far {n5_two:,}  ({time.time()-T0:.0f} s)")
    res["two_factor"] = dict(n_pairs=nall * (nall - 1) // 2, n_five=n5_two, best=dict(member=L.describe(best2[3]), factors=best2[3], n_words=best2[0], slack=best2[1], n_fit=best2[2]))
    P(f"  [{foot}] two-factor: {nall*(nall-1)//2:,} pairs, five-word {n5_two:,}; best {L.describe(best2[3])} words {best2[0]} slack {best2[1]:.3f}")
    # mutation (40 generations, population 200)
    rng = np.random.default_rng(seed)
    pop = [[f] for f in allf[:100]] + five_two[:100] if five_two else [[f] for f in allf[:200]]
    pop = pop[:200]
    def mutate(fs):
        fs = [dict(f) for f in fs]; f = fs[rng.integers(len(fs))]
        u = rng.random()
        if u < 0.5: f["Xs"] *= 10 ** rng.normal(0, 0.1)
        elif u < 0.7 and "w" in f: f["w"] = float(np.clip(f["w"] * 10 ** rng.normal(0, 0.15), 0.05, 6))
        elif u < 0.7 and "m" in f: f["m"] = float(np.clip(f["m"] * 10 ** rng.normal(0, 0.15), 0.2, 48))
        elif u < 0.8 and f["shape"] != "notch": f["sense"] = "falling" if f["sense"] == "rising" else "rising"
        elif u < 0.9: f["Amax"] = float(rng.choice(AMAX))
        elif f["shape"] == "notch": f["A"] = float(np.clip(f["A"] + rng.normal(0, 0.1), 0.05, 1.0))
        return fs
    def cross(a, b): return [dict(a[0]), dict(b[-1])] if rng.random() < 0.5 else [dict(rng.choice(a + b))]
    bestm = None; n5_mut = 0; seen = set()
    for gen in range(40):
        kids = [mutate(pop[rng.integers(len(pop))]) for _ in range(150)] + [cross(pop[rng.integers(len(pop))], pop[rng.integers(len(pop))]) for _ in range(50)]
        cand = pop + kids
        nw, sl, num = eval_list(r, X, cand); nf = np.array([L.n_fit(c) for c in cand]); o = rank_key(nw, sl, nf)
        for k in np.where(nw == 5)[0]:
            s = json.dumps(cand[k], sort_keys=True)
            if s not in seen: seen.add(s); n5_mut += 1
        pop = [cand[k] for k in o[:200]]
        b = int(o[0]); bestm = dict(member=L.describe(cand[b]), factors=cand[b], n_words=int(nw[b]), slack=float(sl[b]), n_fit=int(nf[b]),
                                    **{k: float(v[b]) for k, v in num.items()})
    res["mutation"] = dict(generations=40, distinct_five=n5_mut, best=bestm)
    P(f"  [{foot}] mutation: distinct five-word {n5_mut:,}; best {bestm['member']} words {bestm['n_words']} slack {bestm['slack']:.3f}")
    # every five-word one-factor member, saved for the funnel
    five = []
    for key in KEYS:
        fl = grid_factors(key, X[key]); nw, sl, num = eval_list(r, X, [[f] for f in fl])
        for k in np.where(nw == 5)[0]: five.append(dict(factors=[fl[k]], slack=float(sl[k]), n_fit=L.n_fit([fl[k]])))
    five += [dict(factors=p, slack=None, n_fit=L.n_fit(p)) for p in five_two]
    res["five_word_members"] = five
    return res

if __name__ == "__main__":
    out = {}
    for foot, seed in (("canonical", 20261209), ("alt", 20261210)):
        P(f"================ [{foot}] {'MUTATE a0 x 10' if MUT else 'main'}")
        out[foot] = search(foot, seed)
    fn = "law1_search_MUTATE.json" if MUT else "law1_search.json"
    json.dump(out, open(fn, "w"), indent=1, default=float); P(f"wrote {fn}  ({time.time()-T0:.0f} s)")
