#!/usr/bin/env python3
"""SWI1 blind second program, attacks AFTER THE FACT. Changes no word. python3 -B attack.py rules | faults
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
from blind import *
import blind as Z
mode = sys.argv[1]
if mode == "faults":
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import gsh1_edge_after as AF
E, SS = load()
def sl(L, V=None, S=None, W=None, e=None, cov=None, f=1.0, size=False, take=None, Cmod=None, light=False, k=None, false=None):
    """corrected slope and chance error with something changed"""
    S0 = L.S; S1 = S or S0; W = rings(S0) if W is None else W; e = S0["last"] if e is None else e; V = S1["V"] if V is None else V; k = W.any(1) if k is None else k & W.any(1); Q = sub(S1, k); c = Cal(Q, W[k], e[k], L.a0, f)
    if Cmod: Cmod(c, k)
    X = design(Q["x"], Q["mb"], 0.5, ([L10(sub(S0, k)["Rd"])] if size else []) + [q[k] for q in (cov or [])]); y = c.miss(V[k])[0]; y0 = c.miss(L.true[ONE][:, k])[0] if false is None else None; ft = huber(X, y0)[:, 0].mean() if false is None else false; b = huber(X, y)[0, 0] - ft; n = k.sum(); ix = np.random.default_rng(5).integers(0, n, (300, n)); return b, huber(X[ix], y[0][ix])[:, 0].std(), ft
sh = lambda o: f"{o[0]:+.3f} +- {o[1]:.3f}"
def both(o): w = [1 / a[1] ** 2 for a in o]; return f"SPARC {sh(o[0])}, fresh {sh(o[1])}, joined {sum(a * b[0] for a, b in zip(w, o)) / sum(w):+.3f} (chance errors only)"
for ft in ("canonical", "alt"):
    say(f"[{ft}]"); Ls = {a: Lab(E, S, ft) for a, S in SS.items()}; LL = list(Ls.values())
    if mode == "rules":
        Rs = [grade(L, "main") for L in LL]; J = {k: join(Rs, k) for k in ("b", "bs", "f")}; w = np.array(J["b"]["w"]); wf = w; er = lambda R, j, drop=(): math.sqrt(R["byf"]["chance"][j] ** 2 + sum(q[j] ** 2 for a, q in R["byf"]["sh"].items() if a not in drop))
        lv = []
        for j in range(len(FG)): nm = set().union(*(R["byf"]["sh"] for R in Rs)); v = sum(a * R["curve"][j] for a, R in zip(w, Rs)); s = math.sqrt(sum((a * R["byf"]["chance"][j]) ** 2 for a, R in zip(w, Rs)) + sum(sum(a * R["byf"]["sh"].get(q, np.zeros(9))[j] for a, R in zip(w, Rs)) ** 2 for q in nm)); lv.append((v, s))
        say("  joined slope and its full error at each f: " + "; ".join(f"f {a:g}: {v:+.3f} +- {s:.3f} ({v / s:+.1f})" for a, (v, s) in zip(FG, lv))); fine = np.linspace(-1, 2, 301); z = np.interp(fine, FG, [v for v, _ in lv]) / np.interp(fine, FG, [s for _, s in lv]); ok = fine[abs(z) <= 2]; say(f"  every f whose own slope lies within 2 errors of zero: {ok.min():+.2f} to {ok.max():+.2f}; so 0 inside: {ok.min() <= 0 <= ok.max()}, 1 inside: {ok.min() <= 1 <= ok.max()}")
        def words(b, bs, eb, ebs, s1, s2, hm, e1, e2): D = (b <= -3 * eb) & (bs <= -2 * ebs) & (s1 <= -1.5 * e1) & (s2 <= -1.5 * e2); C = (abs(b) <= 2 * eb) & (b - hm > 2 * eb); return D.mean(), C.mean()
        hm = 0.5 * (J["b"]["halo"]["moster"] + J["b"]["halo"]["lensing"]); ws = np.array(J["bs"]["w"])
        for lab, kw in (("law true", {}), ("gas without extra pull", dict(f=0.0)), ("Moster halos", dict(halo="moster")), ("lensing halos", dict(halo="lensing"))):
            P = []
            for L, R in zip(LL, Rs): d = draws(L.S, 31 + L.S["sparc"], 200); V = worlds(E, L.S, d, L.a0, **kw); k, S, W, e, o = row(L.S, "main"); P.append((L.slopes(k, S, W, e, o, V, 1.0) - R["b"]["false"], L.slopes(k, S, W, e, o, V, 1.0, True) - R["bs"]["false"]))
            b = w[0] * P[0][0] + w[1] * P[1][0]; bs = ws[0] * P[0][1] + ws[1] * P[1][1]; q = words(b, bs, J["b"]["err"], J["bs"]["err"], P[0][0], P[1][0], hm, Rs[0]["b"]["err"], Rs[1]["b"]["err"]); say(f"  what the rules can say, 200 made-up pairs, {lab:24s}: joined slope {b.mean():+.3f}, scatter {b.std():.3f}; DO NOT SAVE {q[0]:.2f}, COULD SAVE {q[1]:.2f}, CANNOT TELL {1 - q[0] - q[1]:.2f}; as far below as the real one {np.mean(b <= J['b']['v']):.3f}")
        say("  the words under other readings of the error list:")
        for lab, cut in (("sizes measured in SPARC (no size lean there)", {0: ("false trend, sizes",)}), ("no size lean at all", {0: ("false trend, sizes",), 1: ("false trend, sizes",)}), ("edge stars left out (it can only deepen the slope)", {0: ("edge stars",), 1: ("edge stars",)}), ("both left out", {0: ("edge stars", "false trend, sizes"), 1: ("edge stars", "false trend, sizes")})):
            G = [dict(R, **{q: dict(R[q], sh={a: v for a, v in R[q]["sh"].items() if a not in cut.get(i, ())}) for q in ("b", "bs", "f")}) for i, R in enumerate(Rs)]
            for g in G:
                for q in ("b", "bs", "f"): g[q]["err"] = math.sqrt(g[q]["chance"] ** 2 + sum(a * a for a in g[q]["sh"].values()))
            j = {q: join(G, q) for q in ("b", "bs", "f")}; tell(lab, 283, j["b"], j["bs"], j["f"], [g["b"] for g in G])
        for lab, err in (("star masses 0.25", (0.25, 0.05, None, None)), ("gas 0.10", (None, 0.10, None, None)), ("gas 0.15", (None, 0.15, None, None)), ("star sizes 0.15", (None, None, 0.15, None)), ("distance 0.12", (None, None, None, 0.12))):
            o = []
            for L in LL: q = tuple(a if a is not None else b for a, b in zip(err, ERR[L.S["sparc"]])); o.append(sl(L, false=huber(design(L.S["x"], L.S["mb"]), Cal(L.S, rings(L.S), L.S["last"], L.a0, 1.0).miss(worlds(E, L.S, draws(L.S, 1000, NW, q), L.a0))[0])[:, 0].mean()))
            say(f"  random errors larger in the made-up samples, {lab:17s}: {both(o)}; false trends {o[0][2]:+.3f} {o[1][2]:+.3f}")
    if mode == "faults":
        say("  as graded:                                   " + both([sl(L) for L in LL])); fr = Ls["fresh"]; sp = Ls["SPARC"]
        # field equation, fresh galaxies only
        F = AF.Field() if ft == "canonical" else F; S = fr.S; us = np.array([-0.5, 0.0, 0.5]); C = np.zeros((len(us),) + S["r"].shape)
        for a in range(len(S["Ms"])):
            n = S["last"][a] + 1; g = dict(n=S["n"][a], r=S["r"][a, :n], Rd=S["Rd"][a])
            for j, u in enumerate(us): C[j, a, :n] = AF.corr(F, dict(g, Ms=S["Ms"][a] * 10 ** u), fr.a0)
        t = np.clip((U + 0.5) / 0.5, 0, 2); lo = np.minimum(t.astype(int), 1); h = t - lo; full = C[lo] * (1 - h)[:, None, None] + C[lo + 1] * h[:, None, None]
        def fld(c, k): f = full[:, k].transpose(1, 2, 0); c.p = c.p + np.take_along_axis(f, c.ix[:, :, None], 1); c.pe = c.pe + f[c.a, c.e]
        ff = sl(fr)[2]; say(f"  the law's field equation solved (fresh only):  slope {sh(sl(fr, Cmod=fld, false=ff))}, with size {sh(sl(fr, Cmod=fld, size=True, false=sl(fr, size=True)[2]))}; correction middle: edge {np.median(C[1][np.arange(len(S['Ms'])), S['last']]):+.4f}, inside {np.median(C[1][S['i']]):+.4f}")
        # beam smearing: true inner speeds higher by k (ring step / r)^2
        def step(S): n = S["last"]; return np.where(n > 0, (S["r"][np.arange(len(n)), n] - S["r"][:, 0]) / np.maximum(n, 1), 1.0)[:, None]
        for kk in (0.05, 0.1, 0.2, 0.4): say(f"  inner rings smeared, true speed higher by {kk:.2f} (ring step / radius)^2: fresh {sh(sl(fr, V=fr.S['V'] * (1 + kk * (step(fr.S) / fr.S['r']) ** 2)))}")
        for kk in (0.05, 0.10, 0.2): say(f"  inner rings raised by {kk:.2f} dex per factor ten LESS gas:   " + both([sl(L, V=np.where(rings(L.S), L.S["V"] * 10 ** (-kk * L.S["x"][:, None]), L.S["V"])) for L in LL]))
        say("  ring step over inner radius in the fit:        " + both([sl(L, cov=[L10(step(L.S)[:, 0] / np.array([np.median(r[i]) for r, i in zip(L.S["r"], rings(L.S))]))]) for L in LL]))
        # edges
        say("  how far the curve reaches (over disc length):  " + both([sl(L, cov=[L10(L.S["r"][np.arange(len(L.S["Ms"])), L.S["last"]] / L.S["Rd"])]) for L in LL])); say("  that and size together:                        " + both([sl(L, size=True, cov=[L10(L.S["r"][np.arange(len(L.S["Ms"])), L.S["last"]] / L.S["Rd"])]) for L in LL]))
        for sg in (8, 12): say(f"  random motions of {sg} km/s hold the gas up:      " + both([sl(L, V=np.sqrt(L.S["V"] ** 2 + 3.5 * sg ** 2 * L.S["r"] / L.S["r"][np.arange(len(L.S["Ms"])), L.S["last"]][:, None])) for L in LL]))
        for kk in (0.02, 0.05): say(f"  edge speeds of gas-rich discs too low by {kk:.2f}:   " + both([sl(L, V=np.where(np.arange(L.S["r"].shape[1])[None] == L.S["last"][:, None], L.S["V"] * 10 ** (kk * L.S["x"][:, None]), L.S["V"])) for L in LL]))
        def calm(L): S = L.S; a = np.arange(len(S["Ms"])); q = L10(S["V"][a, S["last"]] / S["V"][a, S["last"] - 1]) / L10(S["r"][a, S["last"]] / S["r"][a, S["last"] - 1]); return abs(q) < 0.25
        say("  only discs flat between the last two rings:    " + both([sl(L, k=calm(L)) for L in LL]) + f"; kept {[int(calm(L).sum()) for L in LL]}")
        # gas
        for c in (0.5, 0.7, 1.4, 2.0): say(f"  all gas x {c:.1f}:                                  " + both([sl(L, S=dict(L.S, gs=L.S["gs"] * c), false=sl(L)[2]) for L in LL]))
        # stars' shape
        say("  SPARC's stars as one plain disc, as the fresh: " + sh(sl(sp, S=dict(sp.S, st=E.P.exp_v2(sp.S["r"], sp.S["Ms"][:, None], sp.S["Rd"][:, None])), false=sl(sp)[2])))
        for z in (0.10, 0.20, 0.30): say(f"  true sizes = listed x 10^({z:+.2f} or {-z:+.2f} x gas share): " + "; ".join(both([sl(L, S=dict(L.S, st=(stretch(L.S, 10 ** (q * L.S["x"])) if L.S["sparc"] else E.P.exp_v2(L.S["r"], L.S["Ms"][:, None], L.S["Rd"][:, None] * 10 ** (q * L.S["x"][:, None])))), false=sl(L)[2]) for L in LL]) for q in (z, -z)))
        for lab, s in (("Apertif", "Apertif"), ("WALLABY", "WALLABY")): say(f"  {lab} alone: {sh(sl(fr, k=fr.S['src'] == s))}")
save("attack_" + mode)
