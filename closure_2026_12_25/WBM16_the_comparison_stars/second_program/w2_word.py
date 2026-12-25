"""WBM16 second program, step 7: parts 1 to 4 with their words, rows and shown items. Mode real: read once.   -> result.json (large folder)
Mode own: part 1 on WBM15's own stars (all of them on no list)."""
from w2_lib import *
from w2_world import *
from w2_link import sky, cores
from w2_parts import *
import glob
Q = Sample(); S, T, G = Q.S, Q.T, Q.G; f, nol = Q.f, Q.nol; J = {}; LINK = load(os.path.join(OUT, "link.npz")) if not OWN else load(os.path.join(BIG, "dry/link.npz")); p = LINK["p"]; co = cores(Q); r3 = lambda x: np.round(np.asarray(x, float), 3).tolist(); E92 = np.r_[9.2, STEPS]
GATE = json.load(open(os.path.join(OUT, "gates.json"))) if not OWN else dict(G1=True, G2=True, G3=True, G4=True)
G5 = OWN or json.load(open(os.path.join(HERE, "g5.json")))["G5"]
if not (GATE["G1"] and GATE["G2"]): sys.exit("G1 or G2 failed: no word at all")
if not OWN: say("gates:", GATE, "G5", G5, "|", "; ".join(t for k, t in (("G3", "G3 failed: no word in part 3"), ("G4", "G4 failed: the skies do not fit the stars, part 4 is printed under that line")) if not GATE[k]), "" if G5 else "G5 failed: no word in part 1")
D0 = T["base|Dn"]; hi = G >= GCUT

# ---------------------------------------------------------------- the halves of the field stars on no list, and the two recipes
def recipe(name, v):
    F = [load(x) for x in sorted(glob.glob(os.path.join(OUT, "noise_%s_%s_*.npz" % (name, v))))]; r = np.concatenate([a["rows"] for a in F]); D = np.concatenate([a["D"] for a in F], 1); H = np.concatenate([a["H"] for a in F], 1); b = Q.bF[r]
    for i in range(10): D[:, b == i] /= np.median(D[:, b == i]) / MED; H[:, b == i] /= np.median(H[:, b == i]) / MED          # each recipe over its own middle, like the stars
    return r, D, H
REC = {(n, v): recipe(n, v) for n in ("TURNS", "MATCHED") for v in VARS}
SKYF = {v: sky(Q, "field", "C", p, co, v) for v in VARS + ("gauss",)}
def real_cases(v, rows): H = np.stack([T[v + "|D0n"][rows], T[v + "|D1n"][rows]], 1); A = np.stack([T[v + "|a0"][rows], T[v + "|a1"][rows]], 1); return cases(H, A)

def z_turns(v, keep, line):
    """mean z of the cases TURNS makes: chance as the halves see it"""
    F = [load(x) for x in sorted(glob.glob(os.path.join(OUT, "noise_TURNS_%s_*.npz" % v)))]; r, D, H = REC["TURNS", v]; A = np.concatenate([a["A"] for a in F], 1); q = keep(r); x = np.concatenate([np.stack(cases(h[q], a[q])[1:]) for h, a in zip(H, A)], 1); return float(x[1][x[0] > line].mean())


def part1(v="base", half_=None, line=LINE, share=None):
    E = E92 if line < 10 else STEPS; keep = (lambda r: np.ones(len(r), bool)) if half_ is None else (lambda r: hi[r] == half_); rows = nol[keep(nol)]; i, d, z = real_cases(v, rows); O = SKYF[v]; sel = keep(O["rows"]).astype(float); z0 = z_turns(v, keep, line); k, lam = self_k(d, z, k_table(O, share, E, sel), k_table(SKYF["gauss"], share, E, sel), len(rows), E, z0); c, e, by, n = chance_cases(d, z, k, E, z0); plain = chance_cases(d, z, k, E)[:2]; out = dict(z0=round(float(z0), 3), plain=r3(plain), noise_share=round(lam, 2), cases=int(n.sum()), by_step=n.tolist(), k=r3(k[1:]), mean_z=r3([z[step(d, E) == s].mean() if (step(d, E) == s).any() else np.nan for s in range(1, len(E))]), c=round(float(c), 1), err=round(e, 1), chance_by_step=r3(by))
    for name in ("TURNS", "MATCHED"): r, D, H = REC[name, v]; q = keep(r); out[name] = round(float((H[:, q] > line).sum() / len(H)), 1); out[name + " whole stars"] = float((D[:, q] > LINE).mean())
    out.update(word=word1(c, e, out["MATCHED"], out["TURNS"]), plain_word=word1(*plain, out["MATCHED"], out["TURNS"]), half_stars=2 * len(rows), c_per_half=float(c) / (2 * len(rows)), c_per_half_err=e / (2 * len(rows))); return out
rT, DT, HT = REC["TURNS", "base"]; whole_T = np.array([((DT > a) & (DT <= b)).mean() for a, b in zip(STEPS[:-1], STEPS[1:])])
if OWN:           # shares on no list: the measured ones once they exist, else the rules' guess
    fr = os.path.join(BIG, "real/result.json"); share = np.array(json.load(open(fr))["share_none"]) if os.path.exists(fr) else np.array([1, 1, .67, .4, .1, .05, .05]); a = part1(share=share); say("PART 1 on WBM15's own stars (shown), shares on no list", share.round(2)); say(json.dumps(a)); a["per star"] = float(whole_T.sum() * a["c"] / max(a["TURNS"], 1e-9)); a["per star err"] = a["per star"] * a["err"] / max(abs(a["c"]), 1e-9); json.dump(a, open(os.path.join(OUT, "part1.json"), "w")); sys.exit()
# part 1 needs the shares of part 2 and part 2 the chance of part 1: a few rounds from share = 1
share = np.ones(7)
for _ in range(6):
    P1 = part1(share=share); ps = whole_T * max(P1["c"], 0) / max(P1["TURNS"], 1e-9); TT, X, Sh, eS = lists(D0[f], Q.fk, ps); share = np.r_[(Q.fk[D0[f] <= LINE] == 0).mean(), np.where(X.clip(0).sum(0) > 0, Sh[2], Sh[2][-2])]
J["share_none"] = share.tolist()
say("== PART 1: how often does noise alone bend a path?"); say("  field stars on no list %d; halves over the line %d, by step %s" % (len(nol), P1["cases"], P1["by_step"])); say("  k taken %.2f of the way from plain Gaussian to MATCHED noise" % P1["noise_share"]); say("  mean of z by step", P1["mean_z"], "\n  k by step       ", P1["k"], "\n  chance by step  ", P1["chance_by_step"]); say("  chance cases c = %.1f +- %.1f;  TURNS %.1f, MATCHED %.1f" % (P1["c"], P1["err"], P1["TURNS"], P1["MATCHED"])); say("  by the plain sum of the rules (chance taken to give z = 0; it gives %.3f): c = %.1f +- %.1f, %s" % (P1["z0"], *P1["plain"], P1["plain_word"])); say("  per half-star %.5f +- %.5f; per whole star, by the TURNS ladder: %.5f (TURNS alone %.5f, MATCHED alone %.5f); by the MATCHED ladder (shown) %.5f" % (P1["c_per_half"], P1["c_per_half_err"], ps.sum(), whole_T.sum(), P1["MATCHED whole stars"], P1["MATCHED whole stars"] * P1["c"] / P1["MATCHED"]))
def tell(part, gate, w): J[part + " word"] = w if gate else "NO WORD (gate)"; say("  WORD %s: %s" % (part, J[part + " word"]))
tell("part 1", G5, P1["word"]); R1 = {"brighter half": part1(half_=False, share=share), "fainter half": part1(half_=True, share=share), "two-peaked and blended visits out": part1("nom", share=share), "blocks of 10 days": part1("b10", share=share), "line 9.2": part1(line=9.2, share=share)}
for n, a in R1.items(): say("  row %-34s c %.1f +- %.1f  TURNS %.1f MATCHED %.1f  cases %d  %s" % (n, a["c"], a["err"], a["TURNS"], a["MATCHED"], a["cases"], a["word"]))
J["part 1"] = P1; J["part 1 rows"] = R1; J["part 1 FRAGILE"] = any(a["word"] != P1["word"] for a in R1.values()); say("  FRAGILE:", J["part 1 FRAGILE"])

say("\n== PART 2: what did Gaia's lists take away? (D from 13.8, 20, 30, 50, 100, 200)"); [say("  %-24s bending %s   chance off %s   share %s +- %s" % (n, TT[a, 1:], X[a].round(1), Sh[a].round(2), eS[a].round(2))) for a, n in enumerate(("on the acceleration list", "on a list of orbits", "on neither"))]
wt = Q.fw; B0 = D0[f] > LINE
for n, k in (("acceleration", (1,)), ("orbit in positions", (2, 3)), ("speeds or eclipses", (4,)), ("neither", (0,))): m = np.isin(Q.fk, k); a = B0[m].mean(); say("  of %5d stars, list %-20s share that bends %.4f +- %.4f; weighted %.4f" % (m.sum(), n, a, np.sqrt(a * (1 - a) / max(m.sum(), 1)), (B0 * wt)[m].sum() / max(wt[m].sum(), 1e-9)))
DM_ = REC["MATCHED", "base"][1]; psM = np.array([((DM_ > a) & (DM_ <= b)).mean() for a, b in zip(STEPS[:-1], STEPS[1:])]) * max(P1["c"], 0) / max(P1["MATCHED"], 1e-9); _, XM, ShM, _ = lists(D0[f], Q.fk, psM); say("  shown: with the chance per star by the MATCHED ladder (%.5f, not %.5f), on neither: %s, share %s" % (psM.sum(), ps.sum(), XM[2].round(1), ShM[2].round(2))); J["share_none by MATCHED"] = r3(ShM[2])
low = X[:, 0].clip(0).sum() + X[:, 1].clip(0).sum(); J["part 2"] = dict(counts=TT.tolist(), share=r3(Sh), err=r3(eS), chance_per_star=ps.tolist()); say("  D 13.8 to 30: on some list %.2f of the real bends (WBM15 assumed hardly any)" % (X[:2, :2].clip(0).sum() / max(low, 1e-9)))

# ---------------------------------------------------------------- parts 3 and 4
def flags(line=LINE, firm=False, v="base"): b = T[v + "|Dn"] > line; return b & (np.nan_to_num(T["base|firmn"]) > FIRM) if firm else b
Pp = Q.w["P"]; pr = Q.w["pairs"]; M = Pp["M1_msun"] + Pp["M2_msun"]; vel = (Pp["v_perp_kms"] / (29.7847 * np.sqrt(M / (Pp["sep_kAU"] * 1e3))))[pr]; gG = catalogue(Q.w["gid"].ravel()); gg = gG["phot_g_mean_mag"].reshape(-1, 2)
def data(b, w=None): return Data(np.stack([b[Q.i], b[Q.j]], 1), vel, b[f], Q.fw if w is None else w, Q.fk, hi[f], b[Q.t], Q.tk, hi[Q.t], Q.w["gk"], gg >= GCUT, Q.w["gv"], np.stack([hi[Q.i], hi[Q.j]], 1))
def part3(b, w=None, half_=None, small=True): d = data(b, w); q, a, c = d.q(None, half_, small); z = draws(lambda g: d.q(g, half_, small)); e = z.std(0); return dict(q=round(float(q), 3), err=round(float(e[0]), 3), ours=round(float(a), 2), ours_err=round(float(e[1]), 2), field=round(float(c), 2), field_err=round(float(e[2]), 2), word=word3(q, e[0]), rates=r3(d.rate))
say("\n== PART 3: do the stars of our pairs bend more often than ordinary stars?"); P3 = part3(flags()); say("  bending per thousand: ours before the lists %.2f +- %.2f, field %.2f +- %.2f;  q = %.3f +- %.3f" % (P3["ours"], P3["ours_err"], P3["field"], P3["field_err"], P3["q"], P3["err"]))
g_ = data(flags()); g_.gone(g_.draw(None)); [say("  gone stars, %-22s bend in %.3f (brighter), %.3f (fainter)" % (n, *g_.rate[c])) for c, n in enumerate(KINDS + ("none or smaller lists",))]; say("  our kept stars: %.2f per thousand; field stars on no list, weighted: %.2f" % (1e3 * g_.pb.mean(), 1e3 * (g_.fb * g_.fw)[g_.fk == 0].sum() / g_.fw[g_.fk == 0].sum())); tell("part 3", GATE["G3"], P3["word"])
R3 = {"firm bends": part3(flags(firm=True)), "line 20": part3(flags(20)), "D > 30": part3(flags(30)), "field without weights": part3(flags(), np.ones(len(f))), "brighter half": part3(flags(), half_=False), "fainter half": part3(flags(), half_=True), "two-peaked and blended visits out": part3(flags(v="nom")), "gone stars on smaller lists out": part3(flags(), small=False)}
for n, a in R3.items(): say("  row %-34s q %.3f +- %.3f  ours %.2f field %.2f  %s" % (n, a["q"], a["err"], a["ours"], a["field"], a["word"]))
J["part 3"] = P3; J["part 3 rows"] = R3; J["part 3 FRAGILE"] = any(a["word"] != P3["word"] for a in R3.values()); say("  FRAGILE:", J["part 3 FRAGILE"])

say("\n== PART 4: fast pairs and hidden stars (numbers, no word)" + ("" if GATE["G4"] else "\n  THE SKIES DO NOT FIT THE STARS")); MIX = ("C", "slow30", "LO", "HI"); NEW = {m: sky(Q, "pairs", m, p, co) for m in MIX}
def old(m):
    K = [load(x) for x in sorted(glob.glob(os.path.join(EXT, "wbm15_second/sky_%s_*.npz" % m)))]; K = {k: np.concatenate([x[k] for x in K]) for k in ("s", "D", "P", "has", "firm")}; return dict(v=K["s"][:, 0], w=np.full(K["s"][:, 0].shape, 1 / len(K["s"])), P=np.where(K["has"], K["P"], 0), bend=lambda line, firm=False: ((K["D"] > line) & ((np.nan_to_num(K["firm"]) > FIRM) | (not firm))).any(2))
OLD = {m: old(m) for m in MIX}
def Rs(K, line=LINE, firm=False): return {m: R_of(K[m]["v"], K[m]["bend"](line, firm), K[m]["w"]) for m in MIX}
def two(P, n): return np.stack([P[:, :n], P[:, n:]], 2)
n_ = len(pr); rN = {m: r_of(NEW[m]["v"], NEW[m]["bend"](LINE), NEW[m]["w"], two(NEW[m]["P"], n_)) for m in MIX}; rO = {m: r_of(OLD[m]["v"], OLD[m]["bend"](LINE), OLD[m]["w"], OLD[m]["P"]) for m in MIX}
def part4(b, line=LINE, firm=False, twins=None, own=None, use=NEW, speed=False):
    d = data(b); f0 = lambda g=None: d.carried(g, twins, own, speed); B, nf, nN, sf, ss = f0(); z = draws(f0); ex = nf - nN; Rn, Ro = Rs(use, line, firm), Rs(OLD, line, firm); H = {m: B * Rn[m] / ex for m in MIX}; hz = z[:, 0] / (z[:, 1] - z[:, 2]); step_ = abs(Rn["C"] - Ro["C"]) / 2 * B / ex; e = np.sqrt((hz * Rn["C"]).var() + np.var(list(H.values())) + step_ ** 2); r = max(rN["C"][:5, 0]) if use is NEW else max(rO["C"][:5, 0]); U = B * r / ex; eU = np.sqrt((hz * r).var() + (abs(max(rN["C"][:5, 0]) - max(rO["C"][:5, 0])) / 2 * B / ex) ** 2)
    return dict(H=round(float(H["C"]), 3), err=round(float(e), 3), err_draws=round(float((hz * Rn["C"]).std()), 3), err_mixes=round(float(np.std(list(H.values()))), 3), err_step=round(float(step_), 3), H_by_mix={m: round(float(x), 3) for m, x in H.items()}, B=round(float(B), 1), fast=round(float(nf), 1), newton=round(float(nN), 1), fast_bend=round(float(sf), 4), slow_bend=round(float(ss), 4), R={m: round(x, 2) for m, x in Rn.items()}, U=round(float(U), 3), U_err=round(float(eU), 3))
P4 = part4(flags()); say("  before the lists: fast pairs %.1f, Newton's %.1f; bend: fast %.3f, slow %.3f; B = %.1f" % tuple(P4[k] for k in ("fast", "newton", "fast_bend", "slow_bend", "B"))); say("  R by mix, new skies", P4["R"], " old skies", {m: round(x, 2) for m, x in Rs(OLD).items()}); say("  R by mix with the star-by-star link", {m: round(R_of(K["v"], K["bend"](LINE), K["w"]), 2) for m, K in ((m, sky(Q, "pairs", m, LINK["direct"], co)) for m in MIX)})
say("  H = %.2f +- %.2f (draws %.2f, mixes %.2f, new against old skies %.2f)" % tuple(P4[k] for k in ("H", "err", "err_draws", "err_mixes", "err_step")), P4["H_by_mix"])
say("  fast pairs per bending fast pair by period (years), mix C: new / old skies"); [say("     %4d to %-6s %6.1f (%.1f bending fast pairs per sky) / %.1f" % (a, z if z < 1e6 else "more", rN["C"][i, 0], rN["C"][i, 1], rO["C"][i, 0])) for i, (a, z) in enumerate(SPANS)]; say("  U, the most that orbits of 3 to 200 years carry: %.2f +- %.2f" % (P4["U"], P4["U_err"]))
# four twins: nearest slow pairs in both brightnesses, distance, separation, mass (as WBM6), before the lists
gp = gG["parallax"].reshape(-1, 2).mean(1); ra, de = (np.radians(gG[k].reshape(-1, 2)) for k in ("ra", "dec")); gs = np.hypot((ra[:, 0] - ra[:, 1]) * np.cos(de.mean(1)), de[:, 0] - de[:, 1]) * 206264.806 / gp; MGa = np.r_[Q.G[Q.i], Q.G[Q.j]] - 5 * np.log10(np.tile(Pp["d_pc"][pr], 2) / 10); Ma = np.r_[Pp["M1_msun"][pr], Pp["M2_msun"][pr]]; o = np.argsort(MGa); gm = np.interp(gg - 5 * np.log10(1000 / gp / 10)[:, None], np.convolve(MGa[o], np.ones(51) / 51, "valid"), np.convolve(Ma[o], np.ones(51) / 51, "valid")).sum(1)
feat = lambda a, d, s, m: np.c_[np.sort(a, 1), 5 * np.log10(d), 3 * np.log10(s), 4 * np.log10(m)]; FE = np.r_[feat(np.stack([Q.G[Q.i], Q.G[Q.j]], 1), Pp["d_pc"][pr], Pp["sep_kAU"][pr], M[pr]), feat(gg, 1000 / gp, gs, gm)]; vv = np.r_[vel, Q.w["gv"]]; Fa, Sl = np.flatnonzero(vv > 1.2), np.flatnonzero(vv < .8); Fa = np.random.default_rng(6).permutation(Fa); dist = np.sqrt(((FE[Fa][:, None] - FE[Sl][None]) ** 2).sum(2)); Tw = np.zeros((len(Fa), 4), int)
for c in range(4):
    for i in range(len(Fa)): j = dist[i].argmin(); Tw[i, c] = Sl[j]; dist[:, j] = np.inf
gid = S.find(Q.w["gid"].ravel()); m = (gid >= 0) & np.isin(Q.w["gk"].ravel(), (1, 2, 3, 4)); fet = (flags()[gid[m]], Q.w["gk"].ravel()[m])
say("  gone stars on a list of kinds 1 to 4 that were really fetched:", int(m.sum()), "; gone stars fetched at all", int((gid >= 0).sum())); R4 = {"line 20": part4(flags(20), 20), "firm bends": part4(flags(firm=True), LINE, True), "old skies": part4(flags(), use=OLD), "four twins for all slow pairs": part4(flags(), twins=(Fa, Tw)), "gone pairs' speeds told to teachers": part4(flags(), speed=True), "teachers: fetched gone stars only": part4(flags(), own=fet) if m.any() else None}
for n, a in R4.items(): a and say("  beside: %-34s H %.2f +- %.2f  R %.2f  bend fast %.3f slow %.3f" % (n, a["H"], a["err"], a["R"]["C"], a["fast_bend"], a["slow_bend"]) + ("" if n in ("line 20", "firm bends") else "  U %.2f" % a["U"]))
J["part 4"] = P4; J["part 4 beside"] = R4
say("  strongly bending field stars (D > 30) over those in the new skies:"); n30 = int((D0[f] > 30).sum())
for m in MIX: K = SKYF["base"] if m == "C" else sky(Q, "field", m, p, co); x = (K["w"] * (K["Dn"] > 30)).sum(); J["amount " + m] = [n30 / x, np.sqrt(n30) / x]; say("     %-7s %d / %.1f = %.2f +- %.2f" % (m, n30, x, n30 / x, np.sqrt(n30) / x))

say("\n== SHOWN, no vote"); late = np.setdiff1d(np.arange(len(M)), pr); a, b = S.find(Pp["source_id1"][late]), S.find(Pp["source_id2"][late]); ok = (a >= 0) & (b >= 0); a, b = a[ok], b[ok]; lv = (Pp["v_perp_kms"] / (29.7847 * np.sqrt(M / (Pp["sep_kAU"] * 1e3))))[late][ok]; fl = flags(); lb = fl[a] | fl[b]; say("  late pairs: %d read, %d bend; fast %d, of these bend %d" % (ok.sum(), lb.sum(), (lv > 1.2).sum(), (lb & (lv > 1.2)).sum()))
DP = np.maximum(D0[Q.i], D0[Q.j]); obs = ((DP > LINE) & (DP <= 30)).sum(); ch = 2 * len(pr) * ps[:2].sum(); K = NEW["C"]; n = len(pr); keep = share[step(K["Dn"])]; w = K["w"] * keep[:, :n] * keep[:, n:]; w = w / w.sum() * n; dm = np.maximum(K["Dn"][:, :n], K["Dn"][:, n:]); rM, DM, _ = REC["MATCHED", "base"]; own = 2 * n * ((DM > LINE) & (DM <= 30)).mean(); made = (w * ((dm > LINE) & (dm <= 30))).sum() - own; F = (obs - ch) / made; eF = np.hypot(np.sqrt(obs + (2 * n * ps[:2].sum() * P1["err"] / max(P1["c"], 1)) ** 2) / made, .15)
say("  WBM15's part A with the measured chance and lists: pairs at 13.8 to 30 seen %d, by chance %.1f, made up and kept %.1f: F = %.2f +- %.2f" % (obs, ch, made, F, eF)); J["part A again"] = [F, eF]; json.dump(J, open(os.path.join(OUT, "result.json"), "w"), indent=1, default=float)
say("\nWORDS: part 1 %s%s; part 3 %s%s; parts 2 and 4 are numbers" % (J["part 1 word"], " (FRAGILE)" if J["part 1 FRAGILE"] else "", J["part 3 word"], " (FRAGILE)" if J["part 3 FRAGILE"] else ""))
