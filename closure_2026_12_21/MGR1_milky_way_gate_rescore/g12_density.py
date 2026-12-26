#!/usr/bin/env python3
"""Gate G12 with the density of dark matter near the Sun counted: applies CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md (190ce8b2d3).
    python3 -B g12_density.py                  -> g12_density.out, .json ; exit 1 if a check fails ; about a minute, longer on a busy computer
    G12D_MUTATE=1 python3 -B g12_density.py    the error of the density is doubled: checks must fail
    G12D_MUTATE=2 python3 -B g12_density.py    the density is left out, as before the decision: checks must fail
1. Form B. The speeds' votes come from g12_rule.py, unedited (Carl's rule of 21 December (b)); the density's label from the sealed scorer MWB1, unedited (row P3 of the decision of 24 November (b)).
2. Ordinary halos, read by the same line of 3 sigma: the very halos that HEQ1 graded for the speeds, bare and drawn in by their galaxy. Their speeds must come back first.
   Then drawn-in halos from 0.2 dex lighter to 0.1 dex heavier than the average for the Galaxy's ordinary matter, because HEQ1 had left one of them, 0.1 dex lighter, undecided.
3. The gate counts of the page THE_ANSWER_2026-12-25, counted again.
Not blind: every measured number was known. The card moves only by Carl's decision. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); sys.dont_write_bytecode = True
MUT = os.environ.get("G12D_MUTATE", "0"); T0 = time.time(); LOG, BAD, OUT = [], [], {}
P3 = "P3_rho_dark_Msun_pc3"; ROW = "density near the Sun"; FT = ("canonical", "alt"); R0 = 8.122
Q = os.path.join(ROOT, "closure_2026_12_22", "HEQ1_wave_halo_equation"); LIT = os.path.join(ROOT, "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score")
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok):
    say(f"  {'PASS' if ok else 'FAIL'}  {n}")
    if not ok: BAD.append(n)
load = lambda *p: json.load(open(os.path.join(*p)))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share"))
import numpy as np
from scipy.interpolate import CubicSpline
import nwt33_lib as N                                                   # HEQ1's grader; it brings g12_rule.py with it
W = N.mw(); G, S = W["R"], W["S"]; MW = G.MW

# ---------------------------------------------------------------- the rule: one word from all votes
def word(rows):
    """rows: {row: [votes]}, a vote is 'against', 'not against' or None. The density can add a vote against, and never helps towards a pass."""
    cast = {r: [v for v in x if v] for r, x in rows.items()}
    if any(v and all(x == "against" for x in v) for v in cast.values()): return "FAILS"
    return "PASSES" if cast.get(G.WC) and not any("against" in v for v in cast.values()) else "NOT DECIDED"
def against(rows): return sorted(r for r, x in rows.items() if [v for v in x if v] and all(v == "against" for v in x if v))
def density(v, e, bands, ours=False):
    lab, d = MW.vertical_scalar(v, e, bands); return (None if ours else "against" if lab.startswith("EXCLUDED") else "not against"), d
k = load(LIT, "mwb1_khoperskov_2612.26826_primary.json")["scalars"][P3]; VAL, ERR = k["value"], math.hypot(k["sigma_stat"], k["sigma_sys"]) * (2 if MUT == "1" else 1)
USE = MUT != "2"

say("Gate G12 with the density of dark matter near the Sun counted (Carl's decision of 26 December 2026). kappa = 1/2, 5.41, L* FITTED; footings never pooled." + (f"  MUTATE {MUT}" if MUT != "0" else ""))
say(f"\n== 1. form B: the density is {VAL} +- {ERR:g} solar masses per cubic parsec (Khoperskov et al., arXiv:2612.26826); the line is 3 sigma ==")
BRO = [load(ROOT, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json") for i in (1, 2, 3)]; PUB = G.published() + BRO
BANDS = {f: [S.band(m, f, P3)[:2] for m in ("RMv", "RMphi", "PD")] for f in FT}; SPEED, FORM = {}, {}
for f in FT:
    w, rows = G.word(PUB, f); SPEED[f] = {r: [x[1] for x in v] for r, v in rows.items()}; vote, d = density(VAL, ERR, BANDS[f]); FORM[f] = dict(SPEED[f], **({ROW: [vote]} if USE else {}))
    x = OUT[f"form B, {f}"] = dict(speeds_only=w, word=word(FORM[f]), against=against(FORM[f]), sigma=d, extra_error_to_3_sigma=math.sqrt(max((d * ERR / 3) ** 2 - ERR ** 2, 0)))
    say(f"  [{f:<9}] speeds only: {w}. The density lies {d:.2f} sigma from the nearest of form B's three sealed readings: {vote}. **{x['word']}**" + (f", at: {', '.join(x['against'])}" if x["against"] else ""))
check("speeds only, the words of 21 and 22 December come back: NOT DECIDED / FAILS, by g12_rule.py and by the rule as written here", [OUT[f"form B, {f}"]["speeds_only"] for f in FT] == ["NOT DECIDED", "FAILS"] == [word(SPEED[f]) for f in FT])
check("with the density: FAILS on canonical, by the density alone", OUT["form B, canonical"]["word"] == "FAILS" and OUT["form B, canonical"]["against"] == [ROW])
check("on alt the density does not go against form B; the word stays FAILS, by the mass inside 50 kpc alone", OUT["form B, alt"]["word"] == "FAILS" and OUT["form B, alt"]["against"] == ["P5_V50"])
check("the distances are those of lane DR4LIT7: 3.61 / 2.34 sigma", [round(OUT[f"form B, {f}"]["sigma"], 2) for f in FT] == [3.61, 2.34])

say("\n== planted votes ==")
c = FORM["canonical"]; mid = float(np.mean(BANDS["canonical"][0])); own, _ = density(mid, ERR, BANDS["canonical"]); strong, _ = density(VAL, ERR, BANDS["canonical"])
check("a second published density that form B meets: the votes differ, canonical reads NOT DECIDED", own == "not against" and word(dict(SPEED["canonical"], **{ROW: [strong, own]})) == "NOT DECIDED")
check("a density measured by this project has no vote", density(VAL, ERR, BANDS["canonical"], ours=True)[0] is None)
check("a density that form B meets does not make a pass", word({ROW: [own]}) == "NOT DECIDED")
good = {G.WC: ["not against"], "P2_V20": ["not against"]}
check("a whole curve that form B meets: PASSES alone, PASSES beside a density it meets, FAILS beside this one", [word(good), word(dict(good, **{ROW: [own]})), word(dict(good, **{ROW: [strong]}))] == ["PASSES", "PASSES", "FAILS"])
best = {r: list(v) for r, v in c.items()}; best[ROW] = [strong, own]; best["P2_V20"] = best["P2_V20"] + ["not against"]; best[G.WC] = ["not against"]
check("the best that is left on canonical (new data follow form B exactly, today's votes stand) is NOT DECIDED, so the reachable maximum stays 11/17 and 10/17", word(best) == "NOT DECIDED" and word({r: [v for v in x if v != "against"] for r, x in best.items()}) == "PASSES")

# ---------------------------------------------------------------- ordinary halos, the same line
say("\n== 2. ordinary halos, by the same line (the halos HEQ1 graded for the speeds; five weights of the Galaxy's ordinary matter) ==")
KP3 = 1e9; A0 = N.A0; GK = N.G * N.MSUN / N.KPC ** 2
V_B = {f: [CubicSpline(S.Rc, v) for v in np.asarray(W["orig"]("RMv", f), float)] for f in FT}      # a smooth curve: with straight lines between the radii the slope, and so the density, hung on the step by 0.8 per cent
def pulls(i, f, r):
    """pull of ordinary matter and of the untouched cold halo at r kpc (m/s^2), as in nwt33_lib.mw_V and OVL1's milky()"""
    g = (float(V_B[f][i](r)) * 1e3) ** 2 / (r * N.KPC); return g * g / (A0[f] + g), GK * N.lump(N.lump_gal(W["Mb"][i]), r) / r ** 2
draw = lambda b, c: 0.45 + 0.38 * (N.COLDF / (1 - N.COLDF) * b / c + 1.16) ** 0.53               # Cautun et al. 2020, as in OVL1
def cold(i, f, r, tight, cs=1.0): b, c = pulls(i, f, r); return cs * N.lump(N.lump_gal(W["Mb"][i]), r) * (draw(b, cs * c) if tight else 1.0)        # cs: a heavier or lighter halo
def speed(i, f, r, tight): b, c = pulls(i, f, r); return math.sqrt((b + c * (draw(b, c) if tight else 1.0)) * r * N.KPC) / 1e3
def rho(i, f, tight, h=0.3, cs=1.0): return (cold(i, f, R0 + h, tight, cs) - cold(i, f, R0 - h, tight, cs)) / (2 * h) / (4 * math.pi * R0 ** 2) / KP3
def nfw(i): M = N.lump_gal(W["Mb"][i]); c, R = N.pars(M); s = R / c; return float(N.COLDF * M / (4 * math.pi * N.mn(c)) / (R0 * (R0 + s) ** 2) / KP3)
TI = load(Q, "heq1_tight.json"); HAL = {}
for name, tight in (("bare", False), ("tightened", True)):
    for f in FT:
        st = TI[f] if tight else load(Q, f"heq1_rows_{f}.json"); st = st if tight else (st.get("MW") or st["rows"]["MW"]); votes = {r: list(v) for r, v in st["votes"].items()}
        v8 = [speed(i, f, R0, tight) for i in range(5)]; v20 = [speed(i, f, 20.0, tight) for i in range(5)]; far = max(abs(np.median(v8) - st["V"][0]), abs(np.median(v20) - st["V"][1])) if tight else float(np.max(np.abs(np.array([v8, v20]).T - np.array(st["V"]))))
        d = [rho(i, f, tight) for i in range(5)]; band = (min(d), max(d)); vote, z = density(VAL, ERR, [band]); all_ = dict(votes, **({ROW: [vote]} if USE else {}))
        x = HAL[name, f] = dict(band=band, sigma=z, vote=vote, speeds_only=word(votes), word=word(all_), against=against(all_), votes=all_); OUT[f"{name} halos, {f}"] = {a: b for a, b in x.items() if a != "votes"}
        say(f"  [{f:<9}] {name:<9} halos: density {band[0]:.5f} to {band[1]:.5f}, {z:.2f} sigma off: {vote}. Speeds only: {x['speeds_only']}. **{x['word']}**, at: {', '.join(x['against'])}")
        check(f"[{f}] {name} halos: HEQ1's stored speeds at the Sun and at 20 kpc come back (off by {far:.2f} km/s at most) and so does its word", far < 0.5 and x["speeds_only"] == (st["MW"] if tight else st["word"]) == "FAILS")
        check(f"[{f}] {name} halos: the density does not hang on the step (half the step moves it by {max(abs(rho(i, f, tight, .15) / d[i] - 1) for i in range(5)):.1e})" + ("" if tight else f"; the textbook formula gives the same ({max(abs(nfw(i) / d[i] - 1) for i in range(5)):.1e})"),
              max(abs(rho(i, f, tight, .15) / d[i] - 1) for i in range(5)) < 2e-3 and (tight or max(abs(nfw(i) / d[i] - 1) for i in range(5)) < 2e-3))

def speeds(f, cs):
    """HEQ1's own Milky Way row for a tightened halo cs times as heavy as the average for its galaxy (OVL1's milky()): the votes of all published speeds"""
    def V(V_, r, k, keep, foot, lw):
        r = np.asarray(r, float); g = (np.asarray(V_, float) * 1e3) ** 2 / (r * N.KPC); b = g * g / (A0[foot] + g); c = cs * GK * N.lump(N.lump_gal(W["Mb"][k]), r) / r ** 2; return np.sqrt((b + c * draw(b, c)) * r * N.KPC) / 1e3
    old, W["pub"], N.mw_V = N.mw_V, PUB, V
    try: return N.milkyway(lambda *a: 1.0, f, True)["votes"]
    finally: N.mw_V = old
after = open(os.path.join(Q, "heq1_after.out")).read(); known = {x: re.search(rf"^\s+{re.escape(f'{x:+.1f}')} dex: (FAILS|NOT DECIDED|PASSES)", after, re.M).group(1) for x in (-0.2, -0.1, 0.0, 0.1)}
say("  Lighter and heavier tightened halos (dex from the average for the Galaxy's ordinary matter; the usual scatter is 0.15 to 0.2):"); SCAN = {}
for f in FT:
    S_ = SCAN[f] = {}
    for x in np.round(np.arange(-0.20, 0.101, 0.02), 2):
        d = [rho(i, f, True, cs=10 ** x) for i in range(5)]; vote, z = density(VAL, ERR, [(min(d), max(d))]); v = speeds(f, 10 ** x); S_[float(x)] = (word(v), z, vote, word(dict(v, **({ROW: [vote]} if USE else {}))))
    a, b = [x for x, q in S_.items() if q[0] != "FAILS"], [x for x, q in S_.items() if q[3] != "FAILS"]; r = lambda q: f"{min(q):+.2f} to {max(q):+.2f} dex" if q else "none"; OUT[f"tightened halos by mass, {f}"] = dict(not_failed_by_speeds=a, not_failed_with_density=b, scan={f"{x:+.2f}": q for x, q in S_.items()})
    say(f"  [{f:<9}] not failed by the speeds: {r(a)}; with the density: {r(b)}.  " + "; ".join(f"{x:+.2f}: {q[1]:.1f} sigma, {q[3]}" for x, q in S_.items() if x in (-0.2, -0.1, -0.08, -0.06, -0.04, -0.02, 0.0, 0.1)))
check("HEQ1's words for lighter and heavier halos come back (-0.2, -0.1, 0, +0.1 dex: " + ", ".join(known.values()) + ")", all(SCAN["canonical"][x][0] == w for x, w in known.items()))
if USE and MUT == "0": check("the halo that HEQ1 reads NOT DECIDED, 0.1 dex lighter, fails by the density (3.7 sigma)", SCAN["canonical"][-0.1][2] == "against" and SCAN["canonical"][-0.1][3] == "FAILS" and round(SCAN["canonical"][-0.1][1], 1) == 3.7)

# ---------------------------------------------------------------- the counts
say("\n== 3. the gates of the summary page, counted again (met / failed / not decided; the word is ordinary halos against form B) ==")
card = re.findall(r"^\[.*?: (\d+) PASS / (\d+) FAILS / (\d+) NOT DECIDED", open(os.path.join(Q, "heq1_card.out")).read(), re.M); card = [tuple(map(int, x)) for x in card]
check("HEQ1's own cards: bare 10 / 5 / 2, tightened 10 / 4 / 3, on each footing; G12 is one of the failed gates in all four", card == [(10, 5, 2), (10, 4, 3)] * 2)
BASE = {("form B", f): (9, 4, 3) for f in FT}; BASE.update({("bare", f): (10, 4, 2) for f in FT}); BASE.update({("tightened", f): (10, 3, 3) for f in FT})     # the sixteen gates other than G12
def full(b, w): return (b[0] + (w == "PASSES"), b[1] + (w == "FAILS"), b[2] + (w == "NOT DECIDED"))
def cmp_(a, b): return "a trade" if a[:2] == b[:2] else "ahead" if a[0] >= b[0] and a[1] <= b[1] else "behind" if a[0] <= b[0] and a[1] >= b[1] else "a trade"
SIGN = {"given": lambda c: c, "refused": lambda c: (c[0] - 1, c[1] + 1, c[2]), "left open": lambda c: (c[0] - 1, c[1], c[2] + 1)}
def table(title, drop=(), change=None, show=True):
    D = {("form B", f): full(BASE["form B", f], word({r: v for r, v in FORM[f].items() if r not in drop})) for f in FT}
    for n in ("bare", "tightened"):
        for f in FT: D[n, f] = full(BASE[n, f], word({r: v for r, v in HAL[n, f]["votes"].items() if r not in drop}))
    if change: D = {k_: change(k_, c_) for k_, c_ in D.items()}
    T = {s: {(f, n): (g(D[n, f]), cmp_(g(D[n, f]), D["form B", f])) for f in FT for n in ("bare", "tightened")} for s, g in SIGN.items()}; fm = lambda c_: " / ".join(map(str, c_))
    if show:
        say(f"\n  {title}\n    form B: " + " | ".join(f"{f} {fm(D['form B', f])}" for f in FT)); [say(f"    sign-off on G0b {s:<9} " + " | ".join(f"{f}, {n}: {fm(a)} {b}" for (f, n), (a, b) in t.items())) for s, t in T.items()]
    OUT[title] = {"form B": {f: D["form B", f] for f in FT}, **{s: {f"{f}, {n}": [fm(a), b] for (f, n), (a, b) in t.items()} for s, t in T.items()}}; return D, T
D, NOW = table("as it stands from 26 December"); _, OLD = table("before the decision (the density left out)", (ROW,)); _, NOB = table("without Brooks et al. at 50 kpc", ("P5_V50",)); D2, NO2 = table("without either single paper (Brooks et al. and the density)", ("P5_V50", ROW))
_, ALIKE = table("G13 read alike: bare halos' miss by 0.03 of an error left undecided, as form B's is", change=lambda k_, c_: (c_[0], c_[1] - 1, c_[2] + 1) if k_[0] == "bare" else c_)
_, PART = table("G7, no particle, read against ordinary halos as well", change=lambda k_, c_: c_ if k_[0] == "form B" else (c_[0] - 1, c_[1] + 1, c_[2]))
rank = {"behind": 0, "a trade": 1, "ahead": 2}; mv = lambda A, B: [sum(rank[B[s][c_][1]] > rank[A[s][c_][1]] for s in A for c_ in A[s]), sum(rank[B[s][c_][1]] < rank[A[s][c_][1]] for s in A for c_ in A[s])]
OUT["cells that move toward halos, toward form B"] = {"by the decision": mv(OLD, NOW), "if Brooks et al. fall away": mv(NOW, NOB)}
say(f"\n  of the twelve cells the decision moves {sum(mv(OLD, NOW))}, {mv(OLD, NOW)[0]} toward ordinary halos and {mv(OLD, NOW)[1]} toward form B; if Brooks et al. fell away, {sum(mv(NOW, NOB))} would move from here, {mv(NOW, NOB)[0]} toward halos and {mv(NOW, NOB)[1]} toward form B")
check("form B's card: 9 / 5 / 3 on each footing; before, 9 / 4 / 4 and 9 / 5 / 3", [D["form B", f] for f in FT] == [(9, 5, 3)] * 2 and OUT["before the decision (the density left out)"]["form B"] == {"canonical": (9, 4, 4), "alt": (9, 5, 3)})
stored = open(os.path.join(ROOT, "closure_2026_12_26/WRD1_words_against_their_own_rules/wrd1_g12.out")).read().split("without Brooks et al.\n")
def rows_of(t): return re.findall(r"(\d+ / \d+ / \d+) (a trade|ahead|behind)", t)
flat = lambda T: [(" / ".join(map(str, a)), b) for s in SIGN for a, b in T[s].values()]
check("with the density left out the table of this morning comes back, with and without Brooks et al. (wrd1_g12.out)", rows_of(stored[0]) == flat(OLD) and rows_of(stored[-1]) == flat(NO2))
check("no halo's card moves by the decision", all(HAL[x]["word"] == HAL[x]["speeds_only"] for x in HAL))

say(f"\nfailed checks: {BAD or 'none'}" + ("  (a MUTATE run: some must fail)" if MUT != "0" else "")); OUT["failed checks"] = BAD; tag = "" if MUT == "0" else f"_MUTATE{MUT}"
open(os.path.join(HERE, f"g12_density{tag}.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(HERE, f"g12_density{tag}.json"), "w"), indent=1, default=float)
print(f"{time.time() - T0:.0f} s"); sys.exit(0 if (not BAD) == (MUT == "0") else 1)
