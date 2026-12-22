#!/usr/bin/env python3
"""OVL1 part C: the six rows with NO tuned number.   nice -n 5 python3 -B ovl1_rows.py [threshold [x=FACTOR]] [MUTATE]  -> ovl1_rows[_threshold].out, .json ; exit 1 if a control fails or (MUTATE) the word changes
Every system gets the counted cold halo (NWT28 / NWT33 counts, cold share 5.41/6.41, normal concentration), changed only by the theory's own response:
  M_c -> M_c (0.45 + 0.38 (h + 1.16)^0.53), h = 5.41 (y/c - 1) (Cautun et al. 2020 with the extra inward pull on the cold part in the place of the baryons'), y = the pull the cold part feels.
Pulls (parallel formula, exact for round systems; s = threshold in a0, 0 for the first equation): ordinary matter and light max(law(b - s), b + c); cold part b + c when locked, a0 (c + s)/(a0 - c - s) in the law zone.
G13a: lens clusters' halos run on to 2 R200 as in its harness (printed beside it: ended at R200, as all other rows have them). Section 5: the same halos without the law, and law plus halo simply added, both with the published response.
Graders are the record's (nwt33_lib.py, read-only). MUTATE: the lock removed (U = Fc(|y|) + F(|y + u|)): ordinary matter feels law(b) everywhere, cold has no say. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); N33 = os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share"); sys.path.insert(0, N33); sys.path.insert(0, os.path.join(HERE, "g13a")); sys.dont_write_bytecode = True; sys.path.insert(0, HERE); from ovl1_s import S as THR, TAG
MUT = "MUTATE" in sys.argv[1:]; sys.argv = sys.argv[:1]
import nwt33_lib as N, ovl1_g13a as G13
OUT, BAD, RES = [], [], dict(rows={}, controls={}); LINE = dict(G10a=0.0660, G11a=73.68, XCOP=0.05, G13a=2.0); KNOWN = {"canonical": dict(G10a=0.0541, G11a=127.03, raw=84.6), "alt": dict(G10a=0.0537, G11a=95.08, raw=85.1)}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
A0, KPC, MSUN, G = N.A0, N.KPC, N.MSUN, N.G; GK = G * MSUN / KPC ** 2                      # m/s^2 per Msun/kpc^2
law = lambda b, a0: 0.5 * b + np.sqrt(0.25 * b * b + a0 * b)
lawt = lambda b, a0: law(np.maximum(b - THR * a0, 0), a0); MODE = "max"; std = lambda b, c: np.where(c > 0, 0.45 + 0.38 * (5.41 * b / np.maximum(c, 1e-300) + 1.16) ** 0.53, 1.0)
def response(b, c, a0):
    """factor on the cold mass inside r; b, c = Newton pulls of baryons and of the unchanged cold halo"""
    lock = b + c >= lawt(b, a0); k = c + THR * a0; y = np.where(lock, b + c, k * a0 / np.maximum(a0 - np.minimum(k, 0.999999 * a0), 1e-300)); h = 5.41 * np.maximum(y / np.maximum(c, 1e-300) - 1, 0); return np.where(c > 0, 0.45 + 0.38 * (h + 1.16) ** 0.53, 1.0)
def cold(b, c, a0, resp): return c * response(b, c, a0) if resp else c
def felt(b, c, a0, resp=True):
    """pull on ordinary matter and light"""
    if MODE != "max": return (law(b, a0) if MODE == "sum" else b) + c * std(b, c)
    g = lawt(b, a0); return g if MUT else np.maximum(g, b + cold(b, c, a0, resp))
def extra_mass(Mb, Mc, r, a0, resp=True):
    k = GK / np.maximum(r, 1e-9) ** 2; return (felt(k * Mb, k * Mc, a0, resp) - law(k * Mb, a0)) / k      # mass beyond the law's, Msun
# ---- rows
def g10a(f, resp=True, cs=1.0, kill=False): b = N.S_["GB"]; c = 0 * N.GC1 if kill else cs * N.GC1; return N.rms_disc(felt(b, c, A0[f], resp) - law(b, A0[f]), f, True)
def lens(f, resp=True, cs=1.0, kill=False, cut=1.0):
    r = np.maximum(N.RG, 1e-9)[None] * 1e3; Mb = N.LMB[:, None]; Mc = np.array([N.lump(M, N.RG * 1e3, 0.3, cut=cut, coldf=1.0) for M in N.LL]) * N.COLDF * cs; m = N.lens_vec(0 * Mc if kill else extra_mass(Mb, Mc, r, A0[f], resp), f, True); return N.krr(m), N.raw(m)[0]
def hot(Mb, r, M200, z, f, resp, cs): return float(Mb + (law(GK * Mb / r ** 2, A0[f]) - GK * Mb / r ** 2) / (GK / r ** 2) + extra_mass(Mb, cs * N.lump(M200, r, z), r, A0[f], resp))
def xcop(f, resp=True, cs=1.0): return np.array([math.log10(p["M_obs"] / hot(p["M_b"], p["r_kpc"], N.lump_hot(N.XS[p["name"]]["g5"]), N.XS[p["name"]]["z"], f, resp, cs)) for p in N.XC])
def groups(f, resp=True, r25=True, cs=1.0):
    def E(s=0.75, low=0.0):
        o = {}
        for q in N.GRP: st = N.T27.kvm(q["M5"]); Mb = (q["g25"] + s * st) if r25 else q["g5"] + st * max(1.0, s); r = q["R25"] if r25 else q["R5"]; o[q["name"]] = math.log10((q["M25"] if r25 else q["M5"]) * (1 - low) / hot(Mb, r, N.lump_hot(q["g5"]), q["z"], f, resp, cs))
        return o
    B, w = N.T27.gline(E); return B["s 0.75"][0], B["s 0.75"][1], w
def milky(f, resp=True, cs=1.0):
    old = N.mw_V
    def V(V_, r, k, keep, foot, lw): g = (np.asarray(V_, float) * 1e3) ** 2 / (r * KPC); a0 = A0[foot]; b = g * g / (a0 + g); M = N.lump_gal(N.mw()["Mb"][k]); return np.sqrt(felt(b, cs * GK * N.lump(M, r) / r ** 2, a0, resp) * r * KPC) / 1e3
    N.mw_V = V
    try: return N.milkyway(lambda *a: 1.0, f, True)
    finally: N.mw_V = old
def g13a(f, resp=True, cut=2.0):
    if MODE != "max": O = G13.run_table(G13.puff_table(1.0, 1.0, cut), MODE == "sum", cut=cut, name=MODE, resp="std", rule="sum")
    else: O = G13.run_table(G13.puff_table(0.0 if MUT else 1.0, 1.0, cut), True, cut=cut, name="law_alone" if MUT else "count_once", resp=True if MUT else resp, thr=THR)
    return G13.Zof(O, f)
P(f"OVL1 rows{' MUTATE (lock removed)' if MUT else ''}: max(law({f'b - s a0' if THR else 'b'}), b + c){f', s = {THR:.5f}' if THR else ''}, counted halos, nothing tuned. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. Controls: no cold part (threshold off)" if THR else "\n== 1. Controls: no cold part"); _T, THR = THR, 0.0
for f in N.FEET:
    a, (k, r) = g10a(f, kill=True), lens(f, kill=True); K = KNOWN[f]; control(f"law_alone {f}", abs(a - K["G10a"]) < 6e-5 and abs(k - K["G11a"]) < 0.01 and abs(r - K["raw"]) < 0.06, f"G10a {a:.4f} ({K['G10a']}), KRR {k:.2f} ({K['G11a']}), raw D7 {r:.1f} ({K['raw']})")
b, c, a0 = np.array([1e-12]), np.array([1e-10]), A0["canonical"]; control("deep_lock_is_Newton", MUT or abs(float(felt(b, c, a0, False)[0]) / 1.01e-10 - 1) < 1e-12, "cold far stronger: b + c")
x = float(response(np.array([2e-11]), np.array([1e-9]), a0)[0]); y = 0.45 + 0.38 * (5.41 * 0.02 + 1.16) ** 0.53; control("response_standard_when_locked", abs(x - y) < 1e-12, f"locked: the published formula with h = 5.41 b/c ({x:.4f})")
THR = _T; P("\n== 2. The six rows"); WORD = {}
for f in N.FEET:
    for resp in (True, False):
        t = "own response" if resp else "no response"; a = g10a(f, resp); k, r = lens(f, resp); xc = xcop(f, resp); g2, g5 = groups(f, resp), groups(f, resp, False); m = milky(f, resp); z = g13a(f, resp)
        fail = [n for n, ok in (("G10a", a <= LINE["G10a"]), ("G11a", k <= LINE["G11a"]), ("X-COP", abs(xc.mean()) <= LINE["XCOP"]), ("groups R2500", g2[2] == "FOLLOW"), ("G13a", max(map(abs, z)) <= 2), ("Milky Way", m["word"] != "FAILS")) if not ok]
        v = [np.median([q[i] for q in m["V"]]) for i in (0, 1)]; w = "PASSES ALL SIX" if not fail else "FAILS ONLY G11a" if fail == ["G11a"] else "FAILS (" + ", ".join(fail) + ")"
        P(f"[{f}] {t}: G10a {a:.4f} (0.0660) | KRR {k:.1f} (73.68), raw D7 {r:.1f} (68.71) | X-COP {xc.mean():+.3f} (0.05) | groups R2500 {g2[0]:+.3f} +- {g2[1]:.3f} {g2[2]}, R500 {g5[0]:+.3f} {g5[2]} | G13a {z[0]:+.2f}, {z[1]:+.2f} (2) | Milky Way {m['word']}, V(8.1) {v[0]:.0f}, V(20) {v[1]:.0f} km/s -> {w}")
        z1 = g13a(f, resp, 1.0); P(f"      G13a with the halo ended at R200: {z1[0]:+.2f}, {z1[1]:+.2f}"); RES["rows"][f"{f}|{t}"] = dict(G13a_R200=z1, G10a=a, KRR=k, raw=r, XCOP=float(xc.mean()), groups2500=list(g2), groups500=list(g5), G13a=z, MW=m["word"], V=v, word=w)
        if resp: WORD[f] = w
P("\n== 3. Beside it: how it hangs on the halo count (own response)")
for f in N.FEET: P(f"[{f}] " + "; ".join(f"halos x {10 ** d:.2f}: G10a {g10a(f, cs=10 ** d):.4f}, KRR {lens(f, cs=10 ** d)[0]:.0f}, X-COP {xcop(f, cs=10 ** d).mean():+.3f}, groups {groups(f, cs=10 ** d)[0]:+.3f}, Milky Way {milky(f, cs=10 ** d)['word']}" for d in (-0.2, -0.1, 0.1, 0.2)))
for f in N.FEET: P(f"[{f}] lens halos carried on to 2 and 4 R200: KRR " + ", ".join(f"{lens(f, cut=q)[0]:.0f}, raw {lens(f, cut=q)[1]:.1f}" for q in (2.0, 4.0)))
P("\n== 4. Which zone (own response)")
for f in N.FEET:
    b, c0 = N.S_["GB"], N.GC1; j = int(np.argmin(abs(np.asarray(N.T10.N["UPS"]) - 0.5))); b, c0 = b[:, j], c0[:, j]; Mb = N.S_["Mb"][:, j]; ok = N.S_["W"][:, j] > 0; lk = b + c0 * response(b, c0, A0[f]) >= lawt(b, A0[f])
    P(f"[{f}] SPARC points where the cold part's pull is the stronger, at a stellar mass-to-light ratio of 0.5: " + ", ".join(f"lg M_b {lo}-{hi} {100 * lk[ok & (np.log10(Mb) >= lo) & (np.log10(Mb) < hi)].mean():.0f} per cent" for lo, hi in ((6, 9), (9, 10), (10, 10.75), (10.75, 12))))
if not (THR or MUT):
    P("\n== 5. The same halos in two other theories (published response)")
    for MODE, t in (("halo", "same halos, no law"), ("sum", "law plus halo, added")):
        for f in N.FEET[:1] if MODE == "halo" else N.FEET:
            a = g10a(f); k, r = lens(f); xc = xcop(f); g2, g5 = groups(f), groups(f, True, False); m = milky(f); z = g13a(f); z1 = g13a(f, True, 1.0); v = [np.median([q[i] for q in m["V"]]) for i in (0, 1)]
            P(f"[{'both' if MODE == 'halo' else f}] {t}: G10a {a:.4f} | KRR {k:.1f}, raw D7 {r:.1f} | X-COP {xc.mean():+.3f} | groups R2500 {g2[0]:+.3f} +- {g2[1]:.3f} {g2[2]}, R500 {g5[0]:+.3f} {g5[2]} | G13a {z[0]:+.2f}, {z[1]:+.2f}, ended at R200 {z1[0]:+.2f}, {z1[1]:+.2f} | Milky Way {m['word']}, V(8.1) {v[0]:.0f}, V(20) {v[1]:.0f} km/s"); RES["rows"][f"{f}|{t}"] = dict(G10a=a, KRR=k, raw=r, XCOP=float(xc.mean()), groups2500=list(g2), groups500=list(g5), G13a=z, G13a_R200=z1, MW=m["word"], V=v)
    MODE = "max"
P(f"\nWORD TWO: " + "; ".join(f"{f}: {w}" for f, w in WORD.items())); RES["word"] = WORD; base = "FAILS ONLY G11a"
if MUT: ch = any(w != base for w in WORD.values()); P(f"MUTATE: word {'changed' if ch else 'NOT changed'}"); BAD += ["word changed (as it must)"] if ch else []
P(f"checks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, f"ovl1_rows{TAG}{'_MUTATE' if MUT else ''}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_rows{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
