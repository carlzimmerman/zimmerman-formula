#!/usr/bin/env python3
"""ETM1 step 3: the frozen measurement (FROZEN_CRITERIA.md): shift of the stars weighed by motion against the gate's published scale, seven ties, errors, words, rows. ETM1_TMP=... nice -n 10 python3 -W ignore -B etm1_real.py [SABOTAGE] -> etm1_real.out / .json (etm1_SABOTAGE.out). kappa = 1/2, 5.41 and L* FITTED; adopts nothing; footings never pooled."""
import sys; import etm1_core as E; from etm1_core import *
SAB = "SABOTAGE" in sys.argv; E.BIAS = -.2 if SAB else 0.; OUT = []; R = {}; NB = 100
def P(s=""): print(s, flush=True); OUT.append(s)
CASES = [("law", "canonical"), ("law", "alt"), ("halo", "-"), ("none", "-")]; NAME = {"law": "the law's extra taken off", "halo": "ordinary halo model (rival)", "none": "no extra pull at all"}
def word(S, e, t):
    if e > .05: return "NOT DECIDED"
    if t: return "TOO SMALL" if S - .15 > 2 * e else "TOO LARGE" if .15 - S > 2 * e else "SUPPORTED" if S > 2 * e else "NOT DECIDED"
    return "NO SHIFT NEEDED" if abs(S) <= 2 * e else "SHIFT NEEDED"
def word_wide(S, e): return ("above" if S > .15 else "below") + f" +0.15 by {abs(S - .15) / e:.1f} errors, above 0 by {S / e:.1f}"
drift = {}
for t in (0, 1):                               # change of KiDS and GAMA against Wisconsin between z 0.06 and 0.28
    v = []
    for r in ("WG", "WK"):
        c, g, z = d[r + "_c"], d[r + "_g"], d[r + "_z"]; k = (d[r + "_t"] == t) & (z > .03) & (z < .33) & (g > 10.2) & (g < 11.5); cf, kk = line(np.c_[np.ones(k.sum()), c[k] - 10.8, z[k] - .06, (z[k] - .06) ** 2], g[k] - c[k]); v.append(cf[2] * .22 + cf[3] * .22 ** 2)
    drift[t] = v
P("gate's scale against Wisconsin's between z 0.06 and 0.28 (GAMA, KiDS): early " + " ".join(f"{x:+.3f}" for x in drift[1]) + "; late " + " ".join(f"{x:+.3f}" for x in drift[0]))
def measure(case, foot, t, full=True):
    base = Q >= 1; typ = RED if t else ~RED; sel = base & typ; y = stars(case, foot); o, D, w = shift(y, t, sel, full=True); rng = np.random.default_rng(11); bs = []
    for b in range(NB if full else 0): bs.append(shift(y, t, sel, idx=rng.integers(0, NG, NG), b=b))
    sd = {r: float(np.nanstd([x[r] for x in bs])) for r in ROUTES} if full else {}; use = [r for r in ROUTES if np.isfinite(o[r]) and sd.get(r, 0) < .05] if full else list(ROUTES); S = head(o, use); er = {}
    if not full: return o
    er["chance"] = float(np.nanstd([head(x, use) for x in bs])); er["tie"] = float(np.std([o[r] for r in use], ddof=1)); ms = [head(shift(stars(case, foot, (k,)), t, sel), use) for k in ((HALO if case == "halo" else SIX))]; er["model"] = float(np.std(ms, ddof=1)); er["radius"] = .5 * abs(head(shift(stars(case, foot, radius="Re"), t, sel), use) - S); nm_ = head(shift(y, t, sel, match=False), use); er["speed"] = .5 * abs(nm_ - S); er["drift"] = .5 * max(abs(x) for x in drift[t]); er["gas"] = .01 if t else .04; er["scale"] = .02; e = float(np.sqrt(sum(x * x for x in er.values())))
    sm = d["m_nsa_sersic_n"]; rows = {}
    F = lambda yy, s_, **k: head(shift(yy, t, s_, **k), use)
    rows["quality 3 only"] = F(y, (Q == 3) & typ); rows["quality 0 too"] = F(y, (Q >= 0) & typ); rows["z below 0.05"] = F(y, sel & (Z < .05)); rows["z above 0.05"] = F(y, sel & (Z >= .05)); rows["tables 6 and 7"] = F(stars(case, foot, (6, 7)), sel); rows["no speed matching"] = nm_; rows["equal weights per bin"] = F(y, sel, weights=[1, 1, 1, 1]); rows["mean of the masses"] = F(y, sel, linear=True); rows["DESI's label"] = F(y, base & (d["m_Dq"] == (1 if t else 0)))
    if t: rows["Sersic index above 2.5"] = F(y, base & (sm > 2.5)); rows["cut at u - r 2.0"] = F(y, base & (d["m_ur"] > 2.0)); rows["cut at u - r 2.2"] = F(y, base & (d["m_ur"] > 2.2)); rows["outer half without the extra weight"] = float(np.log10((1 + 10 ** S) / 2))
    W0 = word(S, e, t); fr = [k for k, v in rows.items() if np.isfinite(v) and word(v, e, t) != W0]
    # climb with mass and with central speed at fixed mass, mean of the two Wisconsin routes
    lb = d["L_t"] == t; rm = np.percentile(d["A_m"][(d["A_t"] == t) & (d["A_m"] > 9.5)], [16, 84]); k = lb & (d["L_m"] > 10.3) & np.isfinite(d["L_s"]); c1 = np.polyfit(d["L_m"][k], d["L_s"][k], 1); rs = np.percentile(d["L_s"][k] - np.polyval(c1, d["L_m"][k]), [16, 84]); sl = lambda DD: (np.mean([DD["WG_cf"], DD["WK_cf"]], axis=0)); c = sl(D); rng = np.random.default_rng(12); cb = np.array([sl(shift(y, t, sel, idx=rng.integers(0, NG, NG), b=b, full=True)[1]) for b in range(NB)]).std(0); cl = {}
    for nm, i, dx in (("star mass", 1, rm[1] - rm[0]), ("star speed at fixed mass", 2, rs[1] - rs[0])): v = c[i] * dx; cl[nm] = dict(slope=float(c[i]), err=float(cb[i]), change=float(v), word=("CLIMBS" if v > 0 else "FALLS") if abs(c[i]) > 3 * cb[i] and abs(v) >= .05 else "NOT SHOWN")
    return dict(S=S, e=e, errors=er, routes={r: (o[r], sd[r]) for r in ROUTES}, used=use, bins={r: D[r].tolist() for r in ("WG", "WK", "DG", "DK", "L")}, direct={r: D[r] for r in "GK"}, models=ms, rows=rows, word=W0, fragile=fr, climb=cl)
for case, foot in CASES:
    for t in (1, 0):
        r = R[f"{case}|{foot}|{'early' if t else 'late'}"] = measure(case, foot, t); P(f"\n[{foot}] {'EARLY' if t else 'LATE'} types, {NAME[case]}: S = {r['S']:+.3f} +- {r['e']:.3f} dex -> {r['word']}{' [FRAGILE]' if r['fragile'] else ''}   ({word_wide(r['S'], r['e'])})")
        P("   routes: " + "  ".join(f"{k} {v[0]:+.3f} +- {v[1]:.3f}{'' if k in r['used'] else ' (not used)'}" for k, v in r["routes"].items())); P("   errors: " + ", ".join(f"{k} {v:.3f}" for k, v in r["errors"].items()))
        P("   per bin, mean of WG WK DG DK L: " + " ".join(f"{np.nanmean([r['bins'][k][i][0] for k in r['bins']]):+.3f}" for i in range(4)) + "; galaxies (WK) " + " ".join(str(x[1]) for x in r["bins"]["WK"]) + "; moved by speed (WK) " + " ".join(f"{x[2]:+.3f}" for x in r["bins"]["WK"]))
        P("   rows: " + "; ".join(f"{k} {v:+.3f}{' *' if k in r['fragile'] else ''}" for k, v in r["rows"].items())); P("   climb: " + "; ".join(f"with {k}: slope {v['slope']:+.2f} +- {v['err']:.2f}, {v['change']:+.3f} dex over the lenses' range: {v['word']}" for k, v in r["climb"].items()))
P("\n* row changes the word. Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
nm = "etm1_SABOTAGE" if SAB else "etm1_real"; open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(OUT) + "\n"); json.dump(R, open(os.path.join(HERE, nm + ".json"), "w"), indent=1)
