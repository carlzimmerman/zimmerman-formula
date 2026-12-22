"""PKW1 grade: G10a / G10b with SPD1's grader, the word per footing, and where the law misses.   python3 -B grade.py [--mutate | --smooth | --allsmooth]"""
import json, os, sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
import sparc as S
Q8, SP = S.Q8, S.SP; HERE = S.HERE; MUT, SMO, ALL = "--mutate" in sys.argv, "--smooth" in sys.argv, "--allsmooth" in sys.argv; NAME = "_MUTATE" if MUT else "_SMOOTH" if SMO else "_ALLSMOOTH" if ALL else ""
LOG = []; G = Q8.load_sparc(); n = len(G); i50 = int(np.where(Q8.UPS == .5)[0][0]); I29 = [q["name"] for q in G].index("UGC02953")
def say(s=""): print(s, flush=True); LOG.append(s)
def part(i, d="parts"): return np.load(os.path.join(HERE, d, f"{i:03d}.npz"))
def P(i):
    p = os.path.join(HERE, "parts" + NAME, f"{i:03d}.npz"); return np.load(p) if NAME and os.path.exists(p) else part(i)
Z = [P(i) for i in range(n)] if not MUT else [part(i, "parts_MUTATE") for i in range(n)]
grade = lambda T, a0, idx=range(n): SP.grade_set(G, T, a0, idx, False, np.random.default_rng(SP.SEED))
def line(l, r): return f"  {l:<30} rms {r['S_ex']['rms']:.4f}, median U {r['S_ex']['U_median']:.2f} -> G10a {'PASS' if SP.sline(r['S_ex']) else 'FAIL'}; tilt {r['t_ex']:+.3f} +- {r['sd_ex']:.3f} (U slow {r['medU_lo_ex']:.3f} n {r['n_lo']}, fast {r['medU_hi_ex']:.3f} n {r['n_hi']}) -> G10b {'PASS' if abs(r['t_ex']) <= SP.LINE_T else 'FAIL'}"
say(f"PKW1 SPARC grade{' -- MUTATE: deep constant of e times 2/3' if MUT else ' -- smooth gas for the seven galaxies with too much gas' if SMO else ' -- smooth gas for all galaxies' if ALL else ''}. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
MW = json.load(open(os.path.join(HERE, "mw.json"))) if NAME in ("", "_ALLSMOOTH") else {}; J = {}
def ladder(lab, A, B, k1, k2):
    out = {}
    for m in S.MS:
        js = [j for j, x in enumerate(S.JOBS) if x[3] == m]; e = {i: np.abs(B[i][k2][js] - A[i][k1][js]) for i in SUB}; x = np.concatenate([v.ravel() for i, v in e.items() if i != I29]); w = [G[i]["name"] for i, v in e.items() if np.percentile(v, 95) > .005]
        say(f"  {lab}, m = {m}: 95 per cent {np.percentile(x, 95):.4f}, largest {x.max():.4f} -> {'PASS' if np.percentile(x, 95) < .005 else 'FAIL'}; galaxies over the line: {', '.join(w) or 'none'}; UGC02953 apart {np.percentile(e[I29], 95):.4f}"); out[m] = [float(np.percentile(x, 95)), float(x.max())]
    return out
SUB = sorted(set(Q8.subset_idx(n)) | {I29})
if NAME in ("", "_ALLSMOOTH"):
    say(f"Grid error on {len(SUB) - 1} galaxies, 5 star masses, 2 footings (line 0.005 dex at 95 per cent of radii)"); J["grid"] = ladder("everything doubled, gas refitted on the finer grid", Z, Z, "T", "T2")
if not NAME:
    J["grid_fixed_matter"] = ladder("windows and nodes doubled, matter unchanged", Z, {i: part(i, "parts_FIX") for i in SUB}, "T", "T2")
    for c, nm in (("d", "stellar disc"), ("g", "gas"), ("b", "bulge")):
        e = np.concatenate([(z["newton"][k] - z["gNq"][k]) / np.maximum(z["gNq"].sum(0) - np.minimum(z["gNq"], 0).sum(0), 1e-30) for z in Z for k in range(len(z["names"])) if z["names"][k] == c]); say(f"  e = w = 1 against QX8's Newton, {nm}, as a share of the total pull: median {np.median(e):+.4f}, 95 per cent of |x| {np.percentile(np.abs(e), 95):.4f}")
    mixN = np.concatenate([3 * z["third"] / sum({"g": 1., "d": .42, "b": 1.4 * .42}[c] * z["newton"][k] for k, c in enumerate(z["names"])) - 1 for z in Z]); say(f"  e = 1, w = c uncut against Newton / 3 on the real galaxies: 95 per cent {np.percentile(np.abs(mixN), 95):.1e}")
for f, a0 in S.FOOT.items():
    say(f"\n=== {f}")
    TA = [np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"))["T"] for i in range(n)]
    if not NAME:
        r = grade(TA, a0); q = json.load(open(os.path.join(S.ROOT, "closure_2026_11_06/QX11_fg1_tilt_exact/qx11.json")))["footings"][f]
        say(f"  control, algebraic law: rms {r['S_law']['rms']:.4f}, median U {r['S_law']['U_median']:.2f}, tilt {r['t_law']:+.3f}"); say(line("control, AQUAL (stored parts)", r) + f"; stored score reproduced to {abs(r['S_ex']['rms'] - q['S_exact']['rms']):.0e}, tilt to {abs(r['t_ex'] - q['tilt_exact']):.0e}")
        say(f"    (stored AQUAL parts of UGC02953: {int((TA[I29] == 0).sum())} of {TA[I29].size} values exactly 0, largest |T| {np.abs(TA[I29]).max():.4f} dex, because of 5e7 times too much gas; the control is graded with them as they are. Without this galaxy:"); say(line("AQUAL, 174 galaxies", grade(TA, a0, [i for i in range(n) if i != I29])) + ")")
    for m in S.MS:
        js = [j for j, x in enumerate(S.JOBS) if x[2] == f and x[3] == m]; T = [z["T"][js] for z in Z]; r = grade(T, a0); say(line(f"peaked law, m = {m}", r))
        guard = int(sum((t == 0).sum() for t in T)); gi = [G[i]["name"] for i in range(n) if (T[i] == 0).any()]; a, b = SP.sline(r["S_ex"]), abs(r["t_ex"]) <= SP.LINE_T; J[f"{f}|{m}"] = dict(rms=r["S_ex"]["rms"], U=r["S_ex"]["U_median"], tilt=r["t_ex"], sd=r["sd_ex"], G10a=a, G10b=b, guard=guard)
        w9 = grade(T, a0, [i for i in range(n) if i != I29]); U5 = [np.array([np.interp(np.log(.5), np.log(Q8.NODES), t[:, k]) for k in range(t.shape[1])]) for t in T]; allT = np.concatenate([u[q["OK"][:, i50]] for u, q in zip(U5, G)])
        say(f"      points set to 0 by the guard: {guard} of {sum(t.size for t in T)} ({', '.join(gi) or 'none'}); without UGC02953: rms {w9['S_ex']['rms']:.4f}, U {w9['S_ex']['U_median']:.2f}, tilt {w9['t_ex']:+.3f}; pull over the algebraic law at U 0.5, dex: 5 / 50 / 95 per cent {' / '.join(f'{x:+.3f}' for x in np.percentile(allT, [5, 50, 95]))}")
        if not MW: continue
        sun, cur = MW[f"sun|{f}|{m}"]["word"] == "NOT EXCLUDED", MW[f"curve|{f}|{m}"]["word"]; bad = [x for x, y in (("G10a", not a), ("THE SUN", not sun), ("G12", cur == "FAILS")) if y]; loc = "FAILS AT " + ", ".join(x for x in bad if x != "G12") if [x for x in bad if x != "G12"] else "DISCS AND SUN FIT" if b else "G10a AND SUN ONLY"
        w = "FAILS AT " + ", ".join(bad) if bad else loc; J[f"{f}|{m}"]["word"] = w; J[f"{f}|{m}"]["discs_and_sun"] = loc; say(f"      WORD, {f}, m = {m}: **{w}**   (discs and Sun alone: {loc}; G12 {cur})")
        # ---- where it misses, each galaxy at its own best star mass
        rows = []; pt = []
        for q, t in zip(G, T):
            Tf = np.array([np.interp(SP.lU, SP.lN, t[:, k]) for k in range(t.shape[1])]); lg = np.log10(np.maximum(SP.nu(q["GB"], a0) * q["GB"], 1e-300)); wr2, ws, iu = Q8.fit_one(q, lg + Tf); wl, _, il = Q8.fit_one(q, lg); ok = q["OK"][:, iu]; res = (np.log10(q["GO"]) - lg[:, iu] - Tf[:, iu])[ok]
            rows.append((wr2, wl, q["name"], float(Q8.UPS[iu]), float(Q8.UPS[il]), q["meta"]["Vflat"], float(np.sum(q["W"][ok] * res) / np.sum(q["W"][ok])))); Rd = max(q["meta"]["Rdisk"], .05)
            pt += [(R / Rd, R / q["R"][-1], np.log10(gb / a0), x, w_, wr2) for R, gb, x, w_ in zip(q["R"][ok], q["GB"][ok, iu], res, q["W"][ok])]
        tot = sum(x[0] for x in rows); rows.sort(key=lambda x: -x[0]); pt = np.array(pt)
        if m == 3:
            say("      largest shares of the weighted misfit (share here / the same galaxy's misfit under the algebraic law in the same units; best U here / there; Vflat):"); [say(f"        {x[2]:<10} {x[0] / tot:.3f} / {x[1] / tot:.3f}; U {x[3]:.2f} / {x[4]:.2f}; Vflat {x[5]:.0f}") for x in rows[:12]]
            for lab, c, ed in (("radius in disc lengths", 0, (0, .5, 1, 2, 3, 5, 99)), ("log g_N/a0", 2, (-9, -2, -1.5, -1, -.5, 0, .5, 9))):
                say(f"      observed minus predicted, dex, by {lab}: " + "; ".join(f"{lo:g} to {hi:g}: {np.average(s[:, 3], weights=s[:, 4]):+.3f} (median {np.median(s[:, 3]):+.3f}, n {len(s)})" for lo, hi in zip(ed[:-1], ed[1:]) for s in [pt[(pt[:, c] >= lo) & (pt[:, c] < hi)]] if len(s)))
            for lab, c, ed in (("radius in disc lengths", lambda q: q["R"] / max(q["meta"]["Rdisk"], .05), (0, .5, 1, 2, 3, 5, 99)), ("central surface brightness, L/pc^2", lambda q: q["R"] * 0 + q["SBd"][0], (0, 50, 200, 1000, 1e9))):
                x = np.concatenate([c(q)[q["OK"][:, i50]] for q in G]); say(f"      pull over the algebraic law at U 0.5, dex, by {lab}: " + "; ".join(f"{lo:g} to {hi:g}: median {np.median(s):+.3f}, 5 per cent {np.percentile(s, 5):+.3f}" for lo, hi in zip(ed[:-1], ed[1:]) for s in [allT[(x >= lo) & (x < hi)]] if len(s)))
            up = sorted(((x[0] - x[1]) / tot, x[2], x[6]) for x in rows); say("      fits worse than the algebraic law most in: " + ", ".join(f"{b} ({a:+.3f}, mean residual {c:+.3f})" for a, b, c in up[::-1][:8]) + "; better most in: " + ", ".join(f"{b} ({a:+.3f})" for a, b, c in up[:4]))
            k = sum(x[3] >= 1.195 for x in rows); say(f"      galaxies at the top edge of the star-mass range (U = 1.20): {k}; at the bottom (0.30): {sum(x[3] <= .305 for x in rows)}")
bite = MUT and not any(v["G10a"] for v in J.values())
if MUT: say(f"\nMUTATE: {'BITES, no footing or m keeps G10a' if bite else 'does not break G10a everywhere; the point-mass check in checks_MUTATE.out is what it breaks'}")
json.dump(J, open(os.path.join(HERE, f"grade{NAME}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"grade{NAME}.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if MUT else 0)
