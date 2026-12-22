"""BRC2: G10a, G10b, and whether the galaxy law is needed on SPARC beside halos.   python3 -B grade.py -> grade.out, grade.json   (needs sparc_pulls.npz from sparc.py solve, in $BRC2_SCRATCH; 4.7 MB, not committed)
Grader: SPD1's grade_set, read only. Added pulls go on QX8's own Newton pull (as PKW1); 'own' = on SPARC's own.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
from sparc import *
LOG = []; GG = Q8.load_sparc(); n = len(GG); Z = np.load(os.path.join(SC, "sparc_pulls.npz")); I29 = [q["name"] for q in GG].index("UGC02953"); IN = [int(np.argmin(np.abs(Q8.UPS - u))) for u in NODES]; J = {}
def P(s=""): print(s, flush=True); LOG.append(s)
get = lambda f, i, k: Z[f"{i:03d}|{f}|{k}"].astype(float)
nu_ = lambda g, a0: law(np.maximum(g, 1e-9) / a0) * a0
MEM = {"MAIN: halo + T1 + T2": lambda g: g("N") + g("c") + g("T1h") + g("T2h"), "halo + the larger of T1, T2": lambda g: g("N") + g("c") + np.maximum(g("T1h"), g("T2h")), "halo + T1": lambda g: g("N") + g("c") + g("T1h"), "T1 alone, no halo": lambda g: g("N") + g("T1a"), "T1 + T2, no halo": lambda g: g("N") + g("T1a") + g("T2a"),
       "halos alone, no law": lambda g: g("N") + g("c"), "hand rule max(law, Newton of all)": None, "round law (control)": None,
       "answering halo + T1 + T2": lambda g: g("N") + g("c_ans") + g("T1_ans") + g("T2_ans"), "answering halos alone": lambda g: g("N") + g("c_ansN"),
       "MAIN, thin rings": lambda g: g("N") + g("c") + g("T1h_ring") + g("T2h"), "T1 alone, thin rings": lambda g: g("N") + g("T1a_ring")}
VAR = {"power 0.25": "q25", "power 1": "q100", "blur r^2/5": "s5", "X 1": "X1", "X 10": "X10", "sigma 0.03": "sig3", "sigma 0.08": "sig8"}
for lab, k in VAR.items(): MEM["information, " + lab] = (lambda k: lambda g: g("N") + g("c") + g("v_" + k))(k)
def total(f, i, lab, own=False):
    a0 = A0K[f]; g = lambda k: get(f, i, k); N = g("N")
    if own: q = GG[i]; h = g; N = (np.sign(q["Vgas"]) * q["Vgas"] ** 2 + NODES[:, None] * q["Vdisk"] ** 2 + 1.4 * NODES[:, None] * q["Vbul"] ** 2) / q["R"]; g = lambda k: N if k == "N" else h(k)
    t = nu_(N, a0) if lab.startswith("round") else np.maximum(nu_(N, a0), N + g("c")) if lab.startswith("hand") else MEM[lab](g); return N, t
def T_of(f, lab, own=False):
    T, bad, nm = [], 0, []
    for i in range(n): N, t = total(f, i, lab, own); ok = (N > 0) & (t > 0); T.append(np.where(ok, np.log10(np.where(ok, t, 1.) / nu_(N, A0K[f])), 0.)); bad += int((~ok).sum()); nm += [GG[i]["name"]] if (~ok).any() else []
    return T, bad, nm
gr = lambda T, f, idx=range(n): SP.grade_set(GG, T, FOOT[f], idx, False, np.random.default_rng(SP.SEED))
P("BRC2 on SPARC. Lines: rms at most 0.0660 with median U 0.50 to 0.80 (G10a); tilt within 0.15 (G10b). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))["footings"]; BEST = {}
for f in FOOT:
    r = gr([np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"))["T"] for i in range(n)], f); e = (abs(r["S_ex"]["rms"] - q11[f]["S_exact"]["rms"]), abs(r["t_ex"] - q11[f]["tilt_exact"])); P(f"\n=== {f}\n  {'PASS' if max(e) < 1e-9 else 'FAIL'} known score: stored AQUAL parts give rms {r['S_ex']['rms']:.4f}, tilt {r['t_ex']:+.3f}, off QX11's by {max(e):.0e}; round law {r['S_law']['rms']:.4f}, median U {r['S_law']['U_median']:.2f}, tilt {r['t_law']:+.3f}")
    for lab in MEM:
        T, bad, nm = T_of(f, lab); r = gr(T, f); w = gr(T, f, [i for i in range(n) if i != I29]); a, b = SP.sline(r["S_ex"]), abs(r["t_ex"]) <= SP.LINE_T
        J[f"{f}|{lab}"] = dict(rms=r["S_ex"]["rms"], U=r["S_ex"]["U_median"], tilt=r["t_ex"], sd=r["sd_ex"], G10a=a, G10b=b, no_pull=bad, rms_without=w["S_ex"]["rms"], tilt_without=w["t_ex"])
        o = "" if lab.startswith("info") else gr(T_of(f, lab, True)[0], f); o = o and f"; on SPARC's own Newton pull rms {o['S_ex']['rms']:.4f}, tilt {o['t_ex']:+.2f}"
        P(f"  {lab:<34} rms {r['S_ex']['rms']:.4f}, median U {r['S_ex']['U_median']:.2f} G10a {'PASS' if a else 'FAIL'}; tilt {r['t_ex']:+.3f} +- {r['sd_ex']:.3f} G10b {'PASS' if b else 'FAIL'}; without UGC02953 {w['S_ex']['rms']:.4f}, {w['t_ex']:+.3f}; no inward pull {bad}{' (' + ', '.join(sorted(set(nm))) + ')' if bad and lab.startswith(('MAIN: ', 'T1 alone, no')) else ''}{o}")
    # ---- question 2, galaxy by galaxy
    def rows(T): return [Q8.fit_one(q, np.log10(np.maximum(SP.nu(q["GB"], FOOT[f]) * q["GB"], 1e-300)) + np.array([np.interp(SP.lU, SP.lN, t[:, j]) for j in range(t.shape[1])])) for q, t in zip(GG, T)]
    S = {}
    for lab in ("MAIN: halo + T1 + T2", "halos alone, no law", "answering halo + T1 + T2", "answering halos alone", "T1 alone, no halo", "hand rule max(law, Newton of all)"): x = rows(T_of(f, lab)[0]); S[lab] = (np.array([float(v[0]) for v in x]), np.array([float(v[1]) for v in x]), np.array([Q8.UPS[int(v[2])] for v in x]))
    for A_, B_ in (("MAIN: halo + T1 + T2", "halos alone, no law"), ("answering halo + T1 + T2", "answering halos alone"), ("T1 alone, no halo", "halos alone, no law"), ("hand rule max(law, Newton of all)", "halos alone, no law")):
        (a, w, ua), (b, _, ub) = S[A_], S[B_]; d = b - a; rng = np.random.default_rng(20261222); K = rng.integers(0, n, (4000, n)); bs = (d[K].sum(1)) / b.sum(); s = d.sum() / b.sum(); se = bs.std(); o = np.argsort(-d); s3 = np.delete(d, o[:3]).sum() / np.delete(b, o[:3]).sum(); l3 = np.delete(d, o[-3:]).sum() / np.delete(b, o[-3:]).sum(); med = np.median(np.log10(np.sqrt(a / w)) - np.log10(np.sqrt(b / w)))
        word = "NEEDED" if s / se >= 3 and s3 > 0 else "HURTS" if s / se <= -3 else "NOT NEEDED"; J[f"{f}|need|{A_}"] = dict(gain=s, se=float(se), without_best3=s3, without_worst3=l3, share_better=float((d > 0).mean()), word=word)
        P(f"  {A_} against {B_}: fits better in {int((d > 0).sum())} of {n} galaxies, worse in {int((d < 0).sum())}; summed misfit lower by {100 * s:+.1f} +- {100 * se:.1f} per cent of it; without its best three {100 * s3:+.1f}, without its worst three {100 * l3:+.1f}; median change of a galaxy's own scatter {100 * (10 ** med - 1):+.1f} per cent; best star mass {np.median(ua):.2f} against {np.median(ub):.2f} -> {word}")
        if A_.startswith("MAIN"): P("      gains most in " + ", ".join(f"{GG[i]['name']} ({100 * d[i] / b.sum():+.1f})" for i in o[:6]) + "; loses most in " + ", ".join(f"{GG[i]['name']} ({100 * d[i] / b.sum():+.1f})" for i in o[::-1][:6]))
    # ---- where the law is at work beside the halo, and what the push does
    i5 = 2; c = np.concatenate
    N, h, T1, T2, p, D1, Ta, pa = (c([get(f, i, k)[i5] for i in range(n)]) for k in ("N", "c", "T1h", "T2h", "push1h", "D1", "T1a", "push1a")); x = c([q["R"] / max(q["meta"]["Rdisk"], .05) for q in GG]); ok = N > 0
    P(f"  at U 0.6, {int(ok.sum())} points: T1's share of the whole pull beside a halo, 16/50/84 per cent: " + "/".join(f"{v:.3f}" for v in np.percentile((T1 / (N + h + T1 + T2))[ok], [16, 50, 84])) + "; T2's " + "/".join(f"{v:.4f}" for v in np.percentile((T2 / (N + h + T1 + T2))[ok], [16, 50, 84])) + f"; T1 is a pull outward at {int((T1[ok] < 0).sum())} points; push from D over T1: median {np.median((p / T1)[ok]):.2f} beside a halo, {np.median((pa / Ta)[ok]):.2f} alone")
    for nm, y in (("halo + T1 + T2", N + h + T1 + T2), ("T1 alone", N + Ta), ("halo alone", N + h)): P(f"    {nm:<15} over the round law, dex, by radius in disc lengths: " + "; ".join(f"{lo:g} to {hi:g}: {np.median(v):+.3f} ({np.percentile(v, 5):+.3f} to {np.percentile(v, 95):+.3f})" for lo, hi in ((0, .5), (.5, 1), (1, 2), (2, 3), (3, 5), (5, 99)) for v in [np.log10(np.maximum(y, 1e-9) / nu_(N, A0K[f]))[ok & (x >= lo) & (x < hi)]]))
    hol = [(GG[i]["name"], float(get(f, i, "hollow")[i5][0])) for i in range(n)]; P(f"  galaxies whose centre is no peak up to some ball radius: {sum(v > 0 for _, v in hol)} of {n}; the largest: " + ", ".join(f"{a} {v:.1f} kpc (last point {[q['R'][-1] for q in GG if q['name'] == a][0]:.0f})" for a, v in sorted(hol, key=lambda t: -t[1])[:8]))
    # ---- thin rings against full cells, and grids
    for a, b, l in (("T1h_ring", "T1h", "beside a halo"), ("T1a_ring", "T1a", "alone")): u = c([np.abs(np.log10((get(f, i, "N") + (get(f, i, "c") if l != "alone" else 0) + get(f, i, a)) / (get(f, i, "N") + (get(f, i, "c") if l != "alone" else 0) + get(f, i, b))))[:, get(f, i, "N")[0] > 0].ravel() for i in range(n)]); u = u[np.isfinite(u)]; P(f"  thin rings against full cells, whole pull, {l}: median {np.median(u):.4f}, 95 per cent {np.percentile(u, 95):.4f}, largest {u.max():.3f} dex (lines 0.02, 0.05)")
    for k, l in (("fine", "everything doubled"), ("fine_r", "only the radii doubled")):
        for t, m in (("_h", MEM["MAIN: halo + T1 + T2"]), ("_a", MEM["T1 alone, no halo"])): u = c([np.abs(np.log10(get(f, i, k + t) / m(lambda s: get(f, i, s))))[:, get(f, i, "N")[0] > 0].ravel() for i in range(0, n, 15)]); u = u[np.isfinite(u)]; P(f"  grid, {l}, {'main' if t == '_h' else 'T1 alone'}: 95 per cent {np.percentile(u, 95):.4f}, largest {u.max():.4f} dex -> {'PASS' if np.percentile(u, 95) < .005 else 'FAIL'}")
json.dump(J, open(os.path.join(HERE, "grade.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "grade.out"), "w").write("\n".join(LOG) + "\n")
