"""ULM1 after the word, no votes: why the fresh discs' edges look one-sided. python3 -W ignore -B ulm1_after.py tail | widths
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import ulm1 as U; from ulm1 import *; import csv
END = "ULM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def resid(y, x, m, e): p, _ = fit(y, x, m, e, "EVEN"); return y - p[0] - p[1] * (m - 10.3) - p[2] * x
def tail():
    R = pooled(); D = {t: np.add(R[f"S|diff|{t}"]["gain"], R[f"F|diff|{t}"]["gain"]) for t in ("EVEN", "LIMIT", "TIGHT", "TAILS")}; P("made-up skies with a gain edge less inside at or below the real -4.70: " + ", ".join(f"{t} {np.mean(v <= -4.70):.1%}" for t, v in D.items()))
    for K, t, r in (("S", "diff", .27), ("F", "diff", .25)): P(f"  {K}: skies with a skew at or above the real {r:+.2f}: " + ", ".join(f"{q} {np.mean(np.array(R[f'{K}|{t}|{q}']['skew']) >= r):.1%}" for q in ("EVEN", "LIMIT", "TIGHT")))
    G = load()["F"]; T = get("F"); src = np.array([g["src"] for g in G]); I = P_.fresh(say=lambda s: 0); inc = dict(zip(I["n"], I["inc"])); F = os.path.join(A.B.REPO, "_external_data", "wrb1"); w = {}
    for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"): w.update({r["name"]: float(r["inc_model"]) for r in csv.DictReader(open(os.path.join(F, f)))})
    i = np.array([float(inc[g["n"]]) if g["src"] == "Apertif" else w[g["n"]] for g in G]); ed, ins, df = (resid(seenof(T, v), T["x"], T["mb"], noise(T, v)) for v in ("edge", "inside", "diff")); P(f"fresh discs: edge and inside residuals go together with correlation {np.corrcoef(ed, ins)[0, 1]:+.2f}")
    lo = np.argsort(ed)[:14]; P("lowest 14 edges: survey, tilt, gas share, edge, inside, edge less inside")
    for j in lo: P(f"  {src[j]:8s} {i[j]:4.0f}  {T['x'][j]:+.2f}  {ed[j]:+.3f} {ins[j]:+.3f} {df[j]:+.3f}")
    P(f"  their means: edge {ed[lo].mean():+.3f}, inside {ins[lo].mean():+.3f}, edge less inside {df[lo].mean():+.3f}, gas share {T['x'][lo].mean():+.2f}, tilt {i[lo].mean():.0f} against {i.mean():.0f} for all")
    for lab, c in (("Apertif", src == "Apertif"), ("WALLABY", src == "WALLABY"), ("tilt below 50", i < 50), ("tilt 50 to 65", (i >= 50) & (i < 65)), ("tilt 65 and more", i >= 65), ("inside not low by over 0.10", ins > -.10), ("without the 14 lowest edges", ~np.isin(np.arange(len(ed)), lo))):
        C = {k: (v[c] if isinstance(v, np.ndarray) else v) for k, v in T.items()}; o = {v: read(seenof(C, v), C["x"], C["mb"], noise(C, v)) for v in VIEWS}; P(f"  {lab:28s} n {c.sum():3d}: " + "; ".join(f"{v} gain {o[v]['gain']:+.2f}, skew {o[v]['skew']:+.2f}" for v in VIEWS))
def widths():
    t = A.sample(); y = t["v"] - A.fore(t, "law", A0["canonical"]); x, m = t["x"], t["mb"]; j = np.floor((m - 9) / .25).astype(int); lev = np.zeros(j.max() + 1); b = A.beta(y, x, m)
    for k in range(j.max() + 1): lev[k] = np.median((y - b * x)[j == k]) if (j == k).any() else 0
    r = y - b * x - lev[j]; P(f"FASHI line widths, {len(y)} discs, no vote: slope {b:+.3f}"); th = np.percentile(x, (0, 33.3, 66.7, 100)); rng = np.random.default_rng(1)
    sk = lambda a: (lambda p: ((p[2] + p[0] - 2 * p[1]) / (p[2] - p[0])))(np.percentile(a, (5, 50, 95))); wd = lambda a: np.subtract(*np.percentile(a, (84, 16))) / 2
    for lab, c in [(f"gas share third {k + 1}", (x >= th[k]) & (x <= th[k + 1])) for k in range(3)]: a = r[c]; B = [(lambda q: (sk(q), wd(q)))(rng.choice(a, len(a))) for _ in range(200)]; e = np.std(B, 0); P(f"  {lab}: half width {wd(a):.3f} +- {e[1]:.3f}, lean of the 5 and 95 per cent points {sk(a):+.3f} +- {e[0]:.3f} (below 0 = tail to slow discs), signal over noise {np.median(t.get('snr', np.array([np.nan]))):.0f}")
if __name__ == "__main__": {"tail": tail, "widths": widths}[sys.argv[1]](); P(END); open(os.path.join(HERE, f"ulm1_after_{sys.argv[1]}.out"), "w").write("\n".join(OUT) + "\n")
