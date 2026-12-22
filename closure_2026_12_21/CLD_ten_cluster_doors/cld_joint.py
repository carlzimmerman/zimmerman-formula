#!/usr/bin/env python3
"""CLD shared tool: JCF1's 17 rows and error terms, with a lane's changes put in. Reads JCF1's stored inputs only; fits nothing.
    python3 -I cld_joint.py                    the unchanged rows (must return JCF1's 22.30 / 20.42 and the rival's 28.15 / 26.10)
    python3 -I cld_joint.py shifts.json [...]  one or more lanes' changes, added together
shifts.json: {"formb": {ROW: {"0.672": [d, e], "0.686": [d, e]}}, "lcdm": {same}, "terms": {...}, "drop": [ROW, ...]}
  d  change of log10(data / prediction) in dex: NEGATIVE when the prediction goes up or the data go down;   e  extra independent error in dex
  terms (both models), JCF1's names: cen = [KiDS, HSC] shear centres and tau = [KiDS, HSC] sizes in dex (a centre is ADDED to data / prediction), ge / de = [centre, size] of
  the eRASS1 / extra eFEDS gas scale, sx = star error, out = size of the outer-gas term. "terms" of several files: the last one wins, and it is printed.
From Python: from cld_joint import joint, NAME.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); JD = os.path.join(os.path.dirname(HERE), "JCF1_joint_cluster_fit"); SRC = open(os.path.join(JD, "jcf1.py")).read()
_n = {"__file__": os.path.join(JD, "jcf1.py"), "__name__": "jcf1_ro"}; exec(compile(SRC[:SRC.index('P("JCF1: one joint test')], "jcf1_head", "exec"), _n)
for a, b in (("# ---------------- does the share rise", "def pattern("), ("x0 = np.array(", 'P("\\nextra parameter'), ("def rival(h, frame", "RL = {}")):
    i = SRC.index(a) if a.startswith("x0") or a.startswith("def") else None
    if i is not None: exec(compile(SRC[i:SRC.index(b, i)], "jcf1_part", "exec"), _n)
NAME, LN, N = _n["NAME"], _n["LN"], _n["N"]; rows, terms, evaluate, share, rival, word, pattern, x0 = (_n[k] for k in ("rows", "terms", "evaluate", "share", "rival", "word", "pattern", "x0"))
def put(r, S, ch, h, kids_linear=7):
    r, S = r.copy(), S.copy()
    for n, v in (ch or {}).items():
        i = NAME.index(n); d, e = v[str(h)] if isinstance(v, dict) else v
        if i < kids_linear: f = 10 ** d; r[i] = ((1 + LN * r[i]) * f - 1) / LN; S[i, :] *= f; S[:, i] *= f          # KiDS rows are linear in data / prediction
        else: r[i] += d
        S[i, i] += e ** 2
    return r, S
def joint(files=(), model="formb", frame="own", foot="canonical", h=.672):
    """files: list of dicts as above. Returns chi2, n, p, word, per-row (data / prediction as put in, with all errors), share or None, slope, pulls"""
    T_ = {}; [T_.update(f.get("terms", {})) for f in files]; T_ = {k: (tuple(v) if isinstance(v, list) else v) for k, v in T_.items()}; drop = {NAME.index(n) for f in files for n in f.get("drop", [])}; keep = np.array([i for i in range(N) if i not in drop])
    if model == "formb": r, S, q, st = rows(foot, h); T = terms(q, st, **T_); u = None
    else: r, S, T, u = rival(h, frame); T = terms(np.zeros(N), T[10][1], resp=T[7][1], dep=u, **T_)
    for f in files: r, S = put(r, S, f.get(model), h)
    x, n, p, rt, C = evaluate(r, S, T, keep); V = np.array([v[keep] * z for _, v, _, z in T]).T; Si = np.linalg.inv(S[np.ix_(keep, keep)]); y = np.linalg.solve(V.T @ Si @ V + np.eye(len(T)), V.T @ Si @ rt)
    v = (-.84 * x0 if u is None else u * x0)[keep]; return dict(chi2=x, n=n, p=p, word=word(p), names=[NAME[i] for i in keep], raw=r[keep], own=np.sqrt(np.diag(S)[keep]), full=rt, err=np.sqrt(np.diag(C)), share=share(rt, C)[:3] if u is None else None, slope=pattern(rt, C, v)[:2], pulls={t[0]: float(a) for t, a in zip(T, y)})
if __name__ == "__main__":
    F = [json.load(open(a)) for a in sys.argv[1:]]; Q = {}
    for f in F: Q.update(f.get("terms", {}))
    print("changes put in:", sys.argv[1:] or "none", "| terms:", Q or "JCF1's")
    for m, cells in (("formb", [("canonical", .672), ("canonical", .686), ("alt", .672), ("alt", .686)]), ("lcdm", [("canonical", .672), ("canonical", .686)])):
        for ft, h in cells:
            o = joint(F, m, foot=ft, h=h); lab = f"form B {ft}" if m == "formb" else "standard cosmology (own distances)"
            print(f"{lab}, h {h}: chi-square {o['chi2']:.2f} for {o['n']}, p {o['p']:.3f}: {o['word']}" + (f"; share asked for {o['share'][0]:.2f} ({o['share'][1]:.2f} to {o['share'][2]:.2f})" if o["share"] else "") + f"; mass trend b {o['slope'][0]:+.2f} +- {o['slope'][1]:.2f}; pulls " + ", ".join(f"{k} {v:+.1f}" for k, v in o["pulls"].items() if abs(v) >= .7))
            if ft == "canonical" and h == .672: print("\n".join(f"    {n:26s} data/pred {a:+.3f} +- {s:.3f} (lensing error only: {a / s:+.1f})    with every error {t:+.3f} +- {e:.3f} ({t / e:+.1f})" for n, a, s, t, e in zip(o["names"], o["raw"], o["own"], o["full"], o["err"])))
