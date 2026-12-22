#!/usr/bin/env python3
"""SYN13 Part A (criteria section 2, CANDIDATES.md): RAW11's own per-lens sums stacked for the lens sets all, clean, sham, sham2 and f20, graded by RAW11's grade_S (executed from its source) against each set's own model.
    python3 -B syn13_partA.py            -> syn13_partA.out / .json
    python3 -B syn13_partA.py --mutate   -> syn13_partA_MUTATE.out / .json, exits 1 (the clean stack's signal halved beyond 0.45 Mpc)
Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, zipfile, glob
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); X = os.path.join(REPO, "_external_data", "syn13"); MUT = "--mutate" in sys.argv; STEM = "syn13_partA" + ("_MUTATE" if MUT else "")
RD = os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids"); OUT = []; RES = dict(lane="SYN13", part="A", mutate=MUT, controls={}, rows={}, D={}, words={}); say = lambda s: (print(s, flush=True), OUT.append(s)); FOOTS = ("canonical", "alt")
s = open(os.path.join(RD, "raw11_grade.py")).read(); G = {"__file__": os.path.join(RD, "raw11_grade.py"), "__name__": "raw11_lib"}
exec(compile(s[:s.index("# ---------------- K-model2")] + "\n" + s[s.index("def load_stage(label):"):s.index("for f in FOOTS:\n    fi = FOOTS.index(f); d = float(")], "raw11_grade.py", "exec"), G)
grade_S, levels, GIDX, NP, RR = G["grade_S"], G["levels"], G["GIDX"], G["NPATCH"], G["RR"]; GR = list(GIDX)
M = {}; [M.update(dict(np.load(p))) for p in sorted(glob.glob(os.path.join(X, "model_A_*.npz")))]; K = dict(np.load(os.path.join(X, "masks.npz")))
K["all"] = np.ones(181477, bool); K["f20"] = np.load(os.path.join(REPO, "real_research/data/lensing_rar/cfg96_isoflags.npz"))["f20"].astype(bool)
def member(path, name):                                           # one array of the 2.8 GB file, mapped, not loaded (FREECOLD's fc_model.py)
    z = zipfile.ZipFile(path).getinfo(name + ".npy"); assert z.compress_type == zipfile.ZIP_STORED
    with open(path, "rb") as h:
        h.seek(z.header_offset); b = h.read(30); h.seek(z.header_offset + 30 + int.from_bytes(b[26:28], "little") + int.from_bytes(b[28:30], "little")); v = np.lib.format.read_magic(h)
        sh, fo, dt = (np.lib.format.read_array_header_1_0 if v == (1, 0) else np.lib.format.read_array_header_2_0)(h); o = h.tell()
    return np.memmap(path, dtype=dt, mode="r", offset=o, shape=sh, order="F" if fo else "C")
def ctl(n, ok, t): RES["controls"][n] = bool(ok); say(f"  {'PASS' if ok else 'FAIL'} {n}: {t}")
def logA(m, d, C, g): lam = levels(m, d, C); ix = GIDX[g]; Ci = np.linalg.inv((C / np.outer(lam, lam))[np.ix_(ix, ix)]); A = m[ix] @ Ci @ (d / lam)[ix] / (m[ix] @ Ci @ m[ix]); return math.log10(A) if A > 0 else float("nan")
REF = json.load(open(os.path.join(RD, "raw11_info.json")))["rows"]; far = np.tile(RR > .45, 4)
MOD = {"all, stored counts": ("all", "all|old_W10"), "f20, stored counts": ("f20", "f20|old_f20"), "all": ("all", "all|fill_W10"), "clean": ("clean", "clean|fill_clean"), "sham": ("sham", "sham|fill_sham"), "sham2": ("sham2", "sham2|fill_sham2"), "f20": ("f20", "f20|fill_f20")}
say(f"SYN13 Part A{' MUTATE' if MUT else ''}. log10(data / model) with sigma; the level of each mass bin is fitted inside 0.45 Mpc (GRADE-S, 44 degrees of freedom).")
r = (len(K["all"]) - K["clean"].sum()) / (len(K["all"]) - K["sham"].sum()) - 1; ctl("sham removes the same number", abs(r) <= .05, f"{r:+.4f}")
nan = {}
for lab in ("K1000", "LEGACY"):
    p = os.path.join(RD, "raw", f"raw11_stage_{lab}.npz"); sm = lambda n: np.array(member(p, n)); v = [str(q) for q in sm("VARS")].index("A|0.2|pt|none"); lb, rb, lp, rp, KG = sm("lbin"), sm("rbin"), sm("patch"), sm("rpatch"), float(sm("KG2SUN")); L, R = np.array(member(p, "L")[v]), np.array(member(p, "Rn")[v])
    def grp(a, b, q, sel):
        ok = (b >= 0) & sel; i = b[ok] * NP + q[ok]; return np.array([[np.bincount(i, weights=a[k][ok][:, j], minlength=4 * NP) for j in range(15)] for k in range(a.shape[0])]).transpose(0, 2, 1).reshape(a.shape[0], 4, NP, 15)
    cnt = lambda b, q, sel: np.bincount(b[(b >= 0) & sel] * NP + q[(b >= 0) & sel], minlength=4 * NP).reshape(4, NP).astype(float)
    SR = grp(R, rb, rp, np.ones(len(rb), bool)); NR = cnt(rb, rp, np.ones(len(rb), bool)); DAT = {}; D8 = {}
    for st in ("all", "clean", "sham", "sham2", "f20"):
        SL, NL = grp(L, lb, lp, K[st]), cnt(lb, lp, K[st]); reps = G["cell_reps"](dict(SL={"x": SL}, SR={"x": SR}, NLp=NL, NRp=NR, KG=KG), "x", True, True)
        h = lambda q: np.stack([q[:, :NP // 2].sum(1), q[:, NP // 2:].sum(1)], 1) / q.sum(1, keepdims=True); w = np.repeat(h(NL) / h(NR), NP // 2, 1); r8 = G["cell_reps"](dict(SL={"x": SL}, SR={"x": SR * w[None, :, :, None]}, NLp=NL, NRp=NR * w, KG=KG), "x", True, True)
        if MUT and st == "clean": reps = reps * np.where(far, .5, 1.); r8 = r8 * np.where(far, .5, 1.)
        DAT[st] = (reps, G["jk_cov"](reps)); D8[st] = (r8, G["jk_cov"](r8))
    del L, R
    for f in FOOTS:
        say(f"\n===== {lab} {f}")
        for tag, (st, key) in MOD.items():
            g = grade_S(M[f"{key}|{f}"], DAT[st][0][0], DAT[st][1]); RES["rows"][f"{lab}|{f}|{tag}"] = {**{q: [g[q]["logA"], g[q]["nsig"]] for q in GR}, "chi2": g["chi2"], "p": g["p"], "pass": g["pass_"]}
            say(f"  {tag:19s} {int(K[st].sum()):7,} " + " ".join(f"{q} {g[q]['logA']:+.3f} ({g[q]['nsig']:+.1f})" for q in GR) + f" | chi2 {g['chi2']:.1f} {'PASS' if g['pass_'] else 'FAIL'}")
            if tag.endswith("stored counts"):
                q0 = REF[f"{lab}|{'W10, own-recount a1 (D7)' if st == 'all' else st}|{f}"]["grade"]; dm = max(abs(g[q]["logA"] - q0[q]["logA"]) for q in GR); ctl(f"RAW11's stored row returned, {st} [{lab} {f}]", dm <= .002, f"largest difference {dm:.1e} dex, chi2 {g['chi2']:.2f} against {q0['chi2']:.2f}")
        def diff(a, b, g, S=DAT):
            t = np.array([logA(M[f"{MOD[a][1]}|{f}"], S[a][0][i], S[a][1], g) - logA(M[f"{MOD[b][1]}|{f}"], S[b][0][i], S[b][1], g) for i in range(NP + 1)]); u = t[1:]; return float(t[0]), float(math.sqrt((NP - 1) / NP * ((u - u.mean()) ** 2).sum()))
        for a, b in (("clean", "sham"), ("clean", "all"), ("sham", "all"), ("clean", "sham2")):
            z = {q: diff(a, b, q) for q in GR}; RES["D"][f"{lab}|{f}|{a}-{b}"] = z; say(f"  {a} minus {b}: " + " ".join(f"{q} {x:+.3f} +- {e:.3f}" for q, (x, e) in z.items()))
        x8 = diff("clean", "sham", "G1M", D8); RES["D"][f"{lab}|{f}|D8"] = x8; D, e = RES["D"][f"{lab}|{f}|clean-sham"]["G1M"]; say(f"  D = {D:+.4f} +- {e:.4f} dex ({D / e:+.2f} errors); with RAW11's hemisphere reweighting {x8[0]:+.4f} +- {x8[1]:.4f}")
say("")
for f in FOOTS:
    d = [RES["D"][f"{lab}|{f}|clean-sham"]["G1M"] for lab in ("K1000", "LEGACY")]; t = [x / e for x, e in d]
    w = "NO VERDICT" if not all(RES["controls"].values()) else "LEAK MATTERS" if min(abs(q) for q in t) >= 2 and t[0] * t[1] > 0 else "LEAK DOES NOT MATTER" if max(abs(q) for q in t) < 2 and max(e for _, e in d) <= .05 else "NO VERDICT"
    RES["words"][f] = w; say(f"PART A WORD [{f}]: {w}")
say("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n")
if MUT: sys.exit(1 if all(w == "LEAK MATTERS" for w in RES["words"].values()) else 0)
sys.exit(0 if all(RES["controls"].values()) else 2)
