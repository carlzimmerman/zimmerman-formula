#!/usr/bin/env python3
"""SYN13 step 2: G11a's model curves for each lens set and neighbour count. ISO1's build() (KRR1's harness, rule 6, counted-once fix) is executed read-only; no data enter except in KRR1's own known answers.
    python3 -B syn13_model.py A <set>=<neighbour file or pool> ...   -> _external_data/syn13/model_A_<tag>.npz   (CENTRAL, variant c, own mask)
    python3 -B syn13_model.py B c|m|p                                -> _external_data/syn13/model_B_<v>.npz     (W10, every pool; corners; the law alone from NWT4's M3_arm)
Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy is a gravitating field component."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); X = os.path.join(REPO, "_external_data", "syn13"); T0 = time.time()
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py"); src = open(ISO).read()
I = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO, "main"]; exec(compile(src[:src.index("# ---------------- reproduction with the old inputs (main mode only)")], ISO, "exec"), I); sys.argv = _a
FOOTS = ("canonical", "alt"); FILES = {"old_W10": os.path.join(ISOD, "iso1_nb_iso.npz"), "old_f20": os.path.join(ISOD, "iso1_nb_f20.npz"), "old_HF": I["OLD_NB"]}
nbf = lambda t: FILES.get(t, os.path.join(X, f"nb_{t}.npz"))
def ncnt(NS, path, key="ex230"):                                  # KRR1's own loop, with the window as a parameter
    nb = np.load(path); ex = nb[key].astype(np.float64); Ng = nb["Ng"]; gM = (np.arange(len(Ng)) // 16) % 15; out = []
    for b in NS["BINS"]:
        n = np.zeros((len(NS["RHO"]), len(NS["MJ"])))
        for j in range(15):
            sel = gM == j; nl = Ng[sel].sum()
            if nl > 0 and b["wgM"][j] > 0: n += b["wgM"][j] * ex[sel].sum(0) / nl
        out.append(n)
    return out
def swap(NS, n):
    NS["NCNT"] = n
    for k in [k for k in NS["_cache"] if k[0] == "comp"]: del NS["_cache"][k]
R = {}
if sys.argv[1] == "A":
    M = dict(np.load(os.path.join(X, "masks.npz"))); M["f20"] = I["FL"]["f20"].astype(bool); tag = "_".join(j.split("=")[0] + "-" + j.split("=")[1] for j in sys.argv[2:])
    for job in sys.argv[2:]:
        st, nb = job.split("="); NS = I["build"](nbf(nb), M.get(st)); assert NS["KA_OK"]
        for f in FOOTS: R[f"{st}|{nb}|{f}"] = NS["assemble"](NS["components"]("B", f, 3, "central", "R6cX"), a="a1", cF=0.013)
        print(job, [b["N"] for b in NS["BINS"]], f"[{time.time() - T0:.0f} s]", flush=True)
    if R: np.savez(os.path.join(X, f"model_A_{tag}.npz"), **R)
elif sys.argv[1] == "B":
    v = sys.argv[2]; NS = I["build"](nbf("old_W10"), None); assert NS["KA_OK"]; n0 = NS["NCNT"]; assert all(np.array_equal(a, b) for a, b in zip(n0, ncnt(NS, nbf("old_W10"))))
    pools = [("old_W10", "ex230"), ("fill_W10", "ex230")] + ([("old_HF", "ex230"), ("fill_HF", "ex230"), ("old_W10", "ex460"), ("fill_W10", "ex460"), ("cap115_W10", "ex230"), ("x30_W10", "ex230")] + [(f"rand{i}_W10", "ex230") for i in range(8)] if v == "c" else [])
    CN = {p: ncnt(NS, nbf(p[0]), p[1]) for p in pools}
    for p, n in CN.items(): R[f"mass|{p[0]}|{p[1]}"] = np.array([(a * NS["MJ"][None, :]).sum() for a in n])
    full = lambda p: p[0] in ("old_W10", "fill_W10", "old_HF", "fill_HF", "x30_W10") and p[1] == "ex230"
    for f in FOOTS:
        for p in pools:
            swap(NS, CN[p]); key = f"B|{v}|{p[0]}|{p[1]}|{f}"
            if full(p):
                o, _ = NS["corner_set"]("B", f, 3, f"R6{v}X"); R[key] = o["CENTRAL"]; R[key + "|FAV"] = o["FAVOURABLE"]; R[key + "|favch"] = np.array(str(o["_fav_choice"]))
            else: R[key] = NS["assemble"](NS["components"]("B", f, 3, "central", f"R6{v}X"), a="a1", cF=0.013)
        print(f, "form B", f"[{time.time() - T0:.0f} s]", flush=True)
    if v == "c":
        g = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT4_density_band/nwt4_g11a.py"); s = open(g).read(); G = dict(np=np, math=math, nfw_pars=NS["nfw_pars"], m_nfw=lambda y: np.log1p(y) - np.asarray(y, float) / (1 + np.asarray(y, float)), G_SI=6.6743e-11, MSUN=1.98847e30, MPC=3.0856775814913673e22)
        exec(compile(s[s.index("X = 5.41; ZMOD"):s.index("def build(f, M3")], g, "exec"), G); base = NS["M3_formB"]; NS["M3_formB"] = G["M3_arm"]("LAW"); NS["_cache"].clear()
        for f in FOOTS:
            for p in pools: swap(NS, CN[p]); R[f"LAW|{v}|{p[0]}|{p[1]}|{f}"] = NS["assemble"](NS["components"]("B", f, 3, "central", "R6cX"), a="a1", cF=0.013)
            print(f, "law alone", f"[{time.time() - T0:.0f} s]", flush=True)
    R["dvec"], R["COV"], R["RR"] = NS["dvec"], NS["COV"], NS["RR"]; np.savez(os.path.join(X, f"model_B_{v}.npz"), **R)
