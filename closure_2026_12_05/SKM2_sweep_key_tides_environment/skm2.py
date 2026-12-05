"""SKM2 -- sweep-key mutation search with tides, host type and orbits.  Criteria FROZEN_CRITERIA.md.
Run: python3 -I -B skm2.py  (-> skm2.out / skm2.json);  python3 -I -B skm2.py --mutate  (tidal flag shuffled; skm2_MUTATE.*).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  Survivors are candidates; FEATURE CHOSEN WITH
KNOWLEDGE OF THE SWEEP SET.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
SK1 = os.path.join(CL, "SKM1_sweep_key_mutation_search", "skm1.py")
src = open(SK1).read(); ns = {"__file__": SK1, "__name__": "skm1_lib"}
exec(compile(src[:src.index("R = dict(lane=")], "skm1_prefix", "exec"), ns)
systems, KEYS, A0, kname, ON = ns["systems"], ns["KEYS"], ns["A0"], ns["kname"], ns["ON"]
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


T_STRICT = {"NGC 147", "NGC 205", "Andromeda I", "Andromeda XXVII", "Bootes I", "Bootes II", "Bootes III", "Hercules",
            "Sagittarius", "Ursa Major II", "DF4"}
T_IMAGING = T_STRICT | {"Andromeda XIX", "Carina", "Canes Venatici II", "Grus I", "Leo I", "Leo V", "Sculptor", "Segue 1",
                        "Ursa Minor", "Willman 1", "DF2"}
T_LOOSE = T_IMAGING | {"Antlia II", "Crater II"}
READ = {"strict": T_STRICT, "imaging": T_IMAGING, "loose": T_LOOSE}
EXPLICIT_NO = {"NGC 185", "Centaurus I", "Coma Berenices", "Draco", "Fornax", "Horologium I", "Leo II", "Leo IV", "Pisces II",
               "Sextans", "Tucana II"}
PHI_EXTRA = {"NGC 147": 107 / 68, "NGC 185": 160 / 87}
NPERM, SEED = 2000, 20261205
E = np.array(KEYS, float)


def host(s):
    k = s["kind"]
    return "big" if k.startswith("dwarf") else ("cluster" if k == "Coma UDG" else "group")


def fam_margins(LX, sw, kp, T, Hm):
    """margins (keys,) for F2, F3, F4a, F4b; F1 as a scalar bool."""
    inf = np.inf
    out = {}
    out["F1"] = bool(T[sw].all() and not T[kp].any())
    # F2: swept iff T and X > Xc
    if not T[sw].all(): out["F2"] = np.full(len(LX), -inf)
    else:
        k2 = kp & T
        out["F2"] = LX[:, sw].min(1) - (LX[:, k2].max(1) if k2.any() else -inf)
    # F3: swept iff T or X > Xc
    if T[kp].any(): out["F3"] = np.full(len(LX), -inf)
    else:
        s3 = sw & ~T
        out["F3"] = (LX[:, s3].min(1) if s3.any() else np.full(len(LX), inf)) - LX[:, kp].max(1)
    for g, m in Hm.items():
        if not m[sw].all(): out[g] = np.full(len(LX), -inf)
        else:
            k4 = kp & m
            out[g] = LX[:, sw].min(1) - (LX[:, k4].max(1) if k4.any() else -inf)
    return out


def count(marg):
    return {k: (int(v) if isinstance(v, bool) else int((v > 0).sum())) for k, v in marg.items()}


def run(S, Tset, rng_null, shuffleT=None, keep_mask=None):
    L = np.array([[math.log10(s["A"]), math.log10(s["B"]), math.log10(s["C"])] for s in S])
    LX = np.einsum("kj,ij->ki", E, L)
    lab = np.array([s["lab"] for s in S])
    if keep_mask is not None: lab = np.where((lab == "KEEP") & ~keep_mask, "NONE", lab)
    T = np.array([s["name"] in Tset for s in S])
    if shuffleT is not None: T = T[shuffleT.permutation(len(S))]
    Hs = np.array([host(s) for s in S])
    Hm = {"F4 {big,group}": np.isin(Hs, ["big", "group"]), "F4 {big,group,cluster}": np.ones(len(S), bool)}
    sw, kp = lab == "SWEEP", lab == "KEEP"
    marg = fam_margins(LX, sw, kp, T, Hm); real = count(marg)
    idx = np.where(sw | kp)[0]; nsw = int(sw.sum())
    nulls = {k: [] for k in real}
    for _ in range(NPERM):
        perm = rng_null.permutation(idx); s_ = np.zeros(len(S), bool); k_ = np.zeros(len(S), bool)
        s_[perm[:nsw]] = True; k_[perm[nsw:]] = True
        for k, v in count(fam_margins(LX, s_, k_, T, Hm)).items(): nulls[k].append(v)
    res = {}
    for k in real:
        nc = np.array(nulls[k]); p = float((nc >= real[k]).mean()) if real[k] > 0 else 1.0
        surv = [] if k == "F1" else [(kname(KEYS[i]), float(marg[k][i])) for i in np.argsort(-marg[k]) if marg[k][i] > 0][:10]
        res[k] = dict(n=real[k], p_null=p, null_mean=float(nc.mean()), null_q95=float(np.percentile(nc, 95)), top=surv)
    return res, T, sw, kp


R = dict(lane="SKM2", mutate=MUT, footings={}); CHK = {}; words = {}
P("=" * 100); P("SKM2  sweep-key search with tides, host type, orbits" + ("   *** MUTATE: tidal flag shuffled ***" if MUT else "")); P("=" * 100)
P("  FEATURE CHOSEN WITH KNOWLEDGE OF THE SWEEP SET (not blind; see criteria).")
S1 = json.load(open(os.path.join(CL, "SKM1_sweep_key_mutation_search", "skm1.json")))
for f, a0 in A0.items():
    P(f"\n--- footing {f}")
    S = systems(f, a0)
    ref = S1["footings"][f]["systems"]
    k2 = max(max(abs(s[x] / r[x] - 1) for x in "ABC") for s, r in zip(S, ref)); k2l = all(s["lab"] == r["lab"] for s, r in zip(S, ref))
    CHK[f"K2_{f}"] = k2 < 1e-12 and k2l
    P(f"[K2_{f}] {'PASS' if CHK[f'K2_{f}'] else 'FAIL'}  SKM1 systems reproduced (max rel {k2:.1e}, labels equal {k2l})")
    sw_names = [s["name"] for s in S if s["lab"] == "SWEEP"]
    for rd, Ts in READ.items():
        P(f"  T_{rd}: SWEEP flagged {[n for n in sw_names if n in Ts]}; KEEP flagged {[s['name'] for s in S if s['lab'] == 'KEEP' and s['name'] in Ts]}")
    if f == "canonical" and not MUT:
        # K1 planted
        Tm = np.array([s["name"] in T_IMAGING for s in S]); lp = np.array([math.log10(s["B"] / s["A"]) for s in S])
        med = np.median(lp[Tm]); S2 = []
        for s, t, v in zip(S, Tm, lp):
            lab = s["lab"]
            if lab != "NONE": lab = "SWEEP" if (t and v > med) else "KEEP"
            S2.append(dict(s, lab=lab))
        L = np.array([[math.log10(s["A"]), math.log10(s["B"]), math.log10(s["C"])] for s in S2]); LX = np.einsum("kj,ij->ki", E, L)
        lab2 = np.array([s["lab"] for s in S2]); mg = fam_margins(LX, lab2 == "SWEEP", lab2 == "KEEP", Tm, {})
        ik = KEYS.index((-1, 1, 0)); CHK["K1"] = bool(mg["F2"][ik] > 0)
        P(f"[K1] {'PASS' if CHK['K1'] else 'FAIL'}  planted F2 key A^-1 B recovered (margin {mg['F2'][ik]:.3f})")
    rec = {}
    readings = ["imaging"] if MUT else list(READ)
    for rd in readings:
        res, T, sw, kp = run(S, READ[rd], np.random.default_rng(SEED), shuffleT=np.random.default_rng(1) if MUT else None)
        rec[rd] = res
        for fam, v in res.items():
            if fam.startswith("F4") and rd != "imaging": continue
            w = "NO KEY" if v["n"] == 0 else ("KEYS FOUND (CANDIDATES)" if v["p_null"] < 0.05 else "CHANCE LEVEL")
            v["word"] = w
            P(f"  [{rd:7s}] {fam:24s} survivors {v['n']:4d}  null mean {v['null_mean']:.2f} q95 {v['null_q95']:.0f}  p_null {v['p_null']:.4f}  -> {w}"
              + (f"; top {[t[0] + f' ({t[1]:+.2f})' for t in v['top'][:5]]}" if v["top"] else ""))
    P("  F5 (orbital phase): NOT EVALUABLE by construction (only NGC 147 of the SWEEP set has an orbit)")
    if not MUT:
        tot = sum(1 if fam == "F1" else len(KEYS) for rd in READ for fam in rec[rd] if not (fam.startswith("F4") and rd != "imaging"))
        exp = sum(v["null_mean"] for rd in READ for fam, v in rec[rd].items() if not (fam.startswith("F4") and rd != "imaging"))
        P(f"  look-elsewhere: keys tried {tot}; survivors expected by chance (sum of null means) {exp:.1f}")
        var = {}
        for lab_, kw in (("V-known", dict(keep_mask=np.array([(s["name"] in T_IMAGING) or (s["name"] in EXPLICIT_NO) or s["kind"] == "Coma UDG" for s in S]))),
                         ("V-noSPARC", dict(keep_mask=np.array([s["kind"] != "SPARC member" for s in S])))):
            rv, _, swv, kpv = run(S, T_IMAGING, np.random.default_rng(SEED), **kw)
            var[lab_] = {k: dict(n=v["n"], p=v["p_null"], top=v["top"][:3]) for k, v in rv.items()}
            P(f"  {lab_:9s} (T_imaging, KEEP {int(kpv.sum())}): " + "; ".join(f"{k} {v['n']} (p {v['p_null']:.3f})" for k, v in rv.items()))
        rec["variants"] = var
        rec["look_elsewhere"] = dict(keys=tot, expected_chance=exp)
    prim = rec["imaging"]["F2"]
    words[f] = prim["word"]
    P(f"  SKM2 PRIMARY WORD [{f}] (F2, T_imaging){' (MUTATE: not a word)' if MUT else ''}: {prim['word']}")
    if MUT:
        rec["mutant_ok"] = prim["p_null"] >= 0.01 or prim["n"] == 0
        P(f"  MUTATE: shuffled flag -> F2 survivors {prim['n']}, p_null {prim['p_null']:.4f}: {'bites (no manufactured key)' if rec['mutant_ok'] else 'FAILS (flag manufactures survivors)'}")
    R["footings"][f] = rec
ok = all(CHK.values())
P(f"\n  gates: {'ALL PASS' if ok else 'FAIL'}")
P("  Survivors are mutations to audit, never results; FEATURE CHOSEN WITH KNOWLEDGE OF THE SWEEP SET. kappa = 1/2 and 5.41 FITTED; adopts nothing.")
R.update(checks=CHK, words=words)
open(os.path.join(HERE, f"skm2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"skm2{TAG}.json"), "w"), indent=1, default=float)
if MUT: sys.exit(0 if all(R["footings"][f]["mutant_ok"] for f in A0) else 1)
sys.exit(0 if ok else 1)
