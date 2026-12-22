#!/usr/bin/env python3
"""LCK3: one coupling, several measurements. Consistency of kappa across independent data sets, per footing, with the
rule frozen in ../FROZEN_CRITERIA.md section 3. Values are read from the record (SWEEP.md lists every row and its source);
each number used here is checked to appear verbatim in its source file. Information only; kappa = 1/2 FITTED; footings
never pooled. Run: nice -n 15 python3 -B lck3.py      (MUTATE=1: rho_crit on canonical in K2, errors halved in K3)
"""
import os, sys, json, math
sys.dont_write_bytecode = True
MUT = os.environ.pop("MUTATE", "").strip() == "1"
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TAG = "lck3" + ("_MUTATE" if MUT else "")
OUT, CHECKS = [], []
C = 2.99792458e8; G = 6.67430e-11; MPC = 3.0856775814913673e22
H0 = 67.4e3 / MPC; OL = 0.6847


def P(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)


def check(name, detail, ok):
    CHECKS.append(dict(name=name, detail=detail, ok=bool(ok))); P(("PASS " if ok else "FAIL ") + name + ": " + detail)


def src_has(path, *needles):
    txt = open(os.path.join(REPO, path), errors="replace").read()
    return all(nd in txt for nd in needles)


# ------------------------------------------------------------------ K2: conversion
rho_c = 3 * H0 ** 2 / (8 * math.pi * G)
rho_can = (rho_c if MUT else OL * rho_c)
a0_can = 0.5 * C * math.sqrt(G * rho_can); a0_alt = 0.5 * C * math.sqrt(G * rho_c)
check("K2 kappa = 1/2 gives the footings' a0", f"canonical {a0_can:.5e} (9.3603e-11), alt {a0_alt:.5e} (1.1312e-10), ratio {a0_can / a0_alt:.5f} "
      f"(sqrt(0.6847) = {math.sqrt(OL):.5f})", abs(a0_can / 9.3603e-11 - 1) < 1e-4 and abs(a0_alt / 1.1312e-10 - 1) < 1e-4)


# ------------------------------------------------------------------ K3: the test itself
def chi2_test(rows):
    """rows: list of (name, k, sig_lo, sig_hi). Errors facing the inverse-variance mean, iterated to a fixed point."""
    sig = [0.5 * (r[2] + r[3]) for r in rows]
    for _ in range(50):
        w = [1 / s ** 2 for s in sig]
        mean = sum(wi * r[1] for wi, r in zip(w, rows)) / sum(w)
        new = [(r[2] if r[1] > mean else r[3]) for r in rows]
        if new == sig:
            break
        sig = new
    w = [1 / s ** 2 for s in sig]
    mean = sum(wi * r[1] for wi, r in zip(w, rows)) / sum(w); smean = 1 / math.sqrt(sum(w))
    chi2 = sum(((r[1] - mean) / s) ** 2 for r, s in zip(rows, sig)); dof = len(rows) - 1
    p = float(stats.chi2.sf(chi2, dof)) if dof > 0 else 1.0
    pairs = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            sa = a[2] if a[1] > b[1] else a[3]; sb = b[2] if b[1] > a[1] else b[3]
            pairs.append((abs(a[1] - b[1]) / math.hypot(sa, sb), a[0], b[0]))
    pairs.sort(reverse=True)
    word = "CONSISTENT" if p >= 0.05 else ("TENSION" if p >= 0.0027 else "INCONSISTENT")
    return dict(mean=mean, smean=smean, chi2=chi2, dof=dof, p=p, word=word, pairs=pairs, sig=sig)


h = 0.5 if MUT else 1.0
t1 = chi2_test([("x", 0.5, 0.1, 0.1), ("y", 0.5, 0.1, 0.1), ("z", 0.5, 0.2, 0.2)])
t2 = chi2_test([("x", 0.5, 0.1 * h, 0.1 * h), ("y", 0.5 + 3 * math.hypot(0.1, 0.2), 0.2 * h, 0.2 * h)])
check("K3 equal values give p = 1; a planted 3-sigma pair gives p = 0.0027", f"p {t1['p']:.4f}; planted p {t2['p']:.5f}, pair z {t2['pairs'][0][0]:.3f}",
      abs(t1["p"] - 1) < 1e-12 and abs(t2["p"] - 0.0027) < 0.0002)

# ------------------------------------------------------------------ the record's values (SWEEP.md); (name, k, lo-side sigma, hi-side sigma, stat-only lo, hi)
S15 = "closure_2026_12_21/SHO_shutoff_swing/SHO15_measured_kappa/RESULT.md"
S23 = "closure_2026_12_21/SHO_shutoff_swing/SHO23_disc_field_kappa/RESULT.md"
S36 = "closure_2026_12_21/SHO_shutoff_swing/SHO36_mw_true_law/RESULT.md"
S32 = "closure_2026_12_21/SHO_shutoff_swing/SHO32_two_sided_bounds/RESULT.md"
REG = "campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv"
SRC_OK = []


def sym(name, k, st, sy, path, *needles):
    SRC_OK.append((name, path, src_has(path, *needles)))
    t = math.hypot(st, sy)
    return (name, k, t, t, st, st)


def env(name, k, lo, hi, path, *needles, st=None):
    SRC_OK.append((name, path, src_has(path, *needles)))
    return (name, k, k - lo, hi - k, (st[0] if st else None), (st[1] if st else None))


DATA = json.load(open(os.path.join(HERE, "lck3_inputs.json")))
GROUPS = {}
for foot in ("canonical", "alt"):
    g = {}
    for key, spec in DATA[foot].items():
        if spec["kind"] == "sym":
            g[key] = sym(key, spec["k"], spec["stat"], spec["sys"], spec["src"], *spec["needles"])
        else:
            g[key] = env(key, spec["k"], spec["lo"], spec["hi"], spec["src"], *spec["needles"],
                         st=(spec["k"] - spec["st_lo"], spec["st_hi"] - spec["k"]) if "st_lo" in spec else None)
    GROUPS[foot] = g
bad = [f"{n} ({p})" for n, p, ok in SRC_OK if not ok]
check("K7 every number used appears verbatim in its source file", f"{len(SRC_OK) - len(bad)} of {len(SRC_OK)}; missing: {bad}", not bad)

RES = {}
for foot in ("canonical", "alt"):
    g = GROUPS[foot]; spec = DATA[foot]
    P(""); P(f"===== {foot} =====")
    for k, r in g.items():
        P(f"  {k}: kappa {r[1]:.3f}, total -{r[2]:.3f} / +{r[3]:.3f}; group {spec[k]['group']}; role {spec[k]['role']}")
    reps = [g[k][:4] for k in g if spec[k]["role"] == "representative"]
    A = chi2_test(reps)
    P(f"T-A groups {[r[0] for r in reps]}: mean {A['mean']:.3f} +- {A['smean']:.3f}, chi2 {A['chi2']:.3f} / {A['dof']}, p {A['p']:.4f} -> {A['word']}")
    P(f"   largest pair: {A['pairs'][0][1]} vs {A['pairs'][0][2]}, {A['pairs'][0][0]:.3f} sigma; all pairs: " +
      "; ".join(f"{a} vs {b} {z:.2f}" for z, a, b in A["pairs"]))
    SRC_OK.append(("ceiling", DATA["ceiling_src"][0], src_has(*DATA["ceiling_src"])))
    ceil = DATA["ceiling"][foot]
    cw = "CONSISTENT WITH CEILING" if A["mean"] + 2 * A["smean"] < ceil else "ABOVE CEILING"
    P(f"   cluster ceiling (SHO32, lowest) {ceil}: mean + 2 sigma = {A['mean'] + 2 * A['smean']:.3f} -> {cw}")
    RES[foot] = dict(TA=dict((k, v) for k, v in A.items() if k != "pairs"), pairs=A["pairs"], ceiling=cw)
    # stat only (information)
    st_rows = [(g[k][0], g[k][1], g[k][4], g[k][5]) for k in g if spec[k]["role"] == "representative" and g[k][4]]
    if len(st_rows) >= 2:
        B = chi2_test(st_rows)
        P(f"   info, stat only ({[r[0] for r in st_rows]}): chi2 {B['chi2']:.3f} / {B['dof']}, p {B['p']:.4f} -> {B['word']}; largest pair {B['pairs'][0][1]} vs {B['pairs'][0][2]} {B['pairs'][0][0]:.2f}")
        RES[foot]["stat_only"] = dict(chi2=B["chi2"], dof=B["dof"], p=B["p"], word=B["word"])
    # alternatives in place of their group's representative (information)
    for alt in [k for k in g if spec[k]["role"] == "alternative"]:
        rows = [g[k][:4] for k in g if spec[k]["role"] == "representative" and k != spec[alt]["replaces"]] + [g[alt][:4]]
        B = chi2_test(rows)
        P(f"   info, {alt} in place of {spec[alt]['replaces']}: chi2 {B['chi2']:.3f} / {B['dof']}, p {B['p']:.4f} -> {B['word']}; largest pair {B['pairs'][0][1]} vs {B['pairs'][0][2]} {B['pairs'][0][0]:.2f}")
        RES[foot].setdefault("alternatives", {})[alt] = dict(chi2=B["chi2"], p=B["p"], word=B["word"], pair=B["pairs"][0])
    # T-B within SPARC (information), correlation 0 and 0.8
    sp_rows = [g[k] for k in g if spec[k]["group"] == "SPARC"]
    P("   info, T-B within SPARC (same galaxies), pair z at correlation 0 / 0.8:")
    for i in range(len(sp_rows)):
        for j in range(i + 1, len(sp_rows)):
            a, b = sp_rows[i], sp_rows[j]
            sa = a[2] if a[1] > b[1] else a[3]; sb = b[2] if b[1] > a[1] else b[3]
            d = abs(a[1] - b[1]); s0 = math.hypot(sa, sb); s8 = math.sqrt(max(sa ** 2 + sb ** 2 - 1.6 * sa * sb, 1e-12))
            P(f"      {a[0]} vs {b[0]}: {d / s0:.2f} / {d / s8:.2f}")
    # T-C internal splits as printed (information)
    P("   info, T-C splits of one data set, as printed:")
    for nm, sp in DATA["splits"][foot].items():
        SRC_OK.append((nm, sp["src"], src_has(sp["src"], *sp["needles"])))
        a, b = sp["a"], sp["b"]
        sa = (a["k"] - a["lo"]) if a["k"] > b["k"] else (a["hi"] - a["k"])
        sb = (b["k"] - b["lo"]) if b["k"] > a["k"] else (b["hi"] - b["k"])
        z = abs(a["k"] - b["k"]) / math.hypot(sa, sb) if (sa > 0 and sb > 0) else float("nan")
        P(f"      {nm}: {a['name']} {a['k']:.3f} [{a['lo']:.3f}, {a['hi']:.3f}] vs {b['name']} {b['k']:.3f} [{b['lo']:.3f}, {b['hi']:.3f}]: "
          f"{'%.2f' % z if z == z else 'no interval'} sigma ({sp['note']})")
bad = [f"{n} ({p})" for n, p, ok in SRC_OK if not ok]
check("K8 split numbers appear verbatim in their source files", f"missing: {bad}", not bad)
same = RES["canonical"]["TA"]["word"] == RES["alt"]["TA"]["word"]
P("")
P(f"WORD canonical: {RES['canonical']['TA']['word']}; WORD alt: {RES['alt']['TA']['word']}; same word on both footings: {same}")
nf = sum(not c["ok"] for c in CHECKS)
P(f"{len(CHECKS) - nf} of {len(CHECKS)} checks pass")
json.dump(dict(mutate=MUT, checks=CHECKS, results=RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=str)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if nf == 0 else 1)
