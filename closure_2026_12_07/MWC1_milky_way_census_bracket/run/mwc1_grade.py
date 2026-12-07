#!/usr/bin/env python3
"""MWC1 grade (MWC1_CRITERIA.md, committed alone: local 607b2fd6c4): controls C0-C2, K0-K3, K6, MUTATE; the flip scan
(M*_flip per footing and shape); the 65 census rows (band word headline, point word beside); the halo-free summary words;
then MWC1.lean and MWC1_MUTATE.lean.
  python3 -B mwc1_grade.py   -> run/mwc1_grade.json, run/mwc1_grade.out, ../MWC1.lean, ../MWC1_MUTATE.lean
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing."""
import contextlib, io, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
sys.path.insert(0, HERE)
import mwc1_common as C   # noqa: E402
MWS1 = C.MWS1; MWS2 = C.MWS2
FOOTS = ("canonical", "alt"); GAP = -9.0
IN = json.load(open(os.path.join(HERE, "mwc1_inputs.json"))); CEN = IN["census"]; ROWS = IN["rows"]
LOG, CHK = [], []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def J(*p):
    return json.load(open(os.path.join(*p)))


def check(ok, msg):
    CHK.append(bool(ok)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
    return bool(ok)


def g12(tag):
    return J(HERE, "out", tag, "rows.json")


def tab(tag):
    return J(HERE, f"tab_{tag}.json")


def nums(r):
    return {f: (r["G12"][f]["chi2_F"], tuple(r["G12"][f]["chi2_L"]), r["G12"][f]["delta"], r["G12"][f]["word"]) for f in FOOTS}


def close(a, b, tol):
    ok = True
    for f in FOOTS:
        x, y = a[f], b[f]
        ok &= x[3] == y[3]
        for u, v in zip((x[0], *x[1], x[2]), (y[0], *y[1], y[2])):
            ok &= abs(u - v) <= tol * max(1.0, abs(v))
    return ok


P("MWC1 grade. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
P("== controls")
missing = [t for t in CEN if not os.path.exists(os.path.join(HERE, "out", t, "rows.json"))]
check(not missing, f"every tag graded ({len(CEN)} tags; missing {missing[:5]})")
a, b = tab("mcm"), J(MWS1, "tab_mcm.json")
check(a["predictions"] == b["predictions"] and a["baryon_variants"] == b["baryon_variants"] and nums(g12("mcm")) == nums(J(MWS1, "mcm", "rows.json")),
      "C0 mcm reproduces MWS1 tab_mcm and G12 numbers exactly")
for t in ("N1", "N3"):
    a, b = tab(t), J(MWS1, f"tab_{t}.json")
    check(a["predictions"] == b["predictions"] and nums(g12(t)) == nums(J(MWS1, t, "rows.json")),
          f"C1 {t} reproduces MWS1 exactly: Delta " + " / ".join(f"{g12(t)['G12'][f]['delta']:+.2f}" for f in FOOTS))
for t in ("L1", "L2"):
    a, b = tab(t), J(MWS2, f"tab_{t}.json")
    check(a["predictions"] == b["predictions"] and nums(g12(t)) == nums(J(MWS2, t, "rows.json")),
          f"C2 {t} reproduces MWS2 exactly: Delta " + " / ".join(f"{g12(t)['G12'][f]['delta']:+.2f}" for f in FOOTS))

# K0: copied McMillan discs + record bulge shape = CFG514 rho_stars_only
SRC = os.path.join(ROOT, "campaign_fresh_gravity", "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
src = open(SRC).read(); head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
head = head.replace("CR, CV, CE = parse_compilation(REVIEW_TEX)", "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])")
N5 = {"__file__": SRC}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
GR = N5["GR"]; rst = N5["ns"]["ns"]["rho_stars_only"]; rmcm = N5["rho_mcm"]; R0 = N5["ns"]["R0"]
RS, ZS = np.meshgrid(np.linspace(0.01, 30, 61), np.linspace(-5, 5, 41))
k1f = C.make_comp("X", IN["SIG_MCM"], IN["MB_MCM"])
rel = float(np.max(np.abs(k1f(RS, ZS) / rst(RS, ZS) - 1)))
check(rel < 1e-10, f"K0 copied McMillan discs + bulge = CFG514 rho_stars_only (max rel {rel:.1e})")
check(close(nums(g12("K1_X_mcm")), nums(g12("mcm")), 1e-6), "K1 composite path with McMillan's own components = mcm G12 numbers (1e-6)")
check(close(nums(g12("K2_L_lian")), nums(g12("L1")), 1e-6), "K2 composite path with Lian's components = L1 G12 numbers (1e-6)")

# K3: the composite density was really used
mg = lambda f: float(2 * np.sum(2 * math.pi * f(GR.RR, GR.ZZ) * GR.VOL))
zc = np.linspace(0.0, 1.1, 2201); Rc = np.full_like(zc, R0)
S11 = lambda f: float(2 * np.trapz(f(Rc, zc), zc) / 1e6)
gas11 = S11(lambda R, z: rmcm(R, z) - rst(R, z)); MGM = mg(rst)
k3 = {}
for t, c in CEN.items():
    if c["spec"]["kind"] != "comp":
        continue
    f = C.make_comp(c["spec"]["disc"], c["spec"]["Sigma0"], c["spec"]["Mb"])
    s1 = tab(t)["settings"]["s_list"][2]
    want = s1 * MGM / mg(f) * S11(f) + gas11; mcmv = s1 * S11(rst) + gas11
    got = tab(t)["predictions"]["canonical"]["RMv"]["B1_s1"]["P3"]["Sigma11_baryon_Msun_pc2"]
    k3[t] = dict(got=got, want=want, mcmillan_shape=mcmv, match=abs(got / want - 1) < 1e-4, distinct=abs(want / mcmv - 1) > 0.01)
k3rows = [t for t in k3 if t not in ("C_MUTATE",)]
nd = [t for t in k3rows if not k3[t]["distinct"]]
check(all(k3[t]["match"] for t in k3rows), f"K3 every composite tab's Sigma11(R0) equals its own density ({len(k3rows)} tags); within 1 % of McMillan's shape (named, not failures): {nd}")
m = k3["C_MUTATE"]
P(f"  K3 C_MUTATE: tab {m['got']:.4f}, composite expects {m['want']:.4f}, McMillan shape {m['mcmillan_shape']:.4f}")
check(not m["match"], "MUTATE (C_MUTATE, hook skipped) caught by K3: DETECTED")
check(all(g12(t)["K6"] for t in CEN if t != "C_MUTATE"), "K6 (MWS1's census check) in every run")
ctrl = all(CHK)
P(f"controls {sum(CHK)}/{len(CHK)}" + ("" if ctrl else "  -> NO WORD IS READ"))
if not ctrl:
    open(os.path.join(HERE, "mwc1_grade.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1)

# ------------------------------------------------------------------ flip scan
P("== flip scan (point census, sigma 0.001 M): LFL1 Delta and G12 word")
scan, flips = {}, {}
for sh in ("mcm", "lian"):
    tags = sorted([t for t in CEN if t.startswith(f"P_{sh}_")], key=lambda t: CEN[t]["M"])
    Ms = np.array([CEN[t]["M"] for t in tags])
    for f in FOOTS:
        D = np.array([g12(t)["G12"][f]["delta"] for t in tags]); W = [g12(t)["G12"][f]["word"] for t in tags]
        X = [g12(t)["G12"][f]["mwb1_excluded"] for t in tags]
        cr = []
        for i in range(len(Ms) - 1):
            if (D[i] - GAP) * (D[i + 1] - GAP) < 0 or D[i] == GAP:
                cr.append(float(Ms[i] + (GAP - D[i]) * (Ms[i + 1] - Ms[i]) / (D[i + 1] - D[i])))
        mwb = [(float(Ms[i]), X[i]) for i in range(len(Ms)) if X[i]]
        wflip = [float(0.5 * (Ms[i] + Ms[i + 1])) for i in range(len(Ms) - 1) if W[i] != W[i + 1]]
        flips[f"{sh}|{f}"] = dict(crossings=cr, word_changes_between=wflip, mwb1_excluded_points=mwb)
        scan[f"{sh}|{f}"] = [dict(M=float(M), delta=float(d), word=w, excl=x) for M, d, w, x in zip(Ms, D, W, X)]
        P(f"  [{sh} shape, {f}] M*_flip (Delta = -9) at " + ", ".join(f"{x / 1e10:.3f}e10" for x in cr) +
          f"; word changes near {[round(x / 1e10, 3) for x in wflip]}; MWB1-excluded points: {len(mwb)}" +
          (f" (M {mwb[0][0] / 1e10:.2f}-{mwb[-1][0] / 1e10:.2f}: {mwb[0][1]})" if mwb else ""))
    for i in range(0, len(tags), 4):
        t = tags[i]; r = g12(t)["G12"]
        P(f"    {sh} M {CEN[t]['M'] / 1e10:.2f}: Delta can {r['canonical']['delta']:+7.2f} {r['canonical']['word']:<6} | alt {r['alt']['delta']:+7.2f} {r['alt']['word']}")


def nearest_flip(disc, f):
    sh = "lian" if disc in ("L", "F") else "mcm"
    cr = flips[f"{sh}|{f}"]["crossings"]
    return sh, (cr[0] if cr else None)


# ------------------------------------------------------------------ census rows
P("== census rows (band word = headline; point word beside)")
res = {}
for t in ROWS:
    c = CEN[t]; r = g12(t)["G12"]; q = g12("Q" + t[1:])["G12"]; disc = c["spec"]["disc"]
    res[t] = dict(M=c["M"], err=c["err"], halo_free=c["halo_free"], disc=disc, sources=c["sources"])
    for f in FOOTS:
        sh, fl = nearest_flip(disc, f)
        res[t][f] = dict(word=r[f]["word"], delta=r[f]["delta"], s_F=r[f]["s_F"], excl=r[f]["mwb1_excluded"], vec=r[f]["lfl1_vector"],
                         point_word=q[f]["word"], point_delta=q[f]["delta"], point_excl=q[f]["mwb1_excluded"], flip_shape=sh, flip=fl,
                         side=("above" if fl is not None and c["M"] > fl else "below") if fl is not None else "no flip")
    P(f"  {t:<15} M {c['M'] / 1e10:.3f} +- {c['err'] / 1e10:.3f} (top {(c['M'] + c['err']) / 1e10:.3f}) hf {'Y' if c['halo_free'] else 'n'} | "
      + " | ".join(f"{f[:3]} {res[t][f]['word']:<6} {res[t][f]['delta']:+6.2f} (pt {res[t][f]['point_word']} {res[t][f]['point_delta']:+6.2f}, {res[t][f]['side']} {sh_} flip)"
                   for f, sh_ in ((f, res[t][f]['flip_shape']) for f in FOOTS)))

summ = {}
for f in FOOTS:
    hf = [t for t in ROWS if res[t]["halo_free"]]
    hp = [t for t in hf if res[t][f]["word"] == "PASSES"]
    hu = [t for t in hp if "_APO_" not in t]
    allp = [t for t in ROWS if res[t][f]["word"] == "PASSES"]
    summ[f] = dict(any_halo_free_passes=bool(hp), halo_free_passing=hp, undisputed_halo_free_passes=bool(hu), undisputed_passing=hu,
                   n_pass=len(allp), n_rows=len(ROWS), n_halo_free=len(hf))
    P(f"== [{f}] rows passing {len(allp)}/{len(ROWS)}; ANY HALO-FREE ROW PASSES: {'YES' if hp else 'NO'} {hp}; "
      f"UNDISPUTED (APO excluded): {'YES' if hu else 'NO'} {hu}")

# ------------------------------------------------------------------ Lean
L = ["/- MWC1: the Milky Way census bracket for G12 (MWC1_CRITERIA.md; run/mwc1_grade.out). decide only.",
     "Delta chi2 x 100 (G12 gap -900); masses x 1e-8 Msun. A row FAILS iff Delta <= -900 or an MWB1 row is excluded",
     "(excl = count) or the LFL1 vector reads PREDICTED HALO PREFERRED / BOTH EXCLUDED (rival = 1).",
     f"Controls {sum(CHK)}/{len(CHK)} pass (C0-C2, K0-K3, K6, MUTATE detected). Adopts nothing. -/", "namespace MWC1", ""]


def thm(name, prop):
    L.append(f"theorem {name} : {prop} := by decide")


def row_thm(name, d, x, rv, word):
    if word == "PASSES":
        thm(name + "_passes", f"(({d} : Int) > -900) ∧ ({x} = 0) ∧ ({rv} = 0)")
    else:
        thm(name + "_fails", f"(({d} : Int) ≤ -900) ∨ ({x} > 0) ∨ ({rv} > 0)")


lean_rows = {}
for t in ROWS:
    for f in FOOTS:
        r = g12(t)["G12"][f]
        d, x, rv = round(100 * r["delta"]), len(r["mwb1_excluded"]), int(r["lfl1_vector"] in ("PREDICTED HALO PREFERRED", "BOTH EXCLUDED"))
        lean_rows[f"{t}|{f}"] = (d, x, rv, r["word"])
        row_thm(f"{t.lower()}_{f[:3]}", d, x, rv, r["word"])
L.append("")
for k, v in flips.items():
    sh, f = k.split("|")
    sc = scan[k]
    for x in v["crossings"]:
        i = max(j for j in range(len(sc) - 1) if sc[j]["M"] <= x)
        a, b = sc[i], sc[i + 1]
        thm(f"flip_{sh}_{f[:3]}_{round(x / 1e8)}", f"((({round(100 * a['delta'])} : Int) + 900) * (({round(100 * b['delta'])} : Int) + 900) < 0) ∧ "
            f"({round(a['M'] / 1e8)} ≤ {round(x / 1e8)}) ∧ ({round(x / 1e8)} ≤ {round(b['M'] / 1e8)})")
L.append("")
thm("controls_all_pass", f"{sum(CHK)} = {len(CHK)}")
L += ["end MWC1", ""]
open(os.path.join(LANE, "MWC1.lean"), "w").write("\n".join(L))
hf_fail = [t for t in ROWS if res[t]["halo_free"] and res[t]["canonical"]["word"] == "FAILS"]
tm = hf_fail[0] if hf_fail else ROWS[0]
d, x, rv, w = lean_rows[f"{tm}|canonical"]
mut = f"theorem {tm.lower()}_can_passes : (({d} : Int) > -900) ∧ ({x} = 0) ∧ ({rv} = 0) := by decide"
open(os.path.join(LANE, "MWC1_MUTATE.lean"), "w").write(
    f"/- MWC1 MUTATE: one failing halo-free row negated: claims {tm} canonical PASSES. Must FAIL. -/\nnamespace MWC1M\n{mut}\nend MWC1M\n")
json.dump(dict(controls_pass=ctrl, checks=CHK, k3=k3, flips=flips, scan=scan, rows=res, summary=summ, lean_rows=lean_rows),
          open(os.path.join(HERE, "mwc1_grade.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "mwc1_grade.out"), "w").write("\n".join(LOG) + "\n")
