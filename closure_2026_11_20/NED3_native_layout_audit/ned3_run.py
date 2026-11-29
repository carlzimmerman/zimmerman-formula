#!/usr/bin/env python3
"""NED3 driver: native layouts, the three checks, the re-grade (FROZEN_CRITERIA.md sections 2-6).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.
Usage (from this folder; after ned3_shells.py):  nice -n 10 python3 ned3_run.py   -> ned3.out, ned3_results.json
"""
import os
import sys
import json
import math
import time
from fractions import Fraction

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np

import ned3_core as nc
from ned3_core import FOOTS, HERE, REPO, MSUN, KPC, MSPC3

T0 = time.time()
NED2 = HERE.parent / "NED2_second_law_mutation_search"
OUT = []
SPARC_RHO = [2.199575533957976e-4, 6.848609082207164e-4, 2.6484694225574483e-3]     # SLR2b's regime table (computed, N 175)
BETA_NORMS = {"low": 2.3e10, "central": 1.0e11, "high": 1.8e11}
MSUN_KPC3 = MSUN / KPC ** 3                                                         # kg/m^3 per Msun/kpc^3


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def parse(ks):
    return {t.split("^")[0]: float(Fraction(t.split("^")[1])) for t in ks.split()}


# ---------------------------------------------------------------- layouts
SPECS = {
    "REF": dict(kind="REF"),
    "N1": dict(kind="shell", dyn="N1", zi=10.0, sigma=0.1),
    "N2": dict(kind="shell", dyn="N2", zi=10.0, sigma=0.1),
    "WRONG": dict(kind="shell", dyn="N1", zi=10.0, sigma=0.1, rscale=2.0),
    "N1_zi30": dict(kind="shell", dyn="N1", zi=30.0, sigma=0.1),
    "N2_zi30": dict(kind="shell", dyn="N2", zi=30.0, sigma=0.1),
    "N1_s0.05": dict(kind="shell", dyn="N1", zi=10.0, sigma=0.05),
    "N1_s0.2": dict(kind="shell", dyn="N1", zi=10.0, sigma=0.2),
    "N2_s0.05": dict(kind="shell", dyn="N2", zi=10.0, sigma=0.05),
    "N2_s0.2": dict(kind="shell", dyn="N2", zi=10.0, sigma=0.2),
}
for _n, _v in BETA_NORMS.items():
    SPECS[f"M1_{_n}"] = dict(kind="measured", dyn="N1", zi=10.0, sigma=0.1, norm=_v)
    SPECS[f"M2_{_n}"] = dict(kind="measured", dyn="N2", zi=10.0, sigma=0.1, norm=_v)
GRADED = {"N1": ["N1"], "N2": ["N2"], "M1": [f"M1_{n}" for n in BETA_NORMS], "M2": [f"M2_{n}" for n in BETA_NORMS]}
REPORTED = ["N1_zi30", "N2_zi30", "N1_s0.05", "N1_s0.2", "N2_s0.05", "N2_s0.2"]


class Layout:
    def __init__(self, env, spec):
        self.env, self.spec = env, spec
        self._sh = {}

    def _shell(self, lM):
        if lM not in self._sh:
            sp = self.spec
            self._sh[lM] = np.load(HERE / "shells" / f"{sp['dyn']}_{self.env.f}_M{lM:g}_zi{sp['zi']:g}.npz")
        return self._sh[lM]

    def _from_shells(self, z, lM, r_kpc):
        sp = self.spec
        d = self._shell(lM)
        rq = np.asarray(r_kpc, float) / sp.get("rscale", 1.0)
        rs, no, mb = d[f"r_{z:g}"], d[f"norb_{z:g}"], d["m_b"]
        lq, lr, sg = np.log(rq), np.log(rs), sp["sigma"]
        rho = np.empty(len(rq))
        N = np.empty(len(rq))
        for i in range(0, len(rq), 500):
            K = np.exp(-0.5 * ((lq[i:i + 500, None] - lr[None, :]) / sg) ** 2) / (sg * math.sqrt(2 * math.pi))
            w = K @ mb
            rho[i:i + 500] = np.maximum(w, 1e-200) / (4 * math.pi * rq[i:i + 500] ** 3)      # floor: no exact zeros
            N[i:i + 500] = (K @ (mb * no)) / np.maximum(w, 1e-300)
        mean = float(d["rho_b_mean0"]) * (1 + z) ** 3
        return rho, rho / mean, N, mean                      # Msun/kpc^3, delta_b, orbits, mean density

    def fields(self, z, lM, r_kpc):
        e, sp = self.env, self.spec
        r_kpc = np.asarray(r_kpc, float)
        if sp["kind"] == "REF":
            db, incap = e.ref_delta_b(z, lM, r_kpc)
            return dict(rb=db * nc._RHOB05 * (1 + z) ** 3 * MSPC3 / e.rhoDE, db=db, No=e._hist_at(lM, r_kpc, z)["No"], incap=incap)
        rho, db, N, mean = self._from_shells(z, lM, r_kpc)
        if sp["kind"] == "measured" and z < 1.0:             # HGE1's beta model (measured, PROVISIONAL), Msun/kpc^3
            rho = sp["norm"] / e.beta_norm * (1 + (r_kpc / 5.0) ** 2) ** (-1.5 * 0.43)
            db = rho / mean
        return dict(rb=rho * MSUN_KPC3 / e.rhoDE, db=db, No=N, incap=np.ones(len(r_kpc), bool))


_RC = json.load(open(REPO / "fable52_push" / "FLD1_fold_reach" / "fld1_compare.json"))


def rc_cases(foot, own_mass):
    if not own_mass:
        return [(nc.ZRC, 10.45, None)]
    return [(w["z"], w["logM"], w["ratio_2.2"]) for w in _RC["footings"][foot]["RC100"]["worst"][:2]]


def build_env(foot, spec_id):
    env = nc.Env(foot)
    lay = Layout(env, SPECS[spec_id])
    rb, db, no = [], [], []
    for lM in (10.75, 11.0):
        rk = np.geomspace(30.0, env.kids_edges[lM], 40)
        fl = lay.fields(0.3, lM, rk)
        rb.append(fl["rb"]); db.append(fl["db"]); no.append(fl["No"])
    Lk = env.blk["kids"]["L"]
    for p, arr in (("rb", rb), ("db", db), ("No", no)):
        Lk[p] = np.broadcast_to(nc._l10(np.concatenate(arr)), (4, 80)).copy()
    cases = [("kids", 0.3, lM, None) for lM in (10.75, 10.9, 11.0)] + [("forest", z, 10.0, None) for z in (2.2, 2.5, 2.8)] \
        + [("rc", z, lM, ln) for z, lM, ln in rc_cases(foot, SPECS[spec_id]["kind"] != "REF")]
    out = []
    for kind, z, lM, line in cases:
        fg = np.unique(np.concatenate([np.geomspace(0.02, 3.0, 3000), [env.E1, env.E4, nc.G2RC] + ([line] if line else [])]))
        rk = fg * env.rfold(z, lM)
        st = env._state_at(10 ** lM * MSUN, rk * KPC, z)
        hi = env._hist_at(lM, rk, z)
        fl = lay.fields(z, lM, rk)
        d = dict(st, ts=hi["ts"], No=fl["No"], db=fl["db"], rb=fl["rb"])
        out.append(dict(kind=kind, z=z, lM=lM, f=fg, incap=fl["incap"], L=nc._L(d), line=line or nc.G2RC))
    env._surf_fine = out
    return env


def probes(env):
    d = {p: [] for p in nc.PRIMS}
    for Mb in (1e9, 1e10, 1e11):
        for rho in SPARC_RHO:
            r_kpc = (3 * Mb / (4 * math.pi * rho)) ** (1 / 3) / 1e3
            st = env._state_at(Mb * MSUN, np.array([r_kpc * KPC]), 0.0)
            for p in nc.STATE:
                d[p].append(float(st[p][0]))
            d["rb"].append(rho * MSPC3 / env.rhoDE)
            d["db"].append(rho / nc._RHOB05)
            d["ts"].append(env.t_full * nc.GYR * env.HDE)
            d["No"].append((env.rta(0.0, math.log10(Mb)) / r_kpc) ** 1.5 - 1.0)
    zg = np.linspace(0.0, 3.0, 301)
    return nc._L({p: np.array(v) for p, v in d.items()}), (env.frw(zg)["L"], zg)


def rset_table(env, key, lXc):
    """R_set of a STEP key at threshold lXc on every settled-surface case: (kind, z, lM, f, kpc)."""
    rows = []
    for c in env._surf_fine:
        lx = nc.logx(c["L"], key)
        soft = (lx >= lXc) & (c["incap"] if (set(key) & nc.DENS) else True)
        f = float(np.where(soft, c["f"], 0.0).max())
        rows.append([c["kind"], c["z"], c["lM"], round(f, 4), round(f * env.rfold(c["z"], c["lM"]), 1), round(float(c["line"]), 4)])
    return rows


CAL_LAYOUT = [("C3 K2-N", {"No": 1.0}, "STEP", "FAILS AT H7/H9"), ("C4 K3", {"db": 1.0}, "STEP", "FAILS AT H7/H9"),
              ("C5 K4", {"rb": -1.0}, "STEP", "FAILS AT H6")]
SIMPLE = [("db^2 rb^-1", {"rb": -1.0, "db": 2.0}), ("No^2 rb^-1", {"rb": -1.0, "No": 2.0})]


def task(args):
    """One (footing, layout) pair: every candidate under both standards, the calibration keys, the simplest members."""
    foot, spec_id, cands = args
    t0 = time.time()
    env = build_env(foot, spec_id)
    sp, t02 = probes(env)
    ceil = nc.MU_SPARC[foot]
    res = dict(foot=foot, spec=spec_id, rows={}, cal={}, simple={})
    for ks, form in cands:
        key = parse(ks)
        a = nc.grade(env, dict(key=key, form=form, fine=True, br_only=3, extra_soft=[(sp, ceil)], t02=t02), want_null=False)
        b = nc.grade(env, dict(key=key, form=form, fine=True, br_only=3), want_null=False)
        res["rows"][ks + "|" + form] = dict(audit_ff=a["first_fail"], audit_window=(a.get("window") or {}).get("ranges"),
                                            audit_mu=(a.get("window") or {}).get("mu_fac"), frozen_ff=b["first_fail"],
                                            frozen_window=(b.get("window") or {}).get("ranges"))
    for name, key, form, want in CAL_LAYOUT:
        g = nc.grade(env, dict(key=key, form=form, fine=True, br_only=3), want_null=False)
        res["cal"][name] = dict(label=g["label"], margin=g["margin"], want=want, ok=g["label"] == want)
    for name, key in SIMPLE:
        g = nc.grade(env, dict(key=key, form="STEP", fine=True, br_only=3, extra_soft=[(sp, ceil)], t02=t02), want_null=False)
        rg = (g.get("window") or {}).get("ranges")
        d = dict(ff=g["first_fail"], margin=g["margin"], window=rg, mu=(g.get("window") or {}).get("mu_fac"))
        if g["first_fail"] is None and rg:
            mid = 0.5 * (rg[0][0] + rg[0][1])
            d["lXc_mid"] = mid
            d["rset"] = rset_table(env, key, mid)
        res["simple"][name] = d
    res["wall_s"] = round(time.time() - t0, 1)
    return res


def mech(ks):
    has = lambda p: any(t.startswith(p + "^") for t in ks.split())
    return "mixed" if (has("db") and has("No")) else ("mechanism 1" if has("db") else ("mechanism 2" if has("No") else "other"))


def main():
    from multiprocessing import Pool
    crit = __import__("hashlib").sha256(open(HERE / "FROZEN_CRITERIA.md", "rb").read()).hexdigest()
    P(f"NED3 native-layout audit. criteria sha256 {crit} ({'equal to SEAL' if crit in open(HERE / 'SEAL.md').read() else 'DIFFERS FROM SEAL'}). "
      f"kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    aud = json.load(open(NED2 / "audit.json"))
    rows130 = [(r["key"], r["form"]) for r in aud["rows"]]
    set62 = {r["key"] + "|" + r["form"] for r in aud["rows"] if r["passes_audit_both"]}
    P(f"candidates: {len(rows130)} frozen survivors of NED2, of which {len(set62)} passed its audit pass on both footings")
    # ---- shell known answers
    ka = {}
    d = np.load(HERE / "shells" / "N1_canonical_M10.45_zi10.npz")
    fld = np.array(json.load(open(REPO / "fable52_push/FLD1_fold_reach/runs/hubble_canonical_M10.45_zi10_N2400.json"))["series"])
    n = min(len(fld), len(d["series"]))
    with np.errstate(all="ignore"):
        rel = np.abs(d["series"][:n, 2:4] / fld[:n, 2:4] - 1)
    ka["N1_vs_FLD1"] = dict(n_rows=[len(fld), len(d["series"])], max_rel=float(np.nanmax(np.where(fld[:n, 2:4] > 0, rel, 0.0))),
                            R_fold_end=[float(fld[-1, 2]), float(d["series"][-1, 2])], R_ta_end=[float(fld[-1, 3]), float(d["series"][-1, 3])])
    ka["N1_vs_FLD1"]["ok"] = bool(len(fld) == len(d["series"]) and ka["N1_vs_FLD1"]["max_rel"] <= 1e-6)
    g = json.load(open(REPO / "closure_2026_11_20/GCR1_gated_collapse_run/runs/canonical_z10_M10.5.json"))
    d2 = np.load(HERE / "shells" / "N2_canonical_M10.5_zi10.npz")
    rg = np.array(g["profile_r"]); sel = (rg >= 30) & (rg <= 1000)
    relp = np.abs(d2["profile_Mtot"][sel] / np.array(g["profile_Mtot"])[sel] - 1)
    ka["N2_vs_GCR1"] = dict(max_rel_Mtot_30_1000kpc=float(relp.max()), r_ta=[g["r_ta_now"], float(d2["r_ta_now"])],
                            ok=bool(relp.max() <= 0.02 and abs(float(d2["r_ta_now"]) / g["r_ta_now"] - 1) <= 0.01))
    for k, v in ka.items():
        P(f"shell check {k}: {'PASS' if v['ok'] else 'FAIL'} {json.dumps({a: b for a, b in v.items() if a != 'ok'})}")
    # ---- all (footing, layout) tasks on 8 processes
    order = ["REF", "WRONG"] + [s for b in GRADED.values() for s in b] + REPORTED
    tasks = [(f, s, rows130) for s in order for f in FOOTS]
    R = {}
    with Pool(8) as pool:
        for r in pool.imap_unordered(task, tasks):
            R[(r["foot"], r["spec"])] = r
            print(f"  done {r['spec']} {r['foot']} in {r['wall_s']} s", flush=True)
    # ---- parallel reproduces serial on a sample (N1 canonical, 12 formulas)
    samp = rows130[::11][:12]
    ser = task(("canonical", "N1", samp))
    same = all(ser["rows"][k + "|" + fm] == R[("canonical", "N1")]["rows"][k + "|" + fm] for k, fm in samp)
    P(f"parallel run reproduces a serial run on {len(samp)} formulas (N1, canonical): {same}")

    def passes(spec, std):                       # set of formulas with a window on both footings
        return {k for k in R[("canonical", spec)]["rows"]
                if all(R[(f, spec)]["rows"][k][std + "_ff"] is None for f in FOOTS)}

    def passes_foot(spec, std, f):
        return {k for k, v in R[(f, spec)]["rows"].items() if v[std + "_ff"] is None}
    # ---- K-REF
    ref = passes("REF", "audit")
    kref = ref == set62
    P(f"\nK-REF: the reference layout through this lane's interface and engine copy gives {len(ref)} formulas on both footings; "
      f"identical to NED2's 62: {kref}" + ("" if kref else f" (missing {sorted(set62 - ref)[:5]}, extra {sorted(ref - set62)[:5]})"))
    ref130 = passes("REF", "frozen")
    P(f"       frozen-gate standard on the fine grid, reference layout: {len(ref130)} of 130 on both footings (NED2's R + A: 83)")
    # ---- K-WRONG
    n1a, wra = passes("N1", "audit"), passes("WRONG", "audit")
    s1 = {n: R[("canonical", "N1")]["simple"][n]["window"] for n, _ in SIMPLE}
    sw = {n: R[("canonical", "WRONG")]["simple"][n]["window"] for n, _ in SIMPLE}
    kwrong = (n1a != wra) or (s1 != sw)
    P(f"K-WRONG: N1 with every radius doubled: {len(wra)} of the 62-set formulas pass against {len(n1a & set62)} for N1 "
      f"(of 130: {len(wra)} vs {len(n1a)}); simplest members' windows (canonical) N1 {s1} / doubled {sw}; the answer changes: {kwrong}")
    # ---- K-CAL
    P("\nK-CAL: calibration keys that read the layout (label; margin in dex), canonical / alt")
    kcal = True
    cal = {}
    for b, specs in GRADED.items():
        for s in specs:
            for name, _, _, want in CAL_LAYOUT:
                c, a = R[("canonical", s)]["cal"][name], R[("alt", s)]["cal"][name]
                ok = c["ok"] and a["ok"]
                kcal &= ok
                cal[f"{s}|{name}"] = dict(canonical=c, alt=a, ok=ok)
                P(f"  {s:11s} {name}: {c['label']} [{c['margin']:+.3f}] / {a['label']} [{a['margin']:+.3f}]  (hand: {want}) -> "
                  f"{'as before' if ok else 'CHANGED'}")
    old = {r["id"]: r for r in json.load(open(NED2 / "calibration.json"))["rows"]}
    x14 = json.load(open(REPO / "rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion_results.json"))["classes"]["C1"]["FT_window"]
    stat = [("C1", {}, "ONE", None), ("C2", {}, "ONE", "x14"), ("C6", {"Pi": 1.0}, "E", None), ("C7a", {"Pi": 1.0}, "P1", None),
            ("C7b", {"Pi": 1.0}, "PH", None), ("C8", {"Pi": 3.0}, "E", None), ("C10", {"Pi": 1.0}, "FERMI", None)]
    same_state = True
    envs_n1 = {f: build_env(f, "N1") for f in FOOTS}
    for cid, key, form, extra in stat:
        labs = []
        for f in FOOTS:
            c = dict(key=key, form=form)
            if extra:
                c["mu_list"] = [0.1 * math.sqrt(x14["beta_max"]["mu_0.1"] / x14["beta_min_conservative(M-1=x)"][f])]
            gq = nc.grade(envs_n1[f], c, full=(cid == "C2"), want_null=False)
            labs.append((gq["label"], (gq.get("window") or {}).get("ranges")))
            same_state &= (gq["label"] == old[cid][f]["label"]) and ((gq.get("window") or {}).get("ranges") == (old[cid][f].get("window") or {}).get("ranges"))
        P(f"  state-only {cid}: {labs[0][0]} {labs[0][1] or ''} / {labs[1][0]} {labs[1][1] or ''}")
    P(f"  the seven keys that read no layout field are unchanged from NED2's calibration: {same_state}")
    P(f"K-CAL as a whole: {'every label as before' if (kcal and same_state) else 'THE NATIVE LAYOUT CHANGES THE CALIBRATION (see the rows marked CHANGED)'}")
    # ---- the re-grade
    P("\n=== re-grade: formulas with a non-empty window on both footings ===")
    P("layout | of the 62 (audit standard) | of the 130 (audit standard) | of the 130 (frozen gates, fine grid)")
    tab = {}
    for s in order:
        a, fz = passes(s, "audit"), passes(s, "frozen")
        tab[s] = dict(audit62=len(a & set62), audit130=len(a), frozen130=len(fz),
                      per_foot={f: len(passes_foot(s, "audit", f) & set62) for f in FOOTS})
        P(f"{s:11s} | {tab[s]['audit62']} (c {tab[s]['per_foot']['canonical']}, a {tab[s]['per_foot']['alt']}) | {tab[s]['audit130']} | {tab[s]['frozen130']}")
    # graded brackets: a bracket passes a formula on a footing if any of its layouts gives a window
    def br_pass(b, k, f, pool_=None):
        return any(R[(f, s)]["rows"][k]["audit_ff"] is None for s in GRADED[b])
    P("\n=== per mechanism (the 62-set; audit standard; NATIVE FIELDS, BORROWED LINES) ===")
    verdict = {}
    for m in ("mechanism 1", "mechanism 2", "mixed"):
        ks = sorted(k for k in set62 if mech(k.split("|")[0]) == m)
        verdict[m] = {}
        for f in FOOTS:
            per = {b: [k for k in ks if br_pass(b, k, f)] for b in GRADED}
            all4 = [k for k in ks if all(br_pass(b, k, f) for b in GRADED)]
            some = [k for k in ks if any(br_pass(b, k, f) for b in GRADED)]
            word = "SURVIVES THE NATIVE LAYOUT" if all4 else ("FRAGILE" if some else "KILLED")
            verdict[m][f] = dict(n=len(ks), per_bracket={b: len(v) for b, v in per.items()}, all_four=all4, some=len(some), word=word)
            P(f"{m} [{f}]: {len(ks)} formulas; with a window in N1 {len(per['N1'])}, N2 {len(per['N2'])}, M1 {len(per['M1'])}, "
              f"M2 {len(per['M2'])}; in all four {len(all4)} -> {word}")
        if verdict[m]["canonical"]["all_four"]:
            P(f"   in all four on canonical: {verdict[m]['canonical']['all_four'][:12]}")
    P("\n=== the simplest members (STEP): window for log10 X_c, per layout, canonical / alt ===")
    simp = {}
    for name, _ in SIMPLE:
        simp[name] = {}
        for s in order[2:]:
            c, a = R[("canonical", s)]["simple"][name], R[("alt", s)]["simple"][name]
            simp[name][s] = dict(canonical=c, alt=a)
            P(f"{name:11s} {s:11s}: {c['window'] if c['ff'] is None else 'none (fails ' + str(c['ff']) + ')'} / "
              f"{a['window'] if a['ff'] is None else 'none (fails ' + str(a['ff']) + ')'}")
        for b in GRADED:
            okc = any(R[("canonical", s)]["simple"][name]["ff"] is None for s in GRADED[b])
            oka = any(R[("alt", s)]["simple"][name]["ff"] is None for s in GRADED[b])
            simp[name][b + "_bracket"] = [okc, oka]
        P(f"   {name}: survives every graded bracket: canonical {all(simp[name][b + '_bracket'][0] for b in GRADED)}, "
          f"alt {all(simp[name][b + '_bracket'][1] for b in GRADED)}")
    P("\n=== R_set of the simplest members at the window's centre (kind z logM: R_set/R_fold [line] = kpc), canonical ===")
    for name, _ in SIMPLE:
        for s in ["REF", "N1", "N2", "M1_central", "M2_central"]:
            c = R[("canonical", s)]["simple"][name]
            if "rset" in c:
                P(f"{name} {s} (log10 X_c {c['lXc_mid']:.3f}): " + "; ".join(f"{k} {z:g} {lM:g}: {f_:.3f} [{ln:.3f}] = {kp:g}" for k, z, lM, f_, kp, ln in c["rset"]))
            else:
                P(f"{name} {s}: no window (fails {c['ff']}, margin {c['margin']})")
    res = dict(criteria_sha256=crit, shell_checks=ka, K_REF=dict(ok=bool(kref), n=len(ref), frozen130=len(ref130)),
               K_WRONG=dict(ok=bool(kwrong), n_wrong=len(wra), n_N1=len(n1a), simple_N1=s1, simple_wrong=sw),
               K_CAL=dict(layout_keys=cal, ok=bool(kcal), state_only_unchanged=bool(same_state)), parallel_equals_serial=bool(same),
               table=tab, verdict=verdict, simple=simp,
               rows={f"{f}|{s}": R[(f, s)]["rows"] for (f, s) in R}, wall_s=round(time.time() - T0, 1))
    json.dump(res, open(HERE / "ned3_results.json", "w"), indent=1, default=float)
    P(f"\nwall {res['wall_s']} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    open(HERE / "ned3.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
