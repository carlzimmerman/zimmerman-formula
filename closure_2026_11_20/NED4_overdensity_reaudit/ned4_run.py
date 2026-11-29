#!/usr/bin/env python3
"""NED4 driver: convergence and noise, the turnaround gate, the re-grade of K3, mechanism 1 and the No^3 / rb remnant
(FROZEN_CRITERIA.md sections 1-5).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.
Usage (from this folder; after ned4_shells.py):  nice -n 10 python3 ned4_run.py   -> ned4.out, ned4_results.json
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

import ned4_core as nc
from ned4_core import FOOTS, HERE, REPO, MSUN, KPC, MSPC3

T0 = time.time()
NED2 = HERE.parent / "NED2_second_law_mutation_search"
NED3 = HERE.parent / "NED3_native_layout_audit"
OUT = []
SPARC_RHO = [2.199575533957976e-4, 6.848609082207164e-4, 2.6484694225574483e-3]
NORMS = {"low": 2.3e10, "central": 1.0e11, "high": 1.8e11}
MSUN_KPC3 = MSUN / KPC ** 3
TAS = ("none", "1.0", "0.9")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def parse(ks):
    return {t.split("^")[0]: float(Fraction(t.split("^")[1])) for t in ks.split()}


# ---------------------------------------------------------------- layouts
N1V = {"base": dict(src="N1", zi=10.0, sigma=0.1), "s0.05": dict(src="N1", zi=10.0, sigma=0.05),
       "s0.2": dict(src="N1", zi=10.0, sigma=0.2), "zi30": dict(src="N1", zi=30.0, sigma=0.1),
       "half": dict(src="N1H", sigma=0.1)}
N2V = {"L0": dict(src="N2L", level=0, sigma=0.1), "L1": dict(src="N2L", level=1, sigma=0.1), "L2": dict(src="N2L", level=2, sigma=0.1)}
SPECS = {"REF": dict(kind="REF"), "WRONG": dict(kind="shell", rscale=2.0, **N1V["base"])}
for _k, _v in N1V.items():
    SPECS[f"N1@{_k}"] = dict(kind="shell", **_v)
    for _n, _m in NORMS.items():
        SPECS[f"M1_{_n}@{_k}"] = dict(kind="measured", norm=_m, **_v)
for _k, _v in N2V.items():
    SPECS[f"N2@{_k}"] = dict(kind="shell", **_v)
    if _k != "L0":
        for _n, _m in NORMS.items():
            SPECS[f"M2_{_n}@{_k}"] = dict(kind="measured", norm=_m, **_v)
BASE = {"N1": "base", "N2": "L2", "M1": "base", "M2": "L2"}
VARS = {"N1": ["s0.05", "s0.2", "zi30", "half"], "N2": ["L1"], "M1": ["s0.05", "s0.2", "zi30", "half"], "M2": ["L1"]}


def shell_file(sp, foot, lM):
    if sp["src"] == "N1":
        return NED3 / "shells" / f"N1_{foot}_M{lM:g}_zi{sp['zi']:g}.npz"
    if sp["src"] == "N1H":
        return HERE / "shells" / f"N1H_{foot}_M{lM:g}.npz"
    return HERE / "shells" / f"N2L{sp['level']}_{foot}_M{lM:g}.npz"


class Layout:
    def __init__(self, env, spec):
        self.env, self.spec, self._sh = env, spec, {}

    def _shell(self, lM):
        if lM not in self._sh:
            self._sh[lM] = np.load(shell_file(self.spec, self.env.f, lM))
        return self._sh[lM]

    def rta(self, lM, z=0.3):
        d, sp = self._shell(lM), self.spec
        if sp["src"] == "N2L":
            v = float(d[f"rta_{z:g}"])
        else:
            s = d["series"]
            o = np.argsort(s[:, 1])
            v = float(np.interp(z, s[o, 1], s[o, 3]))
        return v * sp.get("rscale", 1.0)

    def _from_shells(self, z, lM, r_kpc):
        sp = self.spec
        d = self._shell(lM)
        rq = np.asarray(r_kpc, float) / sp.get("rscale", 1.0)
        rs, no, mb = d[f"r_{z:g}"], d[f"norb_{z:g}"], d["m_b"]
        lq, lr, sg = np.log(rq), np.log(rs), sp["sigma"]
        rho, N = np.empty(len(rq)), np.empty(len(rq))
        ch = max(50, int(2.0e6 // len(rs)))
        for i in range(0, len(rq), ch):
            K = np.exp(-0.5 * ((lq[i:i + ch, None] - lr[None, :]) / sg) ** 2) / (sg * math.sqrt(2 * math.pi))
            w = K @ mb
            rho[i:i + ch] = np.maximum(w, 1e-200) / (4 * math.pi * rq[i:i + ch] ** 3)
            N[i:i + ch] = (K @ (mb * no)) / np.maximum(w, 1e-300)
        mean = float(d["rho_b_mean0"]) * (1 + z) ** 3
        return rho, rho / mean, N, mean

    def fields(self, z, lM, r_kpc):
        e, sp = self.env, self.spec
        r_kpc = np.asarray(r_kpc, float)
        if sp["kind"] == "REF":
            db, incap = e.ref_delta_b(z, lM, r_kpc)
            return dict(rb=db * nc._RHOB05 * (1 + z) ** 3 * MSPC3 / e.rhoDE, db=db, No=e._hist_at(lM, r_kpc, z)["No"], incap=incap)
        rho, db, N, mean = self._from_shells(z, lM, r_kpc)
        if sp["kind"] == "measured" and z < 1.0:
            rho = sp["norm"] / e.beta_norm * (1 + (r_kpc / 5.0) ** 2) ** (-1.5 * 0.43)
            db = rho / mean
        return dict(rb=rho * MSUN_KPC3 / e.rhoDE, db=db, No=N, incap=np.ones(len(r_kpc), bool))


_RC = json.load(open(REPO / "fable52_push" / "FLD1_fold_reach" / "fld1_compare.json"))


def build_env(foot, spec_id):
    env = nc.Env(foot)
    sp = SPECS[spec_id]
    lay = Layout(env, sp)
    rb, db, no = [], [], []
    for lM in (10.75, 11.0):
        fl = lay.fields(0.3, lM, np.geomspace(30.0, env.kids_edges[lM], 40))
        rb.append(fl["rb"]); db.append(fl["db"]); no.append(fl["No"])
    Lk = env.blk["kids"]["L"]
    for p, arr in (("rb", rb), ("db", db), ("No", no)):
        Lk[p] = np.broadcast_to(nc._l10(np.concatenate(arr)), (4, 80)).copy()
    rcs = [(nc.ZRC, 10.45, None)] if sp["kind"] == "REF" else [(w["z"], w["logM"], w["ratio_2.2"]) for w in _RC["footings"][foot]["RC100"]["worst"][:2]]
    cases = [("kids", 0.3, lM, None) for lM in (10.75, 10.9, 11.0)] + [("forest", z, 10.0, None) for z in (2.2, 2.5, 2.8)] \
        + [("rc", z, lM, ln) for z, lM, ln in rcs]
    out = []
    for kind, z, lM, line in cases:
        fg = np.unique(np.concatenate([np.geomspace(0.02, 3.0, 3000), [env.E1, env.E4, nc.G2RC] + ([line] if line else [])]))
        rk = fg * env.rfold(z, lM)
        st = env._state_at(10 ** lM * MSUN, rk * KPC, z)
        hi = env._hist_at(lM, rk, z)
        fl = lay.fields(z, lM, rk)
        c = dict(kind=kind, z=z, lM=lM, f=fg, incap=fl["incap"], L=nc._L(dict(st, ts=hi["ts"], No=fl["No"], db=fl["db"], rb=fl["rb"])),
                 line=line or nc.G2RC)
        if kind == "kids" and sp["kind"] != "REF":
            c["rta_f"] = lay.rta(lM) / env.rfold(z, lM)
        out.append(c)
    env._surf_fine = out
    env._lay = lay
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


def grade_two_pass(env, key, form, std):
    """Coarse pass (0.1 dex in X_c), then a pass refined to 0.005 dex around each best coarse threshold."""
    g = nc.grade(env, dict(key=key, form=form, **std), want_null=False)
    out = dict(label=g["label"], ff=g["first_fail"], surf=g.get("surf", {}))
    cen = sorted({round(v["lXc"], 3) for v in out["surf"].values() if v.get("margin") is not None and np.isfinite(v["lXc"])})
    if cen:
        grid = np.unique(np.round(np.concatenate([np.arange(c - 0.3, c + 0.3001, 0.005) for c in cen]), 4))
        g2 = nc.grade(env, dict(key=key, form=form, lxc=grid, **std), want_null=False)
        for k, v in g2.get("surf", {}).items():
            if v.get("margin") is not None and (out["surf"][k].get("margin") is None or v["margin"] >= out["surf"][k]["margin"]):
                out["surf"][k] = v
    return out


def task(args):
    foot, spec_id, forms, full130 = args
    t0 = time.time()
    env = build_env(foot, spec_id)
    sp, t02 = probes(env)
    std = dict(fine=True, br_only=3, extra_soft=[(sp, nc.MU_SPARC[foot])], t02=t02)
    res = dict(foot=foot, spec=spec_id, rows={}, ref={}, win={}, rta_f=[c.get("rta_f") for c in env._surf_fine if c["kind"] == "kids"])
    for ks, form in forms:
        res["rows"][ks + "|" + form] = grade_two_pass(env, parse(ks), form, std)
    for ks, form in full130:                              # K-REF only: NED3's standard, default grid
        a = nc.grade(env, dict(key=parse(ks), form=form, **std), want_null=False)
        res["ref"][ks + "|" + form] = a["first_fail"]
    if spec_id.split("@")[-1] in ("base", "L2") or spec_id in ("REF", "WRONG"):
        for ks in ("db^1", "rb^-1 db^2", "rb^-1 No^3"):   # windows of the simplest members on a 0.005 grid
            r0 = res["rows"].get(ks + "|STEP")
            if not r0:
                continue
            for ta in ("none", "1.0"):
                s0 = r0["surf"].get(ta)
                if s0 is None or s0.get("margin") is None:
                    res["win"][f"{ks}|{ta}"] = None
                    continue
                grid = np.round(np.arange(s0["lXc"] - 1.2, s0["lXc"] + 1.2001, 0.005), 4)
                g = nc.grade(env, dict(key=parse(ks), form="STEP", lxc=grid, ta=(None if ta == "none" else 1.0), **std), want_null=False)
                res["win"][f"{ks}|{ta}"] = (g.get("window") or {}).get("ranges") if g["first_fail"] is None else None
    res["wall_s"] = round(time.time() - t0, 1)
    return res


def status(mb, mv):
    """PASS / FAIL / UNDECIDED of a base margin against its variants; also returns the noise."""
    if mb is None and all(v is None for v in mv):
        return "FAIL", None
    if mb is None or any(v is None for v in mv):
        return "UNDECIDED", None
    n = max(abs(v - mb) for v in mv) if mv else 0.0
    return ("PASS" if mb > n else ("FAIL" if mb < -n else "UNDECIDED")), n


def main():
    from multiprocessing import Pool
    import hashlib
    crit = hashlib.sha256(open(HERE / "FROZEN_CRITERIA.md", "rb").read()).hexdigest()
    P(f"NED4 overdensity re-audit. criteria sha256 {crit} ({'equal to SEAL' if crit in open(HERE / 'SEAL.md').read() else 'DIFFERS FROM SEAL'}). "
      f"kappa = 1/2 FITTED; not theory closed. Adopts nothing. NATIVE FIELDS, BORROWED LINES.")
    RES = dict(criteria_sha256=crit)
    # ---------------- 1. noise first: N2 ladder, GCR1, N1 half step
    g = json.load(open(REPO / "closure_2026_11_20/GCR1_gated_collapse_run/runs/canonical_z10_M10.5.json"))
    rg = np.array(g["profile_r"]); sel = (rg >= 30) & (rg <= 1000); gp = np.array(g["profile_Mtot"])
    L = {lv: np.load(HERE / "shells" / f"N2L{lv}_canonical_M10.5.npz") for lv in (0, 1, 2)}
    cv = {}
    for a, b in ((0, 1), (1, 2)):
        rel = np.abs(L[b]["profile_Mtot"][sel] / L[a]["profile_Mtot"][sel] - 1)
        cv[f"L{a}-L{b}"] = dict(max=float(rel.max()), median=float(np.median(rel)), frac_above_1pct=float((rel > 0.01).mean()))
    conv = "L1" if cv["L0-L1"]["max"] <= 0.01 else ("L2" if cv["L1-L2"]["max"] <= 0.01 else None)
    seq = np.load(HERE / "shells" / "N2seq_canonical_M10.5.npz")
    ga = float(np.abs(seq["profile_Mtot"] / gp - 1).max())
    gb = {f"L{lv}": dict(max=float(np.abs(L[lv]["profile_Mtot"][sel] / gp[sel] - 1).max()),
                         median=float(np.median(np.abs(L[lv]["profile_Mtot"][sel] / gp[sel] - 1)))) for lv in (0, 1, 2)}
    P("\n=== 1. noise first ===")
    for k, v in cv.items():
        P(f"N2 ladder {k} (log M_b 10.5, canonical, z 0, M_tot(<r) at 30-1000 kpc): max {v['max'] * 100:.2f} %, median "
          f"{v['median'] * 100:.2f} %, radii above 1 %: {v['frac_above_1pct'] * 100:.0f} %  -> {'meets' if v['max'] <= 0.01 else 'MISSES'} the 1 % line")
    P(f"N2 convergence: {'CONVERGED AT 1 % at ' + conv if conv else 'NOT CONVERGED AT 1 % at these levels (the frozen line fails); L2 used, noise from L1 against L2'}")
    P(f"N2 against GCR1 (a) own stop list, level L0: max difference {ga:.2e} (line 1e-9) -> {'PASS' if ga <= 1e-9 else 'FAIL'}; steps {int(seq['steps'])} (stored {g['steps']})")
    P("N2 against GCR1 (b) stored profile vs each level: " + "; ".join(f"{k} max {v['max'] * 100:.2f} %, median {v['median'] * 100:.2f} %" for k, v in gb.items())
      + f" -> level used (L2) {'meets' if gb['L2']['max'] <= 0.01 else 'MISSES'} the 1 % line")
    fld = np.array(json.load(open(REPO / "fable52_push/FLD1_fold_reach/runs/hubble_canonical_M10.45_zi10_N2400.json"))["series"])
    h = np.load(HERE / "shells" / "N1H_canonical_M10.45.npz")["series"]
    zz = np.linspace(0.0, 3.0, 61)
    o1, o2 = np.argsort(fld[:, 1]), np.argsort(h[:, 1])
    n1n = {nm: float(np.max(np.abs(np.interp(zz, h[o2, 1], h[o2, c]) / np.interp(zz, fld[o1, 1], fld[o1, c]) - 1))) for nm, c in (("R_fold", 2), ("R_ta", 3))}
    P(f"N1 half step against FLD1's stored series (log M_b 10.45, canonical, z <= 3): R_fold within {n1n['R_fold'] * 100:.2f} %, R_ta within "
      f"{n1n['R_ta'] * 100:.2f} % (line 2 %) -> {'PASS' if max(n1n.values()) <= 0.02 else 'FAIL'}")
    RES["noise_first"] = dict(n2_ladder=cv, converged_level=conv, gcr1_own_sequence=ga, gcr1_vs_levels=gb, n1_half_vs_fld1=n1n)
    # ---------------- formulas
    aud = json.load(open(NED2 / "audit.json"))
    rows130 = [(r["key"], r["form"]) for r in aud["rows"]]
    set62 = {r["key"] + "|" + r["form"] for r in aud["rows"] if r["passes_audit_both"]}
    has = lambda ks, p: any(t.startswith(p + "^") for t in ks.split())
    K3 = [(f"db^{e}", fm) for e in ("1/2", "1", "2", "3") for fm in nc.FORMS]
    M1F = sorted(tuple(k.split("|")) for k in set62 if has(k.split("|")[0], "db") and not has(k.split("|")[0], "No"))
    REM = [("rb^-1 No^3", fm) for fm in nc.FORMS]
    CAL = [("No^1", "STEP"), ("rb^-1", "STEP")]
    forms = K3 + M1F + REM + CAL
    P(f"\nformulas: K3 {len(K3)}, mechanism 1 {len(M1F)}, mechanism-2 remnant {len(REM)}, calibration keys {len(CAL)}")
    tasks = [(f, s, forms, rows130 if s == "REF" else []) for s in SPECS for f in FOOTS]
    R = {}
    with Pool(8) as pool:
        for r in pool.imap_unordered(task, tasks):
            R[(r["foot"], r["spec"])] = r
            print(f"  done {r['spec']} {r['foot']} in {r['wall_s']} s", flush=True)
    samp = forms[::9][:6]
    ser = task(("canonical", "N1@base", samp, []))
    same = all(ser["rows"][k + "|" + fm] == R[("canonical", "N1@base")]["rows"][k + "|" + fm] for k, fm in samp)
    P(f"parallel run reproduces a serial run on {len(samp)} formulas (N1, canonical): {same}")
    # smoothed gas density, level against level, at every probe between 0.3 and 3 R_fold (reported)
    dens = {}
    for f in FOOTS:
        e = nc.Env(f)
        lays = {k: Layout(e, SPECS[f"N2@{k}"]) for k in N2V}
        lays.update({"N1b": Layout(e, SPECS["N1@base"]), "N1h": Layout(e, SPECS["N1@half"])})
        acc = {"L0-L1": [], "L1-L2": [], "N1 half step": []}
        for z, lM in [(0.3, 10.75), (0.3, 10.9), (0.3, 11.0), (2.2, 10.0), (2.5, 10.0), (2.8, 10.0), (2.29, 10.19), (2.45, 9.88)]:
            rk = np.geomspace(0.3, 3.0, 200) * e.rfold(z, lM)
            d = {k: lay.fields(z, lM, rk)["db"] for k, lay in lays.items()}
            acc["L0-L1"].append(np.abs(d["L1"] / d["L0"] - 1)); acc["L1-L2"].append(np.abs(d["L2"] / d["L1"] - 1))
            acc["N1 half step"].append(np.abs(d["N1h"] / d["N1b"] - 1))
        dens[f] = {k: dict(max=float(np.max(v)), median=float(np.median(np.concatenate(v)))) for k, v in acc.items()}
        P(f"smoothed gas density at the probes, 0.3-3 R_fold [{f}]: " + "; ".join(f"{k}: max {v['max'] * 100:.1f} %, median {v['median'] * 100:.2f} %" for k, v in dens[f].items()))
    RES["smoothed_density_noise"] = dens
    P("R_ta / R_fold at z 0.3 (log M_b 10.75, 10.9, 11.0), canonical: " + "; ".join(
        f"{s} {[round(x, 3) for x in R[('canonical', s)]['rta_f']]}" for s in ("N1@base", "N1@half", "N1@zi30", "N2@L1", "N2@L2")))
    # ---------------- checks
    ref = {k for k, v in R[("canonical", "REF")]["ref"].items() if v is None and R[("alt", "REF")]["ref"][k] is None}
    kref = ref == set62
    P(f"\n=== checks ===\nK-REF: the reference layout through this lane's engine copy gives {len(ref)} formulas on both footings; identical to NED2's 62: {kref}")

    def marg(f, br, key, ta, var=None):
        v = var or BASE[br]
        if br in ("N1", "N2"):
            return R[(f, f"{br}@{v}")]["rows"][key]["surf"].get(ta, {}).get("margin")
        ms = [R[(f, f"{br}_{n}@{v}")]["rows"][key]["surf"].get(ta, {}).get("margin") for n in NORMS]
        ms = [m for m in ms if m is not None]
        return max(ms) if ms else None

    def stat(f, br, key, ta):
        return status(marg(f, br, key, ta), [marg(f, br, key, ta, v) for v in VARS[br]])
    wr = {k: R[("canonical", "WRONG")]["rows"][k]["surf"].get("none", {}).get("margin") for k in ("db^1|STEP", "rb^-1 db^2|STEP")}
    n1 = {k: marg("canonical", "N1", k, "none") for k in wr}
    kwrong = any((wr[k] is None) != (n1[k] is None) or (wr[k] is not None and abs(wr[k] - n1[k]) > 1e-3) for k in wr)
    P(f"K-WRONG: N1 with every radius doubled: surface margins (canonical, no TA) {({k: (None if v is None else round(v, 3)) for k, v in wr.items()})} "
      f"against N1 {({k: (None if v is None else round(v, 3)) for k, v in n1.items()})}; the answer changes: {kwrong}")
    P("K-CAL (no TA): label in the base layout; surface margin and noise in dex of radius; canonical / alt")
    cal = {}
    for ks, fm, want in (("No^1", "STEP", "FAILS AT H7/H9"), ("rb^-1", "STEP", "FAILS AT H6")):
        key = ks + "|" + fm
        for br in BASE:
            cell = []
            for f in FOOTS:
                spec = f"{br}@{BASE[br]}" if br in ("N1", "N2") else f"{br}_central@{BASE[br]}"
                lab = R[(f, spec)]["rows"][key]["label"]
                st, n = stat(f, br, key, "none")
                m = marg(f, br, key, "none")
                cell.append(dict(label=lab, margin=m, noise=n, status=st))
            cal[f"{key}|{br}"] = cell
            P(f"  {ks} {br}: " + " / ".join(f"{c['label']} [margin {('none' if c['margin'] is None else format(c['margin'], '+.3f'))}, noise "
                                         f"{('-' if c['noise'] is None else format(c['noise'], '.3f'))}: {c['status']}]" for c in cell) + f"  (hand: {want})")
    old = {r["id"]: r for r in json.load(open(NED2 / "calibration.json"))["rows"]}
    x14 = json.load(open(REPO / "rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion_results.json"))["classes"]["C1"]["FT_window"]
    same_state = True
    envs = {f: build_env(f, "N1@base") for f in FOOTS}
    for cid, key, form, extra in [("C1", {}, "ONE", None), ("C2", {}, "ONE", "x14"), ("C6", {"Pi": 1.0}, "E", None), ("C7a", {"Pi": 1.0}, "P1", None),
                                  ("C7b", {"Pi": 1.0}, "PH", None), ("C8", {"Pi": 3.0}, "E", None), ("C10", {"Pi": 1.0}, "FERMI", None)]:
        for f in FOOTS:
            c = dict(key=key, form=form)
            if extra:
                c["mu_list"] = [0.1 * math.sqrt(x14["beta_max"]["mu_0.1"] / x14["beta_min_conservative(M-1=x)"][f])]
            gq = nc.grade(envs[f], c, full=(cid == "C2"), want_null=False)
            same_state &= (gq["label"] == old[cid][f]["label"]) and ((gq.get("window") or {}).get("ranges") == (old[cid][f].get("window") or {}).get("ranges"))
    P(f"  the seven keys that read no layout field are unchanged from NED2's calibration: {same_state}")
    RES["checks"] = dict(K_REF=bool(kref), K_WRONG=bool(kwrong), K_CAL=cal, state_only_unchanged=bool(same_state), parallel_equals_serial=bool(same))
    # ---------------- the re-grade
    groups = {"K3 (delta_b alone)": K3, "mechanism 1": M1F, "mechanism-2 remnant (No^3 / rb)": REM}
    verdict, table = {}, {}
    P("\n=== re-grade: status per bracket (PASS / UNDECIDED / FAIL counts over the group's formulas), canonical / alt ===")
    for gname, fl in groups.items():
        verdict[gname] = {}
        for ta in TAS:
            verdict[gname][ta] = {}
            for f in FOOTS:
                per = {}
                for ks, fm in fl:
                    key = ks + "|" + fm
                    per[key] = {br: stat(f, br, key, ta) for br in BASE}
                    table[f"{gname}|{ta}|{f}|{key}"] = {br: dict(status=per[key][br][0], noise=per[key][br][1], margin=marg(f, br, key, ta)) for br in BASE}
                st = {k: [v[br][0] for br in BASE] for k, v in per.items()}
                if any(all(x == "PASS" for x in s) for s in st.values()):
                    word = "SURVIVES"
                elif all(all(x == "FAIL" for x in s) for s in st.values()):
                    word = "KILLED"
                elif any("FAIL" not in s for s in st.values()):
                    word = "UNDECIDED"
                else:
                    word = "FRAGILE"
                cnt = {br: [sum(1 for s in st.values() if s[i] == w) for w in ("PASS", "UNDECIDED", "FAIL")] for i, br in enumerate(BASE)}
                verdict[gname][ta][f] = dict(word=word, counts=cnt, all_four_pass=[k for k, s in st.items() if all(x == "PASS" for x in s)],
                                             no_fail=[k for k, s in st.items() if "FAIL" not in s])
        for ta in TAS:
            c, a = verdict[gname][ta]["canonical"], verdict[gname][ta]["alt"]
            P(f"{gname} [{'no TA' if ta == 'none' else 'TA at ' + ta + ' R_ta'}]: " + "; ".join(f"{br} {c['counts'][br]} / {a['counts'][br]}" for br in BASE)
              + f" -> {c['word']} / {a['word']} (PASS in all four: {len(c['all_four_pass'])} / {len(a['all_four_pass'])})")
    P("\n=== the simplest members: surface margin [noise] in dex of radius and status, per bracket, canonical / alt ===")
    for key in ("db^1|STEP", "rb^-1 db^2|STEP", "rb^-1 No^3|STEP"):
        gname = [g_ for g_, fl in groups.items() if tuple(key.split("|")) in [tuple(x) for x in fl]][0]
        for ta in ("none", "1.0", "0.9"):
            cells = []
            for br in BASE:
                t = [table[f"{gname}|{ta}|{f}|{key}"][br] for f in FOOTS]
                cells.append(f"{br} " + " / ".join(f"{('none' if x['margin'] is None else format(x['margin'], '+.3f'))} [{('-' if x['noise'] is None else format(x['noise'], '.3f'))}] {x['status'][:4]}" for x in t))
            P(f"{key} [{'no TA' if ta == 'none' else 'TA ' + ta}]: " + "; ".join(cells))
    P("\n=== windows for log10 X_c of the simplest members (0.005 dex grid), base layouts, canonical / alt ===")
    wins = {}
    for ks in ("db^1", "rb^-1 db^2", "rb^-1 No^3"):
        for ta in ("none", "1.0"):
            row = []
            for s in ("N1@base", "N2@L2", "M1_low@base", "M1_central@base", "M1_high@base", "M2_low@L2", "M2_central@L2", "M2_high@L2"):
                w = [R[(f, s)]["win"].get(f"{ks}|{ta}") for f in FOOTS]
                wins[f"{ks}|{ta}|{s}"] = w
                row.append(f"{s} {w[0]} / {w[1]}")
            P(f"{ks} STEP [{'no TA' if ta == 'none' else 'with TA'}]: " + "; ".join(row))
    RES.update(verdict=verdict, table=table, windows=wins, rta_f={f"{f}|{s}": R[(f, s)]["rta_f"] for (f, s) in R},
               rows={f"{f}|{s}": R[(f, s)]["rows"] for (f, s) in R}, wall_s=round(time.time() - T0, 1))
    json.dump(RES, open(HERE / "ned4_results.json", "w"), indent=1, default=float)
    P(f"\nwall {RES['wall_s']} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    open(HERE / "ned4.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
