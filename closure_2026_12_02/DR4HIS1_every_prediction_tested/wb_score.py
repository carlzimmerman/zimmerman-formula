#!/usr/bin/env python3
"""DR4HIS1, wide-binary rows: every Gaia DR4 wide-binary prediction of the record scored as HISTORY by its own seal's rule
(criteria FROZEN_CRITERIA.md in this folder; owner decision 2026-12-02g). Rows: wb_rows_meta.py (38 rows of DR4TL1).

  DR4 (run once the registered primary catalogue and the pipeline's fit lines exist):
    python3 -B wb_score.py --release-dir dr4_push_2026_11_05/DP3_release_day/release_2026_12_02 \
                           --catalog dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv
      -> wb_score_dr4.out, wb_rows_dr4.json, wb_sepbins_nssoff_dr4.json (if the NSS-off rung exists), in this folder
  DR3 rehearsal (NON-SCORING, code path only):   python3 -B wb_score.py --rehearsal-dr3
  Twin (one inequality reversed; H2 must fail):  WB_TWIN=1 python3 -B wb_score.py --rehearsal-dr3 --twin-out wb_twin.out

Reads every input read-only. Never runs a fit of the frozen pipeline (no fit function is called); it builds the frozen
Newtonian model population through DP8's registered code only for the binned statistics. Never touches the once-only R
run (it only reads its result file if present). No network (sockets disabled). The headline rows of the adopted theory
(S1, S2, S3, W1, W2, W8, P9, S6) are scored by the registered chain and are only READ here, never rescored.
kappa = 1/2 FITTED; canonical and alt footings never pooled; not theory closed. Nothing here says the data favour the
framework. A retired prediction the data fit is not a point for the adopted theory; one that fails is not a mark against it.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, importlib.util, json, math, os, re, socket

import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4HIS1 wb_score)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from wb_rows_meta import ROWS  # noqa: E402

TWIN = os.environ.get("WB_TWIN") == "1"
FOOT = ("canonical", "alt")
SSYS = 0.02                       # section 1.5 frozen sigma_sys
HIST = "HISTORY: scored for the version that sealed it; no weight for the adopted theory"
CONTAM = ("caveat: contamination by unseen companions can only raise the velocity ratio (section 1.6), so a reading above "
          "Newton may be contamination")
NOTE = ("kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.")
DR3DIR = "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3"
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def rel(p):
    return os.path.relpath(p, ROOT) if p else p


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


# ------------------------------------------------------------------ inputs
def resolve(a):
    if a.rehearsal_dr3:
        D = os.path.join(ROOT, DR3DIR)
        return "dr3", dict(
            catalog=os.path.join(ROOT, "real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv"),
            fitlines=os.path.join(D, "pipeline_dr3_extract_builder_fitlines.out"),
            sigma=os.path.join(D, "sigma_sys_dr3_releasepath_seedmean.json"),
            ruwe=os.path.join(D, "sigma_sys_dr3_releasepath_ruwe_info.json"),
            sepbins=os.path.join(D, "sepbins_dr3.json"),
            outcome=os.path.join(D, "outcome_map_dr3_dryrun.json"),
            rung=os.path.join(D, "nss_off_rung_dr3_cones_fallback.csv"),
            rjson=os.path.join(D, "r_dr3_ref.json"),
            seedlabel=os.path.join(D, "D4_seed_label_g50.out"))
    D = os.path.abspath(a.release_dir)
    return "dr4", dict(
        catalog=os.path.abspath(a.catalog),
        fitlines=os.path.join(D, "pipeline_dr4_fitlines.out"),
        sigma=os.path.join(D, "sigma_sys_dr4.json"),
        ruwe=os.path.join(D, "sigma_sys_dr4_ruwe_info.json"),
        sepbins=os.path.join(D, "sepbins_dr4.json"),
        outcome=os.path.join(D, "outcome_map_dr4.json"),
        rung=os.path.join(D, "nss_off_rung_dr4.csv"),
        rjson=os.path.join(ROOT, "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json"),
        seedlabel=os.path.join(D, "G10_seed_label.out"))


NUM = r"([+-]?\d+\.\d+)"
RE_MAIN = re.compile(r"^\s*catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = " + NUM + r" \+- " + NUM +
                     r"\s+\(chi2/bin=" + NUM + r", bins=(\d+), kappa=" + NUM + r"\)")
RE_PROJ = re.compile(r"^\s*catalog \[a0 (canonical|alt footing)\] proj-(PARALLEL|PERPENDICULAR) gamma_inf = " + NUM + r" \+- " + NUM +
                     r"\s+\(chi2/bin=" + NUM + r", bins=(\d+), kappa=" + NUM + r"\)")
RE_ANI = re.compile(r"\[aniso\] catalog \[a0 (canonical|alt footing)\]: gamma_perp - gamma_par = " + NUM + r" \+- " + NUM +
                    r" \(" + NUM + r" sigma\)")
RE_GATED = re.compile(r"\[gated\] catalog \[a0 (canonical|alt footing)\]")


def parse_fitlines(path):
    F = {f: dict(gated=[]) for f in FOOT}
    nmain = {f: 0 for f in FOOT}
    for ln in open(path, encoding="utf-8"):
        m = RE_MAIN.search(ln)
        if m:
            f = "canonical" if m.group(1) == "canonical" else "alt"
            nmain[f] += 1
            F[f].update(g=float(m.group(2)), sf=float(m.group(3)), chi2=float(m.group(4)), bins=int(m.group(5)), kappa=float(m.group(6)))
            continue
        m = RE_PROJ.search(ln)
        if m:
            f = "canonical" if m.group(1) == "canonical" else "alt"
            F[f]["par" if m.group(2) == "PARALLEL" else "perp"] = dict(g=float(m.group(3)), sf=float(m.group(4)), kappa=float(m.group(7)))
            continue
        m = RE_ANI.search(ln)
        if m:
            f = "canonical" if m.group(1) == "canonical" else "alt"
            F[f]["aniso"] = dict(split=float(m.group(2)), err=float(m.group(3)), nsig=float(m.group(4)))
            continue
        m = RE_GATED.search(ln)
        if m:
            f = "canonical" if m.group(1) == "canonical" else "alt"
            F[f]["gated"].append(ln.strip())
    for f in FOOT:
        if nmain[f] != 1:
            raise SystemExit(f"REFUSED: the fit lines carry {nmain[f]} primary 'catalog [a0 {f}]' lines (exactly one needed)")
    return F


def jload(p):
    return json.load(open(p)) if p and os.path.exists(p) else None


def fitpick(sig, foot, key):
    if not sig:
        return None
    for k, v in sig.get("fits", {}).items():
        if k.startswith(foot + "|") and key in k:
            return v
    return None


# ------------------------------------------------------------------ the section 1.5 stability requirements
def stability(foot, FIT, SIG, RUWE):
    """Section 1.5 (line 649): every strictness-ladder variant shifts gamma-hat by < 1 sigma_fit; kappa in [0.95, 1.05]; the
    NSS-off probe moves gamma-hat TOWARD the verdict value when the screen is turned ON. Read from the registered O12 / O12r
    files. The session's reading of 'toward the verdict value' for a boost-side verdict: turning the screen ON raises gamma-hat."""
    parts, fail, missing = [], False, []
    kap = FIT[foot]["kappa"]
    ok = 0.95 <= kap <= 1.05
    parts.append(f"kappa {kap:.4f} {'inside' if ok else 'OUTSIDE'} [0.95, 1.05]")
    fail |= not ok
    base = fitpick(SIG, foot, "V0 base")
    if base is None:
        missing.append("O12 sigma_sys file (ladder rungs R_chance, sep 3-20 kAU, NSS-off)")
    else:
        for key, nm in (("R_chance", "R_chance < 0.001"), ("sep 3-20", "sep 3-20 kAU"), ("NSS-off", "NSS screen off")):
            r = fitpick(SIG, foot, key)
            if r is None:
                missing.append(f"rung {nm}")
                continue
            sh = r["gamma"] - base["gamma"]
            ok = abs(sh) < base["sigma_fit"]
            fail |= not ok
            parts.append(f"{nm} shift {sh:+.4f} {'<' if ok else '>='} sigma_fit {base['sigma_fit']:.4f}")
        r = fitpick(SIG, foot, "NSS-off")
        if r is not None:
            toward = base["gamma"] > r["gamma"]
            fail |= not toward
            parts.append(f"NSS screen ON moves gamma-hat {r['gamma']:.4f} -> {base['gamma']:.4f} "
                         f"({'toward' if toward else 'not toward'} a boost-side verdict)")
    rb = fitpick(RUWE, foot, "V0 base")
    rr = fitpick(RUWE, foot, "RUWE")
    if rb is None or rr is None:
        missing.append("rung RUWE < 1.2 (O12r file)")
    else:
        sh = rr["gamma"] - rb["gamma"]
        ok = abs(sh) < rb["sigma_fit"]
        fail |= not ok
        parts.append(f"RUWE < 1.2 shift {sh:+.4f} {'<' if ok else '>='} sigma_fit {rb['sigma_fit']:.4f}")
    missing.append("rung 'RV-screened subsample only' (section 1.2 ladder; not built by the registered chain)")
    return dict(fail=fail, missing=missing, parts=parts)


def stab_word(st):
    if st["fail"]:
        return "SYSLIM", "systematic-limited, no verdict"
    return "STAB-NOT-EVALUABLE", ("stability requirements NOT EVALUABLE (" + "; ".join(st["missing"]) +
                                  "): the label cannot be completed as 'falsified'")


# ------------------------------------------------------------------ class A rows scored here
def score_P0(foot, FIT, st):
    g, sf = FIT[foot]["g"], FIT[foot]["sf"]
    stot = math.hypot(sf, SSYS)
    H = (1.00, 1.09, 1.137, 1.33)
    z = {h: (g - h) / stot for h in H}
    if g > 1.20:
        return "GUARD", f"gamma-hat {g:.4f} > 1.20 (section 1.5 as sealed): contamination-guard zone, NO hypothesis verdict", z
    lab = {h: ("C" if abs(z[h]) < 2 else "D" if abs(z[h]) > 3 else "N") for h in H}
    sup = [(h, h2) for h in H for h2 in H if h != h2 and lab[h] == "C" and lab[h2] == "D"]
    nonnewt = any(lab[h] == "C" for h in H if h != 1.00) or lab[1.00] == "D"
    gate = None
    if nonnewt:
        gate = stab_word(st)
    words, codes = [], []
    for h in H:
        L = lab[h]
        gated = (L == "C" and h != 1.00) or (L == "D" and h == 1.00)
        if gated and gate:
            codes.append(f"{h:g}:{gate[0]}")
            words.append(f"H={h:g}: z {z[h]:+.2f} -> {gate[1].split(' (')[0]}")
        else:
            codes.append(f"{h:g}:{L}")
            words.append(f"H={h:g}: z {z[h]:+.2f} -> " + {"C": f"Consistent with {h:g}", "D": f"{h:g} disfavored",
                                                           "N": "neither consistent nor disfavored (2 <= |z| <= 3)"}[L])
    for h, h2 in sup:
        gated = h != 1.00
        if gated and gate:
            codes.append(f"sup{h:g}>{h2:g}:{gate[0]}")
        else:
            codes.append(f"sup{h:g}>{h2:g}")
            words.append(f"supports {h:g} over {h2:g}")
    return "|".join(codes), "; ".join(words), z


def score_P3(foot, FIT):
    g, sf, kap = FIT[foot]["g"], FIT[foot]["sf"], FIT[foot]["kappa"]
    stot = math.hypot(sf, SSYS)
    floor = {"canonical": 1.1614, "alt": 1.1917}[foot]
    d = (floor - g) / stot
    if g > 1.23:
        code, w = "GUARD", "gamma-hat > 1.23: no verdict (Amendment 10 edge)"
    elif d > 3:
        code, w = "FALSIFIED", f"Arm A falsified: {d:.2f} sigma_tot below its floor {floor} (> 3)"
    elif g >= floor and not (0.95 <= kap <= 1.05):
        code, w = "SYSLIM", f"in band with kappa {kap:.4f} outside [0.95, 1.05]: systematic-limited, no verdict (A10(e))"
    else:
        code, w = "NOT-FALSIFIED", f"not falsified: {d:+.2f} sigma_tot below its floor {floor} (line > 3)"
    tab = 1.056
    tw = "falsified" if g < tab else "not falsified"
    info = (f"second reading, A11(d)'s table edge 1.056 (drawn at sigma_tot 0.028; the frozen pipeline's [7(e)] line prints "
            f"'Arm A falsified below 1.056' on both footings): {tw}"
            + ("  <- DISAGREES with the operative sentence" if (tw == "falsified") != (code == "FALSIFIED") and code != "GUARD" else ""))
    return code, w, info


def score_P4(foot, FIT):
    g = FIT[foot]["g"]
    killed = (g <= 1.084) if TWIN else (g >= 1.084)          # WB_TWIN reverses this one inequality
    if killed:
        return "KILLED", f"Arm B killed from above (gamma-hat {g:.4f} >= 1.084, A12(d))"
    return "NOT-KILLED", (f"Arm B not killed (gamma-hat {g:.4f} < 1.084); indistinguishable from Newton by this estimator "
                          "(A12(g)); never confirmed")


def score_armC(foot, FIT, st, model):
    g, sf = FIT[foot]["g"], FIT[foot]["sf"]
    stot = math.hypot(sf, SSYS)
    z = (g - 1.0) / stot
    nm = {"P5": "Arm C", "P8": "the settling model (with Arm C)"}[model]
    if g > 1.23:
        return "GUARD", f"gamma-hat > 1.23: no verdict (guard zone; contamination only raises gamma-hat)", z
    if z <= -3:
        return "DISFAVORED-SUB", f"z_C {z:+.2f}: {nm} disfavored (sub-Newtonian; every registered arm disfavored)", z
    if abs(z) < 2:
        return "CONSISTENT", f"z_C {z:+.2f}: {nm} consistent (|z| < 2); survival, never confirmation", z
    if z >= 3:
        if not st["fail"] and not [m for m in st["missing"]]:
            return "FALSIFIED", f"z_C {z:+.2f}: {nm} falsified (stability requirements pass)", z
        c, w = stab_word(st)
        return c, f"z_C {z:+.2f} (falsification band): {w}", z
    return "NOT-A-KILL", f"z_C {z:+.2f}: between 2 and 3 sigma_tot, not a kill; reported with the z-table", z


def score_P6(foot, FIT, st):
    g, sf = FIT[foot]["g"], FIT[foot]["sf"]
    stot = math.hypot(sf, SSYS)
    ceil, fals = {"canonical": (1.0725, 1.157), "alt": (1.0900, 1.174)}[foot]
    alt3 = ceil + 3 * stot
    info = f"beside it: ceiling + 3 sigma_tot at the measured sigma_tot {stot:.4f} = {alt3:.4f}"
    if g > 1.23:
        return "GUARD", "gamma-hat > 1.23: no verdict (guard zone)", info
    if g <= ceil:
        return "CONSISTENT", f"gamma-hat {g:.4f} <= ceiling {ceil}: consistent, at or below the ceiling (no verdict word on xi)", info
    if g < fals:
        return "NOT-A-KILL", f"gamma-hat {g:.4f} in ({ceil}, {fals}): above the ceiling, not a kill", info
    if not st["fail"] and not st["missing"]:
        return "FALSIFIED", f"gamma-hat {g:.4f} >= {fals}: falsified at every allowed xi (stability passes)", info
    c, w = stab_word(st)
    return c, f"gamma-hat {g:.4f} >= {fals} (falsification row): {w}", info


GRID_EDGES = (0.90, 1.50)


def score_P7(foot, FIT):
    par, perp, an = FIT[foot].get("par"), FIT[foot].get("perp"), FIT[foot].get("aniso")
    if not (par and perp and an):
        return "NOT-QUOTED", "projected fits or [aniso] line absent from the fit lines: NOT QUOTED"
    pinned = [f"proj-{n} {d['g']:.4f}" for n, d in (("PARALLEL", par), ("PERPENDICULAR", perp))
              if any(abs(d["g"] - e) < 1e-9 for e in GRID_EDGES)]
    if pinned:
        return "NOT-QUOTED", ("anisotropy split NOT MEASURABLE (A20): " + ", ".join(pinned) +
                              " on the frozen grid edge; NOT QUOTED, cannot falsify, support or be read")
    ns = an["split"] / an["err"]
    if ns <= -3:
        return "FALSIFIED", f"split {an['split']:+.4f} +- {an['err']:.4f} ({ns:+.2f} sigma): opposite sense at >= 3 sigma, derived EFE falsified (sample-level, Arm-A rule)"
    return "NOT-FALSIFIED", (f"split {an['split']:+.4f} +- {an['err']:.4f} ({ns:+.2f} sigma): no opposite-sense split at 3 sigma; not a kill "
                             "(registered magnitude +0.0013 to +0.0046)")


FN6 = {"canonical": [("(0.3, 1.5)", 1.0044, 0.0182), ("(0.35, 1.5)", 1.0019, 0.0172), ("(0.4, 1.5)", 1.0350, 0.0160)],
       "alt": [("(0.3, 1.5)", 1.0081, 0.0123), ("(0.3, 2.0)", 1.0044, 0.0105), ("(0.35, 1.5)", 1.0106, 0.0069),
               ("(0.35, 2.0)", 1.0062, 0.0102), ("(0.4, 1.5)", 1.0400, 0.0198), ("(0.4, 2.0)", 1.0350, 0.0121),
               ("(0.4, 3.0)", 1.0187, 0.0133), ("(0.45, 2.0)", 1.2125, 0.0150), ("(0.45, 3.0)", 1.1262, 0.0115)]}


def score_S5(foot, FIT):
    g = FIT[foot]["g"]
    codes, words = [], []
    for nm, gi, spread in FN6[foot]:
        s = math.sqrt(0.0276 ** 2 + spread ** 2)
        d = abs(g - gi)
        L = "EXCLUDED" if d > 3 * s else "CONSISTENT" if d <= 2 * s else "TENSION"
        codes.append(L[0])
        words.append(f"{nm} gamma_inf {gi:.4f}: |d| {d:.4f} = {d / s:.2f} sigma_tot -> {L}")
    win = "EXCLUDED" if all(c == "E" for c in codes) else "NOT-EXCLUDED"
    return "".join(codes) + "|window:" + win, f"window {'EXCLUDED' if win == 'EXCLUDED' else 'not EXCLUDED (not every point is)'}; " + "; ".join(words)


# ------------------------------------------------------------------ binned statistics (DP8's registered code, read-only)
class Binned:
    def __init__(self):
        self.dp8 = load_module("dp8_sepbins_ro", os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"))
        self._pop = None

    def pop(self):
        if self._pop is None:
            _, sk, vt1 = self.dp8.model_population()
            self._pop = (sk, vt1)
        return self._pop

    def rows(self, catalog, edges=None):
        s, vt = self.dp8.read_catalogue(catalog)
        sk, vt1 = self.pop()
        return self.dp8.sepbins_data(s, vt, sk, vt1, edges=edges)


def cw1_Q(catalog):
    """CW1 section 2 / KT21: Q = ln median vtilde(2 <= y < 10) - ln median vtilde(y >= 10), y = G M/(a0 s_proj^2);
    sigma = sqrt(sigma_stat^2 + 0.020^2), sigma_stat = SD of 2000 bootstrap Q (seed 11), KT21's constants."""
    G, MS, AU = 6.6743e-11, 1.98892e30, 1.495978707e11
    A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
    d = np.genfromtxt(catalog, delimiter=",", names=True)
    s = d["sep_kAU"] * 1e3 * AU
    Mt = (d["M1_msun"] + d["M2_msun"]) * MS
    vt = d["v_perp_kms"] * 1e3 / np.sqrt(G * Mt / s)
    n = len(s)
    out = {}
    for foot in FOOT:
        y = G * Mt / (A0[foot] * s * s)
        Q = lambda v, yy: math.log(np.median(v[(yy >= 2) & (yy < 10)])) - math.log(np.median(v[yy >= 10]))
        qo = Q(vt, y)
        rng = np.random.default_rng(11)
        b = []
        for _ in range(2000):
            i = rng.integers(0, n, n)
            b.append(Q(vt[i], y[i]))
        out[foot] = dict(Q=qo, sig_stat=float(np.std(b)), sig=math.sqrt(float(np.std(b)) ** 2 + 0.020 ** 2))
    return out


CW1_G = {"canonical": dict(N=(1.002, 0.020), PQ=(1.149, 0.027), LOC3=(0.986, 0.017), LOC1=(0.989, 0.013), E55=(1.214, 0.014), HALF=(1.219, 0.015)),
         "alt": dict(N=(1.010, 0.007), PQ=(1.208, 0.007), LOC3=(0.981, 0.019), LOC1=(0.979, 0.019), E55=(1.276, 0.012), HALF=(1.266, 0.018))}
CW1_Q = {"canonical": dict(N=-0.0010, PQ=0.0514, LOC3=0.0171, LOC1=0.0041, E55=0.0328, HALF=0.0370),
         "alt": dict(N=-0.0030, PQ=0.0542, LOC3=0.0221, LOC1=0.0067, E55=0.0371, HALF=0.0420)}
G018_EDGES = [2.0, 3.0, 6.0, 10.0, 15.0, 22.0, 30.0]
G018_PRED = [1.0020, 1.0134, 1.0287, 1.0386, 1.0440, 1.0467]


# ------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--release-dir")
    ap.add_argument("--catalog")
    ap.add_argument("--rehearsal-dr3", action="store_true")
    ap.add_argument("--twin-out", default=None)
    a = ap.parse_args(argv)
    if not a.rehearsal_dr3 and not (a.release_dir and a.catalog):
        raise SystemExit("need --release-dir DIR --catalog CSV (DR4) or --rehearsal-dr3")
    tag, F = resolve(a)
    for k in ("catalog", "fitlines"):
        if not os.path.isfile(F[k]):
            raise SystemExit(f"REFUSED: {k} missing ({rel(F[k])}); this scorer runs only on the registered primary catalogue "
                             "and the frozen pipeline's fit lines, and never runs a fit itself")
    if tag == "dr4" and ("dr3" in os.path.basename(F["catalog"]).lower()):
        raise SystemExit("REFUSED: a DR3 catalogue given in DR4 mode")
    head = ("DR3 REHEARSAL, NON-SCORING, CODE PATH ONLY: evidence for nothing" if tag == "dr3" else
            "Gaia DR4 wide-binary HISTORY sweep (DR4HIS1, wide-binary rows)")
    if TWIN:
        head = "TWIN RUN (WB_TWIN=1: Arm B's kill inequality reversed; H2 must FAIL). " + head
    P("=" * 110)
    P(head)
    P("=" * 110)
    P(NOTE)
    P("Retired, superseded and information rows are scored for the version that sealed them; none carries weight for the "
      "adopted theory in either direction. The adopted theory's headline rows are read from the registered chain, never rescored.")
    for k, p in F.items():
        P(f"  input {k:9s}: {rel(p)}  " + (f"sha256 {sha(p)[:16]}" if os.path.isfile(p) else "ABSENT"))
    FIT = parse_fitlines(F["fitlines"])
    SIG, RUWE, SEP, OM, RJ = (jload(F[k]) for k in ("sigma", "ruwe", "sepbins", "outcome", "rjson"))
    ncat = sum(1 for _ in open(F["catalog"])) - 1
    P(f"  primary catalogue: {ncat:,d} pairs")
    for f in FOOT:
        X = FIT[f]
        P(f"  [{f}] frozen pipeline fit (read): gamma-hat {X['g']:.4f} +- {X['sf']:.4f} (sigma_fit), kappa {X['kappa']:.4f}, "
          f"chi2/bin {X['chi2']:.2f}, bins {X['bins']}; sigma_tot (section 1.5) {math.hypot(X['sf'], SSYS):.4f}")
    if SIG:
        for f in FOOT:
            b = fitpick(SIG, f, "V0 base")
            if b and abs(b["gamma"] - FIT[f]["g"]) > 1e-9:
                P(f"  [{f}] note: the O12 file's own base fit reads {b['gamma']:.4f} (its own model population); ladder shifts are "
                  "taken inside that file, against its own base")
    RES = {}
    printed = set()
    ST = {f: stability(f, FIT, SIG, RUWE) for f in FOOT}

    def rowhead(rid):
        m = next(r for r in ROWS if r["id"] == rid)
        P()
        P(f"--- {rid} [class {m['cls']}] {m['status']}")
        P(f"    prediction: {m['prediction']}")
        P(f"    rule: {m['rule']}")
        return m

    def caveat(high):
        if high:
            P("    " + CONTAM)

    # ---------------- class A, scored here
    P()
    P("#" * 110)
    P("CLASS A ROWS SCORED HERE BY THEIR SEAL'S OWN RULE -- " + HIST)
    P("#" * 110)
    for f in FOOT:
        P(f"  [{f}] section 1.5 stability requirements (used only where a row's rule calls them): " + "; ".join(ST[f]["parts"])
          + ("; MISSING: " + "; ".join(ST[f]["missing"]) if ST[f]["missing"] else ""))
    rowhead("P0")
    RES["P0"] = {}
    for f in FOOT:
        c, w, z = score_P0(f, FIT, ST[f])
        RES["P0"][f] = dict(code=c, text=w)
        P(f"    [{f}{' (decides, section 1.5)' if f == 'canonical' else ' (reported)'}] {w}")
    caveat(any((FIT[f]["g"] - 1) / math.hypot(FIT[f]["sf"], SSYS) > 2 for f in FOOT))
    printed.add("P0")
    rowhead("P3")
    RES["P3"] = {}
    for f in FOOT:
        c, w, info = score_P3(f, FIT)
        RES["P3"][f] = dict(code=c, text=w, info=info)
        P(f"    [{f}] {w}")
        P(f"    [{f}] {info}")
    printed.add("P3")
    rowhead("P4")
    RES["P4"] = {}
    for f in FOOT:
        c, w = score_P4(f, FIT)
        RES["P4"][f] = dict(code=c, text=w)
        P(f"    [{f}] {w}")
    caveat(any(RES["P4"][f]["code"] == "KILLED" for f in FOOT))
    printed.add("P4")
    for rid in ("P5", "P8"):
        rowhead(rid)
        RES[rid] = {}
        for f in FOOT:
            c, w, z = score_armC(f, FIT, ST[f], rid)
            RES[rid][f] = dict(code=c, text=w)
            P(f"    [{f}] {w}")
        caveat(any((FIT[f]["g"] - 1) / math.hypot(FIT[f]["sf"], SSYS) > 2 for f in FOOT))
        printed.add(rid)
    rowhead("P6")
    RES["P6"] = {}
    for f in FOOT:
        c, w, info = score_P6(f, FIT, ST[f])
        RES["P6"][f] = dict(code=c, text=w, info=info)
        P(f"    [{f}] {w}; {info}")
    caveat(any(RES["P6"][f]["code"] not in ("CONSISTENT",) for f in FOOT))
    printed.add("P6")
    rowhead("P7")
    RES["P7"] = {}
    for f in FOOT:
        c, w = score_P7(f, FIT)
        RES["P7"][f] = dict(code=c, text=w)
        P(f"    [{f}] {w}")
    printed.add("P7")
    rowhead("S5")
    RES["S5"] = {}
    for f in FOOT:
        c, w = score_S5(f, FIT)
        RES["S5"][f] = dict(code=c, text=w)
        P(f"    [{f}] {w}")
    P("    information: Newton through the same pipeline 0.9919 (canonical) / 0.9794 (alt); the window's error 0.0276 is the seal's own "
      "(FN2 row (a)), not the measured sigma_fit")
    printed.add("S5")

    # ---------------- binned statistics
    BN = Binned()
    reg_rows, reg_src = None, None
    if SEP and SEP.get("rows"):
        reg_rows, reg_src = SEP["rows"], f"registered O16 file {rel(F['sepbins'])}"
    else:
        reg_rows, reg_src = BN.rows(F["catalog"]), "COMPUTED HERE with DP8's registered code (the O16 file is absent)"
    recheck = None
    if SEP and SEP.get("rows"):
        mine = BN.rows(F["catalog"])
        recheck = all(abs(x["ratio"] - y["ratio"]) < 1e-12 and abs(x["sig_med"] - y["sig_med"]) < 1e-12 and x["n"] == y["n"]
                      for x, y in zip(mine, SEP["rows"])) and len(mine) == len(SEP["rows"])
    rb = np.array([r["ratio"] for r in reg_rows])
    sb = np.array([r["sig_med"] for r in reg_rows])

    # ---------------- W4, DR4BR1 naming (class A, its own tool imported unchanged)
    rowhead("W4")
    RES["W4"] = {}
    BR = load_module("dr4br1_name_ro", os.path.join(ROOT, "closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py"))
    TTall = BR.load_templates()
    rbn = None
    if os.path.isfile(F["rung"]):
        rrows = BN.rows(F["rung"])
        rbn = np.array([r["ratio"] for r in rrows])
        outp = os.path.join(HERE, f"wb_sepbins_nssoff_{tag}{'_twin' if TWIN else ''}.json")
        if not a.twin_out:
            json.dump(dict(statistic="Amendment 14(c) r_b on the NSS-off rung catalogue (DP8's code, read-only), for DR4BR1's "
                                     "contamination condition", catalogue=rel(F["rung"]), catalogue_sha256=sha(F["rung"]),
                           rows=rrows, note=NOTE + (" DR3 REHEARSAL, NON-SCORING." if tag == "dr3" else "")),
                      open(outp, "w"), indent=1)
        P(f"    NSS-off rung r_b (computed here, DP8's code): 20-30 kAU {rbn[-1]:+.4f} vs primary {rb[-1]:+.4f} +- {sb[-1]:.4f}")
    else:
        P("    NSS-off rung catalogue absent: the contamination condition is NOT EVALUATED")
    if not OM:
        for f in FOOT:
            RES["W4"][f] = dict(code="NOT-RUN", text="frozen labels absent (O15 not run): not named here; W3's stopped-chain naming is the lead's by-hand path")
            P(f"    [{f}] {RES['W4'][f]['text']}")
    else:
        for f in FOOT:
            Fo = OM["footings"][f]
            gn = fitpick(SIG, f, "NSS-off")
            br, why, pr = BR.name(f, Fo["label"], Fo["gamma"], Fo["sigma_fit"], rb, sb, TTall[f], rbn, gn["gamma"] if gn else None)
            RES["W4"][f] = dict(code=str(br), text=why, chi2=pr.get("chi2"), label_read=Fo["label"])
            P(f"    [{f}] frozen label (read) {Fo['label']}, gamma-hat {Fo['gamma']:.4f}: branch {br or '-'} ({why}); chi2 "
              + ", ".join(f"{k} {v:.1f}" for k, v in pr.get("chi2", {}).items()) + " -- a branch name is never a verdict and never a success")
    printed.add("W4")

    # ---------------- class B rows
    P()
    P("#" * 110)
    P("CLASS B ROWS: COMPARED, NO LABEL (the measured number beside the predicted one; difference in units of the measured error)")
    P("#" * 110)
    rowhead("P1")
    RES["P1"] = {}
    for f in FOOT:
        g, sf = FIT[f]["g"], FIT[f]["sf"]
        RES["P1"][f] = dict(code="COMPARED", d_gated=(g - 1.0005) / sf, d_109=(g - 1.09) / sf)
        P(f"    [{f}] gamma-hat {g:.4f} +- {sf:.4f}: {(g - 1.0005) / sf:+.2f} sigma_fit from the gated band centre 1.0005; "
          f"{(g - 1.09) / sf:+.2f} sigma_fit from 1.09 (falsifier (v) gives no threshold for 'detected')")
        for ln in FIT[f]["gated"]:
            P(f"    [{f}] pipeline line (read): {ln}")
    P("    falsifiers (i)-(iv): class C part, pairs beyond 30 kAU are not in the registered catalogue")
    printed.add("P1")
    rowhead("P2")
    RES["P2"] = {}
    for f in FOOT:
        g, sf = FIT[f]["g"], FIT[f]["sf"]
        d = {k: (g - v) / sf for k, v in (("1.0310", 1.0310), ("1.1582", 1.1582), ("1.2139", 1.2139), ("1.2592", 1.2592))}
        RES["P2"][f] = dict(code="COMPARED", **d)
        P(f"    [{f}] gamma-hat {g:.4f} +- {sf:.4f}: " + "; ".join(f"{k}: {v:+.2f} sigma_fit" for k, v in d.items()) +
          "; ranges 1.0218-1.0472 / 1.1311-1.1964 / 1.1339-1.2007 printed in the rule; no verdict word (A7(e), A8(k), A9(f))")
    printed.add("P2")
    rowhead("S4")
    RES["S4"] = {}
    Q = cw1_Q(F["catalog"])
    for f in FOOT:
        g, sf = FIT[f]["g"], FIT[f]["sf"]
        P(f"    [{f}] gamma-hat {g:.4f} +- {sf:.4f} vs CW1 gamma_inf: " +
          "; ".join(f"{k} {v[0]:.3f}+-{v[1]:.3f}: {(g - v[0]) / sf:+.2f} sigma_fit" for k, v in CW1_G[f].items()))
        q = Q[f]
        P(f"    [{f}] Q_obs {q['Q']:+.4f} +- {q['sig']:.4f} (stat {q['sig_stat']:.4f}, sys 0.020) vs Q_pred (DR3 geometry): " +
          "; ".join(f"{k} {v:+.4f}: {(q['Q'] - v) / q['sig']:+.2f} sigma" for k, v in CW1_Q[f].items()))
        RES["S4"][f] = dict(code="COMPARED", Q=q, d_gamma={k: (g - v[0]) / sf for k, v in CW1_G[f].items()})
    if tag == "dr3":
        P("    rehearsal check: the seal's DR3 Q_obs is +0.0011 +- 0.0280 / +0.0016 +- 0.0300; recomputed here "
          f"{Q['canonical']['Q']:+.4f} +- {Q['canonical']['sig']:.4f} / {Q['alt']['Q']:+.4f} +- {Q['alt']['sig']:.4f}")
    P("    note: the Q predictions were computed on DR3's pair geometry; the seal does not say they are recomputed on DR4's pairs")
    caveat(any((FIT[f]["g"] - 1) / FIT[f]["sf"] > 2 for f in FOOT))
    printed.add("S4")
    rowhead("S7")
    gr = BN.rows(F["catalog"], edges=G018_EDGES)
    RES["S7"] = dict(bins=[], pooled={})
    for f in FOOT:
        g, sf = FIT[f]["g"], FIT[f]["sf"]
        RES["S7"]["pooled"][f] = (g - 1.095) / sf if g < 1.095 else (g - 1.111) / sf if g > 1.111 else 0.0
        P(f"    [{f}] Q7 sentence: pooled gamma-hat {g:.4f} +- {sf:.4f} against the registered bracket 1.095-1.111: "
          f"{'below' if g < 1.095 else 'above' if g > 1.111 else 'inside'} it by {abs(RES['S7']['pooled'][f]):.2f} sigma_fit; "
          "the identification is G018's September equilibrium identification; the period-separation half was not evaluated")
    P("    binned (A14(c)'s registered ratio r_b, DP8's code, on G018's own bins; G018 does not define its observed estimator, so this "
      "choice of statistic is the session's; the 1-3 kAU bin starts at 2 kAU by cut 6):")
    hi = False
    for r, pv in zip(gr, G018_PRED):
        d = (1 + r["ratio"] - pv) / r["sig_med"] if r["sig_med"] > 0 else float("nan")
        hi |= r["ratio"] > 2 * r["sig_med"]
        RES["S7"]["bins"].append(dict(lo=r["lo"], hi=r["hi"], n=r["n"], measured=1 + r["ratio"], err=r["sig_med"], predicted=pv, d=d))
        P(f"      {r['lo']:4.0f}-{r['hi']:4.0f} kAU n {r['n']:6d}: 1 + r_b = {1 + r['ratio']:.4f} +- {r['sig_med']:.4f}; G018 table {pv:.4f} ({d:+.2f} sigma)")
    P("    G018's own reading paragraph (~1.06 at 1-3 kAU to ~1.10-1.11 at 20-30 kAU) disagrees with its own table; both printed")
    caveat(hi)
    printed.add("S7")
    rowhead("S8")
    RES["S8"] = dict(pooled={}, bins=[])
    for f in FOOT:
        g, sf = FIT[f]["g"], FIT[f]["sf"]
        pos = "below" if g < 1.047 else "above" if g > 1.11 else "inside"
        RES["S8"]["pooled"][f] = pos
        P(f"    [{f}] Q7 sentence: pooled gamma-hat {g:.4f} +- {sf:.4f} is {pos} the level band [1.047, 1.11] "
          f"({(g - 1.047) / sf:+.2f} / {(g - 1.11) / sf:+.2f} sigma_fit from its edges); identification: the September deepseek "
          "identification; the period-separation ridge was not evaluated (needs orbital periods)")
    for r in reg_rows:
        if r["lo"] >= 10:
            RES["S8"]["bins"].append(dict(lo=r["lo"], hi=r["hi"], measured=1 + r["ratio"], err=r["sig_med"]))
            P(f"      registered r_b {r['lo']:4.0f}-{r['hi']:4.0f} kAU: 1 + r_b = {1 + r['ratio']:.4f} +- {r['sig_med']:.4f} "
              f"(band [1.047, 1.11]: {'inside' if 1.047 <= 1 + r['ratio'] <= 1.11 else 'outside'})")
    caveat(any((FIT[f]["g"] - 1) / FIT[f]["sf"] > 2 for f in FOOT))
    printed.add("S8")
    rowhead("W5")
    RES["W5"] = dict(source=reg_src, rows=reg_rows, xi={})
    P(f"    source: {reg_src}" + (f"; DP8 recomputation here identical to it: {recheck}" if recheck is not None else ""))
    for r in reg_rows:
        P(f"      s_proj {r['lo']:4.0f}-{r['hi']:4.0f} kAU n {r['n']:6d}: r_b {r['ratio']:+.4f} +- {r['sig_med']:.4f}")
    for f in FOOT:
        TS = TTall[f]["T_S"]
        xs_all = sorted(float(k) for k in TS)
        xs = np.exp(np.linspace(np.log(xs_all[0]), np.log(xs_all[-1]), 400))
        cs = np.array([float(np.sum(((rb - BR.tmpl_S(TS, x)) / sb) ** 2)) for x in xs])
        k = int(np.argmin(cs))
        cN = float(np.sum((rb / sb) ** 2))
        ok = xs[cs <= cs[k] + 1]
        RES["W5"]["xi"][f] = dict(xi_hat=float(xs[k]), chi2_min=float(cs[k]), chi2_newton=cN, lo=float(ok.min()), hi=float(ok.max()),
                                  grid=(xs_all[0], xs_all[-1]))
        P(f"    [{f}] xi-hat (A14(c): min chi2 against the chain's committed templates, no offset) {xs[k]:.4g} pc, chi2 {cs[k]:.1f} "
          f"for 7 bins; Delta chi2 <= 1 range {ok.min():.4g}-{ok.max():.4g} pc (template grid {xs_all[0]:.4g}-{xs_all[-1]:.4g} pc"
          f"{', xi-hat on the grid edge' if k in (0, len(xs) - 1) else ''}); r_b = 0 (Newton / Arm C) chi2 {cN:.1f}; "
          "a measurement conditional on the chain's law, not a verdict")
    caveat(any(r["ratio"] > 2 * r["sig_med"] for r in reg_rows))
    printed.add("W5")

    # ---------------- headline / chain rows: read, never rescored
    P()
    P("#" * 110)
    P("ROWS SCORED BY THE REGISTERED CHAIN (headline of the adopted theory and chain steps): READ ONLY, NOT RESCORED")
    P("#" * 110)
    for rid in ("S1", "S2", "S3", "W1", "W2", "W8", "P9", "S6"):
        rowhead(rid)
        RES[rid] = {}
        if rid == "S1":
            for f in FOOT:
                g, sf = FIT[f]["g"], FIT[f]["sf"]
                P(f"    [{f}] information only: gamma-hat {g:.4f} lies {(g - 1) / sf:+.2f} sigma_fit from the sealed Newtonian 1.000")
        elif rid in ("S2", "S3", "W1", "W2"):
            if OM:
                for f in FOOT:
                    Fo = OM["footings"][f]
                    if rid == "S2":
                        P(f"    [{f}] registered label (read from O15, not rescored): {Fo['label']}")
                    elif rid == "S3":
                        P(f"    [{f}] edges printed by O15 (read): law-first excluded if <= {Fo.get('edge_law_first_excluded_if_le', float('nan')):.4f}; "
                          f"screened excluded if >= {Fo.get('edge_screened_excluded_if_ge', float('nan')):.4f}")
                    elif rid == "W1":
                        P(f"    [{f}] sigma_sys(b) used by O15 (read): {Fo.get('sigma_sys', {}).get('b')}; gate pass {Fo.get('gate_pass')}")
                    else:
                        P(f"    [{f}] O15 ran with a sigma_sys file (read); the no-fallback rule's wording applies only if the lead reports it")
            else:
                P("    O15 outcome file absent: nothing to read (the chain's word, per W2 / W3, is the lead's to report)")
        elif rid == "W8":
            if os.path.isfile(F["seedlabel"]):
                for ln in open(F["seedlabel"]).read().splitlines()[:6]:
                    P("    (read) " + ln[:200])
            else:
                P("    G10 seed-label file absent: nothing to read")
        else:
            if RJ:
                br = RJ.get("branches", {}).get("primary", {})
                P(f"    R (read, once-only run, never repeated here): R {br.get('R')}, sigma_R {br.get('sigma_R')}, class {br.get('cls')}")
            else:
                P("    R result file absent: nothing to read (the once-only G14 run is not touched by this lane)")
            if rid == "S6":
                P("    information, no label (the envelope line has no error model and is scored only through R): registered r_b at "
                  "s <= 30 kAU against CFG740's 'gamma_v >= 1.01' line: " +
                  "; ".join(f"{r['lo']:.0f}-{r['hi']:.0f} kAU {r['ratio']:+.4f}+-{r['sig_med']:.4f}" for r in reg_rows))
        RES[rid]["read_only"] = True
        printed.add(rid)

    # ---------------- class C / D
    P()
    P("#" * 110)
    P("CLASS C (not testable as sealed with today's data) AND CLASS D (not a Gaia DR4 quantity / not a registration)")
    P("#" * 110)
    for m in ROWS:
        if m["cls"] in ("C", "D"):
            P(f"--- {m['id']} [class {m['cls']}] {m['status']}: {m['needs']}")
            RES[m["id"]] = dict(code=m["cls"])
            if m["id"] == "S10":
                g = FIT["canonical"]["g"]
                P(f"    Q7 information sentence (not a registration): the pooled gamma-hat {FIT['canonical']['g']:.4f} / {FIT['alt']['g']:.4f} "
                  "(canonical / alt) beside E6's 1.047 at 30 kAU; E7's period break was not evaluated")
            printed.add(m["id"])

    # ---------------- checks
    P()
    P("#" * 110)
    P("CHECKS")
    P("#" * 110)
    h1 = check_h1()
    P(f"H1 (every one of the 38 rows exactly once, with its class and the deciding sentence found on the cited line): {'PASS' if h1[0] else 'FAIL'} {h1[1]}")
    import wb_h2
    h2_ok, h2_lines = wb_h2.compare(RES, F, rb, sb, rbn, TTall)
    for ln in h2_lines:
        P("  " + ln)
    P(f"H2 (every class A label scored here reproduced by the independent evaluation in wb_h2.py): {'PASS' if h2_ok else 'FAIL'}")
    need = {m["id"] for m in ROWS if m["cls"] in ("A", "B") and m["scored_by"] == "lane"}
    h3 = need <= printed
    P(f"H3 (every class A and B scorer run here reached its line): {'PASS' if h3 else 'FAIL'} ({len(need & printed)}/{len(need)})")
    if recheck is not None:
        P(f"code-path check: DP8's sepbins recomputed here equals the registered sepbins file row for row: {recheck}")
    words = "WIDE-BINARY PART: H1 to H3 PASS" if (h1[0] and h2_ok and h3) else "WIDE-BINARY PART: INCOMPLETE"
    P(words + ("" if tag == "dr4" else "  (DR3 rehearsal: code path only, evidence for nothing)"))
    counts = {c: sum(1 for m in ROWS if m["cls"] == c) for c in "ABCD"}
    P("counts per class: " + ", ".join(f"{c} {n}" for c, n in counts.items()))
    P(NOTE)

    # ---------------- write
    if a.twin_out:
        open(os.path.join(HERE, a.twin_out), "w").write("\n".join(OUT) + "\n")
        return 0 if not h2_ok else 1
    base = "wb_score_dr4" if tag == "dr4" else "wb_rehearsal_dr3"
    open(os.path.join(HERE, base + ".out"), "w").write("\n".join(OUT) + "\n")
    js = "wb_rows_dr4.json" if tag == "dr4" else "wb_rows_dr3_rehearsal.json"
    json.dump(dict(tag=tag, header=head, note=NOTE, history_heading=HIST,
                   inputs={k: dict(path=rel(p), sha256=(sha(p) if os.path.isfile(p) else None)) for k, p in F.items()},
                   fit=FIT, results=RES, checks=dict(H1=h1[0], H2=h2_ok, H3=h3, sepbins_recheck=recheck), counts=counts),
              open(os.path.join(HERE, js), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    write_rows_json()
    return 0 if (h1[0] and h2_ok and h3) else 1


def check_h1():
    ids = [m["id"] for m in ROWS]
    inv = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4TL1_master_task_list/inventory_wide_binaries.json")))
    inv_rows = inv["rows"] if isinstance(inv, dict) and "rows" in inv else inv
    inv_ids = sorted(r["id"] for r in inv_rows)
    bad = []
    if len(ids) != len(set(ids)):
        bad.append("duplicate ids")
    if sorted(ids) != inv_ids:
        bad.append(f"ids differ from the inventory: {sorted(set(ids) ^ set(inv_ids))}")
    for m in ROWS:
        if m["cls"] not in "ABCD":
            bad.append(f"{m['id']} class")
        if not m.get("decide"):
            bad.append(f"{m['id']} no deciding sentence")
        for fn, line, text in m.get("decide", []):
            p = os.path.join(ROOT, fn)
            if not os.path.isfile(p):
                bad.append(f"{m['id']}: {fn} missing")
                continue
            L = open(p, encoding="utf-8").read().splitlines()
            if line > len(L) or text not in L[line - 1]:
                bad.append(f"{m['id']}: '{text[:40]}' not on {fn}:{line}")
        if m["cls"] in ("C", "D") and not m.get("needs"):
            bad.append(f"{m['id']} lacks what it would need")
    return (not bad), ("(" + "; ".join(bad) + ")" if bad else f"({len(ids)} rows, inventory ids matched, every quote found)")


def write_rows_json():
    out = []
    for m in ROWS:
        out.append(dict(id=m["id"], cls=m["cls"], scored_by=m["scored_by"], status=m["status"], prediction=m["prediction"], rule=m["rule"],
                        deciding_sentences=[dict(file=fn, line=ln, text=t) for fn, ln, t in m["decide"]],
                        would_need=m.get("needs"), readings=m.get("readings")))
    json.dump(dict(lane="DR4HIS1 wide-binary rows", note=NOTE, classes={c: [m["id"] for m in ROWS if m["cls"] == c] for c in "ABCD"},
                   rows=out), open(os.path.join(HERE, "wb_rows.json"), "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    sys.exit(main())
