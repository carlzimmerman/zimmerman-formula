#!/usr/bin/env python3
"""QW7_RAR_EXACT_REPLICATION -- independent driver + grader for the record's EXACT-FIELD
SPARC arm (QX8), and an independent from-scratch re-solve of the same AQUAL field on a
pre-registered 24-galaxy subset.

This is NOT qx8.py. It reads only the committed per-galaxy part solutions
(closure_2026_11_06/QX8_sparc_exact_field/parts/{canonical,alt}/NNN.npz) and the SPARC
data, implements the frozen QX8/P4/EM1 convention from FROZEN_CRITERIA.md itself, and --
for the field arm -- rebuilds the baryon model from the criteria text and re-solves
div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho with the QX4 solver library, imported
read-only as the brief directs.

Sub-commands
  grade            independent grader over the committed parts: E-1, E-4, twins T1-T3,
                   controls C1-C4.         -> rar_exact_replication.out / .json
  field            independent re-solve on the frozen 24-galaxy subset: E-2, E-3, E-3b,
                   E-3c, k4 control, (240,72) ladder check.
                                              -> rar_field_verification.out / .json
  grade --mutate   twins only; exit 0 iff every twin FAILS E-1 (criteria bite), else 1.

Run from the repo root:
  OMP_NUM_THREADS=1 python3 qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EXACT_REPLICATION/scripts/rar_exact_replication.py grade
  OMP_NUM_THREADS=1 python3 .../rar_exact_replication.py field

No network. Footings never pooled. kappa = 1/2 FITTED; not theory closed.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import os
import resource
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)   # Accelerate FP-flag noise; values are checked
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data")
PARTS = os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field", "parts")
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX4_udg"))
import aqual as A                                                    # noqa: E402  read-only, per the brief

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

# ---- frozen convention (FROZEN_CRITERIA.md) -----------------------------------------
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)                     # 101 values, 0.30..1.20
NODES = np.array([0.30, 0.42, 0.60, 0.85, 1.20])
HELD = np.array([0.50, 0.72])
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}     # house values
A0_QX8 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}                        # QX8's printed literals
TARGET = {"canonical": 0.05604651300949609, "alt": 0.05582588353469019}      # E-1 (record)
TARGET_QX8_NEWTON = 0.25282211036962626                                      # C1 (record)
TARGET_QX8_LAW = {"canonical": 0.05408747413646312, "alt": 0.05371797229149055}   # C2 (record)
QW7_LAW = {"canonical": 0.0540879, "alt": 0.0537180}                         # E-4 (sibling lane)
KPC = 3.0857e19
LN10 = math.log(10.0)
E1_TOL = 1e-6
E2_TOL = 1e-3            # relative in V^2  ->  |dT| <= ln(1+1e-3)/ln10 = 4.3429e-4 dex
E3_TOL = 0.005
E4_TOL = 1e-4


def nu(y):
    """nu(y) = 0.5 + sqrt(0.25 + 1/y): the inverse of mu(x) = x/(1+x)."""
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))


def dT_to_dV2(dt):
    """V^2 relative difference implied by a log10 field-correction difference."""
    return abs(10.0 ** dt - 1.0)


# ---- SPARC loader (own implementation of the frozen sample/mask/weights) -------------
META_KEYS = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff",
             "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")


def load_meta():
    tab = {}
    with open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) != 19:
                continue
            try:
                tab[tok[0]] = dict(zip(META_KEYS, [float(t) for t in tok[1:18]]))
            except ValueError:
                continue
    return tab


def load_galaxies():
    """175 rotmods in filename order (the order of the committed parts); asserts the names."""
    gals = []
    d = os.path.join(DATA, "sparc_data")
    for f in sorted(os.listdir(d)):
        if not f.endswith("_rotmod.dat"):
            continue
        a = np.genfromtxt(os.path.join(d, f), comments="#")
        if a.ndim != 2 or a.shape[1] < 6:
            continue
        gals.append(dict(name=f.replace("_rotmod.dat", ""), R=a[:, 0], Vobs=a[:, 1], eV=a[:, 2],
                         Vgas=a[:, 3], Vdisk=a[:, 4], Vbul=a[:, 5],
                         SBd=a[:, 6] if a.shape[1] > 6 else np.zeros(len(a))))
    return gals


def prep(q, drop_bulge=False):
    """GB (npts,101), GO (npts,), OK mask, W -- verbatim frozen convention."""
    R = q["R"] * KPC
    v2 = np.sign(q["Vgas"])[:, None] * q["Vgas"][:, None] ** 2 \
        + UPS[None, :] * q["Vdisk"][:, None] ** 2
    if not drop_bulge:
        v2 = v2 + 1.4 * UPS[None, :] * q["Vbul"][:, None] ** 2
    GB = v2 * 1e6 / R[:, None]
    GO = (q["Vobs"] * 1e3) ** 2 / R
    OK = (GB > 0) & (GO > 0)[:, None] & np.isfinite(GB) & (q["Vobs"] > 0)[:, None]
    W = 1.0 / (np.clip(q["eV"], 1, None) / np.clip(q["Vobs"], 1, None)) ** 2
    return GB, GO, OK, W


def interp_logU(T, lU=None, lN=None):
    """T (n_nodes, npts) -> (npts, 101), linear in log U, clamped at the node ends."""
    lU = np.log(UPS) if lU is None else lU
    lN = np.log(NODES) if lN is None else lN
    x = np.clip(lU, lN[0], lN[-1])
    out = np.empty((T.shape[1], len(x)))
    for j in range(T.shape[1]):
        col = T[:, j]
        k = np.clip(np.searchsorted(lN, x) - 1, 0, len(lN) - 2)
        t = (x - lN[k]) / (lN[k + 1] - lN[k])
        out[j] = col[k] * (1.0 - t) + col[k + 1] * t
    return out


def fit_pick(wr2, ws, nrow, weighted):
    if weighted:
        return int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
    return int(np.argmin(wr2 / np.maximum(nrow, 1)))


def grade_arm(gals, parts, a0, arm="exact", weighted=True, drop_bulge=False):
    """Pooled weighted (or unweighted) rms under the frozen convention.

    arm: 'exact'  -> log10 g_pred = log10(nu(GB/a0) GB) + T (committed part, log-U interp)
         'law'    -> log10 g_pred = log10(nu(GB/a0) GB)
         'newton' -> log10 g_pred = log10(GB)
    """
    num = 0.0
    den = 0.0
    rows = 0
    used = []
    for q, p in zip(gals, parts):
        GB, GO, OK, W = prep(q, drop_bulge)
        if arm == "exact":
            lgp = np.log10(np.maximum(nu(GB / a0) * GB, 1e-300)) + interp_logU(p["T"])
        elif arm == "law":
            lgp = np.log10(np.maximum(nu(GB / a0) * GB, 1e-300))
        elif arm == "newton":
            lgp = np.log10(np.maximum(GB, 1e-300))
        else:
            raise ValueError(arm)
        r = np.where(OK, np.log10(GO)[:, None] - lgp, 0.0)
        Wm = np.where(OK, W[:, None], 0.0) if weighted else np.where(OK, 1.0, 0.0)
        wr2 = (Wm * r * r).sum(-2)
        ws = Wm.sum(-2)
        i = fit_pick(wr2, ws, OK.sum(-2), weighted)
        num += wr2[i]
        den += ws[i] if weighted else OK[:, i].sum()
        rows += int(OK[:, i].sum())
        used.append(float(UPS[i]))
    return dict(rms=float(math.sqrt(num / max(den, 1e-300))), U_median=float(np.median(used)),
                rows=rows, U_per_galaxy=np.array(used))


def load_parts(foot, n):
    parts = []
    for i in range(n):
        z = np.load(os.path.join(PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)
        parts.append(dict(name=str(z["name"]), T=np.asarray(z["T"], float), k4=float(z["k4"])))
    return parts


def peak_rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / (1024.0 * 1024.0) if sys.platform == "darwin" else r / 1024.0


# ======================================================================================
# arm 1: independent grader over the committed parts
# ======================================================================================
def run_grade(mutate=False):
    t0 = time.time()
    out = []
    P = lambda s="": (print(s, flush=True), out.append(str(s)))
    G = load_galaxies()
    n = len(G)
    P(f"QW7_RAR_EXACT_REPLICATION -- independent grader over the committed QX8 parts "
      f"({'MUTATE: twins only' if mutate else 'E-1, E-4, twins, controls'}).")
    P(f"sample: {n} rotmods; U grid {UPS[0]:.2f}..{UPS[-1]:.2f} step 0.01; U_b = 1.4 U_d; "
      f"mask GB>0/GO>0/Vobs>0; W = 1/(eV/Vobs)^2; pooled weighted rms. a0 never pooled.")
    RES = dict(lane="QW7_RAR_EXACT_REPLICATION", arm="grade", footings={}, checks={})

    # control C0: the part files are the same galaxies in the same order
    for foot in A0:
        parts = load_parts(foot, n)
        mism = [i for i, (g, p) in enumerate(zip(G, parts)) if g["name"] != p["name"]]
        P(f"[C0] part-file identity ({foot}): {n - len(mism)}/{n} names match the sorted rotmods"
          f" -> {'PASS' if not mism else 'FAIL ' + str(mism[:5])}")
        RES["checks"].setdefault("C0_names", {})[foot] = dict(ok=not mism, n_mismatch=len(mism))
    if mutate:
        return mutate_grade(G, P, out, RES, t0)

    for foot in ("canonical", "alt"):
        parts = load_parts(foot, n)
        a0 = A0[foot]
        a0q = A0_QX8[foot]
        F = {}
        st_ex = grade_arm(G, parts, a0, "exact")
        st_ex_q = grade_arm(G, parts, a0q, "exact")
        st_law = grade_arm(G, parts, a0, "law")
        st_law_q = grade_arm(G, parts, a0q, "law")
        st_N = grade_arm(G, parts, a0, "newton")
        st_N0 = grade_arm(G, parts, 0.0, "law")          # C4: law at a0 -> 0
        st_unw = grade_arm(G, parts, a0, "exact", weighted=False)
        st_nob = grade_arm(G, parts, a0, "exact", drop_bulge=True)
        tgt = TARGET[foot]

        e1 = abs(st_ex["rms"] - tgt) <= E1_TOL
        e1q = abs(st_ex_q["rms"] - TARGET[foot]) <= E1_TOL
        P(f"\n=== {foot} (house a0 {a0:.16e}; QX8 literal {a0q:.6e})")
        P(f"[E-1] exact-field pooled weighted rms {st_ex['rms']:.14f}  (record {tgt:.14f})  "
          f"|d| {abs(st_ex['rms'] - tgt):.2e} <= {E1_TOL:g} -> {'PASS' if e1 else 'FAIL'}; "
          f"median U {st_ex['U_median']:.2f}, masked rows {st_ex['rows']}")
        P(f"      reported-only a0-literal arm {st_ex_q['rms']:.14f}  |d| {abs(st_ex_q['rms'] - tgt):.2e}"
          f" -> {'reproduces' if e1q else 'differs'} (the record printed its number with the 5-s.f. a0)")
        c1 = abs(st_N["rms"] - TARGET_QX8_NEWTON) <= E1_TOL
        P(f"[C1] newton arm {st_N['rms']:.14f}  (record {TARGET_QX8_NEWTON:.14f})  "
          f"|d| {abs(st_N['rms'] - TARGET_QX8_NEWTON):.2e} -> {'PASS' if c1 else 'FAIL'}; "
          f"median U {st_N['U_median']:.2f}")
        c2 = abs(st_law["rms"] - TARGET_QX8_LAW[foot]) <= E1_TOL
        c2q = abs(st_law_q["rms"] - TARGET_QX8_LAW[foot]) <= E1_TOL
        P(f"[C2] law arm (house a0) {st_law['rms']:.14f}  (record {TARGET_QX8_LAW[foot]:.14f})  "
          f"|d| {abs(st_law['rms'] - TARGET_QX8_LAW[foot]):.2e} -> {'PASS' if c2 else 'FAIL'}; "
          f"a0-literal arm {st_law_q['rms']:.14f} |d| {abs(st_law_q['rms'] - TARGET_QX8_LAW[foot]):.2e}")
        c4 = abs(st_N0["rms"] - st_N["rms"]) <= 1e-12
        P(f"[C4] law at a0 = 0 vs newton: {st_N0['rms']:.14f} vs {st_N['rms']:.14f} "
          f"|d| {abs(st_N0['rms'] - st_N['rms']):.2e} -> {'PASS' if c4 else 'FAIL'}")
        P(f"[E-4] law arm vs QW7_RAR_EVIDENCE {QW7_LAW[foot]:.7f}: {st_law['rms']:.7f}  "
          f"|d| {abs(st_law['rms'] - QW7_LAW[foot]):.2e} <= {E4_TOL:g} -> "
          f"{'PASS' if abs(st_law['rms'] - QW7_LAW[foot]) <= E4_TOL else 'FAIL'}")
        # twins: every one must FAIL E-1 on content
        t1 = dict(rms=st_N["rms"], U=st_N["U_median"], fails_e1=abs(st_N["rms"] - tgt) > E1_TOL)
        t2 = dict(rms=st_unw["rms"], U=st_unw["U_median"], fails_e1=abs(st_unw["rms"] - tgt) > E1_TOL)
        t3 = dict(rms=st_nob["rms"], U=st_nob["U_median"], shift=st_nob["rms"] - st_ex["rms"],
                  fails_e1=abs(st_nob["rms"] - tgt) > E1_TOL and abs(st_nob["rms"] - st_ex["rms"]) > 0.003)
        P(f"[T1] pure Newton (a0 term dropped): rms {t1['rms']:.6f} @ U {t1['U']:.2f}  "
          f"-> E-1 {'FAIL (bites)' if t1['fails_e1'] else 'PASS (CRITERIA WRONG)'}; "
          f"expected ~{TARGET_QX8_NEWTON:.6f}")
        P(f"[T2] unweighted weighting: rms {t2['rms']:.6f} @ U {t2['U']:.2f}  "
          f"-> E-1 {'FAIL (bites)' if t2['fails_e1'] else 'PASS (CRITERIA WRONG)'}; expected ~0.15")
        P(f"[T3] bulge term zeroed: rms {t3['rms']:.6f} @ U {t3['U']:.2f}  shift {t3['shift']:+.6f} dex  "
          f"-> E-1 {'FAIL (bites)' if t3['fails_e1'] else 'PASS (CRITERIA WRONG)'} "
          f"(needs |shift| > 0.003)")
        F.update(exact=st_ex, exact_a0q=st_ex_q, law=st_law, law_a0q=st_law_q, newton=st_N,
                 unweighted=st_unw, nobulge=st_nob, T1=t1, T2=t2, T3=t3,
                 E1=dict(ok=e1, measured=st_ex["rms"], target=tgt, tol=E1_TOL),
                 C1=dict(ok=c1), C2=dict(ok=c2, ok_a0q=c2q), C4=dict(ok=c4),
                 E4=dict(ok=abs(st_law["rms"] - QW7_LAW[foot]) <= E4_TOL,
                         measured=st_law["rms"], target=QW7_LAW[foot], tol=E4_TOL))
        RES["footings"][foot] = {k: (v if not isinstance(v, dict) else
                                     {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv)
                                      for kk, vv in v.items()})
                                for k, v in F.items() if k not in ("U_per_galaxy",)}

    # tallies
    checks = ["E1_" + f for f in RES["footings"]] + ["C0_names"] + \
             ["C1", "C2", "C4", "E4"] + ["T1", "T2", "T3"]
    ok = dict(E1_canonical=RES["footings"]["canonical"]["E1"]["ok"],
              E1_alt=RES["footings"]["alt"]["E1"]["ok"],
              C0_names=all(v["ok"] for v in RES["checks"]["C0_names"].values()),
              C1=all(F["C1"]["ok"] for F in RES["footings"].values()),
              C2=all(F["C2"]["ok"] for F in RES["footings"].values()),
              C4=all(F["C4"]["ok"] for F in RES["footings"].values()),
              E4=all(F["E4"]["ok"] for F in RES["footings"].values()),
              T1=all(F["T1"]["fails_e1"] for F in RES["footings"].values()),
              T2=all(F["T2"]["fails_e1"] for F in RES["footings"].values()),
              T3=all(F["T3"]["fails_e1"] for F in RES["footings"].values()))
    order = ["E1_canonical", "E1_alt", "C0_names", "C1", "C2", "C4", "E4", "T1", "T2", "T3"]
    npass = sum(bool(ok[k]) for k in order)
    RES["checks"]["summary"] = ok
    RES["checks"]["n_pass"] = npass
    RES["checks"]["n_total"] = len(order)
    RES["runtime_s"] = time.time() - t0
    RES["peak_rss_mb"] = peak_rss_mb()
    P(f"\nchecks: {npass}/{len(order)} PASS  " + " ".join(f"{k}={'PASS' if ok[k] else 'FAIL'}" for k in order))
    P(f"runtime {RES['runtime_s']:.1f} s; peak RSS {RES['peak_rss_mb']:.1f} MB")
    P(f"QW7_RAR_EXACT_REPLICATION grade COMPLETE: {npass}/{len(order)} checks PASS.")
    P(TERM)
    write_out("rar_exact_replication", out, RES)
    return 0 if npass == len(order) else 1


def mutate_grade(G, P, out, RES, t0):
    """Twin-only mode: exit 0 iff every twin FAILS E-1 (the criteria bite)."""
    bad = 0
    for foot in ("canonical", "alt"):
        parts = load_parts(foot, len(G))
        a0 = A0[foot]
        tgt = TARGET[foot]
        st_ex = grade_arm(G, parts, a0, "exact")
        t1 = grade_arm(G, parts, a0, "newton")
        t2 = grade_arm(G, parts, a0, "exact", weighted=False)
        t3 = grade_arm(G, parts, a0, "exact", drop_bulge=True)
        rows = [("T1", t1["rms"]), ("T2", t2["rms"]), ("T3", t3["rms"])]
        P(f"=== {foot}: exact {st_ex['rms']:.14f}")
        for tag, v in rows:
            bite = abs(v - tgt) > E1_TOL
            bad += 0 if bite else 1
            P(f"  {tag}: {v:.6f}  -> E-1 {'FAIL (bites)' if bite else 'PASS (TWIN DID NOT BITE)'}")
        RES["footings"][foot] = dict(exact=st_ex["rms"], T1=t1["rms"], T2=t2["rms"], T3=t3["rms"])
    RES["runtime_s"] = time.time() - t0
    RES["peak_rss_mb"] = peak_rss_mb()
    P(f"\nQW7_RAR_EXACT_REPLICATION MUTATE: {6 - bad}/6 twins fail E-1 on content.")
    P(TERM)
    write_out("rar_exact_replication_MUTATE", out, RES)
    return 0 if bad == 0 else 1


def write_out(stem, lines, payload):
    with open(os.path.join(LANE, stem + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(os.path.join(LANE, stem + ".json"), "w") as fh:
        json.dump(payload, fh, indent=1, default=float)
        fh.write("\n")


# ======================================================================================
# arm 2: independent from-scratch re-solve of the AQUAL field on the frozen subset
# ======================================================================================
class Dep:
    """Mass per cell by midpoint sub-sampling of 2 pi r^2 sin(t) dr dt (the grid's own
    quadrature; identical definition to aqual.Grid.deposit, vectorised for speed)."""

    def __init__(self, g, nsub=6):
        u = (np.arange(nsub) + 0.5) / nsub
        r = np.exp(g.xf[:-1, None] + u[None, :] * g.dx)
        dt = (g.tf[1:] - g.tf[:-1]) / nsub
        th = g.tf[:-1, None] + u[None, :] * (g.tf[1:] - g.tf[:-1])[:, None]
        self.R = r[:, None, :, None] * np.sin(th)[None, :, None, :]
        self.z = r[:, None, :, None] * np.cos(th)[None, :, None, :]
        self.w = (2 * np.pi * (r ** 3)[:, None, :, None] * np.sin(th)[None, :, None, :]
                  * (g.dx / nsub) * dt[None, :, None, None])

    def __call__(self, rho_fn):
        return np.sum(rho_fn(self.R, self.z) * self.w, axis=(2, 3))


def vc2(g, Phi, R):
    """Signed V_c^2 = dPhi/dln r on the plane-adjacent row (aqual.midplane_vc without the clip)."""
    return np.interp(np.log(R), g.xc, np.gradient(Phi[:, -1], g.xc))


def build_components(q, g, dep, ZG=0.15, bulge="shell"):
    """The frozen QX8 baryon model, re-implemented from FROZEN_CRITERIA.md:
       disc   Sigma = U SBdisk(R), log-log interp, exp(-(R-R_last)/R_d) tail, cut at R_last+6R_d,
              vertical exp(-|z|/z_d)/(2 z_d), z_d = 0.196 R_d^0.633
       gas    NNLS on sech^2 annuli (z_g = 0.15), edges at geometric midpoints, outer 1.1 R_last,
              Newtonian basis from the solver with one LU factorisation
       bulge  M(<r) = Vbul^2 r/G running-max, rho = dM/dr/(4 pi r^2); 'shell' = mass per spherical
              shell over its own volume (the recorded implementation, see DEPARTURES D2),
              'diff' = the same mass divided by 4 pi r_mid^2 dr (the criteria text's literal form)
    """
    R = q["R"]
    Rd = max(q["meta"]["Rdisk"], 0.05)
    zd = 0.196 * Rd ** 0.633
    SB = np.asarray(q["SBd"], float) * 1e6
    pos = SB > 0
    if pos.sum() >= 2:
        lR, lS = R[pos], np.log(SB[pos])

        def Sig(Rx):
            inner = np.interp(Rx, lR, lS, left=lS[0], right=lS[-1])
            out = lS[-1] - (Rx - lR[-1]) / Rd
            v = np.where(Rx <= lR[-1], inner, out)
            return np.where(Rx <= lR[-1] + 6 * Rd, np.exp(v), 0.0)
        Md = dep(lambda Rx, z: Sig(Rx) * np.exp(-np.abs(z) / zd) / (2 * zd))
    else:
        Md = np.zeros((g.nr, g.nt))
    Vb = np.asarray(q["Vbul"], float)
    if np.any(Vb > 0):
        Mr = np.maximum.accumulate(np.maximum(Vb ** 2 * R / A.G, 0.0))
        rr = np.concatenate([[0.0], R])
        MM = np.concatenate([[0.0], Mr])
        rho_s = np.zeros(len(R) + 1)
        if bulge == "shell":
            rho_s[1:] = np.diff(MM) / (4.0 / 3.0 * np.pi * np.diff(rr ** 3))
            rmid = rr
        else:
            rmid = 0.5 * (rr[1:] + rr[:-1])
            rho_s[1:] = np.diff(MM) / (4 * np.pi * rmid ** 2 * np.diff(rr))

        def rho_b(Rx, z):
            r = np.sqrt(Rx * Rx + z * z)
            k = np.searchsorted(rmid, r, side="right")
            out = np.where(k < len(rmid), rho_s[np.minimum(k, len(rho_s) - 1)], 0.0)
            return np.where(r <= rr[-1], out, 0.0)
        Mb = dep(rho_b)
    else:
        Mb = np.zeros((g.nr, g.nt))
    # gas: one Newtonian LU, then NNLS on unit-norm columns
    edges = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * R[-1]]])
    An = A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc()
    lu = A.spla.splu(An)
    nsolve = lambda M: lu.solve(4 * np.pi * A.G * M.ravel()).reshape(g.nr, g.nt)
    basis = []
    Mann = []
    for k in range(len(edges) - 1):
        a, b = edges[k], edges[k + 1]
        Mk = dep(lambda Rx, z, a=a, b=b: ((Rx >= a) & (Rx < b)) / (np.pi * (b * b - a * a))
                 / (2 * ZG * np.cosh(np.clip(z / ZG, -50, 50)) ** 2))
        Mann.append(Mk)
        basis.append(vc2(g, nsolve(Mk), R))
    B = np.array(basis).T
    y = np.sign(q["Vgas"]) * q["Vgas"] ** 2
    if np.any(y > 0):
        cn = np.maximum(np.linalg.norm(B, axis=0), 1e-300)
        try:
            wss, _ = A_nnls(B / cn, y, maxiter=200 * B.shape[1])
        except RuntimeError:
            from scipy.optimize import lsq_linear
            wss = lsq_linear(B / cn, y, bounds=(0, np.inf), lsmr_tol="auto", max_iter=10000).x
        wts = wss / cn
    else:
        wts = np.zeros(B.shape[1])
    Mg = np.tensordot(wts, np.array(Mann), axes=1) if len(Mann) else np.zeros((g.nr, g.nt))
    v2 = {k: vc2(g, nsolve(M), R) for k, M in (("gas", Mg), ("disk", Md), ("bul", Mb))}
    return dict(Mg=Mg, Md=Md, Mb=Mb, v2=v2, zd=zd, n_ann=len(Mann))


def A_nnls(B, y, maxiter):
    from scipy.optimize import nnls
    return nnls(B, y, maxiter=maxiter)


def solve_T(q, comp, g, a0, nodes=NODES):
    """Re-solve the AQUAL PDE at each U node and form the record's field correction T."""
    R = q["R"]
    Ts = []
    res = []
    its = []
    Phi0 = None
    for U in nodes:
        M = comp["Mg"] + U * comp["Md"] + 1.4 * U * comp["Mb"]
        Phi, r, it = A.solve(g, M, a0, mu_one=False, tol=1e-7, maxit=400, Phi0=Phi0)
        Phi0 = Phi
        gx = vc2(g, Phi, R) / R
        gN = (comp["v2"]["gas"] + U * comp["v2"]["disk"] + 1.4 * U * comp["v2"]["bul"]) / R
        ok = (gx > 0) & (gN > 0)
        T = np.where(ok, np.log10(np.where(ok, gx, 1.0) / np.where(ok, nu(gN / a0) * gN, 1.0)), 0.0)
        Ts.append(T)
        res.append(float(r))
        its.append(int(it))
    return np.array(Ts), res, its


def k4_one(q, comp, R):
    """QX8's K4: weighted rms fractional difference of the solver's V_bar^2 at U = 0.5."""
    v2s = comp["v2"]["gas"] + 0.5 * comp["v2"]["disk"] + 0.7 * comp["v2"]["bul"]
    v2d = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    m = (np.abs(v2d) > 1.0) & (q["Vobs"] > 0)
    W = 1.0 / (np.clip(q["eV"], 1, None) / np.clip(q["Vobs"], 1, None)) ** 2
    if not m.any():
        return float("nan")
    return float(np.sqrt(np.sum(W[m] * ((v2s[m] - v2d[m]) / np.abs(v2d[m])) ** 2) / max(np.sum(W[m]), 1e-300)))


def select_subset(gals, meta):
    """Frozen rule: quartiles of M_b (frozen mass model at U=0.5 at R_last), 6 per quartile at
    rank positions round(linspace(0, n_stratum-1, 6)) -- endpoints included."""
    Mb = np.array([max(np.sign(q["Vgas"][-1]) * q["Vgas"][-1] ** 2
                       + 0.5 * q["Vdisk"][-1] ** 2 + 0.7 * q["Vbul"][-1] ** 2, 1e-6)
                   * q["R"][-1] / A.G for q in gals])
    order = np.argsort(np.log10(Mb), kind="stable")
    picks = []
    strata = []
    for k in range(4):
        grp = order[0:44] if k == 0 else order[44:88] if k == 1 else order[88:132] if k == 2 else order[132:]
        idx = [int(np.clip(round(p), 0, len(grp) - 1)) for p in np.linspace(0, len(grp) - 1, 6)]
        pk = [int(grp[j]) for j in idx]
        picks += pk
        strata.append(dict(quartile=k + 1, n=len(grp), picks=pk,
                           logMb=(float(np.log10(Mb[grp[0]])), float(np.log10(Mb[grp[-1]])))))
    return picks, Mb, strata


def run_field():
    t0 = time.time()
    out = []
    P = lambda s="": (print(s, flush=True), out.append(str(s)))
    G = load_galaxies()
    meta = load_meta()
    for q in G:
        q["meta"] = meta[q["name"]]
    picks, Mb, strata = select_subset(G, meta)
    P("QW7_RAR_EXACT_REPLICATION -- independent re-solve of the exact AQUAL field on the frozen "
      "24-galaxy subset (E-2, E-3, controls).")
    P(f"subset: 6 per quartile of log10 M_b (frozen mass model at U 0.5 at R_last); "
      f"span log10 M_b {np.log10(Mb).min():.2f}..{np.log10(Mb).max():.2f}")
    for s in strata:
        P(f"  Q{s['quartile']} n {s['n']:2d} logMb [{s['logMb'][0]:.2f},{s['logMb'][1]:.2f}] "
          + ", ".join(G[i]["name"] for i in s["picks"]))
    RES = dict(lane="QW7_RAR_EXACT_REPLICATION", arm="field", subset=[], checks={},
               strata=[{k: v for k, v in s.items() if k != "picks"} for s in strata])
    per = []
    for i in picks:
        q = G[i]
        g = A.Grid(0.02 * q["R"][0], 300.0 * q["R"][-1], 160, 48, p=2.0)
        dep = Dep(g)
        comp = build_components(q, g, dep)
        rec = dict(name=q["name"], index=i, npts=int(len(q["R"])), logMb=float(np.log10(Mb[i])),
                   k4_mine=k4_one(q, comp, q["R"]), n_ann=comp["n_ann"], zd=comp["zd"], footings={})
        for foot in ("canonical", "alt"):
            t0f = time.time()
            a0 = A.a0_kpc(A0[foot])
            T, res, its = solve_T(q, comp, g, a0)
            pt = np.load(os.path.join(PARTS, foot, f"{i:03d}.npz"), allow_pickle=False)
            Tc = np.asarray(pt["T"], float)
            d = np.abs(T - Tc)
            dV2 = dT_to_dV2(d.max())
            rec["footings"][foot] = dict(T_mine=T, T_committed=Tc, max_dT=float(d.max()),
                                         mean_dT=float(d.mean()), max_dV2=float(dV2),
                                         res=res, its=its, k4_committed=float(pt["k4"]),
                                         zero_flips=int(((T == 0) != (Tc == 0)).sum()), secs=time.time() - t0f)
        per.append(rec)
        ff = rec["footings"]
        P(f"{q['name']:10s} npts {len(q['R']):3d} logMb {rec['logMb']:6.3f} | "
          f"can max|dT| {ff['canonical']['max_dT']:.2e} (dV2 {ff['canonical']['max_dV2']:.2e}) | "
          f"alt {ff['alt']['max_dT']:.2e} (dV2 {ff['alt']['max_dV2']:.2e}) | "
          f"k4 {rec['k4_mine']:.4f}/{ff['canonical']['k4_committed']:.4f} | "
          f"resmax {max(ff['canonical']['res']):.1e}/{max(ff['alt']['res']):.1e}")

    # ladder check on the four quartile-first picks: 240 x 72
    ladder = []
    for s in strata:
        i = s["picks"][0]
        q = G[i]
        gL = A.Grid(0.02 * q["R"][0], 300.0 * q["R"][-1], 240, 72, p=2.0)
        compL = build_components(q, gL, Dep(gL))
        for foot in ("canonical", "alt"):
            T, res, _ = solve_T(q, compL, gL, A.a0_kpc(A0[foot]), nodes=NODES)
            rec = next((r for r in per if r["index"] == i), None)
            if rec is None:
                continue
            ladder.append(dict(name=q["name"], foot=foot,
                               max_dT_vs_160=float(np.abs(T - rec["footings"][foot]["T_mine"]).max()),
                               max_dT_vs_committed=float(np.abs(T - rec["footings"][foot]["T_committed"]).max()),
                               res=res))
        P(f"[ladder] {q['name']:10s} 240x72 vs 160x48 max|dT| "
          + " / ".join(f"{l['max_dT_vs_160']:.4f}" for l in ladder[-2:]))

    # ---- E-2 / E-3 / E-3b / E-3c -----------------------------------------------------
    parts_c = {foot: load_parts(foot, len(G)) for foot in ("canonical", "alt")}
    for foot in ("canonical", "alt"):
        a0 = A0[foot]
        mx = max(r["footings"][foot]["max_dT"] for r in per)
        mxV2 = max(r["footings"][foot]["max_dV2"] for r in per)
        e2 = mxV2 <= E2_TOL
        s_full = grade_arm(G, parts_c[foot], a0, "exact")["rms"]
        s_sub_c = grade_arm([G[i] for i in picks], [parts_c[foot][i] for i in picks], a0, "exact")["rms"]
        myparts = [dict(name=r["name"], T=r["footings"][foot]["T_mine"]) for r in per]
        s_sub_m = grade_arm([G[i] for i in picks], myparts, a0, "exact")["rms"]
        hybrid = list(parts_c[foot])
        for r in per:
            hybrid[r["index"]] = dict(name=r["name"], T=r["footings"][foot]["T_mine"])
        s_hyb = grade_arm(G, hybrid, a0, "exact")["rms"]
        e3 = abs(s_sub_c - s_full) <= E3_TOL
        e3b = abs(s_sub_m - s_sub_c) <= E3_TOL
        e3c = abs(s_hyb - s_full) <= E3_TOL
        k4s = np.array([r["k4_mine"] for r in per])
        k4c = np.array([r["footings"][foot]["k4_committed"] for r in per])
        P(f"\n=== {foot}")
        P(f"[E-2] 24-galaxy subset vs committed fields: max |dT| {mx:.2e} dex -> max relative dV^2 "
          f"{mxV2:.2e} <= {E2_TOL:g} -> {'PASS' if e2 else 'FAIL'}")
        P(f"[E-3] subset pooled weighted rms {s_sub_c:.6f} vs full-sample {s_full:.6f}  "
          f"|d| {abs(s_sub_c - s_full):.6f} <= {E3_TOL:g} -> {'PASS' if e3 else 'FAIL'}")
        P(f"[E-3b] re-solve fidelity: subset rms from my T {s_sub_m:.6f} vs committed T {s_sub_c:.6f}  "
          f"|d| {abs(s_sub_m - s_sub_c):.2e} -> {'PASS' if e3b else 'FAIL'}")
        P(f"[E-3c] hybrid: full-sample rms with the 24 parts replaced by my T {s_hyb:.14f} vs "
          f"{s_full:.14f}  |d| {abs(s_hyb - s_full):.2e} -> {'PASS' if e3c else 'FAIL'}")
        P(f"[K4] baryon reconstruction: median {np.nanmedian(k4s):.4f} (mine) vs "
          f"{np.nanmedian(k4c):.4f} (committed); max |diff| {np.nanmax(np.abs(k4s - k4c)):.4f}")
        P(f"[K7] max Picard residual over the subset: "
          f"{max(max(r['footings'][foot]['res']) for r in per):.1e} (solve tol 1e-7)")
        RES["checks"][foot] = dict(E2=dict(ok=e2, max_dT=mx, max_dV2=mxV2, tol=E2_TOL),
                                   E3=dict(ok=e3, subset=s_sub_c, full=s_full, tol=E3_TOL),
                                   E3b=dict(ok=e3b, mine=s_sub_m, committed=s_sub_c, tol=E3_TOL),
                                   E3c=dict(ok=e3c, hybrid=s_hyb, full=s_full, tol=E3_TOL),
                                   K4=dict(median_mine=float(np.nanmedian(k4s)),
                                           median_committed=float(np.nanmedian(k4c)),
                                           max_abs_diff=float(np.nanmax(np.abs(k4s - k4c)))))
    ok = {"E2_can": RES["checks"]["canonical"]["E2"]["ok"], "E2_alt": RES["checks"]["alt"]["E2"]["ok"],
          "E3_can": RES["checks"]["canonical"]["E3"]["ok"], "E3_alt": RES["checks"]["alt"]["E3"]["ok"],
          "E3b_can": RES["checks"]["canonical"]["E3b"]["ok"], "E3b_alt": RES["checks"]["alt"]["E3b"]["ok"],
          "E3c_can": RES["checks"]["canonical"]["E3c"]["ok"], "E3c_alt": RES["checks"]["alt"]["E3c"]["ok"]}
    order = ["E2_can", "E2_alt", "E3_can", "E3_alt", "E3b_can", "E3b_alt", "E3c_can", "E3c_alt"]
    npass = sum(bool(ok[k]) for k in order)
    RES["checks"]["summary"] = ok
    RES["checks"]["n_pass"] = npass
    RES["checks"]["n_total"] = len(order)
    RES["subset"] = [{k: (v.tolist() if isinstance(v, np.ndarray) else v)
                      for k, v in r.items() if k != "footings"} |
                     {f: {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv)
                          for kk, vv in r["footings"][f].items()}
                      for f in ("canonical", "alt")} for r in per]
    RES["ladder"] = ladder
    RES["runtime_s"] = time.time() - t0
    RES["peak_rss_mb"] = peak_rss_mb()
    P(f"\nchecks: {npass}/{len(order)} PASS  " + " ".join(f"{k}={'PASS' if ok[k] else 'FAIL'}" for k in order))
    P(f"runtime {RES['runtime_s']:.1f} s; peak RSS {RES['peak_rss_mb']:.1f} MB")
    P(f"QW7_RAR_EXACT_REPLICATION field COMPLETE: {npass}/{len(order)} checks PASS.")
    P(TERM)
    write_out("rar_field_verification", out, RES)
    return 0 if npass == len(order) else 1


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "grade"
    if cmd == "grade":
        sys.exit(run_grade("--mutate" in sys.argv))
    elif cmd == "field":
        sys.exit(run_field())
    else:
        print("usage: rar_exact_replication.py [grade|field] [--mutate]")
        sys.exit(2)
