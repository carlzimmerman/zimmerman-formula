#!/usr/bin/env python3
"""KLP2 gate 3: G6 outer globular clusters, the record's row for any kernel (FROZEN_CRITERIA section 2.3).

Copied (with changes noted) from closure_2026_12_03/ARA3_action_search_all_gates/gateG6_outer_globulars/g6_arm_a_globulars.py
@ 017c535938 (that script runs at module level and cannot be imported): the data block (CFG332 clusters, Baumgardt distances
and RV bins), Mb_hi, EBR, g_mw, tables(), prior_of, lnL_sig, chi2_law, d10_curve, the row (dchi2_rec against min of D10's
grid and the kernel), the word and the robustness variants. Changes: (i) the likelihood tables are D10's stored tables
(the record's check A2 showed its recomputation equals them to < 1e-9), not recomputed; (ii) tables are computed for the
primary set only (NGC 2419, Pal 4, Pal 14), which is all the row uses; (iii) a kernel is any object with q, dq, nu (g6_solver's
interface), here also the lane's tabulated kernel. g6_solver.py and D10's d10_solver.py are imported read-only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import math
import os
import sys

import numpy as np

import klp2_common as K

G6DIR = os.path.join(K.REPO, "closure_2026_12_03", "ARA3_action_search_all_gates", "gateG6_outer_globulars")
sys.path.insert(0, G6DIR)
import g6_solver as S  # noqa: E402
sys.path.pop(0)

G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
UPS_V, WID = 1.6, 0.15
A_H = 3.0 * kpc
GE2_8KPC = 2.0592e-10
D10J = os.path.join(S.D10DIR, "d10_native_lstar_results.json")
CFG332 = os.path.join(K.REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")
GCDIR = os.path.join(K.REPO, "real_research", "data", "globular_clusters")
RECORD = os.path.join(G6DIR, "g6_arm_a_globulars_results.json")

CL = json.load(open(CFG332))
GC = CL["clusters"]; UMF = CL["route2"]["ups_mf"]


def _rows(fn):
    out = {}
    for line in open(fn, encoding="utf-8"):
        if line.startswith("#") or line.startswith("ClusterName"):
            continue
        f = line.rstrip("\n").split("\t"); out.setdefault(f[0], []).append(f)
    return out


_par = _rows(os.path.join(GCDIR, "baumgardt_gc_parameters.tsv"))
_prof = _rows(os.path.join(GCDIR, "baumgardt_gc_veldisp_profiles.tsv"))
for g in GC:
    D = float(_par[g["name"]][0][3].split("+-")[0]); g["D"] = D
    pr = [p for p in _prof[g["name"]] if p[6] == "RV"]
    g["Rbin_pc"] = float(pr[0][1]) / 206265.0 * D * 1e3 if len(pr) == 1 else g["rhl"]
    g["Rbin"] = g["Rbin_pc"] / g["rhl"]
PRIMARY = ["NGC 2419", "Pal 4", "Pal 14"]
GCD = {g["name"]: g for g in GC}


def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0)
    return gN * (8 * kpc + A_H) ** 2 / G / Msun


EBR = {foot: {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)} for foot, a0 in A0.items()}
EKS = ("E_lo", "E_mid", "E_hi"); PKS = ("P1", "P2", "P3")
GR = S.Grid2D(nper=24, Nt=16)
D10 = json.load(open(D10J))
UPSG = np.array(D10["Ups_grid"]); LG = np.array(D10["L_grid"])
STORED = {tuple(k.split("|")): np.array(v) for k, v in D10["sigma_tables"].items()}
SIGI = np.array(D10["sigma_int_grid"])
LIK = {(n, f): np.array(D10["lik_tables"][f"{n}|{f}"]) for n in [g["name"] for g in GC] for f in (0.0, 0.1, 0.3, 0.5)}
RB = 0.8
LU = np.linspace(math.log(UPSG[0]), math.log(UPSG[-1]), 600)


class TabKernel(S.Kernel):
    """the lane's tabulated kernel in g6_solver's interface: q = 1 - mu(x), dq/dx, nu(y)."""

    def __init__(self, v, name):
        self.v = np.asarray(v, float); self.name = name
        self.nm1 = K.nm1_table(self.v)
        self.T = K.AqualTable(self.nm1)

    def q(self, x):
        return self.T.q(x)

    def dq(self, x):
        return self.T.dq(x)

    def mu(self, x):
        return self.T.mu(x)

    def nu(self, y):
        return 1.0 + self.nm1(np.asarray(y, float))


def g_mw(Kn, R_kpc, Mb, a0):
    gN = G * Mb * Msun / (R_kpc * kpc + A_H) ** 2
    return float(S.law_v(Kn, gN / a0)) * a0


def tables(Kn, mwK, foot, ek, g, upsg=UPSG):
    """[E-P, E-V, E-W, E-P with tracer b = 0.8] x upsg, km/s. Kn None = Newton."""
    a0 = A0[foot]; a = g["rhl"] * PC; unit = math.sqrt(a0 * a) / 1e3
    xe = g_mw(mwK, g["RGC"], EBR[foot][ek], a0) / a0
    tab = np.zeros((4, len(upsg))); worst = 0.0
    for iu, ups in enumerate(upsg):
        y = G * ups * g["LV"] * Msun / (a * a * a0)
        if Kn is None:
            rf = GR.re[1:-1]; gr = S.plummer_gN(rf, y)
        else:
            sv = S.GSolver(GR, y, xe, Kn); sv.solve(); worst = max(worst, sv.res); rf, gr = sv.field_monopole()
        s2, vir, wo = S.jeans(rf, gr, [g["Rbin"]])
        tab[:, iu] = [s2[0], vir, wo, S.jeans_tracer(rf, gr, [g["Rbin"]], RB)[0]]
    return np.sqrt(np.maximum(tab, 0)) * unit, worst


def prior_of(pk, name):
    if pk == "P1":
        return UPS_V, WID
    br = "K" if pk == "P2" else "S"; return UMF[br][name][0], UMF[br][name][1]


def lnL_sig(sig, name, pk, f):
    lsig = np.interp(LU, np.log(UPSG), np.log(sig))
    lp = np.interp(lsig, np.log(SIGI), LIK[(name, f)], left=-690.0, right=-690.0)
    c, w = prior_of(pk, name); z = (LU / math.log(10) - math.log10(c)) / w; pr = np.exp(-0.5 * z * z); pr /= np.trapz(pr, LU)
    mx = lp.max(); return mx + math.log(max(np.trapz(pr * np.exp(lp - mx), LU), 1e-300))


def chi2_law(sigd, pk, f, names=PRIMARY):
    return -2 * sum(lnL_sig(sigd[n], n, pk, f) for n in names)


def d10_curve(foot, ek, pk, f, est, names=PRIMARY):
    return np.array([chi2_law({n: STORED[(foot, ek, n)][est, :, il] for n in names}, pk, f, names) for il in range(len(LG) + 2)])


def grade(Kn, foot, mwK=None, variants=True):
    """the record's G6 row and word for kernel Kn on one footing. Kn None = Newton."""
    mwK = Kn if mwK is None else mwK
    if mwK is None:
        mwK = S.MuN(1e9)        # not used for Newton's sigma; Newton's tables do not depend on x_e
    TAB = {}; worst = 0.0
    for ek in EKS:
        for n in PRIMARY:
            TAB[(ek, n)], w = tables(Kn, mwK if Kn is not None else S.Simple(), foot, ek, GCD[n]); worst = max(worst, w)
    cells = {}
    for pk in PKS:
        for ek in EKS:
            c = chi2_law({n: TAB[(ek, n)][0] for n in PRIMARY}, pk, 0.3)
            c10 = d10_curve(foot, ek, pk, 0.3, 0)
            cells[(pk, ek)] = dict(chi2=c, dchi2_rec=c - min(c10.min(), c), dchi2_newton=c - c10[-1])
    vals = {k: v["dchi2_rec"] for k, v in cells.items()}
    nexc = sum(v > 3.84 for v in vals.values())
    word = "FAILS" if nexc == 9 else ("PASSES" if nexc == 0 else f"NOT DECIDED (Upsilon-prior-limited; excluded in {nexc} of 9 cells)")
    out = dict(word=word, n_excluded=nexc, cells={f"{a}|{b}": v for (a, b), v in cells.items()},
               dchi2_range=[min(vals.values()), max(vals.values())], worst_residual=worst,
               xe={n: [g_mw(mwK if Kn is not None else S.Simple(), GCD[n]["RGC"], EBR[foot][ek], A0[foot]) / A0[foot] for ek in EKS] for n in PRIMARY})
    if variants and Kn is not None:
        least = min(vals, key=vals.get); pk, ek = least
        var = {}
        c10 = d10_curve(foot, ek, pk, 0.0, 0); cA = chi2_law({n: TAB[(ek, n)][0] for n in PRIMARY}, pk, 0.0)
        var["f_b=0"] = cA - min(c10.min(), cA)
        c10 = d10_curve(foot, ek, pk, 0.3, 1); cA = chi2_law({n: TAB[(ek, n)][1] for n in PRIMARY}, pk, 0.3)
        var["E-V"] = cA - min(c10.min(), cA)
        tN = {n: tables(None, S.Simple(), foot, ek, GCD[n])[0][3] for n in PRIMARY}
        tS = {n: tables(S.Simple(), S.Simple(), foot, ek, GCD[n])[0][3] for n in PRIMARY}
        cA = chi2_law({n: TAB[(ek, n)][3] for n in PRIMARY}, pk, 0.3)
        var["segregated tracer b = 0.8 a"] = cA - min(cA, chi2_law(tN, pk, 0.3), chi2_law(tS, pk, 0.3))
        c10 = d10_curve(foot, ek, pk, 0.0, 1); cA = chi2_law({n: TAB[(ek, n)][1] for n in PRIMARY}, pk, 0.0)
        var["f_b=0 and E-V together"] = cA - min(c10.min(), cA)
        flips = [k for k, v in var.items() if v <= 3.84]
        out["least_cell"] = [pk, ek]; out["variants_at_least"] = var
        out["label"] = word + (f" (not robust to {', '.join(flips)} in the {pk} {ek} cell)" if (word == "FAILS" and flips) else "")
    else:
        out["label"] = word
    return out


def record_cells(law, foot):
    R = json.load(open(RECORD))
    return {f"{pk}|{ek}": R["row"][f"{law}|{foot}|{pk}|{ek}"]["dchi2_rec"] for pk in PKS for ek in EKS}


def iso_check(Kn, ys=(0.04, 0.3, 3.0)):
    """the record's check B3: isolated 2D solve against the algebraic law nu(y) (exact for spherical AQUAL)."""
    worst = 0.0
    for y in ys:
        sv = S.GSolver(GR, y, 0.0, Kn, isolated=True); sv.solve(); rf, gr = sv.field_monopole()
        gl = S.law_v(Kn, S.plummer_gN(rf, y))
        s2a = S.jeans(rf, gr, [0.83, 1.0])[0]; s2b = S.jeans(rf, gl, [0.83, 1.0])[0]
        worst = max(worst, float(np.max(np.abs(np.sqrt(s2a / s2b) - 1))))
    return worst
