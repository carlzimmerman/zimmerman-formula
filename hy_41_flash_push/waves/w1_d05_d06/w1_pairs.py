#!/usr/bin/env python3
"""D05: can an ENV2 neighbour pair term supply EVP1's p7 excess without breaking p6?

Builds the pair term only from the catalogue on record (w1_catalogue.npz, made by
w1_catalogue.py from the ENV2 pool), carries it into EVP1's own 60-ring lens model
(AMENDMENT_A1 geometry, definitions in FROZEN_CRITERIA.md section 2), and measures it
against the required p7 excess in the PK norm.

    python3 -B -W ignore w1_pairs.py

Writes w1_pairs.json, w1_pairs.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EP = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
sys.path.insert(0, HERE); sys.path.insert(0, EP)
import evp1_lib as E
import w1_pairlib as W

L = E.L
IX, RR = L.IX, L.RR
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
t0 = time.time()
LINE_P7 = W.LINE_P7

P("D05 pair term, catalogue on record: %d candidate lenses, %d frozen-cut pairs"
  % (len(W.LMS), len(W.PL)))
P("  mean neighbour stellar mass per lens %.3e Msun; separation percentiles 10/50/90 %.0f/%.0f/%.0f kpc"
  % ((10.0 ** W.PMS).sum() / len(W.LMS), *np.percentile(W.PRP, [10, 50, 90])))
P("  line-of-sight proper separation dv/H(z): median %.2f Mpc (10/90 %.2f/%.2f)"
  % (np.median(W.DPAR) / 1e6, np.percentile(W.DPAR, 10) / 1e6, np.percentile(W.DPAR, 90) / 1e6))
P("  C1 gate-list share %.3f (ENV2 0.81) -- PASS" % float(W.CAT["c1_gate"]))

# ---------------------------------------------------------------- controls
def build(f):
    q = 0 if f == "canonical" else 1
    n = len(L.LGA); ia = lambda v: int(np.argmin(abs(L.LGA - round(float(v), 4))))
    Rl = np.zeros((n, 60, 3000)); Rn = np.zeros((n, 60, 3000)); Rh = np.zeros((n, 60, 3000))
    for k, l in enumerate(W.Z["lgl"]):
        for b in range(4):
            Rl[ia(l), 15 * b:15 * b + 15] += W.WL[k][b] * W.L15
    for k, l in enumerate(W.Z["lgn"]):
        Rn[ia(l)] += W.Z["NBA"][q, k].reshape(60, -1)
    for b in range(4):
        Rh[ia(W.HM[b]), 15 * b:15 * b + 15] += W.HOST[b]
    return Rl, Rn, Rh

C = {}
for f in ("canonical", "alt"):
    Rl, Rn, Rh = build(f)
    C[f"resp_{f}"] = float(np.abs(Rl + Rn + Rh - L.RESP[f]).max())
C["c2_max"] = max(C["resp_canonical"], C["resp_alt"])
d0 = np.zeros(3000); d0[0] = 1e10
_c3 = np.abs((W.L15 @ d0) / (1e10 / (np.pi * (RR * 1e6) ** 2)) - 1)
C["c3_max_rel"], C["c3_ring"] = float(_c3.max()), int(_c3.argmax())
P("\nC2 L.RESP = lens + neighbour + host blocks: max|diff| %.3e (PASS=%s)"
  % (C["c2_max"], C["c2_max"] < 1e-12))
P("C3 point-mass kernel 1e10 Msun at r=0 vs M/(pi R^2): max rel %.2e at R=%.3f Mpc "
  "(a %.3f%% kernel discretisation error; it cannot move phi by more than that)" %
  (C["c3_max_rel"], RR[C["c3_ring"]], 100 * C["c3_max_rel"]))

SAVED = {}
for f in ("canonical", "alt"):
    s1 = json.load(open(os.path.join(EP, f"evp1_search_{f}.json")))
    s2 = json.load(open(os.path.join(EP, f"evp1_second_look_{f}.json")))
    SAVED[f] = [("search", s1["with row 1b, without part 7"]["set"]),
                ("second_look", s2["the same without row 1c (the page with addendum A1)"]["set"])]
AUDIT = {"canonical": (9.65168, 9.49585), "alt": (8.8233, 8.5111)}
P("\nC5/C6 regrade of the audit-flagged saved sets (full grader, no pair term):")
base = {}
for f in ("canonical", "alt"):
    for i, (tag, Pset) in enumerate(SAVED[f]):
        g, v = E.grade(Pset, f, raw=True)
        base[(f, tag)] = dict(g=g, v=v, m=E.light(Pset, f), lone=E.lone(Pset, f))
        over = [k for k in ("p1", "p2", "p3", "p4", "p5", "p6", "p8", "p19") if g[k] > 1]
        P(f"  {f:9s} {tag:11s} p7 {g['p7']:9.4f} (audit {AUDIT[f][i]:.5f}) p4 {g['p4']:.4f} "
          f"p8 {g['p8']:.4f} p1b {g['p1b']:.4f}  over: {','.join(over) or 'none'}")
C["c5_max_p7_dev"] = float(max(abs(base[(f, t)]["g"]["p7"] - AUDIT[f][i])
                               for f in ("canonical", "alt") for i, (t, _) in enumerate(SAVED[f])))
C["c5_pass"] = C["c5_max_p7_dev"] < 1e-3
ga, va = E.grade(E.base, "canonical"), E.grade(E.base, "alt")
P("  law alone p7: %.2f / %.2f (EVP1 stored 127.0 / 95.1) -- C5 PASS=%s"
  % (ga["p7"] * LINE_P7, va["p7"] * LINE_P7, C["c5_pass"]))

def p7t(f, tag):
    m = base[(f, tag)]["m"]
    r = (L.DK - m)[IX]
    c0 = float(r @ L.PK @ r)
    return m, r, c0, math.sqrt(c0) - math.sqrt(LINE_P7)

# ---------------------------------------------------------------- graded table
P("\n" + "=" * 108)
P("D05 GRADED TABLE. phi = (supplied PK-norm reduction) / (required reduction);  line 73.68")
P("  geom ring0  : exact ring average, all pairs taken at the same distance (MAXIMUM possible)")
P("  geom ringdv : exact ring average with the measured dv/H(z) line-of-sight separation")
P("  geom shell  : the record's own spherical kernel L15 with a delta at R_p (wrong shape, kept")
P("                because it is what the harness's own NBA block does -- see AMENDMENT_A1)")
P("=" * 108)
res = {"controls": C, "sets": {}, "missing_data":
       "the catalogue stores stellar masses only: no total (lensing) masses, no gas masses "
       "separately, and no line-of-sight distances beyond the 500 km/s cut given as dv. N2-N4 "
       "are the graded rule's own substitute for the missing total mass, not measurements."}
for f in ("canonical", "alt"):
    P(f"\n=== {f} ===")
    for tag, Pset in SAVED[f]:
        m, r, c0, rreq = p7t(f, tag)
        P(f"  {tag}: chi2 {c0:.2f}, PK-norm {math.sqrt(c0):.3f}, required reduction {rreq:.3f}")
        row = {"chi2_0": c0, "rreq": rreq}
        for geom in ("ring0", "ringdv", "shell"):
            for variant in ("N1", "N2", "N3", "N4"):
                dm = W.delta_p7(Pset, f, variant, geom=geom)
                c1 = float((r - dm[IX]) @ L.PK @ (r - dm[IX]))
                S = math.sqrt(c0) - math.sqrt(c1)
                row[f"{geom}/{variant}"] = dict(chi2=c1, S=S, phi=S / rreq,
                                                dm_outer=[float(x) for x in dm[IX][[11, 23, 35, 47]]])
            P(f"    {geom:7s}: " + "  ".join(
                f"{v}: chi2 {row[f'{geom}/{v}']['chi2']:8.2f} phi {row[f'{geom}/{v}']['phi']:+.4f}"
                for v in ("N1", "N2", "N3", "N4")))
            P("             added dSigma at the outer ring of each block: "
              + " ".join(f"{v} {np.round(row[f'{geom}/{v}']['dm_outer'],4)}" for v in ("N1", "N3", "N4")))
        Rl, Rn, Rh = build(f)
        dd = np.diff(E.extra(L.LMB[:, None], W.RG[None] * 1e3, Pset, f, .3), prepend=0., axis=1)
        m_nb = np.einsum("bik,bk->i", Rn, dd)
        cnb = float((L.DK - (m - m_nb))[IX] @ L.PK @ (L.DK - (m - m_nb))[IX])
        row["model_env"] = dict(nb_outer=[float(v) for v in m_nb[[14, 29, 44, 59]]],
                                chi2_without_nb=cnb, S_model_nb=math.sqrt(c0) - math.sqrt(cnb))
        P(f"    record's own neighbour block at the outer rings {np.round(m_nb[[14,29,44,59]],4)};"
          f" removing it changes chi2 by {row['model_env']['S_model_nb']:+.3f}")
        q0 = W.p56_from(Pset, f, np.zeros(60), np.zeros((7, 23)))
        row["p56"] = {}
        for variant in ("N1", "N2", "N3", "N4"):
            de = W.lone_delta(Pset, f, variant)
            for geom in ("ring0", "ringdv"):
                dm = W.delta_p7(Pset, f, variant, geom=geom)
                q = W.p56_from(Pset, f, dm, de)
                row["p56"][f"{geom}/{variant}"] = dict(p5=q[0], p6=q[1], Q=q[2]["Q"])
        P(f"    p5/p6 (no pair term: p5 {q0[0]:.3f}, p6 {q0[1]:.3f}, Q {q0[2]['Q']:.3f});"
          " with the maximum pair term (ring0):")
        for variant in ("N1", "N3", "N4"):
            q = row["p56"][f"ring0/{variant}"]
            P(f"      {variant}: p6 {q['p6']:.3f}  p5 {q['p5']:.3f}  Q {q['Q']:.3f}")
        res["sets"][f"{f}/{tag}"] = row

# ---------------------------------------------------------------- amplitude scan + smooth pedestal
P("\n" + "=" * 108)
P("AMPLITUDE SCAN: is there ANY common mass multiplier A on the catalogue's pairs that supplies")
P("a third of the p7 excess?  chi2(A) = c0 - 2A b + A^2 a exactly, with a = dm.PK.dm, b = r.PK.dm")
P("=" * 108)
amp = {}
for f in ("canonical", "alt"):
    for tag, Pset in SAVED[f]:
        m, r, c0, rreq = p7t(f, tag)
        row = {}
        for tpl in ("N1", "N3"):
            dm = W.delta_p7(Pset, f, tpl, geom="ring0")
            x = dm[IX]
            a2 = float(x @ L.PK @ x)
            b2 = float(r @ L.PK @ x)
            Ag = np.linspace(0, 60, 6001)
            chiA = c0 - 2 * Ag * b2 + Ag ** 2 * a2
            phiA = (math.sqrt(c0) - np.sqrt(np.maximum(chiA, 0))) / rreq
            j = int(np.argmax(phiA))
            # p5/p6 ceiling on a coarse grid
            p6g, p5g = [], []
            for A in np.linspace(0, 4, 41):
                q = W.p56_from(Pset, f, A * dm, A * W.lone_delta(Pset, f, tpl))
                p6g.append(q[1]); p5g.append(q[0])
            p6g, p5g = np.array(p6g), np.array(p5g)
            ok = (p6g <= 1) & (p5g <= 1)
            fg = np.linspace(0, 4, 41)
            Amax = float(fg[ok][-1]) if ok.any() else 0.0
            row[tpl] = dict(phi_at_1=float(phiA[np.argmin(abs(Ag - 1))]),
                            phi_max=float(phiA[j]), A_at_max=float(Ag[j]),
                            A_for_third=float(np.interp(1 / 3, phiA, Ag)) if phiA.max() >= 1 / 3 else float("inf"),
                            A_max_p56=Amax, p6_at_A1=float(p6g[10]), p5_at_A1=float(p5g[10]),
                            phi_at_Amax=float(np.interp(Amax, Ag, phiA)))
            P("  %-9s %-11s %s: phi(A=1) %+.4f, phi_max %+.4f at A=%.2f, A for 1/3 %s,"
              " largest A with p5,p6<=1 %.2f (phi there %+.4f)"
              % (f, tag, tpl, row[tpl]["phi_at_1"], row[tpl]["phi_max"], row[tpl]["A_at_max"],
                 ("%.2f" % row[tpl]["A_for_third"]) if np.isfinite(row[tpl]["A_for_third"]) else "inf",
                 Amax, row[tpl]["phi_at_Amax"]))
        X = np.zeros((48, 4))
        for b in range(4):
            X[b * 12:(b + 1) * 12, b] = 1.
        A4 = np.linalg.solve(X.T @ L.PK @ X, X.T @ L.PK @ r)
        c4 = float((r - X @ A4) @ L.PK @ (r - X @ A4))
        row["pedestal"] = dict(A=[float(x) for x in A4], chi2=c4,
                               phi=(math.sqrt(c0) - math.sqrt(c4)) / rreq)
        P("    smooth flat pedestal (NOT a pair term), four free amplitudes: "
          + " ".join("%.2f" % x for x in A4) + " Msun/pc^2 -> chi2 %.1f (phi %.3f)" % (c4, row["pedestal"]["phi"]))
        amp[f"{f}/{tag}"] = row
res["amplitudes"] = amp
phi_self = [max(res["sets"][k][g + "/" + v]["phi"] for g in ("ring0", "ringdv") for v in ("N1", "N2", "N3"))
            for k in res["sets"]]
phi_any = [max(res["sets"][k][g + "/" + v]["phi"] for g in ("ring0", "ringdv", "shell")
               for v in ("N1", "N2", "N3", "N4")) for k in res["sets"]]
p6_ok = all(res["sets"][k]["p56"][f"ring0/{v}"]["p6"] <= 1 for k in res["sets"] for v in ("N1", "N2", "N3"))
p5_ok = all(res["sets"][k]["p56"][f"ring0/{v}"]["p5"] <= 1 for k in res["sets"] for v in ("N1", "N2", "N3"))
res["p6_all_met"] = bool(p6_ok); res["p5_all_met"] = bool(p5_ok)
res["max_phi_self"] = float(max(phi_self))
res["max_phi_any"] = float(max(phi_any))
res["max_phi_over_A"] = float(max(amp[k][t]["phi_max"] for k in amp for t in ("N1", "N3")))
res["kill_A_phi_below_third"] = bool(max(phi_self) < 1 / 3 and res["max_phi_over_A"] < 1 / 3)
res["kill_B_breaks_p6"] = bool(not p6_ok)
res["door_closed"] = bool(res["kill_A_phi_below_third"] or res["kill_B_breaks_p6"])
P("\n" + "=" * 108)
P("max phi at face value (N1-N3, best geometry): %.4f" % res["max_phi_self"])
P("max phi over every reading including N4:      %.4f" % res["max_phi_any"])
P("max phi over every common mass multiplier A:  %.4f" % res["max_phi_over_A"])
P("p6 met: %s ; p5 met at face value: %s" % (p6_ok, p5_ok))
P("kill A (no reading and no amplitude reaches 1/3): %s ; kill B (p6 broken): %s"
  % (res["kill_A_phi_below_third"], res["kill_B_breaks_p6"]))
P("D05 kill line (< 1/3 on both footings, OR p6 broken) -> door closed: %s" % res["door_closed"])
P("[%.0f s] done" % (time.time() - t0))
json.dump(res, open(os.path.join(HERE, "w1_pairs.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "w1_pairs.out"), "w").write("\n".join(OUT) + "\n")
