#!/usr/bin/env python3
"""D05 amplitude scan: is there ANY common mass multiplier on the catalogue's pairs that supplies
a third of the required p7 excess, and does it keep p5 and p6 met?

chi2(A) = c0 - 2A b + A^2 a is exact for a term that scales linearly with the neighbour masses
(a = dm.PK.dm, b = r.PK.dm), so the scan needs one pair-term build per reading, not one per A.

    python3 -B -W ignore w1_amplitude.py

Writes w1_amplitude.json, w1_amplitude.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EP = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
sys.path.insert(0, HERE); sys.path.insert(0, EP)
import evp1_lib as E
import w1_pairlib as W

L = E.L; IX = L.IX
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

SAVED = {}
for f in ("canonical", "alt"):
    s1 = json.load(open(os.path.join(EP, f"evp1_search_{f}.json")))
    s2 = json.load(open(os.path.join(EP, f"evp1_second_look_{f}.json")))
    SAVED[f] = [("search", s1["with row 1b, without part 7"]["set"]),
                ("second_look", s2["the same without row 1c (the page with addendum A1)"]["set"])]
AG = np.linspace(0, 40, 40001)
res = {}
P("D05 amplitude scan (line 73.68). phi = PK-norm reduction / required reduction.")
P("A = a common multiplier on the catalogue's neighbour masses. A=1 is the declared reading.")
for f in ("canonical", "alt"):
    for tag, Ps in SAVED[f]:
        m = E.light(Ps, f); r = (L.DK - m)[IX]
        c0 = float(r @ L.PK @ r); rreq = math.sqrt(c0) - math.sqrt(W.LINE_P7)
        row = {"chi2_0": c0, "rreq": rreq}
        for geom in ("ring0", "ringdv"):
            for tpl in ("N1", "N3"):
                dm = W.delta_p7(Ps, f, tpl, geom=geom)[IX]
                a = float(dm @ L.PK @ dm); b = float(r @ L.PK @ dm)
                chi = c0 - 2 * AG * b + AG ** 2 * a
                phi = (math.sqrt(c0) - np.sqrt(np.maximum(chi, 0))) / rreq
                j = int(np.argmax(phi))
                A13 = float(np.interp(1 / 3, phi, AG)) if phi.max() >= 1 / 3 else float("inf")
                # the largest A that keeps p5 and p6 met (p6 never binds, p5 does)
                Amax, p5b = 0.0, None
                for A in np.linspace(0, 40, 81):
                    q = W.p56_from(Ps, f, A * W.delta_p7(Ps, f, tpl, geom=geom),
                                   A * W.lone_delta(Ps, f, tpl))
                    if q[0] > 1 or q[1] > 1:
                        break
                    Amax, p5b = float(A), q[0]
                phi_ok = float(np.interp(Amax, AG, phi))
                row[f"{geom}/{tpl}"] = dict(phi_at_1=float(phi[np.argmin(abs(AG - 1))]),
                                            phi_max=float(phi[j]), A_at_max=float(AG[j]),
                                            A_for_third=A13, A_max_p56=Amax, p5_at_Amax=p5b,
                                            phi_at_Amax=phi_ok)
                P("  %-9s %-11s %-6s %s: phi(1) %+.4f  phi_max %+.4f at A=%.2f  A for 1/3 %s"
                  "  largest A with p5,p6<=1: %.2f  (phi there %+.4f)"
                  % (f, tag, geom, tpl, row[f"{geom}/{tpl}"]["phi_at_1"], row[f"{geom}/{tpl}"]["phi_max"],
                     row[f"{geom}/{tpl}"]["A_at_max"],
                     ("%.2f" % A13) if np.isfinite(A13) else "inf", Amax, phi_ok))
        res[f"{f}/{tag}"] = row
allk = [(k, kk) for k, v in res.items() if isinstance(v, dict) for kk in v if isinstance(v[kk], dict)]
res["best_admissible_phi"] = max(res[k][kk]["phi_at_Amax"] for k, kk in allk)
res["best_face_value_phi_selfconsistent"] = max(v["ringdv/N3"]["phi_at_1"] for k, v in res.items()
                                                if isinstance(v, dict) and "ringdv/N3" in v)
res["any_A_reaches_third"] = bool(max(res[k][kk]["phi_max"] for k, kk in allk) >= 1 / 3)
res["any_A_reaches_third_with_p5p6"] = bool(res["best_admissible_phi"] >= 1 / 3)
P("")
P("best phi at the declared masses (N3, faithful geometry): %.4f" % res["best_face_value_phi_selfconsistent"])
P("best phi at ANY amplitude with p5 and p6 met:            %.4f" % res["best_admissible_phi"])
P("some amplitude reaches 1/3 (ignoring p5/p6):             %s" % res["any_A_reaches_third"])
P("some amplitude reaches 1/3 with p5 and p6 met:           %s" % res["any_A_reaches_third_with_p5p6"])
json.dump(res, open(os.path.join(HERE, "w1_amplitude.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "w1_amplitude.out"), "w").write("\n".join(OUT) + "\n")
