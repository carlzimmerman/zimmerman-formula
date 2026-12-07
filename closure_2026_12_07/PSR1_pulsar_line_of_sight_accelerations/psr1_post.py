#!/usr/bin/env python3
"""PSR1 POST-RESULT information (written after the frozen grade was committed; no word is read from it).

  python3 -I psr1_post.py <repo root>

(1) each pulsar's term in D; (2) D without the pulsars that no model comes within 5 sigma of; (3) D with every pull
capped at 3 sigma; (4) the data's own in-plane and vertical strength in units of Newton on the same baryons,
a = p * plane_N + f * vert_N, beside the same two numbers fitted to each model's predictions (UNSTABLE: p is
not constrained, kept for the record, not quoted); (5) where the data sit on the line between the two models,
a = H + lam * (L - H): lam = 0 is the predicted halo, lam = 1 the law's field, error 1 / S times sqrt(chi2/dof).
Adopts nothing.
"""
import csv, math, os, sys
import numpy as np

LANE = os.path.join("closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
FOOT = ["canonical", "alt"]


def main(root):
    lane = os.path.join(root, LANE); lines = []
    say = lambda s="": (print(s), lines.append(s))
    pos = [r for r in csv.DictReader(open(os.path.join(lane, "psr1_positions.csv"))) if r["kept"] == "1"]
    P = {}
    for r in csv.DictReader(open(os.path.join(lane, "psr1_predictions.csv"))):
        P[(r["compilation"], r["name"], r["table"])] = (float(r["dalos_m_s2"]), float(r["vert_m_s2"]), float(r["plane_m_s2"]))
    meas = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(os.path.join(lane, "psr1_measured.csv")))}
    say("PSR1 POST-RESULT information (after the frozen grade; no word is read here). kappa = 1/2 FITTED; adopts nothing")
    for comp in ("Moran2024", "Donlon2024"):
        kept = [r for r in pos if r["compilation"] == comp]
        sg = {r["name"]: float(r["sigma_m_s2"]) for r in kept}
        pull = lambda n, t: (meas[(comp, n)] - P[(comp, n, t)][0]) / sg[n]
        tables = [f"L_{f}__{c}" for f in FOOT for _, c in ROWS] + [f"{m}__{c}" for m in MASSES + ["Hfit", "N"] for _, c in ROWS]
        out5 = [r["name"] for r in kept if all(abs(pull(r["name"], t)) > 5 for t in tables)]
        say(f"\n##### {comp}: {len(kept)} pulsars")
        say(f"  (2) pulsars more than 5 sigma from EVERY model on every census row: {', '.join(out5) if out5 else 'none'}")
        for foot in FOOT:
            say(f"  footing {foot}")
            c = "R_APO_L_Lia"
            terms = sorted(((pull(r["name"], f"H_M117__{c}") ** 2 - pull(r["name"], f"L_{foot}__{c}") ** 2, r["name"]) for r in kept))
            say("    (1) terms in D, middle upper row, M200 1.17e12 (negative = halo closer): "
                + ", ".join(f"{n} {t:+.1f}" for t, n in terms[:7]) + " ... most positive: " + ", ".join(f"{n} {t:+.1f}" for t, n in terms[-3:]))
            for label, cap, drop in (("(2) without those pulsars", None, out5), ("(3) every pull capped at 3 sigma, all pulsars", 3.0, [])):
                Ds = []; chi = []
                for _, cen in ROWS:
                    def c2(t):
                        s = 0.0
                        for r in kept:
                            if r["name"] in drop: continue
                            p = pull(r["name"], t); p = max(-cap, min(cap, p)) if cap else p; s += p * p
                        return s
                    cl = c2(f"L_{foot}__{cen}"); chi.append((cl, c2(f"H_M117__{cen}"), c2(f"Hfit__{cen}"), c2(f"N__{cen}")))
                    Ds += [c2(f"{m}__{cen}") - cl for m in MASSES]
                n = len(kept) - len(drop)
                say(f"    {label}: D {min(Ds):+.1f} to {max(Ds):+.1f} over rows and masses; chi2/N by row (L, H 1.17e12, Hfit, N): "
                    + "; ".join(f"{a / n:.2f}, {b / n:.2f}, {c_ / n:.2f}, {d / n:.2f}" for a, b, c_, d in chi))
            # (4) strengths in units of Newton on the same baryons
            for label, drop in (("all pulsars", []), ("without the >5 sigma pulsars", out5)):
                say(f"    (4) [UNSTABLE, not quoted] a = p * plane_N + f * vert_N, {label}: per census row, data (p, f; errors x sqrt(chi2/dof)) | same fit to L, H 1.17e12, Hfit predictions")
                for rl, cen in ROWS:
                    use = [r["name"] for r in kept if r["name"] not in drop]
                    A = np.array([[P[(comp, n, f"N__{cen}")][2] / sg[n], P[(comp, n, f"N__{cen}")][1] / sg[n]] for n in use])
                    y = np.array([meas[(comp, n)] / sg[n] for n in use])
                    C = np.linalg.inv(A.T @ A); th = C @ A.T @ y; res = y - A @ th; red = float(res @ res) / (len(use) - 2)
                    er = np.sqrt(np.diag(C) * max(red, 1.0)); rho = C[0, 1] / math.sqrt(C[0, 0] * C[1, 1])
                    mod = []
                    for t in (f"L_{foot}__{cen}", f"H_M117__{cen}", f"Hfit__{cen}"):
                        ym = np.array([P[(comp, n, t)][0] / sg[n] for n in use]); mod.append(C @ A.T @ ym)
                    say(f"        {rl:13s} data p {th[0]:+.2f} +- {er[0]:.2f}, f {th[1]:+.2f} +- {er[1]:.2f} (chi2/dof {red:.1f}, corr {rho:+.2f}) | "
                        + " | ".join(f"{nm} p {m[0]:.2f}, f {m[1]:.2f}" for nm, m in zip(("L", "H", "Hfit"), mod))
                        + f" | f: data - L = {(th[1] - mod[0][1]) / er[1]:+.1f} sigma, data - H = {(th[1] - mod[1][1]) / er[1]:+.1f} sigma")
            # (5) one-parameter line between the two models
            for label, drop in (("all pulsars", []), ("without the >5 sigma pulsars", out5)):
                say(f"    (5) a = H + lam (L - H), {label}: lam (error x sqrt(chi2/dof)); halo = 0, law = 1; per census row, range over the four masses")
                for rl, cen in ROWS:
                    cells = []
                    for m in MASSES:
                        use = [r["name"] for r in kept if r["name"] not in drop]
                        d = np.array([(P[(comp, n, f"L_{foot}__{cen}")][0] - P[(comp, n, f"{m}__{cen}")][0]) / sg[n] for n in use])
                        y = np.array([(meas[(comp, n)] - P[(comp, n, f"{m}__{cen}")][0]) / sg[n] for n in use])
                        S2 = float(d @ d); lam = float(d @ y) / S2; red = float((y - lam * d) @ (y - lam * d)) / (len(use) - 1)
                        cells.append((lam, math.sqrt(max(red, 1.0) / S2), red, math.sqrt(S2)))
                    lo = min(cells); hi = max(cells)
                    say(f"        {rl:13s} lam {lo[0]:+.2f} to {hi[0]:+.2f}, error {min(c[1] for c in cells):.2f} to {max(c[1] for c in cells):.2f} "
                        f"(chi2/dof {min(c[2] for c in cells):.1f} to {max(c[2] for c in cells):.1f}; S {min(c[3] for c in cells):.2f} to {max(c[3] for c in cells):.2f}); "
                        f"distance from the law {min((1 - c[0]) / c[1] for c in cells):.1f} to {max((1 - c[0]) / c[1] for c in cells):.1f} sigma, "
                        f"from the halo {min(-c[0] / c[1] for c in cells):+.1f} to {max(-c[0] / c[1] for c in cells):+.1f} sigma")
    open(os.path.join(lane, "psr1_post.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
