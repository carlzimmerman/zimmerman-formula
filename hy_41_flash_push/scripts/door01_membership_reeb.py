#!/usr/bin/env python3
"""D01 + D02: halo membership as a Reeb-graph / Morse-saddle invariant.

NOVEL REFRAMING (not on record): CLO1 proves that no single push-sharing strength
s in [0.2, 0.83] can spare small satellites (HPS1) and still join equal halves
that have merged (CLO1 section 2). The record's joining rules ask a bit about
local speed / density / height (GRH6 T4, LTS3). This door replaces the rule by a
TOPOLOGICAL invariant: the connected component of a sublevel set of the combined
effective potential Phi_eff, labelled by the Reeb graph of Phi_eff.

  * A merger is a MORSE TOPOLOGY CHANGE: the two components of {Phi_eff < c}
    become one when c crosses the index-1 saddle value Phi_s at the neck (L1).
  * A satellite is a separate leaf (its Hill component) if its own energy is
    below the saddle value and the neck exists.
  * A visitor on a hyperbolic orbit has E = v^2/2 + Phi_eff > Phi_s; it never
    enters the merged component, even if it passes through the same region.
  * The conserved label is the leaf index of the Reeb graph (a discrete
    Casimir of the multi-stream transport), not a local force-sharing factor.

Everything here is computed from a local potential and its Hessian; no hidden
halo flag is inserted. Plummer potentials are a toy geometry for the criterion,
NOT the record's action. Units: G = 1, lengths in kpc, masses in Msun,
velocities in km/s (so Phi = -G M / sqrt(r^2 + b^2) with G = 4.30091e-6).

Usage:
  python3 door01_membership_reeb.py --smoke
  python3 door01_membership_reeb.py            # full parameter sweep
"""
import argparse
import math
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, gk

G = gk()


def phi(x, y, z, M, b, cx=0.0):
    """Plummer potential (negative, rises to 0 at infinity), G=1 kpc (km/s)^2/Msun."""
    r2 = (x - cx) ** 2 + y ** 2 + z ** 2 + b ** 2
    return -G * M / math.sqrt(r2)


def grad_phi(x, y, z, M, b, cx=0.0):
    r2 = (x - cx) ** 2 + y ** 2 + z ** 2 + b ** 2
    d = (r2) ** -1.5
    return (G * M * (x - cx) * d, G * M * y * d, G * M * z * d)


def hess_phi(x, y, z, M, b, cx=0.0):
    """Hessian of Plummer potential; trace = Lap Phi = -4 pi G rho < 0.

    Phi = -GM (r^2+b^2)^(-1/2), dPhi/dx_i = +GM x_i (r^2+b^2)^(-3/2),
    d2Phi/dx_i dx_j = GM (r^2+b^2)^(-5/2) [delta_ij (r^2+b^2) - 3 x_i x_j].
    """
    dx, dy, dz = x - cx, y, z
    r2 = dx * dx + dy * dy + dz * dz + b * b
    d = (r2) ** -2.5
    c = G * M * d
    H = np.zeros((3, 3))
    for i, u in enumerate((dx, dy, dz)):
        for j, v in enumerate((dx, dy, dz)):
            H[i, j] = c * ((r2 if i == j else 0.0) - 3.0 * u * v)
    return H


def total_phi(x, y, z, A, B, d):
    return phi(x, y, z, A["M"], A["b"], 0.0) + phi(x, y, z, B["M"], B["b"], d)


def total_grad(x, d, A, B):
    ga = grad_phi(x, 0.0, 0.0, A["M"], A["b"], 0.0)
    gb = grad_phi(x, 0.0, 0.0, B["M"], B["b"], d)
    return ga[0] + gb[0]


def neck_point(A, B, d):
    """Find the index-1 saddle (the neck) on the line of centres.

    Scans for every sign change of dPhi/dx, then selects the critical point
    whose Hessian has exactly one negative eigenvalue (Morse index 1).
    Returns None when no saddle exists: the two wells have already merged
    into a single sublevel component.
    """
    n = 4000
    xs = np.linspace(0.0, d, n + 1)
    gs = np.array([total_grad(float(x), d, A, B) for x in xs])
    roots = []
    for i in range(n):
        if gs[i] * gs[i + 1] <= 0 and gs[i] != gs[i + 1]:
            lo, hi = float(xs[i]), float(xs[i + 1])
            flo = gs[i]
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                fm = total_grad(mid, d, A, B)
                if flo * fm <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            x = 0.5 * (lo + hi)
            H = hess_phi(x, 0.0, 0.0, A["M"], A["b"], 0.0) + hess_phi(x, 0.0, 0.0, B["M"], B["b"], d)
            vals = np.linalg.eigvalsh(H)
            roots.append(dict(x=x, phi=total_phi(x, 0.0, 0.0, A, B, d),
                              hess_eigs=vals.tolist(), index=int(np.sum(vals < 0))))
    saddles = [r for r in roots if r["index"] == 1]
    return saddles[0] if saddles else None


def hill_radius(A, B, d, neck):
    """Distance from satellite centre B to the saddle = Hill radius of its component."""
    return abs(d - neck["x"])


def classify(A, B, d, v_rel, foot=None):
    """Classify a bit of B by the Reeb leaf of its energy in Phi_eff.

    v_rel: speed of the bit relative to the host's local frame (km/s).
    """
    neck = neck_point(A, B, d)
    if neck is None:
        return dict(verdict="MERGER: SAME LEAF AS HOST (no saddle; one component)", neck=None,
                    dE_required=0.0)
    phi_s = neck["phi"]
    phi_b = total_phi(d, 0.0, 0.0, A, B, d)
    E = 0.5 * v_rel ** 2 + phi_b
    circ_speed = math.sqrt(G * B["M"] / (2.0 ** 1.5 * B["b"]))
    E_circ = 0.5 * circ_speed ** 2 + phi_b
    dE_req = max(0.0, phi_s - E)             # dissipation needed to enter the host's leaf
    if neck["index"] != 1:
        return dict(verdict=f"NON_SADDLE index={neck['index']}", neck=neck)
    bound_to_B = E_circ < phi_s
    if E >= phi_s:
        verdict = "VISITOR / UNBOUND (above saddle; can cross neck, no stable leaf)"
    elif bound_to_B:
        verdict = "SATELLITE KEEPS OWN LEAF (bound below saddle)"
    else:
        verdict = "NO SEPARATE LEAF (B's well too shallow; in host's leaf)"
    return dict(
        verdict=verdict,
        neck=neck, hill_radius_kpc=hill_radius(A, B, d, neck),
        E_bit=E, E_circ=E_circ, phi_saddle=phi_s,
        dE_required_for_merger=dE_req,
        v_esc_from_saddle=math.sqrt(max(0.0, 2.0 * (phi_s - phi_b))),
        circ_speed_kms=circ_speed,
    )


def run(smoke=True):
    t0 = time.time()
    header("Reeb/Morse halo membership: merger vs visit vs satellite", "D01+D02", smoke)
    host = dict(M=1.0e11, b=10.0)          # 1e11 Msun host, 10 kpc Plummer scale
    cases = [
        ("equal merger, 1e11 + 1e11, d=10 kpc (overlapping cores)", host, dict(M=1.0e11, b=10.0), 10.0, 0.0),
        ("equal pair with saddle, 1e11 + 1e11, d=20 kpc, v=0", host, dict(M=1.0e11, b=10.0), 20.0, 0.0),
        ("small satellite, 1e11 + 1e8, d=100 kpc, v=0", host, dict(M=1.0e8, b=1.0), 100.0, 0.0),
        ("cluster visitor, 1e11 + 1e10, d=200 kpc, v=600 km/s", host, dict(M=1.0e10, b=4.0), 200.0, 600.0),
    ]
    if not smoke:
        cases += [
            ("1e11 + 1e10, d=60 kpc, v=0", host, dict(M=1.0e10, b=4.0), 60.0, 0.0),
            ("1e11 + 1e10, d=120 kpc, v=300 km/s", host, dict(M=1.0e10, b=4.0), 120.0, 300.0),
        ]
    out = []
    for name, A, B, d, v in cases:
        r = classify(A, B, d, v)
        neck = r.get("neck")
        print(f"\n  {name}")
        print(f"    verdict: {r['verdict']}")
        if neck:
            print(f"    saddle x={neck['x']:.2f} kpc, Phi_s={neck['phi']:.1f}, "
                  f"Hessian eigs={[round(e, 4) for e in neck['hess_eigs']]}, index={neck['index']}")
            print(f"    Hill radius={r['hill_radius_kpc']:.2f} kpc, "
                  f"v_esc(saddle)={r['v_esc_from_saddle']:.1f} km/s, "
                  f"v_circ={r['circ_speed_kms']:.1f} km/s, E_bit/Phi_s={r['E_bit']/neck['phi']:.3f}, "
                  f"dE_req={r['dE_required_for_merger']:.1f} (km/s)^2 per unit mass")
        else:
            print("    no index-1 saddle: single sublevel component")
        out.append(dict(case=name, result=r))
    # Kill condition check: a criterion is useful iff the same local data
    # separates a merged single-well pair, a bound satellite leaf, and a visitor.
    verdicts = [entry["result"]["verdict"] for entry in out]
    ok = (verdicts[0].startswith("MERGER") and "SATELLITE" in verdicts[2]
          and "VISITOR" in verdicts[3])
    print(f"\n  KILL TEST (merger / satellite / visitor separated by one local criterion): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D01+D02", smoke=smoke, seconds=elapsed(t0),
                   kill_test_pass=ok, cases=out,
                   note="Toy Plummer geometry; criterion is topological, not the record's action.")
    p = write_run("door01_reeb_smoke" if smoke else "door01_reeb_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
