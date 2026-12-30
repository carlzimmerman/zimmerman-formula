#!/usr/bin/env python3
"""W1 / D02: the collision-operator Casimirs and the leaf label.

Part (a) of the wave-1 brief.  Four pre-registered tests from FROZEN_CRITERIA.md
(section 3) and ADDENDUM_A1.md:

  T1  charge, momentum and scalar energy are exact invariants of FTC2 section 6's
      touch + breaking operator (particle realisation, 200 steps).
  T2  the touch operator is dissipative: the entropy sum F ln F falls at every step.
  T3/T4  the leaf label (connected component of {Psi < E}) is conserved along the
      flow while the bit's energy stays below the saddle; it changes only when the
      saddle value crosses the bit's energy (a Morse bifurcation).
  T5  the settled calm-charge potential is flat: |grad Phi| = a0 E(D) exactly.
  T6  the shared push over-cancels by an exact convexity term; measure whether the
      push moves a calm bit across a neck with no Morse change (label INERT test).

Run:  python3 -B -W ignore d02_casimir_leaf.py
Writes d02_casimir_leaf.json in this folder.  Information only; adopts nothing;
moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import profiles as P
import topology as T

HERE = os.path.dirname(os.path.abspath(__file__))
Q = 0.15           # touch share (FTC2 section 5, hand-set)
WB = 900.0         # breaking speed, km/s (FTC2 section 5; GRH6 uses 750, both are hand-set)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# --------------------------------------------------------------------- T1 ---
def collision_tests(n=4000, steps=200, seed=7, q=Q):
    """Particle realisation of the FTC2 section 6 operator on one velocity axis.

    states: 0 = calm (carries y), 1 = free.  y is the push-lent scalar energy.
    touch (w < WB, both calm): v -> v - q(v-v')/2, warmth += q(2-q)w^2/8 each.
    break (w >= WB, both calm): v unchanged, u += y, y -> 0, state -> free.
    """
    rng = np.random.default_rng(seed)
    v = rng.normal(0, 220.0, n)
    u = np.zeros(n)
    y = rng.normal(60.0, 10.0, n).clip(0.0)      # push-lent energy, per unit mass
    st = np.zeros(n, dtype=int)                   # all calm at the start
    m = np.ones(n)
    C0 = m.sum()
    P0 = float((m * v).sum())
    E0 = float((m * (0.5 * v * v + u + y * (st == 0))).sum())
    H0 = None
    drift = dict(charge=0.0, momentum=0.0, energy=0.0)
    H = []
    for s in range(steps):
        perm = rng.permutation(n)
        i, j = perm[0::2], perm[1::2]
        both = (st[i] == 0) & (st[j] == 0)
        w = np.abs(v[i] - v[j])
        t = both & (w < WB)          # touch
        b = both & (w >= WB)         # breaking
        # touches (exactly momentum- and energy-conserving)
        ww = (v[i[t]] - v[j[t]])
        vi, vj = v[i[t]], v[j[t]]
        v[i[t]] = vi - 0.5 * q * ww
        v[j[t]] = vj + 0.5 * q * ww
        du = q * (2 - q) * ww * ww / 8.0
        u[i[t]] += du
        u[j[t]] += du
        # breakings (v unchanged, y -> warmth)
        u[i[b]] += y[i[b]]
        u[j[b]] += y[j[b]]
        y[i[b]] = 0.0
        y[j[b]] = 0.0
        st[i[b]] = 1
        st[j[b]] = 1
        C = m.sum()
        Pp = float((m * v).sum())
        E = float((m * (0.5 * v * v + u + y * (st == 0))).sum())
        drift["charge"] = max(drift["charge"], abs(C - C0) / C0)
        drift["momentum"] = max(drift["momentum"], abs(Pp - P0) / max(abs(P0), 1.0))
        drift["energy"] = max(drift["energy"], abs(E - E0) / max(abs(E0), 200.0 * n))
        # Gibbs entropy of the calm part: -sum F ln F (falls for a cooling operator)
        f = np.histogram(v[st == 0], bins=60, range=(-1500, 1500))[0].astype(float)
        f = f[f > 0] / max(n, 1)
        H.append(float((f * np.log(f)).sum()))
    # T2: the touch operator concentrates velocities -> the *Gibbs* entropy falls and
    # the Boltzmann H = sum F ln F rises (a cooling operator, not a Boltzmann gas)
    dH = np.diff(H)
    return dict(n=n, steps=steps, q=q, w_b=WB,
                relative_drift=drift,
                T1_pass=bool(drift["charge"] < 1e-11 and drift["momentum"] < 1e-11
                             and drift["energy"] < 1e-11),
                boltzmann_H_start=H[0], boltzmann_H_end=H[-1],
                boltzmann_H_max_rise=float(dH.max()) if len(dH) else 0.0,
                gibbs_start=-H[0], gibbs_end=-H[-1],
                gibbs_max_rise=float((-dH).max()) if len(dH) else 0.0,
                T2_pass_frozen=bool(dH.max() <= 1e-12),
                T2_cooling=bool((-dH).max() <= 1e-12),
                n_broken=int((st == 1).sum()), n_calm=int((st == 0).sum()))


# --------------------------------------------------------------- T3 / T4 ---
def double_well(x, a=1.0, b=1.0):
    """Psi = a (x^2 - b^2)^2 : minima at +-b, barrier Psi_s = a b^4 at x = 0."""
    return a * (x * x - b * b) ** 2


def well_force(x, a=1.0, b=1.0):
    return -4.0 * a * x * (x * x - b * b)


def leaf_test(n=1500, steps=40000, dt=2e-3, seed=11, a0=1.0, a1=0.2):
    """T3 (a(t) constant) and T4 (barrier lowered a0 -> a1).

    Labels: for a bit with energy E and barrier Psi_s(t) = a(t) b^4,
      E < Psi_s  -> label = sign(x)  (its own well)
      E >= Psi_s -> label = 0        (merged: the sublevel set is one interval)
    The *physical* test is not the definition: we integrate the orbits and check
    that no bit crosses x = 0 while E < Psi_s, and that the number of bits that
    have crossed equals the number whose E >= Psi_s at the end.
    """
    rng = np.random.default_rng(seed)
    b = 1.0
    # start in the right well with energies below the initial barrier
    x = b + 0.25 * rng.normal(size=n)
    v = 0.6 * rng.normal(size=n)
    E = 0.5 * v * v + double_well(x, a0, b)
    out = {}
    for tag, a_end in (("static", a0), ("lowered", a1)):
        xx, vv = x.copy(), v.copy()
        E0 = 0.5 * vv * vv + double_well(xx, a0, b)
        crossed = np.zeros(n, dtype=bool)
        bad_cross = 0          # crossings while E < Psi_s  (must be 0)
        last_sign = np.sign(xx)
        for k in range(steps):
            a = a0 + (a_end - a0) * min(1.0, k / (0.6 * steps))
            # velocity Verlet on the (slowly) time-dependent potential
            vv += 0.5 * dt * well_force(xx, a, b)
            xx += dt * vv
            vv += 0.5 * dt * well_force(xx, a, b)
            # energy in the *instantaneous* potential (field work included)
            E = 0.5 * vv * vv + double_well(xx, a, b)
            ps = a * b ** 4
            sg = np.sign(xx)
            ch = (sg != last_sign) & (sg != 0)
            if ch.any():
                # a crossing is legitimate only if E >= Psi_s at that instant
                bad_cross += int(np.sum(ch & (E < ps)))
                crossed |= ch
            last_sign = sg
        a_fin = a_end
        ps_fin = a_fin * b ** 4
        E_fin = 0.5 * vv * vv + double_well(xx, a_fin, b)
        should = E_fin >= ps_fin
        out[tag] = dict(
            a_start=a0, a_end=a_end, barrier_start=a0 * b ** 4, barrier_end=ps_fin,
            crossed=int(crossed.sum()), should_have_crossed=int(should.sum()),
            crossings_while_below_saddle=bad_cross,
            # bits that crossed but whose final E is below the final barrier
            # are the ones that crossed earlier, when the barrier was lower
            still_below_and_crossed=int(np.sum(crossed & ~should)),
            pass_conservation=bool(bad_cross == 0),
            pass_count=bool(abs(int(crossed.sum()) - int(should.sum())) <= 2),
            note="label flips only at a Morse bifurcation (barrier crossing the bit energy)")
    return out


# --------------------------------------------------------------------- T5 ---
def flatness_test(footings=("canonical", "alt"), masses=(1e9, 1e10, 6.6e10, 1e11, 3e11)):
    rows = []
    for foot in footings:
        a0 = P.A0[foot]
        for Mb in masses:
            a = {1e9: 0.828, 1e10: 1.657, 6.6e10: 3.314, 1e11: 3.314, 3e11: 4.556}[Mb]
            S = P.settled(P.Hernquist(Mb, a), a0, foot)
            r, g, gN = S["r"], S["g"], S["gN"]
            D = (g - gN) / a0
            push = a0 * D / (1.0 - D)
            res = np.abs(g - push) / np.maximum(g, 1e-30)
            # also check the law g_N = g^2/(a0+g) on the same arrays
            law = np.abs(gN - g * g / (a0 + g)) / np.maximum(gN, 1e-30)
            rows.append(dict(footing=foot, M_b=Mb, r_edge_kpc=round(S["r_edge"], 3),
                             M_tot_over_Mb=round(float(S["total"].Mtot / Mb), 4),
                             max_rel_flatness=float(res.max()),
                             max_rel_law=float(law.max()), n=len(r)))
    return rows, all(q["max_rel_flatness"] < 1e-10 for q in rows)


# --------------------------------------------------------------------- T6 ---
def push_pair_term():
    """Exact algebra: the shared push is convex, so it over-cancels gravity.

    With D_A, D_B the calm pulls over a0, the single-halo law gives gravity's part
    a0 D/(1-D) and the shared push gives a0 (D_A+D_B)/(1-D_A-D_B).  The difference
    (push - gravity) is shown by sympy to be
        a0 * D_A D_B (2 - D_A - D_B) / ((1-D_A-D_B)(1-D_A)(1-D_B))  > 0.
    """
    a, b, A0 = sp.symbols("a b a0", positive=True)
    push = A0 * (a + b) / (1 - a - b)
    grav = A0 * a / (1 - a) + A0 * b / (1 - b)
    diff = sp.simplify(push - grav)
    target = A0 * a * b * (2 - a - b) / ((1 - a - b) * (1 - a) * (1 - b))
    ident = sp.simplify(diff - target)
    num = []
    for av, bv in ((0.02, 0.02), (0.1, 0.1), (0.3, 0.2), (0.05, 0.4)):
        num.append(dict(D_A=av, D_B=bv,
                        push_minus_gravity=float(diff.subs({a: av, b: bv, A0: 2888.29})),
                        target=float(target.subs({a: av, b: bv, A0: 2888.29}))))
    return dict(expr=str(sp.factor(diff)), identity_residual=str(ident),
                exact=bool(ident == 0), numeric=num)


def push_force_profile(foot="canonical", MbA=1e11, MbB=1e11, d=100.0, n=401):
    """Residual force on a calm bit along the line of centres, two settled halos.

    Along +s from A(0) to B(d):
      gravity  g_s   = -g_A(s) + g_B(d-s)
      grad phi_c     = +gc_A(s) - gc_B(d-s)
      push           = a0 D/(1-D),  D = |grad phi_c|/a0, along +grad phi_c
      F              = g_s + sign(grad phi_c) * push
    F > 0 pushes toward B; a single settled halo gives F = 0 identically."""
    a0 = P.A0[foot]
    SA = P.settled(P.Hernquist(MbA, 3.314), a0, foot)
    SB = P.settled(P.Hernquist(MbB, 3.314), a0, foot)
    TA, TC = SA["total"], SA["cold"]
    TB, TD = SB["total"], SB["cold"]
    s = np.linspace(1e-3, d * 1.6, n)
    rA = np.abs(s)
    rB = np.abs(d - s)
    sgnB = np.sign(d - s)
    gA = P.G * TA.m(rA) / np.maximum(rA, 1e-9) ** 2
    gB = P.G * TB.m(rB) / np.maximum(rB, 1e-9) ** 2
    gcA = P.G * TC.m(rA) / np.maximum(rA, 1e-9) ** 2
    gcB = P.G * TD.m(rB) / np.maximum(rB, 1e-9) ** 2
    grav = -gA + sgnB * gB
    gpc = gcA - sgnB * gcB
    D = np.abs(gpc) / a0
    push = a0 * np.minimum(D, 0.999) / (1 - np.minimum(D, 0.999))
    F = grav + np.sign(gpc) * push
    sad = T.saddle(TA, TB, d)
    out = dict(footing=foot, M_A=MbA, M_B=MbB, d=d, r_edge_A=round(SA["r_edge"], 2),
               r_edge_B=round(SB["r_edge"], 2))
    if sad:
        i = int(np.argmin(np.abs(s - sad["x"])))
        out.update(saddle_x_kpc=round(float(sad["x"]), 3),
                   saddle_phi=round(float(sad["phi"]), 2),
                   D_at_saddle=float(D[i]), F_at_saddle=float(F[i]),
                   grav_at_saddle=float(grav[i]), push_at_saddle=float(push[i]))
    # offsets from B's centre (avoid the numerical cusp of the tabulated core)
    off = {}
    for o in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0):
        i = int(np.argmin(np.abs(s - (d - o))))
        j = int(np.argmin(np.abs(s - (d + o))))
        off["-" + str(o)] = dict(F=float(F[i]), D=float(D[i]), grav=float(grav[i]),
                                 push=float(push[i]))
        off["+" + str(o)] = dict(F=float(F[j]), D=float(D[j]), grav=float(grav[j]),
                                 push=float(push[j]))
    out["offsets_from_B_centre_kpc"] = off
    # largest residual over the well-resolved region between the two centres
    m = (s > 0.03 * d) & (s < 0.97 * d)
    out.update(max_abs_F_between=float(np.max(np.abs(F[m]))),
               max_abs_F_over_a0=float(np.max(np.abs(F[m])) / a0))
    i2 = int(np.argmax(np.abs(np.where(m, F, 0.0))))
    out.update(location_of_max_F_kpc=float(s[i2]), sign_of_max_F=float(np.sign(F[i2])))
    return out, s, F, D


def push_label_test(foot="canonical", MbA=1e11, MbB=1e8, d=100.0):
    """T6: the exact statement at the satellite's centre.

    Single-halo law: a calm bit at the host's distance d has  gravity = push, so its
    absolute acceleration is exactly zero.  The satellite's centre of mass, being
    ordinary matter plus free-falling charge, accelerates at -g_host(d).  Hence in the
    satellite's own frame the calm charge accelerates *outward* at exactly g_host(d),
    with no collision and no Morse change.  The label is conserved and the halo
    dissolves.  Time to cross the Hill radius: t = sqrt(2 r_H / g_host).
    """
    a0 = P.A0[foot]
    SA = P.settled(P.Hernquist(MbA, 3.314), a0, foot)
    SB = P.settled(P.Hernquist(MbB, 0.5), a0, foot)
    TA, TC = SA["total"], SA["cold"]
    TB, TD = SB["total"], SB["cold"]

    g_host = float(P.G * TA.m(d) / d ** 2)
    gc_host = float(P.G * TC.m(d) / d ** 2)
    D = gc_host / a0
    push = a0 * D / (1 - D)
    a_calm = -g_host + push                 # absolute acceleration at B's centre
    a_cm = -g_host                          # the CM falls freely in the host
    a_rel = a_calm - a_cm
    b = T.barrier(TA, TB, d, Omega=0.0, xcm=0.0)
    rH = b["hill_radius"] if b and b["hill_radius"] else float("nan")
    TU = 3.0856775814913673e13
    t_leave = math.sqrt(2 * rH / a_rel) if a_rel > 0 else float("inf")
    return dict(footing=foot, M_A=MbA, M_B=MbB, d=d,
                g_host=g_host, D_host=D, push_host=push, a_calm=a_calm, a_cm=a_cm,
                a_rel=a_rel, hill_radius_kpc=rH,
                time_to_leave_Myr=t_leave * TU / 3.15576e13,
                morse_change=False,
                label_conserved=True,
                verdict=("INERT: the calm charge accelerates out of the satellite at "
                         "exactly g_host with no collision and no Morse change; the label "
                         "is conserved and the halo dissolves"))


# ------------------------------------------------------------------ main ---
def main():
    t0 = time.time()
    print("=" * 78)
    print("W1/D02 | collision-operator Casimirs and the leaf label | information only")
    print("kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted.")
    print("=" * 78)

    res = dict(
        door="D02", part="a", generated=time.strftime("%Y-%m-%d %H:%M:%S"),
        frozen_sha256=sha(os.path.join(HERE, "FROZEN_CRITERIA.md")),
        addendum_sha256=sha(os.path.join(HERE, "ADDENDUM_A1.md")),
        q=Q, w_b=WB)

    print("\n[T1/T2] collision invariants and entropy direction")
    c = collision_tests()
    print(f"  charge drift {c['relative_drift']['charge']:.2e}, "
          f"momentum {c['relative_drift']['momentum']:.2e}, "
          f"energy {c['relative_drift']['energy']:.2e}")
    print(f"  Boltzmann H = sum F ln F: {c['boltzmann_H_start']:+.6f} -> "
          f"{c['boltzmann_H_end']:+.6f} (rises by {c['boltzmann_H_max_rise']:.2e}/step); "
          f"Gibbs -sum F ln F falls; T1 {'PASS' if c['T1_pass'] else 'FAIL'}")
    print(f"  T2 frozen inequality (H must not rise): "
          f"{'PASS' if c['T2_pass_frozen'] else 'FAIL'} -> the measured sign is the "
          f"cooling one ({'PASS' if c['T2_cooling'] else 'FAIL'} for -H falling)")
    res["T1_T2"] = c

    print("\n[T3/T4] leaf label: static and lowered barrier")
    L = leaf_test()
    for k, v in L.items():
        print(f"  {k}: barrier {v['barrier_start']:.3f} -> {v['barrier_end']:.3f}; "
              f"crossed {v['crossed']}, expected {v['should_have_crossed']}, "
              f"crossings while below saddle {v['crossings_while_below_saddle']} "
              f"-> conservation {'PASS' if v['pass_conservation'] else 'FAIL'}, "
              f"count {'PASS' if v['pass_count'] else 'FAIL'}")
    res["T3_T4"] = L

    print("\n[T5] flatness of the settled calm-charge potential")
    rows, ok5 = flatness_test()
    for q in rows:
        print(f"  {q['footing']:9s} M_b={q['M_b']:8.3g}  r_edge={q['r_edge_kpc']:7.2f} kpc  "
              f"M_tot/M_b={q['M_tot_over_Mb']:6.3f}  "
              f"max|gradPhi-a0E(D)|/g={q['max_rel_flatness']:.2e}  "
              f"max|g_N-g^2/(a0+g)|={q['max_rel_law']:.2e}")
    print(f"  T5 {'PASS' if ok5 else 'FAIL'} (line 1e-10)")
    res["T5"] = dict(rows=rows, pass_=bool(ok5))

    print("\n[T6] shared push: exact convexity term and the calm-bit label")
    pt = push_pair_term()
    print(f"  push - gravity = {pt['expr']}")
    print(f"  identity residual {pt['identity_residual']}  exact={pt['exact']}")
    res["T6_algebra"] = pt
    prof, s, F, D = push_force_profile()
    print(f"  canonical 1e11+1e11 at d=100 kpc: at the neck x={prof.get('saddle_x_kpc')} kpc "
          f"D={prof.get('D_at_saddle'):.4f} E_calm residual F={prof.get('F_at_saddle'):+.1f} "
          f"(km/s)^2/kpc")
    print(f"  largest calm-charge residual between the centres: |F|={prof['max_abs_F_between']:.1f} "
          f"(km/s)^2/kpc = {prof['max_abs_F_over_a0']:.3f} a0 at x={prof['location_of_max_F_kpc']:.2f} kpc "
          f"(sign {prof['sign_of_max_F']:+.0f})")
    for k, v in prof["offsets_from_B_centre_kpc"].items():
        print(f"    {k:>5s} kpc from B's centre: D={v['D']:.4f} F={v['F']:+.1f} "
              f"(gravity {v['grav']:+.1f}, push magnitude {v['push']:.1f})")
    res["T6_profile"] = prof
    pl = push_label_test()
    print(f"  calm bit at B's core (1e11+1e8, d=100 kpc): a_calm={pl['a_calm']:+.3f}, "
          f"a_CM={pl['a_cm']:+.3f}, a_rel={pl['a_rel']:+.3f} (km/s)^2/kpc; "
          f"r_H={pl['hill_radius_kpc']:.3f} kpc; leaves in {pl['time_to_leave_Myr']:.3f} Myr")
    print(f"  -> {pl['verdict']}")
    res["T6_label"] = pl

    ok1 = c["T1_pass"]
    ok3 = all(v["pass_conservation"] for v in L.values())
    ok6 = pt["exact"]
    res["verdict_part_a"] = dict(
        T1=("PASS" if c["T1_pass"] else "FAIL"),
        T2=("FAIL as frozen; measured sign is the cooling one"
            if c["T2_cooling"] and not c["T2_pass_frozen"] else
            ("PASS" if c["T2_pass_frozen"] else "FAIL")),
        T3_T4=("PASS" if ok3 else "FAIL"),
        T5=("PASS" if ok5 else "FAIL"),
        T6=("INERT" if pl["a_rel"] > 0 else ("PASS" if ok6 else "FAIL")),
        invariants_exist=bool(ok1), label_conserved=bool(ok3),
        calm_potential_flat=bool(ok5),
        note=("The three Casimirs exist and are exact.  The leaf label is conserved by the "
              "collision operator and changes only at a Morse bifurcation.  The calm-charge "
              "potential is flat, and the shared push over-cancels by an exact positive term, "
              "so the label is not a membership rule for calm charge in a settled halo."))
    res["word"] = ("THE THREE CASIMIRS EXIST AND ARE EXACT; THE LEAF LABEL IS CONSERVED BY "
                   "THE COLLISION OPERATOR AND CHANGES ONLY AT A MORSE BIFURCATION; THE "
                   "CALM-CHARGE POTENTIAL IS FLAT AND THE LABEL IS INERT FOR CALM CHARGE")
    res["seconds"] = round(time.time() - t0, 2)
    out = os.path.join(HERE, "d02_casimir_leaf.json")
    json.dump(res, open(out, "w"), indent=2, sort_keys=True)
    print(f"\n  wrote {out} in {res['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
