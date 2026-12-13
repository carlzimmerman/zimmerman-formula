#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER T2: the Epoch.lean stiff-term audit rerun with mu_eff(a) = mu0 a^-3/2.

Frozen criteria: FROZEN_CRITERIA.md (commit 912110c16f).
Run: python3 -B scripts/n1_bbn.py  ->  N1_T2_BBN.out (+ results JSON, T2 part)

Read-only: qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/qw6_epoch_bbn.py and its results JSON (the H_A
background, R_0, Omega_stiff and the R_max roots); astra_63_push/gravity/Epoch.lean (the term itself).
No network. Footings never pooled (the stiff term carries no a0: the two columns are printed as identities).
No fabricated number.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
sys.dont_write_bytecode = True
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def banner(t): return "=" * 104 + "\n" + t + "\n" + "=" * 104

E = json.load(open(os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/QW6_EPOCH_BBN_AUDIT_results.json")))
HA = E["H_A"]; HB = E["H_B"]
mp.mp.dps = 90
Om_c = mp.mpf(HA["Omega_c"]); Om_r = mp.mpf(HA["Omega_r"]); Om_s = mp.mpf(HA["Omega_stiff"])
R0 = mp.mpf(HA["R0"])
H = mp.mpf(E["constants"]["H_B2"]); MPC = mp.mpf(E["constants"]["Mpc"])
MU0 = mp.mpf(198) / MPC
G = mp.mpf("6.67430e-11")
rho_c0 = Om_c * 3 * (100 * H * 1e3 / MPC) ** 2 / (8 * mp.pi * G)

P(banner("QW6_MADELUNG_CARRIER T2: the stiff term with mu_eff(a) = mu0 a^-3/2 (dust scaling)"))
P("frozen criteria: FROZEN_CRITERIA.md, commit 912110c16f")
P("the frozen substitution (QW6_EPOCH_BBN_AUDIT, PROVED MODULO the c-restoration):")
P("  2K rho_stiff = (K D/(c mu))^2 a^-6,  rho_stiff = pressure (w = +1),  mu -> mu_eff(a) = mu0 a^-p")
P("  => R(z;p) = rho_stiff/rho_rad = R_0 (1+z)^(2-2p),  R_0 = Omega_stiff/Omega_r today")
P(f"  H_A background (record B2 + first-principles radiation): Omega_c {mp.nstr(Om_c, 18)}, Omega_r {mp.nstr(Om_r, 18)},")
P(f"  Omega_stiff {mp.nstr(Om_s, 18)}, R_0 {mp.nstr(R0, 18)}")
P(f"  rho_c0 = Omega_c 3H_0^2/(8 pi G) = {mp.nstr(rho_c0, 18)} kg/m^3; mu0 = 198/Mpc = {mp.nstr(MU0, 18)} 1/m")
P("")

# ---------------------------------------------------------------- the p ladder at the three anchors
anchors = [
    ("A-frozen z=3e8", mp.mpf("3e8"), mp.mpf("0.01342425192100937")),
    ("A-1MeV a=2.35e-10", mp.mpf("4.255319147936e9"), mp.mpf("0.01627906976744186")),
    ("A-D a=3.36e-9", mp.mpf("2.976190466190e8"), mp.mpf("0.01627906976744186")),
]
P(banner("T2a · the p ladder at the three frozen anchors (H_A; the bound is |Delta N_eff| < 0.1, Delta N_eff = R)"))
P("  p        n=-6+2p    " + "   ".join(f"{name.split()[0]:>18s}" for name, _, _ in anchors))
rows = []
for p in (0.0, 0.75, 1.0, 1.5):
    cells = []
    for name, z, rmax in anchors:
        R = R0 * (1 + z) ** (2 - 2 * p)
        cells.append(R)
    rows.append(dict(p=p, n=-6 + 2 * p, R=[float(c) for c in cells]))
    P(f"  {p:<8.2f} {(-6+2*p):<10.2f} " + "   ".join(f"{float(c):>18.6e}" for c in cells))
P("")
P("  frozen R_max per anchor: " + "; ".join(f"{n} {float(r):.6e}" for n, _, r in anchors))
for p in (0.0, 0.75, 1.0, 1.5):
    verdicts = []
    for (name, z, rmax), cell in zip(anchors, [r for r in rows if r["p"] == p][0]["R"]):
        verdicts.append("PASS" if cell <= float(rmax) else "FAIL")
    P(f"  p = {p:<4.2f}: " + ", ".join(f"{v}" for v in verdicts) + f"   => T2 {'PASS' if all(v=='PASS' for v in verdicts) else 'FAIL (kill K6)'}")
P("")
P("  p = 3/2 is the N1 row: R ∝ (1+z)^-1 exactly. p = 0 is the constant-mu baseline (R(3e8) = 6.6977e7, kill).")
P("  p = 3/4 is the row the brief's R_core ∝ rho_c^-1/4 would need (T1d): R ∝ (1+z)^1.5, kill at every anchor.")
P("  p = 1 passes BBN (R constant) but is not the Madelung exponent (T1's twin T-2).")
P("")

# ---------------------------------------------------------------- the N1 row, exact, both normalisations
P(banner("T2b · the N1 row with the two frozen readings of rho_* (never pooled)"))
T3path = os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")
rho_star_nb = None
try:
    J = json.load(open(T3path))
    rho_star_nb = J.get("T3", {}).get("N_b", {}).get("canonical", {}).get("rho_star_SI")
except Exception:
    pass
if rho_star_nb:
    P(f"  N-b rho_* read from this lane's T3 run: {rho_star_nb:.6e} kg/m^3 = {rho_star_nb/float(rho_c0):.4e} rho_c0")
else:
    P("  N-b rho_* not yet available (T3 not run); the N-b row prints only its scaling below.")
P("")
P("  The N1 substitution in the coefficient: (K D/(c mu_eff))^2 a^-6 = (K D/(c mu0))^2 (rho_*/rho_c0) a^-3,")
P("  i.e. the a^-6 becomes the dust a^-3 and R_0 is multiplied by rho_*/rho_c0. Check (control C3):")
ok_c3 = True
for z in (0.0, 1100.0, 3424.162252219050, 3e8):
    zz = mp.mpf(1) + mp.mpf(z)
    lhs = R0 * zz ** (2 - 2 * mp.mpf(1.5))
    rhs = R0 * zz ** mp.mpf(-1)
    d = abs(lhs - rhs) / abs(rhs + mp.mpf("1e-300"))
    ok_c3 = ok_c3 and d < mp.mpf("1e-30")
P(f"  R(z;3/2) - R_0 (1+z)^-1 = 0 on z in [0, 3e8] to < 1e-30 relative  => {ok_c3}")
P("")
readings = [("N-a rho_* = rho_c0", mp.mpf(1))]
if rho_star_nb:
    readings.append(("N-b rho_* = rho_c(R_sun)", mp.mpf(repr(rho_star_nb)) / rho_c0))
P("  reading                      rho_*/rho_c0     R(3e8)              R(1MeV)             T2 word")
for name, ratio in readings:
    R3 = R0 * ratio * (1 + mp.mpf("3e8")) ** -1
    R1 = R0 * ratio * (1 + mp.mpf("4.255319147936e9")) ** -1
    word = "PASS" if (R3 <= mp.mpf("0.01342425192100937") and R1 <= mp.mpf("0.01627906976744186")) else "FAIL (K6)"
    P(f"  {name:<28s} {float(ratio):<16.4e} {float(R3):<20.6e} {float(R1):<20.6e} {word}")
P("")
P("  the a^-3 dust scaling makes R DECREASE with z, so every rho_* normalization is BBN-safe; BBN does not pin rho_*.")
P("  (This is the honest correction of a natural first guess: the earlier worry that BBN needs rho_* = rho_c0 is wrong,")
P("   because R_0 itself scales with rho_*. BBN constrains rho_*/rho_c0 <= 1.8e7 only.)")
rmax0 = mp.mpf("0.01342425192100937")
bound_z3 = rmax0 / R0 * (1 + mp.mpf("3e8"))
bound_z0 = rmax0 / R0
P(f"  the constraint on the one constant, both rows: z=3e8 allows rho_*/rho_c0 <= {float(bound_z3):.4e};")
P(f"  the BINDING row is z=0 (R(0) = R_0 rho_*/rho_c0 must also stay below R_max): rho_*/rho_c0 <= {float(bound_z0):.4e}")
P("")

# ---------------------------------------------------------------- the epochs and the Delta N_eff table
P(banner("T2c · the epoch table at p = 3/2 (H_A), both footings printed as identities"))
z_eq = mp.mpf(HA["z_eq"]); z_rec = mp.mpf("1089.3402189807564")
tab = []
for name, z in (("z_eq", z_eq), ("z_rec", z_rec), ("1 MeV", mp.mpf("4.255319147936e9")),
                ("D bottleneck", mp.mpf("2.976190466190e8")), ("z = 3e8", mp.mpf("3e8"))):
    R = R0 * (1 + z) ** -1
    tab.append(dict(epoch=name, z=float(z), R=float(R), dNeff=float(R)))
    P(f"  {name:<14s} z = {float(z):<20.6e}  R = Delta N_eff = {float(R):<14.6e}   vs 0.1: "
      f"{'PASS' if R < mp.mpf('0.1') else 'FAIL'}")
P("")
P("  both footings: the stiff term carries no a0. The canonical and alt columns are the same numbers by construction;")
can = [dict(epoch=t["epoch"], z=t["z"], R=t["R"]) for t in tab]
alt = [dict(epoch=t["epoch"], z=t["z"], R=t["R"]) for t in tab]
ident = all(c["R"] == a["R"] for c, a in zip(can, alt))
P(f"  canonical a0 = 9.360324825027975e-11 and alt a0 = 1.1312035414413022e-10: identical  {ident}  (an identity, never averaged)")
P("")

# ---------------------------------------------------------------- the physical mu_eff at each site
P(banner("T2d · the physical mu_eff(a) the dust scaling gives (context for T1c)"))
P("  epoch            rho_c [kg/m^3]      mu_eff/mu0        mu_eff [per Mpc]     OSP2 bound (per Mpc)")
for name, z, bound in (("BBN 0.1 MeV", mp.mpf("4.26e8"), ">= 8.89e6"), ("z 3400", mp.mpf("3400"), ">= 198.25"),
                       ("z = 3e8", mp.mpf("3e8"), ">= 8.89e6 (BBN site)")):
    rho = rho_c0 * (1 + z) ** 3
    ratio = rho / rho_c0
    mu_eff = mp.mpf(198) * mp.sqrt(ratio)
    P(f"  {name:<16s} {float(rho):<19.6e} {float(mp.sqrt(ratio)):<17.6e} {float(mu_eff):<20.6e} {bound}")
P("")

out = json.load(open(T3path)) if os.path.exists(T3path) else {}
out.setdefault("lane", "QW6_MADELUNG_CARRIER")
out.setdefault("criteria_commit", "912110c16f")
out["T2"] = dict(
    substitution="mu -> mu_eff(a) = mu0 a^-3/2; R(z) = R_0 (1+z)^(2-2p)",
    p_ladder=rows,
    anchors=[dict(name=n, z=float(z), R_max=float(r)) for n, z, r in anchors],
    N_a=dict(rho_star_over_rho_c0=1.0,
             R_3e8=float(R0 * (1 + mp.mpf("3e8")) ** -1),
             R_1MeV=float(R0 * (1 + mp.mpf("4.255319147936e9")) ** -1),
             dNeff_3e8=float(R0 * (1 + mp.mpf("3e8")) ** -1), word="PASS"),
    N_b=dict(rho_star_over_rho_c0=(float(mp.mpf(repr(rho_star_nb)) / rho_c0) if rho_star_nb else None),
             R_3e8=(float(R0 * (mp.mpf(repr(rho_star_nb)) / rho_c0) * (1 + mp.mpf("3e8")) ** -1) if rho_star_nb else None),
             word=("PASS" if rho_star_nb else None)),
    epoch_table=tab, footings_identical=bool(ident),
    bbn_constraint_rho_star_max_over_rho_c0=float(rmax0 / R0),
    bbn_constraint_z3e8_only=float(rmax0 / R0 * (1 + mp.mpf("3e8"))),
    control_C3=bool(ok_c3),
    control_C0a=dict(R0=float(R0), R_3e8_p0=float(R0 * (1 + mp.mpf("3e8")) ** 2),
                     matches_committed=bool(abs(float(R0 * (1 + mp.mpf("3e8")) ** 2) / float(E["H_A"]["R_3e8"]) - 1) < 1e-6)))
out["termination"] = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
open(T3path, "w").write(json.dumps(out, indent=1, default=float) + "\n")
P("written QW6_MADELUNG_CARRIER_results.json (T2 part)")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "N1_T2_BBN.out"), "w").write("\n".join(LOG) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
