#!/usr/bin/env python3
"""FBC1: build the mutation twin and the axiom listing from FBC1.lean.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Writes, beside this script:
  FBC1_MUTATE.lean   FBC1.lean unchanged, then one mutant per theorem inside the same namespace. A mutant is
                     the theorem's statement with ONE factor, sign, relation or constant changed, and the
                     theorem's own proof. Each mutant must fail to compile. The unchanged first part must
                     still compile clean, so every error sits inside a mutant.
  FBC1_AXIOMS.lean   FBC1.lean followed by `#print axioms` for every theorem.
  fbc1_mutants.json  the line range of every mutant in FBC1_MUTATE.lean, for fbc1_audit.py.

Run from any directory: python3 fbc1_build.py
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "FBC1.lean")

# theorem name -> (text in the statement, replacement). The text must occur exactly once in the statement.
MUTATIONS = {
    "sq_le_imp": (") : s ≤ t", ") : t ≤ s"),
    "sq_lt_imp": (") : s < t", ") : t < s"),
    "L1_law_solves": ("gN * (a0 + law a0 gN)", "gN * (2 * a0 + law a0 gN)"),
    "L2_law_unique": (": g = law a0 gN", ": g = 2 * law a0 gN"),
    "L3_law_zero": ("law a0 0 = 0", "law a0 0 = a0"),
    "L3_law_nonneg": ("0 ≤ law a0 gN", "1 ≤ law a0 gN"),
    "L3_law_pos": ("0 < law a0 gN", "gN < law a0 gN"),
    "L4_newton_le_law": ("gN ≤ law a0 gN", "gN + a0 ≤ law a0 gN"),
    "L4_law_lt_newton_add": ("law a0 gN < gN + a0", "law a0 gN < gN + a0 / 2"),
    "L5_law_strictMono": ("StrictMonoOn (law a0)", "StrictAntiOn (law a0)"),
    "L6_law_mono_a0": ("law a0 gN ≤ law a0' gN", "law a0' gN ≤ law a0 gN"),
    "L7_pull_times_g": ("= a0 * gN", "= 2 * a0 * gN"),
    "L7_pull_bounds": ("pull a0 gN < a0", "pull a0 gN < a0 / 2"),
    "L7_pull_closed": ("/ (a0 + law a0 gN)", "/ (2 * a0 + law a0 gN)"),
    "L8_mu_form": ("(1 + law a0 gN / a0)) = gN", "(1 + law a0 gN / a0)) = 2 * gN"),
    "L8_nu_form": ("sqrt (1 / 4 + a0 / gN)", "sqrt (1 / 2 + a0 / gN)"),
    "L9_continuous": ("Continuous (law a0)", "Continuous (fun gN => law a0 gN / gN)"),
    "L9_newtonian_ratio": ("atTop (𝓝 1)", "atTop (𝓝 2)"),
    "L9_newtonian_pull": ("atTop (𝓝 a0)", "atTop (𝓝 (a0 / 2))"),
    "L9_deep_identity": ("= 1 + law a0 gN / a0", "= 1 + 2 * law a0 gN / a0"),
    "L9_deep_limit": ("(𝓝[>] 0) (𝓝 1)", "(𝓝[>] 0) (𝓝 2)"),
    "L10_flat_speed_exact": ("= G * M * (a0 + law a0 (G * M / r ^ 2))",
                             "= G * M * (a0 - law a0 (G * M / r ^ 2))"),
    "L10_btfr_limit": ("(𝓝 (G * M * a0))", "(𝓝 (2 * G * M * a0))"),
    "K1_a0_sq": ("kappa ^ 2 * c ^ 2 * (G * rho)", "kappa * c ^ 2 * (G * rho)"),
    "K1_a0_pos": ("0 < a0of kappa c G rho", "1 < a0of kappa c G rho"),
    "K2_lambda_form": ("kappa ^ 2 * c ^ 4 * Lam / (8 * π)", "kappa ^ 2 * c ^ 4 * Lam / (4 * π)"),
    "K2_lambda_at_half": ("Lam = 32 * π", "Lam = 16 * π"),
    "K3_horizon_ratio": ("8 * π / (3 * kappa ^ 2)", "8 * π / (3 * kappa)"),
    "K4_kappa_iff_Z": ("kappa = 1 / 2 ↔", "kappa = 1 / 3 ↔"),
    "K5_footing_ratio": ("= 1 / sqrt Om", "= 1 / Om"),
    "K6_pressure_scale": ("rho * c ^ 2 / (32 * π)", "rho * c ^ 2 / (16 * π)"),
    "K6_column_density": ("c * sqrt (rho / G) / (4 * π)", "c * sqrt (rho / G) / (2 * π)"),
    "K7_a0_tracks_dark_energy": ("= sqrt (rho1 / rho2)", "= rho1 / rho2"),
    "K8_a0_from_H0": ("H0 ^ 2 / (32 * π)", "H0 ^ 2 / (16 * π)"),
    "bracket_of_pi": ("lo ^ 2 * (32 * 3.141593) < N", "lo ^ 2 * (32 * 3.141592) < N"),
    "K8_canonical_footing": ("(9.3603e-11 : ℝ) <", "(9.3604e-11 : ℝ) <"),
    "K8_alt_footing": ("(1.1312e-10 : ℝ) <", "(1.1313e-10 : ℝ) <"),
    "P1_law_point_mass": ("(1 + sqrt (1 + 4 * x ^ 2)) / (2 * x ^ 2)", "(1 + sqrt (1 + 4 * x ^ 2)) / (x ^ 2)"),
    "P2_enclosed_cold_mass": ("/ a0 = halo x", "/ a0 = 2 * halo x"),
    "P3_cold_mass_times_g": ("law a0 (a0 / x ^ 2) = a0", "law a0 (a0 / x ^ 2) = 2 * a0"),
    "P4_halo_zero": ("halo 0 = 0", "halo 0 = 1"),
    "P4_halo_nonneg": ("0 ≤ halo x", "1 ≤ halo x"),
    "P4_halo_weak_field": ("∧ halo x < x", "∧ halo x < x - 1 / 2"),
    "P4_halo_lt_sq": ("halo x < x ^ 2", "halo x < x ^ 2 / 2"),
    "P4_halo_strictMono": ("StrictMonoOn halo", "StrictAntiOn halo"),
    "P5_halo_inverse": ("x ^ 2 = R * (1 + R)", "x ^ 2 = R * (2 + R)"),
    "P6_amount_at_60": ("halo 60 < 59.5025", "halo 60 < 59.502"),
    "P7_halo_deriv": ("HasDerivAt halo (2 * x /", "HasDerivAt halo (4 * x /"),
    "P7_density_positive": ("2 * x / sqrt (1 + 4 * x ^ 2) < 1", "2 * x / sqrt (1 + 4 * x ^ 2) < 1 / 2"),
    "P8_strong_field": ("x ^ 2 - x ^ 4 ≤ halo x", "x ^ 2 + x ^ 4 ≤ halo x"),
    "P9_junction_value": ("halo (xJunction Xs) = Xs", "halo (xJunction Xs) = 2 * Xs"),
    "P9_inside": ("haloCapped Xs x = halo x", "haloCapped Xs x = Xs"),
    "P9_outside": ("haloCapped Xs x = Xs", "haloCapped Xs x = halo x"),
    "P9_field_at_junction": ("= a0 / Xs", "= a0 / (2 * Xs)"),
    "P9_no_charge_no_halo": ("haloCapped 0 x = 0", "haloCapped 0 x = halo x"),
    "P10_cap_in_SI": ("< a0 * r ^ 2 / G", "< a0 * r ^ 2 / (2 * G)"),
    "P10_no_horizon": ("c ^ 4 / (4 * G * a0) < M", "c ^ 4 / (2 * G * a0) < M"),
    "A1_W_deriv": ("(1 / K * (p / (1 - p / a0)))", "(1 / K * (p / (1 + p / a0)))"),
    "A2_legendre_stationary": ("/ (1 + A / a0)", "/ (2 + A / a0)"),
    "A2_polarization_cap": ("(1 + A / a0) < a0", "(1 + A / a0) < a0 / 2"),
    "A3_legendre_value": ("= Jlag a0 K A", "= 2 * Jlag a0 K A"),
    "A4_J_deriv": ("(A / (K * (1 + A / a0))) A", "(A / (K * (2 + A / a0))) A"),
    "A5_mu_gives_law": ("g ^ 2 = gN * (a0 + g)", "g ^ 2 = gN * (a0 - g)"),
    "A6_radial_stress_balance": ("= -(gf r) * (dF / r ^ 2)", "= (gf r) * (dF / r ^ 2)"),
    "A7_isothermal_dispersion": ("sigma2 = v2 / 2", "sigma2 = v2 / 3"),
    "A7_dispersion_value": ("1 / 2 * sqrt (G * M * a0)", "1 / 4 * sqrt (G * M * a0)"),
    "C1_w_of_Q": ("= (Q - 1) / (Q + 1)", "= (Q + 1) / (Q - 1)"),
    "C2_charge_and_density_derivs": ("(mu ^ 2 / K * (Q - 1)) Q", "(mu ^ 2 / K * (Q + 1)) Q"),
    "C2_sound_speed": ("= (Q - 1) / Q", "= Q / (Q - 1)"),
    "C3_offset_from_charge": ("(2 * K * n0) / (2 * mu ^ 2 * a ^ 3)", "(2 * K * n0) / (mu ^ 2 * a ^ 3)"),
    "C3_w_of_a": ("(I0 / (4 * mu ^ 2) + a ^ 3)", "(I0 / (4 * mu ^ 2) + 2 * a ^ 3)"),
    "cold_threshold_w0": ("≤ mu ^ 2", "≤ 2 * mu ^ 2"),
    "C4_cold_threshold": ("≤ mu ^ 2", "≤ 2 * mu ^ 2"),
    "C4_cmb_line_bracket": ("(198:ℝ) ^ 2 <", "(199:ℝ) ^ 2 <"),
    "C5_w_antitone": ("w0 / (w0 + a2 ^ 3) < w0 / (w0 + a1 ^ 3)", "w0 / (w0 + a1 ^ 3) < w0 / (w0 + a2 ^ 3)"),
    "C6_static_dust_over_mean": ("= 2 * mu ^ 2 * (-Phi) / I0", "= mu ^ 2 * (-Phi) / I0"),
    "W1a_no_single_constant": ("(h : Lg < Le)", "(h : Le < Lg)"),
    "W1b_no_one_key": ("(h : Lg < Le)", "(h : Le < Lg)"),
    "W1c_two_keys_suffice": ("(hs : sEarly ≠ sGal)", "(hs : sEarly = sGal)"),
    "W1d_record_lines": ("mu ≤ 7.08", "mu ≤ 708"),
    "B1_amount_over_share": ("(10.99:ℝ) <", "(11.0:ℝ) <"),
    "B2_own_share_runs_out": ("(5.88:ℝ) <", "(5.89:ℝ) <"),
    "R1_hot_branch": ("= 1 + X", "= 2 + X"),
    "J1_speed_intersection": ("v = a0 / (10 * q * H)", "v = a0 / (5 * q * H)"),
    "J2_same_radius_ratio": ("s = (q - 1) / q", "s = (q + 1) / q"),
    "J3_vstar_values": ("(668.5e3:ℝ) <", "(668.6e3:ℝ) <"),
    "Z1_end_state_unique": ("M x = haloCapped Xs x", "M x = halo x"),
    "Z2_end_state_exists_as_a_shape": ("StandingEndState Xs (haloCapped Xs) (xJunction Xs)",
                                       "StandingEndState Xs halo (xJunction Xs)"),
    "Z3_field_from_end_state": ("= a0 * (1 + Xs) / x ^ 2)", "= a0 * Xs / x ^ 2)"),
    "Z4_exterior_clock": ("= a0 * Xs / (x ^ 2 - Xs) ∧", "= a0 * Xs / (x ^ 2 + Xs) ∧"),
}

DECL = re.compile(r"^(private )?theorem ([A-Za-z0-9_']+)")


def theorem_blocks(lines):
    """Each theorem is a run of non-blank lines starting at its `theorem` line."""
    blocks = []
    i = 0
    while i < len(lines):
        m = DECL.match(lines[i])
        if m:
            j = i
            while j < len(lines) and lines[j].strip() != "":
                j += 1
            blocks.append((m.group(2), bool(m.group(1)), i, j))
            i = j
        else:
            i += 1
    return blocks


def split_statement(text):
    """The statement ends at the first `:= by`, `:=` at a line end, or ` where` at a line end."""
    ends = [k for k in (text.find(":= by\n"), text.find(":=\n"), text.find(" where\n")) if k >= 0]
    if not ends:
        raise SystemExit("no statement end found in:\n" + text[:200])
    k = min(ends)
    return text[:k], text[k:]


def main():
    src = open(SRC, encoding="utf-8").read()
    lines = src.split("\n")
    blocks = theorem_blocks(lines)
    names = [b[0] for b in blocks]
    missing = [n for n in names if n not in MUTATIONS]
    extra = [n for n in MUTATIONS if n not in names]
    if missing or extra or len(set(names)) != len(names):
        raise SystemExit(f"mutation table does not match the theorems: missing {missing}, extra {extra}")
    end_marker = "end FBC1"
    if src.count("\n" + end_marker) != 1:
        raise SystemExit("expected exactly one `end FBC1`")
    head = src[: src.rindex("\n" + end_marker)].rstrip("\n")

    # ---- the twin ----
    out = head.split("\n")
    out += ["", "/-! ## MUTANTS. Each must fail. The text above this line is FBC1.lean, unchanged. -/", ""]
    ranges = {}
    for name, _private, i, j in blocks:
        body = "\n".join(lines[i:j]) + "\n"
        stmt, proof = split_statement(body)
        find, repl = MUTATIONS[name]
        if stmt.count(find) != 1:
            raise SystemExit(f"{name}: the text {find!r} occurs {stmt.count(find)} times in the statement")
        stmt_m = stmt.replace(find, repl)
        stmt_m = re.sub(r"^(private )?theorem " + re.escape(name), "theorem M_" + name, stmt_m, count=1)
        if not stmt_m.startswith("theorem M_" + name):
            raise SystemExit(f"{name}: rename failed")
        mutant = (stmt_m + proof).rstrip("\n").split("\n")
        out.append(f"/-- MUTANT of {name}: `{find}` becomes `{repl}`. Same proof. Must fail. -/")
        first = len(out) + 1
        out += mutant
        ranges["M_" + name] = [first, len(out)]
        out.append("")
    out += [end_marker, ""]
    open(os.path.join(HERE, "FBC1_MUTATE.lean"), "w", encoding="utf-8").write("\n".join(out))
    json.dump({"n_theorems": len(blocks), "n_public": sum(1 for b in blocks if not b[1]),
               "n_private": sum(1 for b in blocks if b[1]),
               "first_mutant_line": min(r[0] for r in ranges.values()), "ranges": ranges},
              open(os.path.join(HERE, "fbc1_mutants.json"), "w"), indent=1)

    # ---- the axiom listing ----
    ax = head.split("\n") + ["", "/-! ## Axioms each theorem depends on -/", ""]
    ax += [f"#print axioms {n}" for n in names]
    ax += ["", end_marker, ""]
    open(os.path.join(HERE, "FBC1_AXIOMS.lean"), "w", encoding="utf-8").write("\n".join(ax))
    print(f"theorems {len(blocks)} (public {sum(1 for b in blocks if not b[1])}, "
          f"private helpers {sum(1 for b in blocks if b[1])}); mutants {len(ranges)}")


if __name__ == "__main__":
    sys.exit(main())
