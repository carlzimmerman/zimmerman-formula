"""ELV1 MUTATE twins (FROZEN_CRITERIA.md H4).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/ELV1_variation_and_bianchi/elv1_mutate.py

For each twin, the theorem block is copied verbatim from the library, renamed, and written twice: a CONTROL copy
(unchanged statement) and a MUTANT copy (statement mutated, proof script unchanged). Each copy is compiled with
`lake env lean`. Prediction (written in the criteria before any Lean): every control exits 0, every mutant exits != 0.

  M-a: radial_stationary_iff with the r^2 dropped from DRV1's flux on the right-hand side of the iff
       (d/dr [mu(g/a0) g] = 4 pi G r^2 rho).  The library also proves the mutant claim false
       (`ELV1.dropped_r2_not_EL`).
  M-b: lambda_rho_const with p = -rho/2 in place of p = -rho.  The library also proves the mutant claim false
       (`ELV1.FRW.half_w_not_const`).
  M-c (addendum A1): stationary3_iff with the flux's F' dropped, div(grad phi) = rho in place of div J = rho.
  M-d (addendum A2): Jv_hasFDerivAt_zero (form B's flux has derivative 0 at v = 0) with the Newtonian flux
       v -> v (mu = 1) in place of form B's.
  M-e (addendum A2): ibpU with the hypothesis tsupport eta inside U dropped from the test class.
  M-h (addendum A3): hardy_eps with the Hardy constant 1/4 replaced by 1/2 (4 -> 2).
  M-En (addendum A3): energy_conserved with the wave equation's sign flipped (K psi_tt = -div(G grad psi)).
  M-M (addendum A3): morawetz_neon_bulk with Neon's b = 1/(r+R) replaced by 2/(r+R).
  M-I1 (addendum A4): bulkE_nonneg (smoothed bulk >= 0) with b_eps replaced by 2 b_eps.
  M-I2 (addendum A4): F_bound with max(2, 5A/B) replaced by 0.
  M-Hf (addendum A4): hardy_field with -Q dropped from the left side.
  M-Ng (addendum A4): capacity_zero with W <= C0/|x| weakened to W <= C0 (false for W = 1).
  M-Id (addendum A4): morawetz_identity_G with the factor 1/2 on the (d_k G) term replaced by 1.
  M-W1 (addendum A5): morawetzW_bound with the support window (-1, T+1) shrunk to the closed [0, T].
  M-W2 (addendum A5): contDiff_psiW for the witness without the time cutoff chi (G(ct + r)/r alone).
  M-G1 (addendum A6): growth_bound with the conservation premise replaced by the empty E(t) = E(t).
  M-G2 (addendum A6): growth_bound with 2 E(0)/(k0 eps^2) replaced by 2 E(0)/(k0 eps).
  M-X1 (addendum A6): galaxy_exterior with 4 r^3 replaced by 2 r^3 in the weight.
  M-X2 (addendum A6): galaxy_exterior with the support asked only inside R^3, not ext(rho).
  M-U1 (addendum A6): host_to_mink with G = M^T M in place of M M^T.
  M-U2 (addendum A6): energy_transfer without the factor |det M|^-1.
"""
import os
import re
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "elv1_mutate.out")


def block(path, name):
    src = open(path).read()
    i = src.index(f"theorem {name} ")
    j = len(src)
    for pat in ("\n/--", "\ntheorem ", "\nend ELV1", "\n/-!"):
        k = src.find(pat, i + 1)
        if k != -1:
            j = min(j, k)
    return src[i:j].rstrip() + "\n"


TWINS = [
    dict(
        tag="M-a",
        path="ELV1/Radial.lean",
        name="radial_stationary_iff",
        header="import ELV1.Radial\n\nopen Set Filter Topology MeasureTheory intervalIntegral\n\nnamespace ELV1\nopen DRV1\n\n",
        footer="\nend ELV1\n",
        old="∀ r ∈ Icc a b, HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))",
        new="∀ r ∈ Icc a b, HasDerivAt (fun s => (muB (φ1 s / a0) * φ1 s))",
    ),
    dict(
        tag="M-b",
        path="ELV1/FRW.lean",
        name="lambda_rho_const",
        header="import ELV1.FRW\n\nnamespace ELV1.FRW\nopen DRV1\n\n",
        footer="\nend ELV1.FRW\n",
        old="(hcons : ∀ x ν, divT a ρ (fun t => -ρ t) x ν = 0)",
        new="(hcons : ∀ x ν, divT a ρ (fun t => (-1 / 2) * ρ t) x ν = 0)",
    ),
    dict(
        tag="M-c",
        path="ELV1/Variation3.lean",
        name="stationary3_iff",
        header="import ELV1.Variation3\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {n : ℕ}\n\n",
        footer="\nend ELV1.D3\n",
        old="Stationary3 L ρ a b φ ↔ ∀ x ∈ openBox a b, divV (flux L' φ) x = ρ x",
        new="Stationary3 L ρ a b φ ↔ ∀ x ∈ openBox a b, divV (fun i => pdi φ i) x = ρ x",
    ),
    dict(
        tag="M-d",
        path="ELV1/Nulls3.lean",
        name="Jv_hasFDerivAt_zero",
        header="import ELV1.Nulls3\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\nopen DRV1\n\nvariable {n : ℕ}\n\n",
        footer="\nend ELV1.D3\n",
        old="HasFDerivAt (Jv (n := n) a0) (0 : Eu n →L[ℝ] Eu n) 0",
        new="HasFDerivAt (fun v : Eu n => v) (0 : Eu n →L[ℝ] Eu n) 0",
    ),
    dict(
        tag="M-e",
        path="ELV1/Domain3.lean",
        name="ibpU",
        header="import ELV1.Domain3\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\nopen DRV1\n\nvariable {n : ℕ}\n\n",
        footer="\nend ELV1.D3\n",
        old="(hη : IsTestU U η)",
        new="(hη : ContDiff ℝ 1 η ∧ HasCompactSupport η)",
    ),
    dict(
        tag="M-h",
        path="ELV1/Hardy3.lean",
        name="hardy_eps",
        header="import ELV1.Morawetz4\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="∫ x, ψ x ^ 2 / (sq3 x + ε) ≤ 4 * ∫ x, gsq ψ x",
        new="∫ x, ψ x ^ 2 / (sq3 x + ε) ≤ 2 * ∫ x, gsq ψ x",
    ),
    dict(
        tag="M-En",
        path="ELV1/Energy4.lean",
        name="energy_conserved",
        header="import ELV1.Morawetz4\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="K z * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z",
        new="K z * pdi (pdi ψ 0) 0 z = -∑ j : Fin 3, pdi (gflux G ψ j) j.succ z",
    ),
    dict(
        tag="M-M",
        path="ELV1/Morawetz4.lean",
        name="morawetz_neon_bulk",
        header="import ELV1.Morawetz4\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="≤ bulk A B (aN R) (bN R) ψ x",
        new="≤ bulk A B (aN R) (fun y => 2 * bN R y) ψ x",
    ),
    dict(
        tag="M-I1",
        path="ELV1/Smooth5.lean",
        name="bulkE_nonneg",
        header="import ELV1.Integrate5\nimport ELV1.IdentityG5\nimport ELV1.NoGo5\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}\n\n",
        footer="\nend ELV1.D3\n",
        old="0 ≤ bulk A B (aE R ε) (bE R ε) ψ x := by",
        new="0 ≤ bulk A B (aE R ε) (fun y => 2 * bE R ε y) ψ x := by",
    ),
    dict(
        tag="M-I2",
        path="ELV1/Integrate5.lean",
        name="F_bound",
        header="import ELV1.Integrate5\nimport ELV1.IdentityG5\nimport ELV1.NoGo5\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}\n\n",
        footer="\nend ELV1.D3\n",
        old="max 2 (5 * A / B) * energy (fun _ => A)",
        new="0 * energy (fun _ => A)",
    ),
    dict(
        tag="M-Hf",
        path="ELV1/Galaxy5.lean",
        name="hardy_field",
        header="import ELV1.Integrate5\nimport ELV1.IdentityG5\nimport ELV1.NoGo5\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}\n\n",
        footer="\nend ELV1.D3\n",
        old="∫ x, (divV F x - Q x) * ψ x ^ 2 ≤ ∫ x, w x * gsq ψ x := by",
        new="∫ x, divV F x * ψ x ^ 2 ≤ ∫ x, w x * gsq ψ x := by",
    ),
    dict(
        tag="M-Ng",
        path="ELV1/NoGo5.lean",
        name="capacity_zero",
        header="import ELV1.Integrate5\nimport ELV1.IdentityG5\nimport ELV1.NoGo5\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}\n\n",
        footer="\nend ELV1.D3\n",
        old="(hWb : ∀ x, 1 ≤ sq3 x → W x ≤ C0 / Real.sqrt (sq3 x))",
        new="(hWb : ∀ x, 1 ≤ sq3 x → W x ≤ C0)",
    ),
    dict(
        tag="M-Id",
        path="ELV1/IdentityG5.lean",
        name="morawetz_identity_G",
        header="import ELV1.Integrate5\nimport ELV1.IdentityG5\nimport ELV1.NoGo5\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}\n\n",
        footer="\nend ELV1.D3\n",
        old="+ bulkG A a b G ψ x := by",
        new="+ bulkG A a b G ψ x - (1 / 2) * ∑ k : Fin 3, a k x * ∑ i : Fin 3, ∑ j : Fin 3,\n        pdi (G i j) k.succ x * pdi ψ i.succ x * pdi ψ j.succ x := by",
    ),
    dict(
        tag="M-W1",
        path="ELV1/Window6.lean",
        name="morawetzW_bound",
        header="import ELV1.Witness6\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="(hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t ∈ Ioo (-1) (T + 1), ∀ y, y ∉ Ks → ψ (emb t y) = 0)",
        new="(hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t ∈ Icc 0 T, ∀ y, y ∉ Ks → ψ (emb t y) = 0)",
    ),
    dict(
        tag="M-W2",
        path="ELV1/Witness6.lean",
        name="contDiff_psiW",
        header="import ELV1.Witness6\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="ContDiff ℝ 2 (psiW c) := by",
        new="ContDiff ℝ 2 (fW c) := by",
    ),
    dict(
        tag="M-G1",
        path="ELV1/Grow7.lean",
        name="growth_bound",
        header="import ELV1.Grow7\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}\n\n",
        footer="\nend ELV1.D3\n",
        old="(hcons : ∀ t ∈ Ioo (-1) (T + 1), energy K G ψ t = energy K G ψ 0)",
        new="(hcons : ∀ t ∈ Ioo (-1) (T + 1), energy K G ψ t = energy K G ψ t)",
    ),
    dict(
        tag="M-G2",
        path="ELV1/Grow7.lean",
        name="growth_bound",
        header="import ELV1.Grow7\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\nvariable {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}\n\n",
        footer="\nend ELV1.D3\n",
        old="l2s ψ t ≤ (l2s ψ 0 + 2 * energy K G ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t)",
        new="l2s ψ t ≤ (l2s ψ 0 + 2 * energy K G ψ 0 / (k0 * ε)) * Real.exp (ε * t)",
    ),
    dict(
        tag="M-X1",
        path="ELV1/Hext7.lean",
        name="galaxy_exterior",
        header="import ELV1.Hext7\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="(4 * Real.sqrt (sq3 x) ^ 3 *",
        new="(2 * Real.sqrt (sq3 x) ^ 3 *",
    ),
    dict(
        tag="M-X2",
        path="ELV1/Hext7.lean",
        name="galaxy_exterior",
        header="import ELV1.Hext7\n\nopen Set Filter Topology MeasureTheory Finset\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="(hψ : IsTestU (ext3 ρ) ψ)",
        new="(hψ : IsTestU Set.univ ψ)",
    ),
    dict(
        tag="M-U1",
        path="ELV1/Host7.lean",
        name="host_to_mink",
        header="import ELV1.Host7\n\nopen Set Filter Topology MeasureTheory Finset Matrix\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) ψ j) j.succ (liftM M z)) :",
        new="∑ j : Fin 3, pdi (gflux (fun i j _ => (Mᵀ * M) i j) ψ j) j.succ (liftM M z)) :",
    ),
    dict(
        tag="M-U2",
        path="ELV1/Host7.lean",
        name="energy_transfer",
        header="import ELV1.Host7\n\nopen Set Filter Topology MeasureTheory Finset Matrix\n\nnamespace ELV1.D3\n\n",
        footer="\nend ELV1.D3\n",
        old="|M.det|⁻¹ * energy (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ t := by",
        new="energy (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ t := by",
    ),
]

lines = ["ELV1 MUTATE twins. Prediction: controls exit 0, mutants exit != 0.", ""]
allok = True
for tw in TWINS:
    body = block(tw["path"], tw["name"])
    assert body.count(tw["old"]) >= 1, tw["tag"]
    for kind in ("control", "mutant"):
        b = body.replace(f"theorem {tw['name']} ", f"theorem {tw['name']}_{kind} ", 1)
        if kind == "mutant":
            b = b.replace(tw["old"], tw["new"], 1)
        fn = os.path.join(HERE, f"elv1_{tw['tag'].replace('-', '').lower()}_{kind}.lean")
        open(fn, "w").write(tw["header"] + b + tw["footer"])
        r = subprocess.run(["lake", "env", "lean", fn], capture_output=True, text=True,
                           env=dict(os.environ, LEAN_NUM_THREADS="2"))
        errs = [l for l in (r.stdout + r.stderr).splitlines() if ": error" in l]
        want = (r.returncode == 0) if kind == "control" else (r.returncode != 0)
        allok &= want
        lines.append(f"{tw['tag']} {kind:8s} {os.path.basename(fn)}: exit {r.returncode}, "
                     f"{len(errs)} error line(s) -> {'AS PREDICTED' if want else 'NOT AS PREDICTED'}")
        for e in errs[:3]:
            lines.append("    " + re.sub(r"^.*?(elv1_\w+\.lean)", r"\1", e))
lines += ["", "ALL AS PREDICTED" if allok else "SOME NOT AS PREDICTED"]
open(OUT, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
