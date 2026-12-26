> **SUPERSEDED 2026-12-13 by `QW16_LANDING_PAPER/PAPER.md`** (Lane QW16_LANDING_PAPER, qwen_4_push
> wave 2026-12-12). This file is kept as the draft it was; the definitive landing paper is
> `qwen_4_push/AGENTS_2026_12_12/QW16_LANDING_PAPER/PAPER.md`. Four corrections apply to the text
> below, and every one of them is carried in the paper:
>
> 1. **The wide-binary asymptote is withdrawn.** The values `1.1747 / 1.2091` (full precision
>    `1.174696 / 1.209105`) printed below are rejected by `QW8_EFE_ASYMPTOTE` FROZEN_CRITERIA T1 on
>    content (they need `w ~ 0.54` where the derived weight is `w = 1/3`). The computed W1 values are
>    `1.177377080` canonical / `1.212800198` alt, inside the K-AQUAL band
>    `[1.161400, 1.181400]` / `[1.189200, 1.224200]` (`QW8_BAND_TOP`).
> 2. **The abstract's law is the inverse reading, not the graded law.** `g_obs = g_bar^2/(g_bar+a0)`
>    is not the record's law; the field equations close on `g^2/(a0+g) = g_N`
>    (`QW8_KERNEL_ATTR` §2, Revision 13 item 1). The two differ at `O(a0)`.
> 3. **The `0.38 sigma_b` statement does not survive** (`QW8_DR4_KERNEL` §6: 0/6 kernel cells, sign
>    flips). The surviving reading is `2.17`-`2.80 sigma_b` above Newton, never `3`.
> 4. **The certificate is 8 premises, not 9.** `QW8_WIRE_K12` wires `SymmetriserExists` as C26
>    (`certifiedV3`: 8 explicit premises, 26 top-level conjuncts, 29 axiom reports, 0 sorry); the
>    9-premise master is kept only as the control that reproduces it.
>
> Tallies below (`13/17`, `17/17 needs D10c, D13-B, D15, D16`) are the draft's; the record's final
> table is **10 PASS / 5 FAILS / 2 NOT DECIDED** (`FINAL_CLOSURE_2026_12_12.md` §42), and the paper
> prints that table row for row.

# LANDING PAPER — 2026-12-13 (skeleton, draft)

**Working title:** *Form B: a Lean-certified core, exact boundaries, and five falsifiers*

Status: skeleton only. No claim below is stronger than the record it cites. Termination line:
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

## Abstract (draft)

We present a particle-free theory of gravity in which the observed acceleration is the
inverse of a scalar's own stress-energy response: g_obs = g_bar^2 / (g_bar + a0), with
a0 = kappa c sqrt(G rho_Lambda). The core is machine-certified: `TheoryOfGravity.certified`
composes 25 theorems at exactly [propext, Classical.choice, Quot.sound], zero sorry, from
9 printed premises; the symmetriser premise is now dischargeable at the record's own
witnesses (k1 = 1, k2 = 1/8), taking the count to 8 once wired. The boundaries are exact and
stated: the coefficient kappa = 1/2 is a postulate (its home is the SIS closure), not a
derivation; the stationary member fails the balance equation; every in-model fluid cure for
the cluster/group mass deficit is dead. The model predicts, sharply: a wide-binary boost — the sealed Newtonian null is excluded where the field
is defined, while the band asymptote is still under derivation (the earlier 1.1747/1.2091
figures are withdrawn); a Newton/AQUAL flip for outer globular clusters at R_GC = 3.6 kpc; a
null at 0.5535 mm with alpha_lab ~ 5e-12; and a null in binary-pulsar dipole radiation 31-32
orders below current bounds. Five falsifiers are named, each with a number and a data ask.

## 1. The core (proved)

- `TheoryOfGravity.certified`: 25 conjuncts, 9 printed premises, 0 sorry, standard axioms.
- QW7D_K12: SymmetriserExists at the record's witnesses (k1 = 1, k2 = 1/8; H_red =
  diag(1,8) != I; 768-state class, 0 killed); master 9 -> 8 when wired.
- BHS1: b_c = 3 sqrt3 M and r f'(r) - 2f(r) = 0 => r = 3M, exact.

## 2. The boundaries (proved negative)

- kappa = 1/2: the single-scale horizon action gives q = a0/(cH) = 2 exactly, hence
  kappa = Z = 5.788810036 and the n = 2 quadratic line, not Form B; the a2 bracket excludes
  n = 2. kappa = 1/2 rests on the SIS closure (scoped) plus the one-integer bridge (open).
- StationaryMember: the balance is unsatisfiable on the record's class (residual -1.000000;
  the only global solution is the void C = Q = -1, T = 0).
- Fluid cures: Action B's Landau split, STV1, RCM1 and the isothermal minority fluid all
  fail both footings; the two-invariant screen is empty (0/4,797).
- G16: no unique round shape (four free structures named); no candidate passes the row.

## 3. The predictions (five falsifiers)

1. **Wide binaries:** the sealed null is excluded where R is defined; the band
   [1.1614,1.1814] asymptote is UNDER DERIVATION (QW8_EFE_ASYMPTOTE; the earlier
   1.1747/1.2091 figures are withdrawn). Kill: a DR5-scale sample excluding the band at
   3 sigma_b.
2. **Outer globular clusters:** the EFE gate flips at 2.0 a0 = R_GC 3.6 kpc; NGC 2419 at
   2 kpc is Newtonian (4.36 km/s, -0.85 sigma), at 4 kpc AQUAL (5.81, +2.16 sigma). Kill: a
   matched pair straddling 3.6 kpc that does not flip.
3. **0.5535 mm:** the force is a constant offset a0/2, no resonance; alpha_lab = 4.776e-12 /
   5.771e-12, margins 1.7e9 / 1.7e8. Kill: a confirmed 3 sigma alpha > 1e-10 at 0.5535 mm.
4. **Binary pulsars:** P_dip/P_GR = (5/96) Delta-alpha^2 (c/v)^2; R_dip 31-32 orders below
   the bounds; Delta_SEP = 4.5e-12 vs 3e-4. Kill: any confirmed dipole or SEP violation.
5. **SLACS central fraction:** Salpeter ceiling 30.214/30.559% vs the 31.0% line (0.44-0.79
   points short at the frozen deposition scale; 82% at an admissible one). Kill: a resolved
   central-fraction measurement on either side of the line.

## 4. The data asks

D10c (HUD + AGC 114905), D13-B (independent shear), D15 (DR5 wide binaries), D16 (pulsar
accelerations or G16-P). With D1-D3 signed the card is 13/17; these four close it.

## 5. What this paper does not claim

No dark-matter particle (G7 intact); no derived kappa; no stationary carrier member; no
cluster mass solution inside the current class; no CMB beyond the TT anchor until BOLTZ4
lands.
