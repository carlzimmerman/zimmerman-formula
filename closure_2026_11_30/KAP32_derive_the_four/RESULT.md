# KAP32 RESULT: can a stated physical principle derive the 4 (kappa = 1/2)?

**Lane word: NO PRINCIPLE DERIVES 1/2.** No principle in the frozen list gives kappa = 1/2 with its default choices or
with any listed variant. Three land in the measured band:
- P5v1, Verlinde's entropy matching with his elastic 1/(d - 1): 0.482.
- P3, the Gibbons-Hawking thermal wavelength: 0.461.
- P5v2, Verlinde as printed on H0: 0.583.

Each needs a further factor to reach 1/2: 1.036, 1.085 and 0.858.

T1 is TRUE. Every principle that is linear in horizon quantities gives kappa = sqrt(8 pi / 3) x (rational x pi^n).
So it can never give exactly 1/2, because pi is transcendental. Exactly 1/2 needs a principle quadratic in a0 that
carries a 1/(32 pi) in its comparison, and that is the 4 restated.

Criteria: CRITERIA.md, frozen and committed alone (8e5b2ea4ba) before any script. sha256 in CRITERIA_SHA256.txt
(2026-11-30T02:51:48Z). Script kap32.py; output kap32.out and kap32.json, exit 0. The MUTATE run (kap32_MUTATE.out,
kap32_MUTATE.json) exits 1 as required. Known answers KA1-KA5 pass and twin MT1 bites. A1 and POST HOC PH1-PH4 are in
AMENDMENTS.md. kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled. Adopts nothing.

## Words table

kappa_can = a0 / (c sqrt(G rho_DE)) and kappa_alt = a0 / (c sqrt(G rho_crit)), as in HZN1. Each footing's own value is
1/2. The band is [0.227, 0.607], the record's 0.417 +- 0.095 at 2 sigma. "Factor" is what would have to be multiplied
in to reach 1/2. Variants are choices, not the principle's default.

| id | principle (default choices) | kappa_can exact | kappa_can | kappa_alt | band | factor to 1/2 | word |
|---|---|---|---|---|---|---|---|
| P1 | T_U(a0) = T_GH, de Sitter radius | 2 sqrt(6 pi) / 3 | 2.894 | 2.396 | out | sqrt(6) / (8 sqrt(pi)) = 0.173 | GIVES kappa = 2.894 |
| P1v1 | (variant) Hubble radius | 2 sqrt(6 pi) / (3 sqrt(Omega_L)) | 3.497 | 2.894 | out | 0.143 | GIVES kappa = 3.497 (variant) |
| P2 | Milgrom 1999 net temperature, deep limit | 4 sqrt(6 pi) / 3 | 5.789 | 4.791 | out | 0.086 | GIVES kappa = 5.789 |
| P3 | a0 = c^2 / lambda_T, lambda_T = hbar c / k_B T_GH | sqrt(6) / (3 sqrt(pi)) | 0.461 | 0.381 | **in** | sqrt(6 pi) / 4 = 1.085 | GIVES kappa = 0.461 |
| P3v1 | (variant) h for hbar | sqrt(6) / (6 pi^(3/2)) | 0.073 | 0.061 | out | 6.82 | GIVES kappa = 0.073 (variant) |
| P3v2 | (variant) lambda / 2 pi | 2 sqrt(6 pi) / 3 | 2.894 | 2.396 | out | 0.173 | GIVES kappa = 2.894 (variant) |
| P4 | Padmanabhan: A(r) / L_P^2 = 2 M c^2 / k_B T_GH | 2 sqrt(6 pi) / 3 | 2.894 | 2.396 | out | 0.173 | GIVES kappa = 2.894 |
| P4v1 | (variant) A / 4 L_P^2 | sqrt(6 pi) / 6 | 0.724 | 0.599 | out | 0.691 | GIVES kappa = 0.724 (variant) |
| P4v2 | (variant) E / kT | 4 sqrt(6 pi) / 3 | 5.789 | 4.791 | out | 0.086 | GIVES kappa = 5.789 (variant) |
| P4v3 | (variant) A / 4 and E / kT | sqrt(6 pi) / 3 | 1.447 | 1.198 | out | 0.346 | GIVES kappa = 1.447 (variant) |
| P4v4 | (variant, MT1 twin) Hubble radius | 2 sqrt(6 pi) / (3 sqrt(Omega_L)) | 3.497 | 2.894 | out | 0.143 | GIVES kappa = 3.497 (variant) |
| P5 | Verlinde: S_GH (r / L)^3 = Bekenstein 2 pi k M c r / hbar | sqrt(6 pi) / 3 | 1.447 | 1.198 | out | 0.346 | GIVES kappa = 1.447 |
| P5v1 | (variant) elastic 1/(d - 1) = 1/3 | sqrt(6 pi) / 9 | 0.482 | 0.399 | **in** | 3 sqrt(6) / (4 sqrt(pi)) = 1.036 | GIVES kappa = 0.482 (variant) |
| P5v2 | (variant) elastic 1/3 and H0 (Verlinde as printed) | sqrt(6 pi) / (9 sqrt(Omega_L)) | 0.583 | 0.482 | **in** | 0.858 | GIVES kappa = 0.583 (variant) |
| P6 | Euclidean S^4 share inside r = beta M c^2 / hbar | - | - | - | - | - | NOT A DERIVATION (NO UNIVERSAL SCALE: G M / r^2 = (4 pi / 3) G rho r) |
| P7 | Gauss-Bonnet density of the exterior = de Sitter's; Weyl^2 | - | - | - | - | - | NOT A DERIVATION (NO UNIVERSAL SCALE: G M / r^2 = (4 sqrt(2) pi / 3) G rho r; Weyl^2 has no solution) |
| P8a | GHY boundary term: acceleration term = horizon's | 2 sqrt(6 pi) / 3 | 2.894 | 2.396 | out | 0.173 | GIVES kappa = 2.894 (restates P1) |
| P8b | GHY: mass part = vacuum part of a / c^2 | - | - | - | - | - | NOT A DERIVATION (NO UNIVERSAL SCALE: the zero-velocity radius) |
| P9 | a0^2 / (8 pi G) = rho_DE c^2 | 2 sqrt(2 pi) | 5.013 | 4.149 | out | sqrt(2) / (8 sqrt(pi)) = 0.100 | GIVES kappa = 5.013 |
| P9v1 | (variant) active 2 rho | 4 sqrt(pi) | 7.090 | 5.868 | out | 0.071 | GIVES kappa = 7.090 (variant) |
| P9v2 | (variant) graviton (1/32 pi G)(grad h)^2, h = 4 Phi / c^2 | sqrt(2 pi) | 2.507 | 2.075 | out | 0.200 | GIVES kappa = 2.507 (variant) |
| P9v3 | (variant) two polarisations, h = 2 Phi / c^2 | 2 sqrt(pi) | 3.545 | 2.934 | out | 0.141 | GIVES kappa = 3.545 (variant) |
| P10 | a0 = c / t_ff, t_ff = sqrt(3 pi / 32 G rho_DE) | 4 sqrt(6) / (3 sqrt(pi)) | 1.843 | 1.525 | out | 0.271 | GIVES kappa = 1.843 |
| P10v1 | (variant) active 2 rho | 8 sqrt(3) / (3 sqrt(pi)) | 2.606 | 2.157 | out | 0.192 | GIVES kappa = 2.606 (variant) |
| P11 | surface gravity of the Misner-Sharp mass inside the dS horizon | sqrt(6 pi) / 3 | 1.447 | 1.198 | out | 0.346 | GIVES kappa = 1.447 |
| T1 | linear-class outputs are sqrt(8 pi / 3) x rational x pi^n | - | - | - | - | - | TRUE (13 of 13) |

a0 ratios to the footings are in kap32.out. The three in-band rows give a0 / 9.3603e-11 of 0.965 (P5v1), 0.922 (P3) and
1.166 (P5v2). On the alt footing the same three give 0.799, 0.763 and 0.965.

## The base rate (numerology guard, CRITERIA section 4)

The pool has 8 horizon bases (kappa_s, c^2 sqrt(Lambda), c^2 / sqrt(A), c^2 / L_S, each on H_Lambda and on H0). Each is
multiplied by two factors from {1, 2, 3, 4, 6, 8, 2 pi, 4 pi, 8 pi, 16 pi, 32 pi, pi^2, 32 pi^2}, with exponents
+-1 and +-1/2.

| pool | forms (distinct) | in band | within 1 % of 1/2 | exactly 1/2 |
|---|---|---|---|---|
| full | 11024 (1968) | 1149 = 10.4 % (distinct 145 = 7.4 %) | 26 = 0.24 % (distinct 4 = 0.20 %) | 16 |
| linear class, exponents +-1 (the class of P1-P6, P8, P11) | 2808 (1000) | 226 = 8.1 % (distinct 63 = 6.3 %) | 4 = 0.14 % (distinct 2 = 0.20 %) | 0 |

- About one natural construction in ten lands in the measured band. So landing in the band, as P3 and P5v1 do, is
  what numerology gives about 10 % of the time. On its own it is no evidence.
- Within 1 % of 1/2 is rare: 0.2 %. The linear class never reaches exactly 1/2, as T1 says.
- The 16 exact hits all use a square-root factor such as sqrt(32 pi). Each is the identity a0^2 / c^4 = Lambda / (32 pi)
  rewritten, not a principle (AMENDMENTS PH1).
- So a hit would have counted had a frozen principle produced one. None did.

## Best attempt and its free factor

- **Nearest default-choice principle: P3, the Gibbons-Hawking thermal wavelength.** It gives kappa = sqrt(6) / (3 sqrt(pi))
  = 0.461 (k03's number, reproduced as KA1). Reaching 1/2 needs the factor sqrt(6 pi) / 4 = 1.085. Its own free choice
  is hbar or h: with h it gives 0.073. With the reduced wavelength (lambda / 2 pi) it gives 2.894.
- **Nearest of all: P5v1, Verlinde's entropy matching with his elastic factor 1/(d - 1).** It gives sqrt(6 pi) / 9 =
  0.482 and needs 3 sqrt(6) / (4 sqrt(pi)) = 1.036. It has three choices:
  - the elastic averaging: without it, 1.447;
  - the Bekenstein 2 pi;
  - H_Lambda vs H0: with H0, 0.583.
- Neither factor is a small rational. Each carries sqrt(pi), so no further natural step in the same linear class can
  supply it (T1).

## Said plainly

The 4 was not derived. Every principle tried that is linear in the horizon gives kappa as sqrt(8 pi / 3) times a
rational and a whole power of pi. These are a temperature match, a thermal wavelength, a holographic dof count, an
entropy matching, a boundary term and a Misner-Sharp horizon. One half would need sqrt(3 / (32 pi)) in place of that
factor, and no rational times a whole power of pi equals it, because pi is transcendental.

That is why k03's 0.461 and Verlinde's 0.482 come close but never land: they are the nearest members of a family that
cannot contain 1/2.

The quadratic route, comparing an energy density at a0 with rho_DE, can reach 1/2 in principle, but only if the
comparison carries a 1/(32 pi). Every natural normalisation tried misses by a factor of 5 to 14, and the closest is
the trace-reversed graviton at 2.5. Those normalisations are the Newtonian field energy, the active density, and the
graviton's 1/(32 pi G) with either normalisation of h.

Curvature-squared and Euclidean-saddle comparisons fix no universal acceleration at all. The Gauss-Bonnet density, the
Weyl^2 density and the S^4 action share all compare densities, about 1/length^2. An acceleration needs a first
derivative of the potential, so these give a radius that grows with the mass. The outside model's 32 pi^2 of
Gauss-Bonnet therefore cannot set a0. It is the Euler number's normalisation (KA4: chi(S^4) = 2).

k05's sentence stands: 32 pi has no geometric content beyond the integer 4, and this lane found no principle that
supplies the 4.

## Limits

- The list of principles is finite and was fixed in advance. A principle outside it is untested here: a non-thermal
  dof count, an action with a new coupling, or a dynamical mechanism.
- T1's impossibility step rests on the transcendence of pi (Lindemann 1882), cited, not machine-checked.
- T1 covers principles whose outputs are a horizon length times rationals and integer powers of pi. A principle that
  uses sqrt(A) as a length brings in sqrt(pi) and escapes it. The pool shows such forms reach 0.496, not 1/2, at the
  linear level (kap32.out).
- Lean was not needed: nothing derives. All algebra is sympy-exact in kap32.py.
- No record file outside this folder was changed.

## Files

- closure_2026_11_30/KAP32_derive_the_four/CRITERIA.md, CRITERIA_SHA256.txt (frozen first, commit 8e5b2ea4ba)
- closure_2026_11_30/KAP32_derive_the_four/kap32.py, kap32.out, kap32.json (main run, exit 0)
- closure_2026_11_30/KAP32_derive_the_four/kap32_MUTATE.out, kap32_MUTATE.json (MUTATE run, exit 1: KA1 and KA5 fail)
- closure_2026_11_30/KAP32_derive_the_four/AMENDMENTS.md (A1 implementation; PH1-PH4 POST HOC)

kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing.
