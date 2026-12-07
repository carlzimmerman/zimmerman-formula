# RSM1 Part B: prior art (web search, abstract pages and search snippets only; every line PROVISIONAL)

Queries used generic physics terms only. Nothing downloaded; no full text read except one ar5iv summary (1104.2022),
read through a page summariser. Page text was treated as data.

## Word: PARTLY KNOWN (provisional)

- KNOWN (provisional): a temperature DIFFERENCE as the source of the MOND force. Milgrom, "The Modified Dynamics as a
  Vacuum Effect", astro-ph/9805346 (Phys. Lett. A 1999): the abstract gives the de Sitter accelerated temperature
  T proportional to [a^2 + a0^2]^{1/2} and says the excess T(a) - T(0) depends on a "in the same way that MOND
  inertia does". Klinkhamer and Kopp, arXiv:1104.2022 (2011), and Klinkhamer, arXiv:1201.4160 (2012): entropic
  gravity with a minimum screen temperature, effective mass proportional to T - T_min, A0 = 2 c H_dS. Both give
  g^2 = g_N^2 + a0 g_N, i.e. nu = sqrt(1 + 1/y) (checked in rsm1_mechanism.py, C1), NOT the record's
  nu = 1/2 + sqrt(1/4 + 1/y) (0.062 dex apart at matched a0 on 1e-3 <= y <= 1e2).
- PARTLY KNOWN (provisional, unvetted): mu = x / (1 + x) from horizon thermodynamics. A 2026 Zenodo preprint
  (record 18603299, "Horizon Dynamics: Gravitational Phenomenology from Boundary Thermodynamics") claims mu = x / (1 + x)
  from Poisson activation statistics of boundary cells on cosmic horizons, with a0 = xi c H0, xi about 0.195.
  Not a Rindler-span or Tolman argument per its abstract; not peer reviewed; not checked.
- NOT FOUND IN THIS SEARCH: the rigid-span reading itself: g_N = g - g / (1 + s g / c^2) with a fixed span s (the
  Rindler acceleration, redshift, Tolman or string-force factor across a fixed proper length), or the added horizon
  distances c^2 / g_d = c^2 / g + c^2 / a0. Also not found: the statement that the simple function is the unique
  interpolation with a g-independent span (R5). The algebra is elementary (1 / g_d = 1 / g + 1 / a0), so an
  unpublished or unindexed statement is likely; this search was short.

## Nearest neighbours (one line each, provisional)

- Milgrom astro-ph/9805346: de Sitter Unruh temperature excess; nu = sqrt(1 + 1/y) type; a0_eff = 2 c sqrt(Lambda/3)
  in the deep limit, kappa = 2 sqrt(8 pi / 3) = 5.789 on the record's convention (the KDL1 decoy).
- Deser and Levin (1997, gr-qc/9706018, recalled, abstract not re-read): T = (1/2 pi) sqrt(a^2 + H^2) for an
  accelerated detector in de Sitter; the formula Milgrom's rule rests on.
- Klinkhamer-Kopp arXiv:1104.2022 / Klinkhamer arXiv:1201.4160: mu = sqrt(1 + 1/(2x)^2) - 1/(2x), T - T_min, explicitly
  heuristic; same function as Milgrom's.
- Pazy and Argaman arXiv:1106.4108; Pazy arXiv:1302.4411: mu as a screen specific-heat or entropy ratio (quantum
  statistics); the function depends on the chosen statistics.
- Kaniadakis-entropy screen (summarised in arXiv:2406.02367): reported to give the "standard" mu and an analytic a0
  (not checked).
- Luo arXiv:2602.14515 (2026): second-moment acceleration fluctuations in de Sitter; abstract gives no explicit function.
- Verlinde arXiv:1611.02269 (recalled): emergent gravity from de Sitter entanglement entropy, a0 = c H0 / 6; gives the
  deep-limit relation, not a full interpolation function.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
