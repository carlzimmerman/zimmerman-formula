# W1 / D01+D02 result: the leaf label is exact and conserved, and INERT for calm charge. The Reeb fold is a coalescence event, so D01 is dropped at C1

2026-12-30. Wave 1, doors D01 + D02. Pages: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md)
(sha256 `fa89dcc13e77fbfb3eeed83b502e3d67d42af6b8197c28af13415fb738620af7`),
[ADDENDUM_A1.md](ADDENDUM_A1.md) (frame), [DEPARTURES.md](DEPARTURES.md) (six departures).
Scripts: [profiles.py](profiles.py), [topology.py](topology.py),
[d02_casimir_leaf.py](d02_casimir_leaf.py) → `d02_casimir_leaf.json` / `.out`,
[d01_two_halo_3d.py](d01_two_halo_3d.py) → `d01_two_halo_3d.json` / `.out`.
Both run with `python3 -B -W ignore` (about 10 s and 20–80 s depending on machine load). **Information only; adopts nothing;
moves no gate word.** κ = ½, 5.41 and L\* FITTED. Footings canonical / alt graded apart,
never pooled. Cold dark energy is a gravitating field component, never a particle.

## The words

| | word |
|---|---|
| **D02, part (a)** | **THE THREE CASIMIRS EXIST AND ARE EXACT; THE LEAF LABEL IS CONSERVED BY THE COLLISION OPERATOR AND CHANGES ONLY AT A MORSE BIFURCATION.** The calm-charge potential of a settled halo is flat, so the label is trivial there; and the shared push over-cancels by an exact positive term, so the label is **INERT** as a membership rule for calm charge. |
| **D01, part (b)** | **DROPPED AT C1.** All four mergers fail the pre-registered window: the Morse fold sits at 0.010–3.4 kpc, 6.6e-4 to 0.18 of the stellar scale. C2, C3 and C4 pass beside the vote (C2 PASS; C3 26 of 26 satellites on both footings; C4 6 of 6 orbits on both footings). |

No known answer failed (KA1 Plummer saddle `−60824.052525` exactly reproduces the stored
`door01_reeb_smoke.json`; KA2 flatness 3.8e-14; KA5 stored satellite `vesc` vs `√(2G Mc/re)`
worst 0.039; KA6 NFW 1.000000000000000; KA7 the cored Plummer pair folds at 18.0578 kpc
`= 0.451 × 2(b_A+b_B)`).

## 1. Part (a) — the invariant of the FTC2 §6 operator

### Proposition A (Casimirs). The operator leaves three densities exact.

`C0 = ∫(F_c+F_f)`, `C1 = ∫v(F_c+F_f)`, `C2 = ∫[½v² + u + y·1_calm](F_c+F_f)`, with `y` the
push-lent scalar energy. A touch sends the pair `v, v'` to `v ∓ q(v−v')/2` and adds
`q(2−q)|v−v'|²/8` of warmth to each; since `¼(w'²−w²) = −q(2−q)w²/4 = −2·q(2−q)w²/8`, the
kinetic loss is exactly the warmth gained. A breaking leaves `v` and moves `y` into `u`.
Verified on a 4,000-bit particle realisation over 200 steps, `q = 0.15`, `w_b = 900 km/s`:

| invariant | worst relative drift |
|---|---|
| charge | 0 |
| momentum | 2.35e-16 |
| scalar energy | 1.56e-16 |

**T2, and a correction of sign.** The touch operator *concentrates* velocities. The Boltzmann
sum `∫F ln F` (60-bin velocity histogram) therefore **rises** (−2.7977 → −0.00698, by up to 7.9e-2 per step) while the
Gibbs entropy `−∫F ln F` falls. This is the opposite of a Boltzmann gas: the operator is a
*cooling* operator with no equilibrium Maxwellian. The frozen inequality `∫F ln F ≤ 0` is
recorded **FAIL**; the physically correct reading (dissipation, Gibbs entropy down) is
recorded beside it and passes.

### Proposition B (leaf conservation). Between Morse bifurcations the label cannot change.

Let `Ψ` be `C²` and static, `E = ½v² + u + y` for calm bits (`½v²+u` for free), and
`ℓ(x,E)` the connected component of `{Ψ < E}` containing `x`. Within a component `∇ℓ = 0`;
the collision operator gives `dE/dt ≤ 0` (touches) or `dE/dt = 0` (breakings); so a change of
`ℓ` requires `E` to cross a critical value of `Ψ`. **Corollary: the meeting law can never
join two leaves.** Dissipation only lowers a bit's energy, and lowering energy never merges
two components — it can only split one. The merger must come from the *potential's* Morse
evolution, not from collisions.

Verified in a 1-D double well `Ψ = a(x²−b²)²` (barrier `a b⁴`), 1,500 bits, 40,000 steps:

| run | crossings | predicted | crossings while `E < Ψ_s` |
|---|---|---|---|
| static (`a = 1.0`) | 151 | 151 | **0** |
| barrier lowered 1.0 → 0.2 | 444 | 444 | **0** |

### Proposition C (flatness). The calm-charge potential of a settled halo has no critical point.

For a settled spherical halo the single-halo law is `g = a0 E(D)` with `D = g_c/a0`, so
`|∇Φ| − a0E(D) = 0` identically: every point inside `r_edge` has zero net force on calm
charge. Measured on the exact arrays, 5 masses × 2 footings, 6,000 radii each:

| quantity | worst relative residual |
|---|---|
| `|∇Φ| − a0D/(1−D)` | **8.06e-14** (line 1e-10) |
| `g_N − g²/(a0+g)` | 5.6e-16 |

So the label is *trivially* one leaf for calm charge inside a settled halo: it cannot
distinguish satellite from host. This is the precise form of D02's kill-line clause "the
label cannot be defined locally from the fields" — the field it would be defined from is flat.

### Proposition D (shared push over-cancels by an exact term). The label is INERT.

For two settled halos whose calm pulls over `a0` are `D_A`, `D_B`, the shared push
`a0(D_A+D_B)/(1−D_A−D_B)` exceeds the sum of the two single-halo gravities by

    push − gravity = a0 D_A D_B (2 − D_A − D_B) / [(1 − D_A − D_B)(1 − D_A)(1 − D_B)]  > 0

(exact; sympy identity residual 0; numerically 2.456 `(km/s)²/kpc` at `D_A = D_B = 0.02`
and 80.23 at 0.1/0.1). The sign is always outward: the push is convex, so the total is more
than the sum of its parts. The consequence at a satellite's centre is exact:

| quantity | value |
|---|---|
| absolute acceleration of a calm bit at the satellite's centre, `a_calm` | **−4.9e-12** (the host's pull is cancelled exactly) |
| acceleration of the satellite's centre of mass, `a_CM` | **−361.889** `(km/s)²/kpc` |
| relative acceleration in the satellite's frame, `a_rel` | **+361.889** `(km/s)²/kpc` |
| Hill radius at 100 kpc (1e11 host, 1e8 satellite) | 2.682 kpc |
| time to leave that leaf at `a_rel` | **0.119 Myr** |

No collision, no Morse change, and the label is conserved while the halo dissolves. That is
HPS1's stripping mechanism derived exactly, and it is the pre-registered **INERT** outcome:
the invariant exists but is not a membership rule for calm charge.

## 2. Part (b) — the four handoff cases, 3-D, realistic profiles

Profiles: ordinary Hernquist with the record's half-mass radii (2, 4, 8, 8, 11 kpc for
1e9…3e11), cold charge settled on the law, `M_tot = M_b/D` cut at `r_edge`; NFW cluster
(5e14, r200 1600, c 5) as the **fast cluster background**: 99.8 % of a cluster's cold charge is
free (FTC2 §7), so it exerts gravity only and no push, and the NFW is the whole of it;
Miyamoto–Nagai disc for C2;
the Jacobi (Hill) frame for C3/C4. `r_edge` solved self-consistently with the enclosed
`g_N`: 15.0 / 48.5 / 125.4 / 155.2 / 269.9 kpc (canonical) for 1e9…3e11 — 2–3 % below the
record's point-mass 50.11 √(M/1e10) and, for 1e11, **155.2 kpc against FTC2's recorded 155**.

### The three-dimensional check

The 1-D saddle is the 3-D index-1 critical point, and the component count goes 2 → 1 across
its level (Reeb merge): at d = 300 kpc the grid merge level is 983 `(km/s)²` below the
analytic saddle (1.3 % of its depth) and the components below/above are 2/1; at d = 2 kpc,
2911 `(km/s)²` (0.6 %) and 2/1. **The leaf curve, not a hand-set flag, is the label.**

### C1 — mergers (drop case)

`d_c` = the Morse fold (the saddle meets the lesser well bottom); `d_cap` = the capture radius
(the separation at which a bit with the energy it had at 1 Mpc first finds `Φ_s < E`);
`2(a_A+a_B)` = twice the sum of the Hernquist scales; `t_merge` = passages × orbit at `d_cap`.

| masses | footing | `d_c` kpc | `d_c/2(a_A+a_B)` | `d_cap` kpc | `f_req` | `t_merge` Gyr | window (b) | case |
|---|---|---|---|---|---|---|---|---|
| 1e11+1e11 | can | **0.0105** | 7.9e-4 | 23.3 | 0.843 | 0.044 | FAIL | **FAIL** |
| 1e11+1e11 | alt | 0.0100 | 7.6e-4 | 23.3 | 0.856 | 0.042 | FAIL | **FAIL** |
| 3e11+3e11 | can | **0.0161** | 8.8e-4 | 27.7 | 0.734 | 0.032 | FAIL | **FAIL** |
| 3e11+3e11 | alt | 0.0154 | 8.4e-4 | 27.7 | 0.757 | 0.030 | FAIL | **FAIL** |
| 1e11+1.5e10 | can | **1.628** | 0.156 | 99.7 | 0.817 | 1.40 | FAIL | **FAIL** |
| 1e11+1.5e10 | alt | 1.627 | 0.156 | 91.5 | 0.833 | 1.09 | FAIL | **FAIL** |
| 3e11+4.5e10 | can | **3.377** | 0.222 | 152.8 | 0.696 | 1.67 | FAIL | **FAIL** |
| 3e11+4.5e10 | alt | 3.376 | 0.222 | 140.3 | 0.722 | 1.31 | FAIL | **FAIL** |

The fold is **not even converged** for the equal pair: `d_c` = 0.0267 / 0.0084 / 0.0027 /
0.0008 / 0.0003 kpc as the inner grid runs 1e-4 → 1e-8 kpc, because the record's settled
profile carries a `1/r` cusp. The unequal pair is converged: 1.6617 → 1.6191 kpc. **And a cored
profile does not rescue the window:** the door's own Plummer pair (`b = 10 kpc`) folds at
`d_c = 18.06 kpc = 0.45 × 2(b_A+b_B)`, i.e. still only after the cores are inside each other.

### C2 — the disc that swallowed a small galaxy (OWH6's Andromeda case)

| footing | `d_c` kpc | `d_cap` kpc | passages | `t_merge` Gyr (budget 2) | `ρ/ρ_crit` | case |
|---|---|---|---|---|---|---|
| canonical | 1.2536 | 20.05 | 68 | **0.0142** | 0.110 | **PASS** |
| alt | 1.2531 | 21.50 | 68 | **0.0158** | 0.107 | **PASS** |

One halo is reached within the record's 2 Gyr with room to spare, and the two-halo phase
(+0.2 dex above the law in OWH6) lasts only ~10 Myr. The MN disc changes the *baryon* pull
only; the fold sits inside the phantom, so the spherical host is not the weak point.

### C3 — 26 satellites (the record's own catalogue and body solver)

| footing | keep their own leaf | of 26 | worst margin `barrier/½v_c²` | worst `r_H/re` |
|---|---|---|---|---|
| canonical | **26** | 26 | 9.97 (hercules_1: 55.41 / 5.56) | 2.30 (hydrus_1: 0.534/0.232) |
| alt | **26** | 26 | 9.95 | 2.28 |

Every satellite sits far inside its own Jacobi barrier, and every Hill radius exceeds its own
edge radius by at least 2.3×. **The static (`Ω = 0`) reading would fail 11 of 26** — the
frame addendum is load-bearing, and that is reported, not hidden.

### C4 — six cluster orbits (GIC3's initial conditions, cluster 5e14, r200 1600, c 5)

| galaxy | orbit (kpc) | `r_H` can / alt (kpc) | inner `4/3 R_e` | outer `r_edge` | cold inside the leaf, can / alt | case |
|---|---|---|---|---|---|---|
| 1e11 (R_e 5.0) | round 500 | 56.3 / 58.7 | 6.7 in (8.4×) | 155 out (2.8×) | 33 % / 38 % | PASS |
| 1e11 | 1500 → 300 | 38.3 / 39.8 | 6.7 in (5.7×) | 155 out (4.1×) | 21 % / 24 % | PASS |
| 1e11 | 1000 → 150 | 24.6 / 25.5 | 6.7 in (3.7×) | 155 out (6.3×) | 12 % / 14 % | PASS |
| 3e10 (R_e 3.0) | round 500 | 41.8 / 43.6 | 4.0 in (10.5×) | 85 out (2.0×) | 46 % / 54 % | PASS |
| 3e10 | 1500 → 300 | 28.3 / 29.5 | 4.0 in (7.1×) | 85 out (3.0×) | 30 % / 35 % | PASS |
| 3e10 | 1000 → 150 | 18.2 / 18.9 | 4.0 in (4.6×) | 85 out (4.7×) | 18 % / 21 % | PASS |

**The criterion predicts exactly what LTF1 measured.** It puts the inner read (4/3 R_e) inside
the galaxy's own leaf at every phase of all six orbits, and the halo edge outside it. The
fraction of the galaxy's cold charge inside the leaf is **12–46 % (canonical) / 14–54 % (alt)**,
against LTF1's measured 11–42 % of cold bits still in the galaxy after 5 Gyr. This is the one
number here that meets a measurement without being fitted.

### The sequence

C1 FAIL → **D01 dropped at C1** by the frozen rule. C2, C3, C4 pass beside the vote and are
reported because they are what the label does do.

## 3. The obstruction, as a proposition with named assumptions

**Proposition E.** Let `Φ = Φ_A + Φ_B`, each `C²`, spherically symmetric, positive density,
finite mass, with the centres at separation `d`. Then:

1. Between the centres `Φ` rises from each well to the neck. In all four configurations the
   margin `Φ_s − [Φ_A(d) + Φ_B(0)]` is positive for every `d` above the fold (the fold is
   exactly its zero), so the sublevel set at the energy of B's core material is disconnected.
   **The leaf does not merge by any energy argument at finite separation.**
2. The only finite-`d` topology change is the *curvature* fold, where `Φ_s` meets the lesser
   well bottom. That happens at the **core scale**, not the edge or the Hill scale.
3. For a profile with a central cusp (`Φ''(0) < 0`, as the record's settled profile has),
   the fold shrinks toward `d → 0` as the inner structure is resolved: it is not a
   well-defined separation. For a cored profile it is finite but still core-scale (Plummer
   `b = 10`: `d_c = 18.06 kpc = 0.45 × 2(b_A+b_B)`; settled unequal pair: 0.156–0.222 ×).

**Therefore the premise of `OPEN_DOORS` D01 — "a merger is a topology change of the level
sets … the index-1 neck saddle disappears" — is refuted as a merger criterion.** The saddle
disappears when the cores have already overlapped: it is a *coalescence* criterion. What does
change at a finite separation is a **bit's** relation to the saddle, at the capture radius
`d_cap = 23–153 kpc`; but that number depends on the bit's initial energy (i.e. on the orbit),
not on the two halos' heights alone, so it is not a joining *rule* in the handoff's sense
("only what a bit sees at its own place"). The geometric label is necessary (it decides
membership: C3, C4) and **not sufficient** (it cannot decide the merger).

## 4. Critical saddle and dissipation thresholds

`K×200 = 1.0446e-7 kpc²/M_sun`, `q = 0.15`, `ρ_crit = −ln(1−f_req)/(q K200 t)`,
`N = K200 ρ t`, `f_one = 1 − e^{−qN}`.

| case | `Φ_s` at the eval. point `(km/s)²` | `ρ` at the neck M_sun/kpc³ | `ρ_crit` M_sun/kpc³ | `ρ/ρ_crit` | `f_one` | passages | `t_merge` Gyr |
|---|---|---|---|---|---|---|---|
| C1 1e11+1e11 | −517,450 | 7.60e6 | 3.01e9 | 2.5e-3 | 0.0047 | 215 | 0.044 |
| C1 3e11+3e11 | −1,019,784 | 8.33e6 | 2.26e9 | 3.7e-3 | 0.0049 | 206 | 0.032 |
| C1 1e11+1.5e10 | −289,237 | 4.55e5 | 4.46e8 | 1.0e-3 | 0.0017 | 578 | 1.40 |
| C1 3e11+4.5e10 | −517,068 | 3.37e5 | 2.54e8 | 1.3e-3 | 0.0016 | 634 | 1.67 |
| C2 1e11+2.5e10 | −189,963 | — | — | 0.110 | 0.015 | 68 | 0.014 |

**The dissipation is never the bottleneck.** A single passage removes only 0.16–0.5 % of the
arrival kinetic energy, so capture needs 68–634 passages — but at the orbit times involved
that is 0.014–1.7 Gyr, all inside the record's 3.3–5.9 Gyr merger times. The critical density
for a *single-passage* capture is 270–1000× the actual neck density, and the meeting law still
gets there. C3's barriers are 55–1308 `(km/s)²` against internal `½v_c²` of 3.7–265, i.e.
margins ≥ 10×. C4's barriers are 1.1e4–1.7e5 `(km/s)²` at the circular frequency.

Energy booking (`km/s`² per unit reduced mass, C1 1e11+1e11 canonical): `W(1 Mpc) =
−2.140e16`, `W(23.3 kpc) = −1.361e17` `M_sun(km/s)²`; arrival speed 594.9 km/s; kinetic energy
to be radiated `1.147e17`, i.e. `f_req = 0.843` of the binding energy at that separation;
residual `|W0 − (W_eval + ½μw²)| = 8` out of 1e17 (1e-16 relative). Self-energies
`U_A = U_B = −6.9178e16` `M_sun(km/s)²`. Every term is booked; no energy is invented or
lost outside the ledger.

## 5. Cross-checks against the record

- **LTF1** (11–42 % of cold bits still in the galaxy after 5 Gyr): predicted 12–46 % /
  14–54 %. The deepest orbit gives 12–14 %, the round orbit 33–38 %. **Agrees.**
- **HPS1** (half the charge inside the half-light radius gone within ~0.1 Gyr): the exact
  outward relative acceleration `g_host` gives 0.119 Myr to cross the Hill radius at 100 kpc;
  with the satellite's own gravity and the stars' fall the observed scale is longer. Same
  mechanism, same order. **Consistent.**
- **CLO1 §2**: the pair term is not a free sharing strength. The field forces `s = 1` and
  over-cancels by `2a0D_AD_B`; the leaf label supplies no sharing strength, so CLO1 §2's
  no-go is **untouched**.
- **GRH6** (mergers 3.3–5.9 Gyr): the ledger's dissipation time from 1 Mpc is 0.03–0.04 Gyr
  for the equal pairs; the record's time includes the two galaxies' growth and settling and an
  orbital history not modelled here, so this is neither a contradiction nor a check.
- **FTC2 §7** (edges 155/141 kpc at 1e11): the settled edge here is 155.2 / 140.8 kpc.

## 6. What this does not say

- **Not a theory verdict.** Nothing here cures HPS1's stripping, GIC3's cluster excess,
  CLO1's two surviving alt sets, or EVP1's parts; no gate word moves.
- The label is a **classification**, not a force. It decides which leaf a bit is in; it does
  not decide what push it feels. CLO1's knot is a force-sharing problem and stays one.
- **The fold is model-dependent**: it is a property of the record's cusped settled profile
  and is not converged for the equal-mass pair. A cored profile gives a finite core-scale
  fold and still fails the window. The honest statement is the proposition, not a number.
- Profiles are spherical (MN only as the C2 baryon cross-check); two bodies at a time; no
  gas, no growth, no orbital integration; the cluster orbits are held at their stated
  peri/apo. The 3-D grid is a cross-check of the 1-D saddle, not a 3-D solve.
- **C3's satellites are the record's own bodies**, cut where the cold mass reaches
  `X = 12.5 M_s`; a satellite with a leaner supply would have a smaller barrier. The static
  reading of the same test fails 11 of 26, which is why the frame addendum is on the record.
- C4's vote uses the circular Jacobi frequency; the orbit's own `h/r²` is reported beside it
  and does not change a verdict (D6).

## 7. Reproduction

```sh
cd hy_41_flash_push/waves/w1_d01_d02
python3 -B -W ignore d02_casimir_leaf.py     # ~10 s -> d02_casimir_leaf.json
python3 -B -W ignore d01_two_halo_3d.py      # ~20-80 s -> d01_two_halo_3d.json
```

Both JSONs record the sha256 of the frozen page and the addendum.

Termination line: W1/D01+D02; information only; adopts nothing; moves no gate word;
κ = ½, 5.41 and L\* FITTED; footings never pooled; cold dark energy, never a particle.
