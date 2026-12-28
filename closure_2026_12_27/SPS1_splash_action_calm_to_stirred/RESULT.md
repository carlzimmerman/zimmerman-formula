# SPS1 RESULT: splashy cold dark energy as one action. ACTION WRITTEN (static, weak field, not covariant). EDGE OK on gas. But outside every host's splashback the law answers the host's whole mass: LIKELY DOUBLE COUNTING there, FRAGILE

2026-12-27. Theory lane, symbolic only. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone first (87d776e910). Checks: `sps1_derive.py` (36 of 36 pass, [sps1_derive.out](sps1_derive.out)); mutation run, push weighted S^2 in place of S, 6 checks fail ([sps1_mutation_run.out](sps1_mutation_run.out)); by-hand numbers `sps1_outskirts.py` ([sps1_outskirts.out](sps1_outskirts.out)). Not reviewed by a second reader.

**Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.**

*(Added in the evening of 27 December.)* **What came after.** The double counting feared in section 10 has been put to the data: raw cosmic shear and cluster lensing rule this action out on both footings ([SPS3](../SPS3_splash_outskirts_against_shear/RESULT.md), EXCLUDED). A rework in which calm cold dark energy ignores the host's stirred halo removes the double counting ([SPS4](../SPS4_calm_ignores_the_host_halo/RESULT.md)) and is ruled out by bent light all the same ([SPS5](../SPS5_calm_ignores_host_against_shear/RESULT.md)).

## Verdict, in plain words

A local action can be written in which cold dark energy is calm or stirred, and the law acts only on the calm share. A lone galaxy gets the law exactly. A halo core gets plain Newton and no law. The switch reads only the cold fluid itself (how mixed its flow is), never the pull or the ordinary matter. Because of that, the switch gives back no force on gas, and in a round system the potential stays monotone: no trough. This is the point where the travelling-zone lane failed, and here it does not arise by construction. The price is elsewhere. The calm fluid answers the total pull, so outside a host's splashback radius it answers the host's whole mass, stirred halo included. That is the law on top of a full halo, in the host's outskirts only. By hand it raises the lensing there by about sqrt(1 + 5.41) = 2.5 over the law from ordinary matter alone. TTG1's raw-shear result makes that look bad. Not tested here. A halo that turns from calm to stirred keeps its size only if the push's stored energy goes into the spread of speeds of the cold fluid; otherwise it collapses to half its radius, which DHC1 would rule out. Both are choices by hand: FRAGILE.

| item | word |
|---|---|
| D1 action and field equations | PASS (local, static weak field; not covariant) |
| D2 total cold density conserved, calm to stirred one way | PASS |
| D3 lone galaxy gives the law, v^4 = G M_b a0 with M_b ordinary matter alone | PASS |
| D4 halo core is plain Newton | PASS |
| D5 elliptic for every S in [0,1] | PASS |
| D6 edge on gas | **EDGE OK** (no extra force on ordinary matter; Phi monotone in round systems) |
| D7 edge on the cold fluid | force/gravity = r/(2w); needs an edge at least r/2 wide to stay below gravity |
| D8 calm density positive | S may fall outward no faster than 1/r (deep law) |
| D9 calm to stirred | energy kept: same size; not kept: half the radius, 8 times denser |
| D10 slip, E_G | E_G/E_G^GR = 1 - eps/10 to first order (matter era); eps = 3 f_c sigma/Delta; the written action itself has no slip |
| D11 health | no ghost while calm density > 0; no gradient instability; strong coupling as S -> 0 (PROBLEM, mild) |
| D12 double counting | **ONLY IN A NAMED PLACE:** outside every host's splashback; size below |

## 1. The action

Fields: Phi (Newtonian potential), rho_b (ordinary matter), rho_c (all cold dark energy), Pi (the calm polarisation: the displacement of calm mass, so that calm density is rho_k = -div Pi about the mean), S (calm share, 0 to 1).

L = -|grad Phi|^2/(8 pi G) - (rho_b + rho_s) Phi - Pi . grad Phi - S W(|Pi|/S) + |dPi/dt|^2/(2 S rho_c) + (fluid terms)

- rho_k = S rho_c (calm), rho_s = (1 - S) rho_c (stirred). Total rho_c obeys plain continuity.
- **S = S(Q)**, smooth, with Q = rho_c / sigma^3 the cold fluid's coarse-grained phase-space density (sigma its local spread of speeds). Q is the same under smooth expansion and compression and falls only when streams cross and mix (mixing theorem). So S falls along the flow and never rises: dS/dt + v . grad S = -Gamma, Gamma >= 0. That is "set by history". Q_* and the width of S are new numbers by hand.
- **W, the push.** For mu(x) = x/(1+x), x = |g|/a0:
  W(P) = (a0/4 pi G) [ a0 ln( a0 / (a0 - 4 pi G P) ) - 4 pi G P ],  0 <= P < a0/(4 pi G).
  It is convex and chosen so that W'(P0(s)) = s with P0(s) = (1 - mu(s/a0)) s/(4 pi G). **Chosen for the law, as on the record (NCC1): the law is not derived here.**
- The form S W(Pi/S) makes the push energy grow without limit when there is polarisation and no calm matter. So Pi goes to zero where S does.
- Closest earlier action: Blanchet and Le Tiec 2008 (0804.3518), dipolar dark matter. What is added is the calm share S and its history.

## 2. Field equations (D1, SymPy)

- Pi: -grad Phi = W'(|Pi|/S) Pi/|Pi|. So Pi points along g and |Pi| = S P0(|g|).
- Phi: del^2 Phi = 4 pi G (rho_b + rho_s - div Pi).
- With Pi put in: **div[ ((1 - S) + S mu(|g|/a0)) grad Phi ] = 4 pi G (rho_b + rho_s).**
- The same from L_eff = -|grad Phi|^2/(8 pi G) + S Lambda(|grad Phi|) - (rho_b + rho_s) Phi, with Lambda(s) = (a0^2/4 pi G)(x - ln(1 + x)) >= 0 (the Legendre transform of W).
- The calm mass is -div(S P0 g/|g|). It is not added again as a separate density: calm cold dark energy gravitates as this, and only as this. That it sits where the push puts it is the record's "push = weight", for which WPW1 found no reason. **Premise, not derived.**

## 3. The two limits (D3, D4)

- Lone galaxy, S = 1, rho_s = 0, round: mu(g/a0) g = g_N, g = (g_N + sqrt(g_N^2 + 4 g_N a0))/2, and at weak pull g^2/(g_N a0) -> 1: **v^4 = G M_b a0, M_b ordinary matter alone.**
- Halo core, S = 0: del^2 Phi = 4 pi G (rho_b + rho_s). **Plain Newton, an ordinary cold halo, no law on top.**
- In between the coefficient is linear in S: A = 1 - S/(1 + x).

## 4. Health of the static problem (D5)

The two coefficients of the linearised equation are A = 1 - S/(1+x) and B = d(xA)/dx = 1 - S/(1+x)^2. For S in [0,1] and x > 0 both are positive, at worst x/(1+x) and x(2+x)/(1+x)^2. Elliptic everywhere.

## 5. The edge

**On ordinary matter (D6): EDGE OK.**
- S depends on the cold fluid only, so the Phi equation has no term from S's own variation. A switch that reads the pull (the travel lane's M = g^3/(G s^2)) puts in an extra term Lambda dS/d(grad Phi); SymPy shows it, and shows it is absent here. Gas feels only -grad Phi.
- Round: r^2 A Phi' = G M_enc with A > 0, so Phi' >= 0 for any S profile. Phi is monotone. Gas can see no trough. (The travel lane's trough was 3.7 to 4.7 times the gas heat.)
- Where calm lies outside stirred (a host), a calm layer sits at the edge: effective mass M_enc + 4 pi r^2 S P0. Its column is at most a0/(4 pi G) = 68.5 Msun/pc^2 (a0 = 1.2e-10, nominal). A shell: no pull inside it.
- The edge is the host's splashback surface, one large surface in the thin outskirts, not a small edge round each galaxy in the cluster's hot gas. Coma's smoothness (5 to 10 per cent) is measured in the core, so it does not test this edge.
- Not round (a group falling in, a lopsided edge): not worked. OPEN.

**On cold dark energy (D7).** The switch pushes the cold fluid with force density -Lambda grad S, toward the stirred side. In deep-law outskirts (rho_c = s/(4 pi G r)) this is r/(2w) times gravity, w the edge's width. So the edge must be at least r/2 wide to keep it below gravity. A sharp edge would sweep cold fluid inward at the splashback: a feature where measured profiles steepen. Not computed against data. A force felt by the dark part only: Kesden 2009 (0903.4458) applies to streams.

## 6. Positivity (D8)

Round calm density = (1/r^2) d/dr(r^2 S P0). Where S falls outward (a calm core inside a stirred host) it stays positive only if d ln S/d ln r >= -d ln(r^2 P0)/d ln r, which is -1 in the deep law. **A calm region cannot end sharply.** Where it tries, the calm density would go negative, the kinetic term changes sign, and the action breaks.

## 7. Calm to stirred: does the halo stay (D9)

Deep-law singular isothermal halo, cut at R, M = v^2 R/G. The push's stored energy is U = M v^2/2, exactly the virial kinetic energy, and gravity is -M v^2.
- **Energy kept** (the conversion puts U into the cold fluid's spread of speeds): R_f = R. The same rotation curve as before; DHC1's "same to 3 per cent" can in principle be met.
- **Energy not kept** (S simply falls): cold collapse, R_f = R/2, mean density 8 times higher. DHC1 would rule this out.
- The written action does not say which. Energy-keeping must be added to the conversion. Homologous collapse assumed. FRAGILE.

## 8. Anisotropic stress and slip (D10)

The static action written has no slip; a slip needs a relativistic completion, which is not written.
Parametrised: k^2 (Phi - Psi) = 12 pi G a^2 rho_c sigma (Ma and Bertschinger 1995; Psi the time-time potential, Phi the space one). With k^2 Phi = -4 pi G a^2 rho_m Delta:
- eps = (Psi - Phi)/Phi = 3 f_c sigma/Delta, f_c = rho_c/rho_m.
- Lensing (Phi + Psi)/(2 Phi) = 1 + eps/2. Growth in the matter era: delta ~ a^p, p = (sqrt(25 + 24 eps) - 1)/4.
- **E_G/E_G^GR = (1 + eps/2)/p = 1 - eps/10 + O(eps^2).** Lensing rises by eps/2 but growth rises by 0.6 eps, so E_G barely moves. E_G is a poor probe of this stress; lensing against dynamics at fixed growth is better.
- Calm fluid is everywhere on linear scales. A stress in the calm share acts at all times and meets CMB limits on dark viscosity (generalised dark matter, e.g. Kopp, Skordis and Thomas 2016, 1605.00649; size of the limit not read here). A stress in the stirred share acts only inside hosts and leaves linear E_G alone.
- On the remark that the CMB is anisotropic: its anisotropy is density ripples, not stress. It does not by itself ask for sigma != 0.

## 9. Health of the calm sector (D11)

- Small oscillations of Pi about a uniform pull: omega_L^2 = 4 pi G rho_c [(1 + x)^2 - S] and omega_T^2 = 4 pi G rho_c (1 + x). Both >= 0. **OK.**
- Kinetic term |dPi/dt|^2/(2 S rho_c): positive while calm density > 0. No ghost there; see D8 for where it fails. **OK, with D8.**
- No gradient terms in Pi: no gradient instability, but also no propagation (sound speed 0), so caustics of the calm fluid are not prevented. **OPEN.**
- Canonical calm mode: cubic coupling proportional to S^(-1/2). **Strong coupling as S -> 0.** No calm matter is left there, but the theory of calm modes needs a cut-off scale. **PROBLEM, mild.**
- At x = 0, S = 1 (the mean universe) omega_L = 0: the calm fluid's own pull is cancelled by its push and its ripples neither grow nor ring. Structure would have to be driven by ordinary matter, as in AQUAL. The record's LCC3/LCC4 (other action, with a clock) do not carry over. Cosmology of this action: **OPEN, likely a problem.**

## 10. Double counting (D12): the main weakness

- Lone galaxy: no stirred matter, the calm fluid answers ordinary matter alone. Nothing on top.
- Inside a host's splashback: S = 0, no law. Nothing on top.
- **Outside a host's splashback:** the calm fluid answers the total pull, stirred halo included. The law then runs with the host's whole mass. If the host holds the cosmic ratio, v_flat^4 = G M_tot a0 is (1 + 5.41) times G M_b a0, and the lensing there is sqrt(6.41) = 2.5 times that of the law from ordinary matter alone.
- By hand (round host, simple mu, a0 = 1.2e-10, splashback radius set by hand):

| host, Msun | r_sp, Mpc | calm layer / host | v_flat, km/s | mass inside 2 r_sp / host |
|---|---|---|---|---|
| 1e15 | 2.0 | 1.4 | 2000 | 4.2 |
| 1e14 | 1.2 | 3.1 | 1120 | 7.6 |
| 1e13 | 0.6 | 5.1 | 630 | 11.6 |
| 1e12 | 0.3 | 8.3 | 355 | 18.1 |

- TTG1 found raw cosmic shear excludes the law on top of full halos everywhere. Here it is only in host outskirts, but these are what shear around groups and clusters measures. **Likely excluded; not tested.** I did not look up measured masses of cluster outskirts.
- The way out is a push that reads only ordinary matter and calm fluid, not stirred halos. That is another action: two potentials, and calm cold dark energy no longer falls like everything else (a break of the equivalence principle in the dark sector). Not written here.

## 11. The walls (read, not run)

| wall | word | why |
|---|---|---|
| HPS1, satellites | **CAN IN PRINCIPLE**, if the satellite turns stirred | Inside the host's splashback the host has no push, so HPS1's mechanism (the host's push cancels gravity for the satellite's charge) is absent. But if the satellite's dense core stays calm (Q is high there, since the host's fluid is thin in it), it behaves like AQUAL in the host's field, with the outside pull, and D8 forbids a sharp calm edge round it. Which happens depends on the scale over which Q is coarse-grained: a choice by hand. OPEN beyond that. |
| MWF1, Milky Way | **CAN IN PRINCIPLE** | Its inner halo has been crossed by accreted debris (as Gaia-Enceladus) and can be stirred, an ordinary halo, which MWF1's chi-square prefers. Nothing computed. |
| DHC1, cluster galaxies | **CAN IN PRINCIPLE, only with energy kept** (D9) | Kept: same size, same pull. Not kept: 8 times denser, ruled out. The action must be told which. |
| SUR1, a0 flat | **CAN IN PRINCIPLE** | a0 is one constant in W; S reads stream mixing, not density, expansion or depth. SUR1's discs must be calm (S = 1) within their measured radii; true if stirring is only inside hosts. Galaxies in crowded places, if partly stirred, would show less law: SND2's crowding slope is where to look. Not claimed. |
| TTG1, double counting | **LIKELY CANNOT, as written** (D12) | the law with the host's whole mass outside its splashback |
| travel lane, edge | **CAN** (D6) | no force on gas from the switch; Phi monotone |

## 12. Open

1. Outskirts lensing of groups and clusters against D12 (a data lane), or an action whose push ignores stirred halos.
2. Energy-keeping conversion, written into the action.
3. Coarse-graining scale of Q; Q_* and the width of S: numbers by hand.
4. Relativistic completion; cosmology (D11, last point); slip.
5. Non-round edges; dynamics of infall onto a calm halo (does infalling fluid stay calm, or does it shock and stir?).
6. Positivity of calm density between galaxies (MOND's phantom density can be negative there).

## Statements for Lean (for SPS2)

Notation: G, a0 > 0; x = s/a0 >= 0; mu(x) = x/(1+x); S in [0,1].

- L1 (push). P0(s) = a0 s/(4 pi G (a0 + s)). W(P) = (a0/(4 pi G)) (a0 log(a0/(a0 - 4 pi G P)) - 4 pi G P) on [0, a0/(4 pi G)). Then W'(P0(s)) = s for all s >= 0; W''(P) > 0 on the domain; P0(s) < a0/(4 pi G) for all s; P0 is strictly increasing.
- L2 (Legendre). Lambda(s) = (a0^2/(4 pi G))(x - log(1 + x)). Lambda(0) = 0, Lambda'(s) = P0(s), Lambda(s) >= 0, and P0(s) s - W(P0(s)) = Lambda(s).
- L3 (flux form). In spherical symmetry with Pi_r = -S(r) P0(phi'(r)): r^-2 (r^2 phi')' + 4 pi G r^-2 (r^2 Pi_r)' = r^-2 (r^2 A(S, phi'/a0) phi')', with A(S, x) = (1 - S) + S mu(x) = 1 - S/(1 + x).
- L4 (limits). A(0, x) = 1. For A(1, x): if A(1, g/a0) g = g_N with g, g_N > 0, then g = (g_N + sqrt(g_N^2 + 4 g_N a0))/2, and g^2/(g_N a0) -> 1 as g_N -> 0+.
- L5 (ellipticity). For S in [0,1], x > 0: A(S, x) >= x/(1+x) > 0 and A + x dA/dx = 1 - S/(1+x)^2 >= x(2+x)/(1+x)^2 > 0.
- L6 (no trough). Round, M_enc(r) >= 0, S(r) in [0,1]: if r^2 A(S, phi'/a0) phi' = G M_enc then phi' >= 0.
- L7 (layer). The effective enclosed mass r^2 phi'/G equals M_enc + 4 pi r^2 S P0(phi') and is >= M_enc; its column S P0 <= a0/(4 pi G).
- L8 (conservation). With d_t rho_c + d_X(rho_c v) = 0 and d_t S + v d_X S = -Gamma: rho_k = S rho_c and rho_s = (1 - S) rho_c satisfy d_t rho_k + d_X(rho_k v) = -rho_c Gamma, d_t rho_s + d_X(rho_s v) = rho_c Gamma; Gamma >= 0 gives rho_k non-increasing along the flow.
- L9 (positivity). Round calm density (1/r^2)(r^2 S P0)' >= 0 iff (r^2 S P0)' >= 0; with r^2 P0 = c r (c > 0), this holds iff r S' + S >= 0.
- L10 (conversion). For U = M v^2/2, W_g = -M v^2, M = v^2 R/G: -G M^2/(2 R_f) = W_g + U implies R_f = R; -G M^2/(2 R_f) = W_g implies R_f = R/2.
- L11 (E_G). p(eps) = (sqrt(25 + 24 eps) - 1)/4 solves p^2 + p/2 - (3/2)(1 + eps) = 0 with p(0) = 1; the derivative of (1 + eps/2)/p(eps) at eps = 0 is -1/10.
- L12 (oscillations). For S in [0,1], x >= 0: (1 + x)^2 - S >= 0, = 0 iff x = 0 and S = 1; 1 + x > 0.
- L13 (strong coupling). For c3 != 0, rho > 0: S * c3 * (sqrt(S rho)/S)^3 = c3 rho^(3/2) S^(-1/2).

## Files

`FROZEN_CRITERIA.md`; `sps1_derive.py` -> `sps1_derive.out` (36/36), `--mutate` -> `sps1_mutation_run.out` (30/36; D1b, D3c, D5a, D5b, D11a, D11b fail); `sps1_outskirts.py` -> `sps1_outskirts.out`.

Termination line: SPS1; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
