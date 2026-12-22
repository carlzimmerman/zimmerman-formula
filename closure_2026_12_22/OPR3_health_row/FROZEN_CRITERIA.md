# OPR3: frozen criteria (spine row S14b, the health row)

Written and committed alone, before any proof. Information only: adopts nothing, moves no gate word; kappa = 1/2,
5.41 and L* are FITTED. The row's word belongs to the spine's owner lane.

## Question

ELV1 A6 left two steps of S14b open for the galaxy on R^3: (i) local energy decay, (ii) conservation of the energy at
the centre, because the record's medium `ELV1.D3.galG` is only proved continuous there. Does (ii) need any smoothness
of the medium at all? And does the row, as the spine words it, need (i)?

What had been read before this was written: SPINE.md (row S14b, A22, A23), A9's criteria, ELV1 A3 to A6, SPINE4's
README and `Representation.lean`, the reports of QW4, QW5, QW8 and QW9. A pencil argument for the first three theorems below was
in hand; nothing had been compiled.

## Frozen Lean statements

Setting. V, H Hilbert spaces, J : V ->L H. V is the form domain with norm |u|_V^2 = |Ju|_H^2 + a(u,u), so
a(u,v) = <u,v>_V - <Ju,Jv>_H. The wave K u_tt = div(G grad u) is

    structure Wave (J) (u : R -> V) (w : R -> H) : Prop
      cont_u : Continuous u;  cont_w : Continuous w
      vel    : forall t, HasDerivAt (fun s => J (u s)) (w t) t
      weak   : forall phi : V, forall t, HasDerivAt (fun s => <J phi, w s>) (-(<phi, u t> - <J phi, J (u t)>)) t
    energy J u w t = (1/2) (|w t|^2 + (|u t|^2 - |J (u t)|^2))

No derivative of the medium, no second time derivative in H, no compact support.

- **A1 `energy_conserved`**: Wave J u w -> forall s t, energy J u w s = energy J u w t.
- **A2 `energy_nonneg`**: if |J v| <= |v| for all v (that is, a >= 0), then 0 <= energy.
- **A3 `growth_linear`**: under A2's hypothesis |J (u t)| <= |J (u 0)| + sqrt(2 energy(0)) |t|.
- **A4 `no_exponential_growth`**: for c, lam > 0 it is false that c exp(lam t) <= |J (u t)| for all t >= 0; and a
  mode u(t) = exp(z t) f with J f /= 0 has Re z = 0.
- **A5 `wave_unique`**: two waves with the same u(0), w(0) are equal (J injective).
- **A6 `wave_exists`**: J injective with dense range and |J v| <= |v|: for every u0 in V and v0 in H there is a Wave
  with u(0) = u0, w(0) = v0.

Concrete part, on R^3 = Fin 3 -> R. A `Medium`: K measurable with 0 < k0 <= K <= k1; G_ij measurable, symmetric,
bounded on bounded sets, sum G_ij v_i v_j >= 0. H = L^2(K dx; C). V = closure of {(f, sqrt(G) grad f) : f in
C_c^infinity(R^3; C)} in H x L^2(R^3; C^3) (test functions do NOT vanish at the centre).

- **B1**: for f, g in C_c^infinity: <f,g>_V = int K conj(f) g + int sum G_ij conj(d_i f) d_j g.
- **B2 `weakPDE_iff`**: a pair (u, w) that satisfies the weak equation against C_c^infinity functions only is a
  Wave, and conversely.
- **B3**: A1 to A4 for every Medium, with no further hypothesis on G.
- **B4 `inclusion_injective`**: J is injective if G is continuous and positive definite off a closed null set (so V
  is a space of functions and the form is closable).
- **B5 `galaxy_health`**: for a0, k, R0 > 0 and every K as above, `galG` is a Medium satisfying B4 with exceptional
  set {0}; for every u0 in V, v0 in H there is exactly one Wave; its energy is >= 0 and constant for all t; A3 holds.
- **W `galaxy_witness`**: there is a galaxy Wave with u(0) the class of a C_c^infinity function that is not zero at the
  centre, with positive energy.
- **X (altered twin)**: A3 without the hypothesis a >= 0 is proved FALSE in Lean by an explicit growing solution.
- **Stretch, reported either way**: a twin on R^3 with an explicit negative G and an explicit growing finite-L^2
  solution in the record's own notation (`pdi`, `gflux`).

## Done, partly done, failed

- **DONE**: A1 to A5, B1 to B5, W, X compiled from source, exit 0, no sorry / admit / axiom / native_decide, axioms
  within propext, Classical.choice, Quot.sound. A6 is needed for B5 and W.
- **PARTLY**: A1 to A4 and B3 for the galaxy without A6: "conservation at the centre settled, existence open".
- **FAILED**: A1 needs an extra hypothesis on the medium, or a frozen statement has to be weakened. Any change to a
  statement is written down as a departure.
- A quantified class that turns out to hold only the zero wave is a failure, whatever compiled.

## The row

The result gives a table of the nine A22 checklist items (settled by which theorem, recompiled here, scope, open), and
both readings of the row's words on local energy decay. By A9 a row with a computer-algebra step and no named
postulate behind it is OPEN; A22 item 4 is such a step and this lane does not attack it. So even full success here
does not by itself allow the word PROVED.
