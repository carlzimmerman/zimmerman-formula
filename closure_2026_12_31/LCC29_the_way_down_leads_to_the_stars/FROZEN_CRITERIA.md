Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# LCC29, frozen page: does the way down lead to the stars? What the rule can do, and what nothing simpler can. To be settled in Lean

2027-01-01. Written before any Lean file and any script of this lane. The cold field is meant as cold dark energy. No data are read, no program is run, no outcome of another lane was opened. The rule: [WDS1](../WDS1_the_way_down_to_the_stars/FROZEN_CRITERIA.md), section 1: a halo holds a bit only if the pull of the body itself, its stars and its calm charge, leads down from there to its stars.

## 1. Setting, as I choose it

- Space is EuclideanSpace R (Fin 3); G > 0 is any number.
- **Piece:** round, centre c, M(r) the mass inside r >= 0, edge R > 0. M(0) = 0; M does not fall; M(r') - M(r) <= D (r'^3 - r^3) for 0 <= r <= r'; M(r) = M(R) for r >= R. The one bound D on the density gives M <= D r^3 and a pull that is Lipschitz. It shuts out lone points of charge and shells without thickness.
- **Pull** at x: -G M(|x-c|) (x-c)/|x-c|^3, nil at c. **Potential:** -G M(R)/R + integral of G M(u)/u^2 from R to |x-c|. That the pull is its downward slope is to be proved.
- **Body:** a finite list of star pieces and a finite list of calm pieces. Its pull is the sum over both.
- **Way down** from x: g with g(0) = x and g'(t) = pull of the whole body at g(t) for all t >= 0 (at t = 0 from the right).
- **Leads to** the stars (s, R*): there is a time from which on g(t) stays within R* of s (closed ball). **Comes to** them: at some time g(t) is within R* of s. The rule is about the first. The second is less.

## 2. Targets, in my own words

- **T0.** From every x there is one way down and no other. The potential does not rise along it.
- **T1.** All pieces about one s. (a) Some star mass inside every r > 0: every way down tends to s. (b) Some star mass inside R*: every way down leads to (s, R*). (c) Robust: star pieces about s; at every place at R* or farther the outward part of the pull of the calm charge, wherever that lies, is less than the pull of the stars there: every way down leads to (s, R*).
- **T2.** Stars and near calm pieces, mass M1, all within a of s. Torn-off calm pieces, mass M2, all within b of p. d = |p - s|. (a) If for some rho > b with rho + a < d: M1 (rho + b)^3 < M2 (rho - b) (d - rho - a)^2, then a way down that starts within rho of p stays there for ever, and never comes within a of s. (b) One round torn-off piece about p, rho >= b: M1 rho^2 < M2 (d - rho - a)^2 is enough. (c) From the potentials, as handed over: M1 (1/(d-rho-a) - 1/(d+b+a)) < M2 (1/b - 1/rho) is enough. (d) With numbers. (e) In general: whoever starts inside a sphere at a potential below all its values on that sphere stays inside.
- **T3.** If R + R' < |s - s'|, no way down leads to both (s, R) and (s', R').
- **T4.** There are two bodies with the same stars such that for every r > 0 there is an x with: inside the ball B(x, r) the pulls of the stars, the pulls of the calm charge and both potentials are the same functions; in the one the way down from x leads to the stars, in the other not. As a theorem: for no r is there a test that is given all stars in full, the place x and the pull and potential of the calm charge inside B(x, r), and that answers right for every body.
- **T5.** mu > 0, K the closed star ball. A mark: lam = 1 on K, and along every way down, as long as K is not reached, d/dt lam(g(t)) = mu lam(g(t)), with lam(g(t)) continuous up to the moment of arrival. (a) lam(x) = exp(-mu T(x)), T(x) the time of arrival, and nil if the way never comes to K, is a mark. (b) Every bounded mark is this one. (c) lam(x) > 0 if and only if the way comes to K. (d) If the pull points inward all over the surface of K, the same as: leads to the stars. (e) A continuous function with mu lam = pull . grad lam outside K and 1 on K is a mark.
- **T6**, last. d lam/dt = k (pull . grad lam) - nu lam outside K, 1 on K, read along the ways. (a) Where the way never comes to K (stars taken away): |lam| <= C exp(-nu t). (b) Where it comes to K at T: from t = T/k on it is the steady mark with mu = nu/k.

For each: an example that meets the hypotheses, and an altered statement proved false. At least: T1 with hollow stars, T1 for a body without stars at its foot, T2 without the inequality, T3 with "comes to", T4 if the whole way may be read, T5 with mu = 0, without bound, without continuity on arrival, without the inward surface, T6 with nu = 0.

## 3. Words

**PROVED:** the statement or a stronger one is in Lean, on `propext`, `Classical.choice`, `Quot.sound` only, no `sorry`, no `native_decide`, hypotheses shown to be met by an example. **WEAKENED:** more is asked or less concluded; said how. **FALSE:** a counterexample is proved. A target that is false as handed over and is repaired here gets both words, the falsehood first. **NOT DONE:** anything else.

## 4. Seen on paper before this page

- T1 as handed over ("star mass > 0 however small: every way tends to s") fails if the stars are a hollow shell: a bit in the hollow is not pulled and rests. Hence (a) and (b).
- T5 as handed over ("any bounded lam with that property is this one") fails if nothing is said on the moment of arrival: lam = 1 on K and nil outside satisfies the equation. Hence "continuous up to the moment of arrival".
- lam > 0 says "comes to", not "leads to". A way can pass through a small star ball and end elsewhere. Hence (d).
- T2: the pull on the sphere asks less than the potential on it. T4: two even balls, one small and one wide, should do in place of ball and hollow shell.

## 5. Odds before the first Lean file

T0 0.97. T1 to the letter 0.03, as above 0.96. T2 0.92. T3 0.99. T4 0.93. T5 to the letter 0.05, as above 0.90. T6 0.70. All of T0 to T5 in Lean at the end: 0.80.

## 6. Not said, whatever comes out

Lean checks mathematics. It does not say that nature has labels or this rule. The mark is an addition by hand and stands in no action. A departure from this page goes to DEPARTURES.md.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
