# A causal variational worldline action for modified inertia: the rapidity gap

**Carl P. Zimmerman**
Briar Creek Tech

*Version 6 (2026-08-08); version 7 (2026-12-27, errata only). Changes from earlier versions are listed in §11.*

<!-- v7 erratum begin -->
**VERSION 7 ERRATA (2026-12-27): read before citing.** Seven notices. The text below them stands as
version 6 published it. Where two numbers are given, they belong to the two values of $a_0$ carried in this
work, canonical ($9.36\times10^{-11}$ m s$^{-2}$) and alternative ($1.13\times10^{-10}$ m s$^{-2}$), which are never
pooled. The numbers come from `rgv7_orbits.py`, `rgv7_stability.py` and `rgv7_moving_sun.py`.

1. **Status: this is not a viable fundamental theory.** The action changes a particle's inertia and leaves the metric
   sourced by ordinary matter alone, so light bends as if only the ordinary matter were there. For galaxy clusters that
   makes the dynamical mass 6.4 times the lensing mass; the two are observed to agree to 10 to 30 per cent. Sec. 8 of the
   companion paper (DOI 10.5281/zenodo.25452517) estimates the conflict at about $21\sigma$ for an assumed systematic
   error of 25 per cent, and about $4\sigma$ if that error is five times larger, unless clusters hold unseen mass. That
   estimate is our own. It came after version 6 of this record, which does not mention lensing.

2. **Credit to Milgrom (1994), and a narrower claim of novelty.** For short memory and low speed the action of this paper
   is $L=\tfrac12mv^2\mu(|a|/a_0)-m\Phi$. That is the local Lagrangian of eq. (44) in M. Milgrom,
   *Ann. Phys.* **229** (1994) 384 (arXiv:astro-ph/9303012), who notes there that it is not Galilei invariant. Our
   circular balance, eq. (12), is his eq. (57). This paper cites that work for something else and credits it with neither. The sentence of Sec. 1
   "What is new here is the *action*" is narrowed accordingly: what may be new is the relativistic form, with proper time
   and preferred-frame time as its two limits and the rapidity gap as its memory. A short search found no earlier version
   of that form.

3. **Stability: withdrawn.** Fact 4 of the opening page, the abstract, Sec. 9 and Sec. 10 call the theory perturbatively
   stable where MOND operates. It is not.
    - Sec. 9 switches off the longitudinal term (the one with $\mu''$) as suppressed by the memory kernel. At orbital
      frequencies, and at the growth rate found below for $Y=1$, the suppression factor differs from 1 by less than one
      part in ten thousand, so the term has to be kept.
    - With it, for the $\alpha=2$ function of eq. (14) around a point mass, a circular orbit runs away. At
      $Y=g_{\rm obs}/a_0=1$ the growth rate is $2.7\,\Omega$, one e-fold in 0.06 of an orbit, and that is the slowest of
      the six values of $Y$ scanned from 0.05 to 10. Integrating eq. (9) directly, without linearising, gives the same
      rates to within 1 per cent at the three values tried.
    - In the short-memory limit no other choice of $\mu$ that levels off helps. Wherever $\mu'>0$ and $\mu''<0$, which
      must happen somewhere if $\mu$ rises from 0 and levels off at 1, there is a growing mode (shown for $g_{\rm bar}$
      falling as $1/r^2$, and as $1/r$ if $\mu$ is concave).
    - "Ostrogradsky-free" (opening page, abstract, Secs. 3 and 5) is withdrawn too. The theorem does not cover the nonlocal
      action as written, but galaxies use its short-memory limit. There the Lagrangian is local and not degenerate, the
      theorem applies, and the energy is not bounded below. Eq. (18) is the energy only while $\mu$ is constant, so "no
      instability anywhere" (Sec. 6) holds only in that case.
    - None of this should have been a surprise. Milgrom (1994) says that his eq. (44) has the usual illnesses of
      higher-derivative theories, runaway solutions among them (his grow as a power of time; ours is the exponential rate
      while the disturbance is small). Costa, Franzmann and Pereira (2019, arXiv:1904.07321) found perturbed circular
      orbits unstable in a related local Lagrangian. An extra rule that discards such solutions might be possible. This
      paper gives none.
    - The "genuine growing mode" of $9.8\times10^{-5}\,\Omega$ is not real. It comes from a rounding residue of
      $-2\times10^{-18}$ in a coefficient that rotation symmetry makes exactly zero. The test at 60 to 600 digits kept
      that residue, because it raised the precision only after the coefficients had been rounded.
    - For $\mu=Y$ exactly, which never levels off, and a point mass, exact arithmetic gives $p^4(p^2+6\,\Omega^2)=0$: the
      pole quoted as $2.45\,\Omega$ is $\sqrt6\,\Omega$.

4. **The $\alpha=2$ cancellation holds on exact circles only, so the bound on the memory time is withdrawn.** On a circle
   the tail of the Lagrangian behind eq. (15) does not contain the radius. On an ellipse it does not cancel, however small
   the eccentricity. This notice takes the Sun to be at rest in the preferred frame; notice 5 drops that. Both
   notices follow only the solutions that stay close to Newtonian orbits. That the runaway solutions of notice 3 can be
   discarded is assumed here, not shown.
    - Short memory: the perihelion turns by $-\tfrac14\Theta^{-2}$ of a revolution per revolution, which is
      $-\tfrac{9}{16}(a_0/g)^2$ for the moment $M_1=\tfrac23c/a_0$ of Sec. 8. For the Earth that is
      $1.8\times10^{-5}$ (canonical) or $2.6\times10^{-5}$ (alternative) milliarcseconds per century, far
      below the limits. The residual of $1.2\times10^{-35}$ m s$^{-2}$ and the "further $8Y^2$" of Sec. 5 describe an exact
      circle, not the Earth.
    - Long memory, eqs. (22) and (23): at $\lambda=3.2\times10^4$ years Mercury's perihelion would drift by about 240
      (canonical) or 350 (alternative) arcseconds per century. Eq. (23) is withdrawn.
    - In its place: the drift grows as $\lambda^2$, and the INPOP10a perihelion limits (Fienga et al. 2011, two
      half-widths) give $\lambda$ **below about 47 years (canonical) or 39 years (alternative)**, set by Mars, and $N$
      above about $1.4\times10^9$ on either. This is an estimate, not a fit of planetary data. It is close to the 39
      years of versions 2 to 5, which version 6 called 808 times too strong. Galaxies stay in the short-memory regime.

5. **A limit this paper does not state: the MOND law needs the galaxy at rest in the preferred frame, and with
   $\alpha=2$ the planets need the Sun nearly at rest in it.** The action contains the time of a preferred frame, so $v$ in eq. (9) is the speed in that
   frame.
    - Galaxies. For a galaxy that moves through the frame at $V$, the balance averaged over the orbit is
      $g_{\rm bar}=g_{\rm obs}[\mu+(Y/2)\mu'(1+V^2/v^2)]$. It is exact if $V$ is perpendicular to the disc. If $V$ lies in
      the disc a circle is no longer a solution, and the average is only an indication. In deep MOND, with the frame of
      the cosmic microwave background, a spiral with $v=100$ km/s and $V=370$ km/s would show 0.18 of the intended $a_0$,
      and the Milky Way (230 and 552 km/s) 0.34. If every galaxy moved at 370 km/s, mass would rise as about $v^{2.2}$
      between 50 and 100 km/s, not as $v^4$. Rotation curves and the Tully-Fisher relation therefore follow from this
      action only if each galaxy carries the preferred frame along with it, or moves through it much more slowly than it
      rotates. Neither this paper nor its companion shows that.
    - Planets. If the frame is at rest in the Galaxy, the Sun moves through it at about 230 km/s, and a term in $V^2$
      stays even on circles. For $\alpha=2$, Saturn's perihelion would then drift by about 12 (canonical) or 17
      (alternative) milliarcseconds per century or more, at every memory time tried from 0 to $3\times10^4$ years, where
      INPOP10a leaves room for about 1.2 (two half-widths). The frame of the microwave background does worse. So for the
      $\alpha=2$ function of this paper we know of no memory time for which one frame at rest in the Galaxy gives both its
      rotation curve and the orbits of the planets. A function that approaches 1 somewhat faster ($\alpha$ above about
      2.2, for short memory) would escape this; that is not worked out here, and notice 3 applies to it as well. These
      are first-order estimates, not a fit.

6. **"Unique" and "forced" are withdrawn for the rapidity gap** (fact 2 of the opening page, abstract, Sec. 10).
   Theorem 1 rules out polynomials in $u$. It does not single out $\cosh^{-1}$. The square root in the paper's own eq. (4)
   is also of first order in $v$. Nor is a non-polynomial gap needed: a memory average of the quadratic
   $-u\cdot u'/c^2-1$, with the square root taken inside $\mu$ and the second moment of the kernel set to match, has the
   same short-memory limit. The rapidity gap is one
   natural choice among several.

7. **Smaller corrections.** The second paragraph of the abstract still gives the circular balance as
   $g_{\rm bar}=\mu\,g_{\rm obs}$, although its fourth has the corrected one, and its last paragraph gives $M_1=c/a_0$.
   Both are the values without the memory force; eq. (12) and $M_1=\tfrac23c/a_0$ replace them. The sizes in Sec. 7 also use
   $M_1=c/a_0$; with $\tfrac23c/a_0$ they are $9/4$ times larger. "Equation (10)" at the start of Sec. 6 is eq. (14), and
   several equation numbers in the table of scripts, and one in the change list of version 2, are those of earlier
   versions. The PDF of version 6 also lost symbols, among them the primes of eqs. (9), (12) and (13) and most integral
   signs. The text file of that record was right, and this PDF prints them. No word was changed.

**What stands:** Theorem 1, as a statement about polynomials in $u$; eqs. (3) to (6); eq. (8) at low speed; eq. (10); for
short memory, eqs. (9) and (11) to (14), with eq. (12) for a galaxy at rest in the preferred frame; eq. (15) on circles, to
leading order; the repair of the rest energy in Sec. 6, with the energy of eq. (18) for constant $\mu$; and the statement
that $a_0$ is not derived and $\kappa=\tfrac12$ is fitted.

<!-- v7 erratum end -->

---

## The theory in one line

$$\boxed{\;S \;=\; -mc^{2}\int\Big[\,\mu(\Theta)\,d\tau \;+\; \big(1-\mu(\Theta)\big)\,dt\,\Big]\;,\qquad \Theta(\tau)\;=\;\int_{0}^{\infty}\!ds\;K(s)\;\cosh^{-1}\!\Big(\!-\tfrac{u(\tau)\cdot u(\tau-s)}{c^{2}}\Big)\;}$$

with $d\tau$ the proper time and $dt$ the preferred-frame (cosmological) time. That is the whole
construction, and its two limits are the two most natural scalars a worldline possesses:

- $\mu \to 1$ (Newtonian): $S = -mc^{2}\int d\tau$ — the ordinary free relativistic particle.
- $\mu \to 0$ (deep MOND): $S = -mc^{2}\int dt$ — the Lagrangian becomes exactly velocity-independent,
  so the inertia vanishes identically while the rest energy stays $mc^{2}$. That is modified inertia in
  three symbols.

So the action **interpolates between proper time and cosmological time**, and the interpolation
variable is the *accumulated rapidity gap along the worldline's own past*: $\cosh^{-1}(-u\!\cdot\!u'/c^{2})$
is the hyperbolic angle between the four-velocities at two proper times, and $K(s)$ says how far back
the particle remembers. Four facts about the line, each established below:

1. Writing the second term with $dt$ rather than $\gamma\,d\tau$ *is* the even root $\sqrt{(u\!\cdot\!n)^{2}}$,
   and that is what makes the action **CPT-even** (§6).
2. The $\cosh^{-1}$ is forced, not chosen: no polynomial in $u$ can produce MOND (Theorem 1, §2), and
   the rapidity gap is the unique non-analytic escape (§3).
3. The kernel's **first moment is the only surviving parameter**, $M_{1} = \tfrac{2}{3}c/a_{0}$ (§5, §8).
4. It is causal, variational in the in-in sense, Ostrogradsky-free, and perturbatively stable in the
   MOND regime (§9).

**And the honest caption, which must travel with the line:** that first moment is *fitted* to $a_{0}$,
not derived, and $\mu$'s shape is the $\alpha = 2$ interpolation, chosen because solar-system
ephemerides force $\alpha \geq 1.4$. The line buys the structure. It does not buy the coefficient.

---

---

## Abstract

Modified-inertia (MI) realisations of the MOND phenomenology require an inertial mass that depends
on the magnitude of the proper acceleration, |a| — a non-analytic function of the acceleration
squared. No polynomial-in-velocity worldline self-interaction can produce it. We prove this as a
parity theorem: because Minkowski space admits only the rank-2 metric and the rank-4 Levi-Civita
tensor as invariants, every polynomial scalar built from four-velocities at several proper times has
even degree in u and therefore contributes only even powers of the orbital speed, whereas the deep
MOND limit requires the first power. We then exhibit the unique escape class. The square root of the
velocity bilinear is exactly the **rapidity gap** between the velocities at two proper times,
√(−u·u′/c² − 1) = √2 sinh(θ/2) with cosh θ = −u·u′/c², and it is linear in the speed; its
short-separation limit is θ(s) → |a|s/c, because proper acceleration is the rate at which rapidity
accumulates. A retarded kernel smearing of θ therefore delivers |a| with no (v/c) suppression.

With the minimal causal kernel K(s) = (N/λ)e^(−s/λ) the model reduces, on circular worldlines, to the
closed form Θ = (4Nv/c)·x·coth(π/x)/(4+x²) with x = λΩ, and the circular-orbit equation of motion is
g_bar = μ(g_obs/a₀)·g_obs — Milgrom's modified-inertia relation exactly, with μ = 1 + F. Demanding
the interpolation exponent that solar-system ephemerides require (α ≥ 1.4; α = 1 is excluded) gives
F in closed form. The construction is causal, variational in the in-in sense, free of Ostrogradsky
instability, and Lorentz-invariant up to the preferred frame that MI already presupposes.

We identify and repair its worst defect. In a single-factor worldline action the same function
multiplies the rest energy and the inertia, so μ → 0 in the deep limit forces the rest energy to
vanish. We prove this is structural — every ∫dτ W(Θ) term locks the two at a ratio independent of W —
and repair it with a two-function form built on the preferred-frame four-velocity n that MI already
presupposes. The correct covariant object is √((u·n)²), and with it the repaired action has rest
energy exactly mc², inertia exactly mμ, energy E = mc²[1 + μ(γ−1)] bounded below at every speed, and
CPT-even structure. A linear-in-(u·n) writing agrees with it on every particle worldline but continues
differently to antiparticles, where it gives rest energy mc²(2μ−1) — negative for g < 0.52 a₀, i.e.
throughout the outer-galaxy regime — and is therefore excluded. The surviving preferred-frame coupling
scales as g⁻², so the Lorentz violation is largest in the lowest-acceleration environments and
~10⁻²³ in a terrestrial laboratory.

General orbits are then solved. For an arbitrary worldline θ(τ, τ−s) = (s/c)|a(τ − s/2)| + O(s³) — the
rapidity gap across an interval is s/c times the acceleration magnitude at the *midpoint* — so Θ is a
retarded memory-average of |a| with lag s/2. The equation of motion acquires a **memory force**,
d/dt[mμv] = −m∇Φ + (m/2a₀)d²/dt²[μ′v²â], which does **not** vanish on circular orbits: the correct
balance is g_bar = g_obs[μ + (Y/2)μ′]. MOND survives this as a pure renormalisation a₀ → (2/3)a₀, and
any target interpolation remains exactly reachable. The memory force also cancels the leading Newtonian
anomaly identically at α = 2, suppressing the solar-system residual by a further factor 8Y² = 3 × 10¹⁶.

Finally we settle the perturbative stability of the resulting fourth-order dynamics. The linearised
problem must be posed in the co-rotating frame, because the Coriolis and tidal terms are of the same
order as the higher-derivative corrections; a decoupled treatment yields a spurious runaway at exactly
the epicyclic frequency. Done correctly, the extra poles introduced by the memory force are **purely
imaginary** at |p| ≈ 2.45 Ω, and the residual growing mode has Re(p) = 9.8 × 10⁻⁵ Ω in the deepest
MOND regime, falling to zero at the transition — an e-folding time of ~1600 orbits, some 26 times the
age of the universe. The theory is therefore perturbatively stable where MOND operates, though the
oscillatory pole is an untested prediction and a classically-stable Lee–Wick pole remains a ghost in
the quantum theory.

We are explicit about what is not achieved: the acceleration scale is not derived. The kernel's first
moment must satisfy M₁ = c/a₀, and in the short-memory limit only that moment survives — verified
across three kernel shapes — so one number is traded for one number. **The coefficient of a₀ remains
fitted, not derived.**

---

## 1. Introduction and prior art

MOND phenomenology is organised by a single acceleration scale a₀ ≈ 1.2 × 10⁻¹⁰ m s⁻² and an
interpolating function between the Newtonian and deep regimes. Two realisations are distinguished:
modified gravity (MG), in which the field equations change, and modified inertia (MI), in which the
particle's inertial response changes. This paper is about MI.

**Credit, stated up front and without hedging.** The interpolating kernel used throughout,
ν(y) = √(1 + 1/y) with y = g_bar/a₀, is *identically* Milgrom's kernel — M. Milgrom, *Phys. Lett. A*
**253** (1999) 273, equations 6–9 — obtained there from a de Sitter–Unruh temperature balance
T = √(a² + Λc²/3)/2π, with the coefficient fixed to â₀ = 2cH_Λ. His equations 10–11 give a second
coefficient, and Milgrom 2008 §7.3.1 records that the mismatch between them "isn't necessarily
meaningful." The scale a_λ = c²√(Λ/3) is Milgrom, *Ann. Phys.* **229** (1994) 384. The temperature
√(a² + Λ/3)/2π is Narnhofer, Peter and Thirring, *IJMPB* **10** (1996) 1507. Nothing in the kernel
is new here.

What is new here is the *action*: a causal, variational worldline functional whose equation of motion
is the MI relation, together with the theorem that identifies which structure can produce it.

**What is not claimed.** This paper does not derive a₀, does not derive its coefficient, and makes no
claim about unification or the Standard Model. Section 8 states precisely which single number is
fitted and why the construction cannot fix it.

---

## 2. The obstruction: a parity theorem

Consider a worldline x^μ(τ) with u^μ = dx^μ/dτ, u·u = −c². A nonlocal self-interaction built from
velocities at several proper times is a candidate for an MI action. Take first the bilinear form.

On an exact circular worldline of speed v and coordinate angular velocity Ω, writing γ = (1−v²/c²)^(−1/2),

> **(1)**  u(τ)·u(τ+s) = −γ²c²[1 − (v²/c²)cos(γΩs)]

which is independent of τ and depends on the trajectory only through v and γΩ. Consequently, smearing
with any kernel K(s) returns a constant plus (v²/c²) × (a function of γΩ). But the quantity MOND needs
is the proper acceleration magnitude,

> **(2)**  |a| = γ²Ωv,

which is **first** order in v. The mismatch is exactly one power of v; in amplitude it is (c/v)², which
for galactic speeds of 50–300 km s⁻¹ is 10⁶–3.6 × 10⁷. This reproduces, from power counting alone, the
suppression factor found by direct computation in the modified-inertia programme.

Higher polynomial order does not help, and this is a theorem rather than a survey:

> **Theorem 1 (parity).** Minkowski space admits exactly two invariant tensors, the metric η (rank 2)
> and the Levi-Civita tensor ε (rank 4), both of **even** rank. Every polynomial scalar constructed
> from four-velocities at any number of proper times therefore has even total degree in u, and on a
> circular worldline contributes only **even** powers of v. No polynomial-in-u worldline
> self-interaction, at any degree, can produce the deep-MOND v¹ scaling.

There is no rank-1 or rank-3 invariant, so an odd-degree scalar self-interaction does not exist to be
attempted. Direct check: the quartic (−u·u′/c² − 1)² has short-separation limit |a|⁴s⁴/4c⁴ — degree
four in v, moving further from the target.

---

## 3. The escape: the rapidity gap

Theorem 1 bans polynomials. It does not ban non-analytic functions of the bilinear, and there is a
canonical one. From (1),

> **(3)**  −u·u′/c² − 1 = 2γ²(v²/c²)sin²(γΩs/2)

so that

> **(4)**  √(−u·u′/c² − 1) = √2 · γ(v/c) · |sin(γΩs/2)|

which is **first** degree in v. Geometrically, since cosh θ = −u·u′/c² defines the hyperbolic angle
(rapidity gap) between two unit timelike vectors, and cosh θ − 1 = 2 sinh²(θ/2),

> **(5)**  √(−u·u′/c² − 1) = √2 sinh(θ/2)     exactly.

θ is a Lorentz scalar. Its short-separation behaviour is the point of the construction:

> **(6)**  θ(s)/s → |a|/c,   √(−u·u′/c² − 1)/s → |a|/(√2 c)   as s → 0.

The first of these is the classical statement that **proper acceleration is the rate at which rapidity
accumulates along a worldline**. So |a| appears linearly, with no (v/c) suppression. The proposed
action is a functional of the accumulated rapidity:

> **(7)**  S = −mc² ∫dτ √(1 − v²/c²) [1 + F(Θ)],   Θ(τ) = ∫₀^∞ ds K(s) θ(τ, τ−s)

with the kernel supported on s > 0 only, so the construction is **causal** by fiat. Only u = dx/dτ
appears, at several proper times: there is no second or third derivative of x anywhere, hence **no
Ostrogradsky instability**. With a retarded kernel this is precisely the nonlocal worldline class for
which the in-in (Schwinger–Keldysh) functional is variational, so (7) is variational in that sense.

---

## 4. A kernel, and the closed form

θ(s) is **periodic** in s with period 2π/(γΩ) and bounded above by twice the rapidity, 2 arctanh(v/c).
It behaves as |a|s only for s ≪ 1/Ω. Which regime obtains is therefore the whole content of the model.

Take the minimal causal one-scale kernel K(s) = (N/λ)e^(−s/λ). Using
∫₀^∞ e^(−ps)|sin ks| ds = k(p²+k²)^(−1) coth(πp/2k), the non-relativistic reduction is exact:

> **(8)**  Θ(v, Ω) = (4N v/c) · x coth(π/x) / (4 + x²),   x ≡ λΩ

(verified against numerical quadrature to 20 digits at x = 0.05, 1, 20). Its two limits are qualitatively
different:

- **Short memory, x ≪ 1:** Θ → M₁|a|/c with M₁ ≡ ∫K(s)s ds = Nλ. Setting **M₁ = c/a₀** makes
  Θ = |a|/a₀ *exactly* — the MOND variable itself, with no residual factor.
- **Long memory, x ≫ 1:** Θ → (4N/π)(v/c), a function of **speed**, with Ω absent.

---

## 5. The equation of motion

Non-relativistically (7) expands to L ≃ −mc²[1+F] + ½m[1+F]v² − mΦ, so the inertial mass is
m_eff = m[1 + F(Θ)] with μ ≡ 1 + F and ν ≡ 1/μ. Because Θ depends on the acceleration, the variation
produces a second term. At leading order in λΩ the variation of Θ is *local*, δΘ = (M₁/c) â·δa with
â = a/|a|, and one integration by parts on the first term and two on the second give

> **(9)**  d/dt[ m μ(Θ) v ] = −m∇Φ + (m/2a₀) d²/dt²[ μ′(Θ) v² â ]

The second term is the **memory force**. It is fourth order in x — generic for a nonlocal action, and
*not* an Ostrogradsky instability, since that theorem requires a local higher-derivative Lagrangian
(§10 item 3).

**General orbits.** For an arbitrary worldline, u·u = −c² forces u·a = 0, u·ȧ = −|a|² and u·ä = −3a·ȧ,
whence cosh θ − 1 = s²|a|²/2c² − s³(a·ȧ)/2c² + O(s⁴) and therefore

> **(10)**  θ(τ, τ−s) = (s/c) |a(τ − s/2)| + O(s³)

The rapidity gap across an interval s is s/c times the acceleration magnitude at the **midpoint**, so

> **(11)**  Θ(τ) = (1/c) ∫₀^∞ ds K(s) s |a(τ − s/2)|

is a retarded memory-average of |a| with weight K(s)s and lag s/2, collapsing to |a|/a₀ when |a| varies
slowly over λ. This is where the in-in prescription earns its place: varying a kernel that joins τ to
τ−s places a factor evaluated at τ′ + s/2 — the *future* — in the coefficient of δu(τ′), so a retarded
kernel in the action would otherwise give a time-symmetric equation of motion. The advanced terms enter
only at O(λΩ), which is ≤ 3.2 × 10⁻³ galactically at λ ≤ 3.2 × 10⁴ yr (§8), so (9) is causal at the accuracy
that matters and the in-in machinery is needed only for those corrections.

**The circular reduction, corrected.** On a circular orbit â = −r̂ *rotates*, so d²â/dt² = Ω²r̂ ≠ 0 and
the memory force is outward with magnitude (m/2a₀)μ′g_obs². The balance is therefore

> **(12)**  g_bar = g_obs [ μ(Y) + (Y/2) μ′(Y) ] ≡ g_obs μ_eff(Y),   Y = g_obs/a₀

*not* g_bar = μ g_obs. In the deep limit μ → Y gives μ_eff → (3/2)Y, i.e. g_obs² = (2/3)a₀g_bar: **MOND
survives as a pure renormalisation a₀ → (2/3)a₀**, so the required kernel moment becomes M₁ = (2/3)c/a₀.
The Newtonian limit μ_eff → 1 is preserved. And any target interpolation μ_t remains reachable exactly,
since μ + (Y/2)μ′ = μ_t is a first-order linear ODE with solution

> **(13)**  μ(Y) = (2/Y²) ∫₀^Y Y′ μ_t(Y′) dY′

The long-memory branch is excluded **structurally**, not by data. A kinetic function of speed alone,
L = m f(v) − mΦ, gives circular-orbit balance g_bar = g_obs f′(v)/v; matching the deep limit
g_obs = √(g_bar a₀) then requires f′(v) = v³/(r a₀), which depends on r at fixed v. No such f exists.
The model must therefore live in the short-memory regime, and this is a constraint on λ, not a choice.

**Solving for F.** Solar-system ephemerides bound a constant anomalous radial acceleration. In the
α-family ν_α(y) = (1 + y^(−α))^(1/2α), equivalently g_obs^(2α) = g_bar^(2α) + a₀^α g_bar^α, the
Newtonian-limit anomaly is Δ = a₀^α g_bar^(1−α)/(2α). At α = 1 this is the *constant* Δ = a₀/2, which
exceeds the bound by ~10³; the bound requires α ≥ 1.38 before, and ≥ 1.25 after, the external-field
effect. Taking α = 2 and inverting g_obs⁴ = g_bar⁴ + a₀²g_bar², with Y ≡ g_obs/a₀:

> **(14)**  μ₂(Y) = √( (−1 + √(1 + 4Y⁴)) / 2 ) / Y,   F(Y) = μ₂(Y) − 1

This is monotone, tends to 1 as Y → ∞ (Newtonian recovery, F → 0) and to Y as Y → 0 (deep MOND,
m_eff → m|a|/a₀). The reproduction of ν₂ is exact by construction, so (14) is a **consistency**
result — a solution F exists — not a prediction of the shape.

**And the memory force cancels the Newtonian anomaly at α = 2.** For the α-family 1 − μ = Y^(−α)/2α,
the memory term of (12) contributes +Y^(−α)/4, so

> **(15)**  1 − μ_eff = Y^(−α) (2 − α) / (4α)

which **vanishes identically at α = 2**. For the exact α = 2 kernel (14) the residual is 1/(32Y⁴)
rather than 1/(4Y²), so the solar-system anomaly is suppressed by a further 8Y² = 3.2 × 10¹⁶ at Earth,
falling to 1.2 × 10⁻³⁵ m s⁻² — twenty-one orders under the bound. Two facts cut the other way and
belong here: the α = 1 floor **survives** as Δ = a₀/4 rather than a₀/2, so the exact a₀-line is still
excluded (by 640× rather than 1279×) and α_min softens only from 1.380 to 1.322; and for α > 2 the
residual in (15) changes **sign**, giving net repulsion, which is a further structural constraint on
the exponent.

---

## 6. The rest-energy defect, and its repair

Equation (10) has F(0) = −1. In (7) the same factor multiplies rest energy and inertia, so the rest
energy mc²[1+F] **vanishes** at zero acceleration. This is not a bad choice of F:

> **Theorem 2.** Any reparametrisation-invariant worldline term ∫dτ W(Θ) expands to
> ∫dt W(1 − v²/2c²), so its rest-energy and inertia contributions are locked at a ratio **independent
> of W**. No single function can separate them.

The repair requires a second structure that is not of the form ∫dτ × (scalar). MI already supplies
one: inertia in MI is defined relative to a preferred frame — the cosmological / de Sitter rest frame
— with unit timelike four-velocity n, n·n = −c², so u·n = −γc². Two independent structures follow.

Three candidate second structures exist; only one survives, and the selection is forced rather than
a matter of taste.

**Form I (quadratic in u·n).**

> **(16)**  S = −mc² ∫dτ A(Θ) + (m/c²) ∫dτ B(Θ) (u·n)²

gives rest energy mc²(A − B) and inertial mass m(A + B) — two independent combinations. Imposing
unmodified rest energy and MI inertia gives A = (1+μ)/2, B = (μ−1)/2, so the rest energy is exactly
mc² for every Θ and the inertia is exactly mμ(Θ), with B → 0 as μ → 1: the added structure switches
itself off in the Newtonian limit. It is CPT-even, because (u·n)² is even. Its cost is that the exact
energy E = mc²[Aγ + B(2v²/c² − 1)γ³] becomes negative above v_crit² = 2c²/(3 − μ), i.e. 0.8165 c in
the deep limit.

**Form II (linear in u·n).**

> **(17)**  S = −mc² ∫dτ μ(Θ) − ∫dτ (u·n)[μ(Θ) − 1]

also gives rest energy exactly mc² and inertia exactly mμ, with exact energy

> **(18)**  E = mc²[1 + μ(γ − 1)]

monotone in γ and bounded below by mc² at every speed — no instability anywhere. But a term linear in
u contracted with a background vector is an SME a^μ structure, hence CPT-odd, and the consequence is
not merely aesthetic. On the antiparticle branch the second term reverses sign, giving rest energy

> **(19)**  Ē = mc²(2μ − 1)

which is **negative** for μ < ½. For the α = 2 kernel μ₂ = ½ at Y = 2/√15 = 0.5164, i.e. at
g = 0.5164 a₀ = 4.83 × 10⁻¹¹ m s⁻². **So the CPT-odd writing predicts negative-rest-energy antimatter
throughout the outer-galaxy regime the theory exists to describe.** It is excluded by a structural
catastrophe, not by any numerical bound.

**Form III (the even root) — and it supersedes both.** For a future-directed timelike worldline
u·n = −γc² < 0, so (u·n) = −|u·n| identically, and (17) is *the same action as*

> **(20)**  S = −mc² ∫dτ μ(Θ) − m ∫dτ √((u·n)²) [1 − μ(Θ)]

on every particle trajectory. The two writings differ only in the continuation to past-directed
worldlines. Since √((u·n)²) is manifestly even under u → −u, (20) is **CPT-even**, and therefore:

- rest energy exactly mc² and inertia exactly mμ(Θ), as in both other forms;
- energy (18), monotone and bounded below by mc² at **every** speed — so Form I's 0.8165 c instability
  is not merely displaced but absent;
- antiparticles carry the same rest energy and the same inertia, so (19) does not arise;
- the preferred-frame structure is c^{μν}-type (CPT-even) rather than a^μ-type.

**The CPT-oddness of Form II was therefore an artefact of the writing, not a property of the theory,
and Form I's instability was an unnecessary price.** (20) is adopted for the remainder of this paper.

## 7. A prediction: g⁻² preferred-frame coupling

For the α = 2 kernel, μ₂ = 1 − a₀²/4g² + O(g⁻⁴), so the strength of the preferred-frame term in
(20) is

> **(21)**  (1 − μ)/2 ≃ a₀²/(8g²)

Evaluated with a₀ = 9.36 × 10⁻¹¹ m s⁻²: 1.1 × 10⁻²³ in a terrestrial laboratory (g = 9.81),
3.1 × 10⁻¹⁷ at Earth's orbital acceleration, 2.6 × 10⁻¹³ at Saturn's, and of order unity only in the
outer disc of a galaxy. The g⁻² scaling is exact to numerical precision.

This is a falsifiable statement, and a distinctive one: it is the **opposite** of a constant SME
background. The violation is largest where no Lorentz test exists and smallest where the tests are
tightest. A search that bins Lorentz-violation limits by the local gravitational acceleration would
test it directly. It is not confronted with data here.

---

## 8. What is not derived

The kernel's first moment must satisfy M₁ = (2/3)c/a₀ once the memory force of (12) is included —
numerically 2.13 × 10¹⁸ s ≈ 68 Gyr. (Before that correction it was c/a₀ = 3.20 × 10¹⁸ s ≈ 101 Gyr,
which on the pure-Λ footing is Z/H_Λ with Z = 2√(8π/3), because a₀ = cH_Λ/Z there.)

In the short-memory limit **only** M₁ survives: three different kernel shapes (exponential, gamma-2,
box) normalised to the same first moment give the same Θ to eight digits. The shape is invisible; one
number has been traded for one number. This is the same reparametrisation already known to afflict the
temperature-functional class, in which the crossover is a₀/(cH_Λ) = 2/r with r a free ratio of two
slopes of the generating function.

Additionally the kernel memory time λ is a new constant of the construction, and it is bounded. Short
memory must hold wherever the *acceleration* dependence does physical work — that is, where MOND is
tested. Requiring x = λΩ ≤ 0.1 across the galactic range gives only λ ≤ 0.98 Myr. In the solar system
the theory need merely be Newtonian, which the long-memory branch can be: there Θ → 4v/(πa₀λ), and the
residual anomaly must be computed with the α = 2 cancellation of §5 in force. **That cancellation
carries over to the long-memory branch**, because μ_eff = μ + (Θ/2)dμ/dΘ is the *same functional of Θ*
whether Θ tracks |a| (short memory) or v (long memory) — the chain rule cancels the proportionality
constant. So the residual is the next order, 1 − μ_eff = 1/(32Θ⁴), and with Θ = (8/3)v/(πa₀λ),

> **(22)**  Δ = g/(32Θ⁴) = g (3π a₀ λ)⁴ / (32 · 8⁴ v⁴)

which scales as **λ⁴**, not λ². Imposing Δ ≤ 3.66 × 10⁻¹⁴ planet by planet, the tightest is still
**Mercury**, giving

> **(23)**  λ ≤ 1.00 × 10¹² s ≈ **3.2 × 10⁴ years**,   hence N = M₁/λ ≥ 2.1 × 10⁶

At that λ the Milky Way sits at x = 8.9 × 10⁻⁴ and the inner disc at 3.2 × 10⁻³, still comfortably
short memory, so Θ = |a|/a₀ holds where the radial acceleration relation is measured. A galaxy-scale λ
remains excluded outright: at λ = 35 Myr, Earth falls in the long-memory branch with Θ = 0.37, a
tens-of-percent inertia shift.

**The coefficient problem in its tightest form.** Since only M₁ enters, the whole of κ = ½ is one
statement about one object, and it is an equivalence rather than a fit:

$$\boxed{\;\kappa=\tfrac12 \iff M_{1}=\tfrac43\,\big(G\rho_{\Lambda}\big)^{-1/2}=\tfrac43\,t_{\Lambda}\;}$$

proved in both directions (forward by substitution; reverse by solving for κ, unique root ½), with no
approximation and no dependence on kernel shape. t_Λ = 50.74 Gyr is the vacuum's own free-fall time,
so the statement reads: *the worldline's memory has first moment four thirds of the vacuum free-fall
time.* Note also that the **form** M₁ ∝ t_Λ is forced rather than chosen — the worldline sector supplies
no time at all (no G, no ħ), so any scale must enter through the coupling to the vacuum, and t_Λ is the
only local π-free time that coupling provides. What is *not* forced is the dimensionless coefficient.

**This is not a derivation of κ = ½.** An equivalence derives neither side. Every candidate
determination of M₁ has been tried and closed: the de Sitter horizon time gives M₁ = 1/H_Λ, hence
a₀ = (2/3)cH_Λ — too large by exactly 2Z/3 = 3.859, a BTFR intercept displaced +0.147 dex against
~0.03 dex scatter; the vacuum free-fall time at unit weight gives the moment exactly but requires
λ = t_Λ, excluded by (23) by six orders; and a single round-trip echo supplies the factor 2 but needs a
lag of 50.7 Gyr, 3.7 times the age of the universe. **κ = ½ is fitted.**

**Therefore: the coefficient relating a₀ to Λ is fitted, not derived.** On the pure-Λ footing the
relation a₀ = ½c√(Gρ_Λ) = c²√(Λ/32π) is an input to this construction, and the rational ½ has no
derivation here. The author has previously and publicly retracted broader claims; none are made here.

---

## 9. Perturbative stability of the fourth-order dynamics

The memory force in (9) makes the equation of motion fourth order in x. Ostrogradsky's theorem is
*not* automatically silent here: although (7) is first-order-nonlocal, the second-order expansion of
|a| about an accelerated background,

> **(24)**  |a| = A₀ + â₀·δa + δa_⊥²/(2A₀) + O(δ³)

enters Θ **linearly**, so the smearing collapses to the constant first moment (∫dτ∫ds K(s)s f(τ−s/2)
= M₁∫dτ f) and leaves a genuinely **local** δẍ_⊥² term with no frequency suppression. The longitudinal
piece, entering through μ″ and hence squared, is suppressed as |K̃(ω)|² = M₁²/(1+ω²λ²/4)² and puts its
pole at the nonlocality scale ω ≈ 2/λ — which at the corrected bound of §8 is 2.2 × 10³ times the
galactic orbital frequency rather than the 1.8 × 10⁶ implied by the earlier λ, still safely above the
band but with a smaller margin — while the transverse pole sits at O(Ω). Its character must
therefore be computed, not asserted.

**It must be computed in the co-rotating frame.** Since â₀ = −r̂ *rotates*, the longitudinal and
transverse directions are time-dependent, and the Coriolis and tidal terms are O(Ω) — the same order
as the effect. Writing the perturbations as ξ (radial) and η (tangential), with

> **(25)**  δa_r = ξ̈ − 2Ωη̇ − Ω²ξ,   δa_t = η̈ + 2Ωξ̇ − Ω²η

and retaining the potential's η² term (Φ(√((R+ξ)²+η²)) contributes −(Φ′/R)η²/2, which cancels the
rotating-frame +μΩ²η²/2 when the background balance holds), the quadratic Lagrangian is a coupled
two-variable fourth-order system whose characteristic polynomial has degree eight.

Two checks validate the machinery: it returns the Kepler epicyclic frequency Ω and the
Newtonian flat-curve value √2 Ω, both as **purely imaginary** roots. Omitting the η² cancellation
alone makes even Kepler appear unstable, which is one way to manufacture a false instability; a
decoupled treatment of the transverse sector is another, and it produces a spurious runaway at exactly
√2 Ω — the flat-curve epicyclic frequency, which is the signature of the error.

Scanning Y = g_obs/a₀ from 0.05 to 10 with the consistent background balance g_bar = μ_eff g_obs:

- the extra poles introduced by the memory force are **purely imaginary** at |p| ≈ 2.45 Ω —
  oscillatory, of Lee–Wick type, not exponential;
- a genuine growing mode survives at **Re(p) = 9.8 × 10⁻⁵ Ω** in the deepest MOND regime, falling
  monotonically to zero by Y = 1. Its e-folding time is ~1600 orbits, i.e. 363 Gyr for the Milky Way,
  about 26 times the age of the universe. (This is not a numerical artefact: the value is unchanged
  from 60 to 600 working digits, which rules out root-finder noise on the degenerate zero root.)
- for Y > 1 a large real root appears, but it tracks p = √(μ/B) — the breakdown scale of the very
  truncation that generated it, diverging as the MOND correction switches off. By the standard
  criterion for nonlocal theories that is a spurious pole rather than a physical instability; settling
  it definitively requires the resummed kernel and is not done here.

**So the theory is perturbatively stable in the regime where MOND operates**, with the caveat that
this is established at quadratic order, non-relativistically, on a circular background, with the
longitudinal term switched off, and for the α = 2 kernel. It is *not* a proof of ghost-freedom: the
oscillatory pole at 2.45 Ω is a real prediction that has not been confronted with data, and a
classically-stable Lee–Wick pole is still a ghost in the quantum theory.

---

## 10. Summary and open problems

Established: a parity theorem excluding all polynomial-in-u worldline self-interactions (Theorem 2 in
the text numbering above is the rest-energy theorem; the parity result is Theorem 1); the rapidity gap
as the unique escape class; a closed-form reduction of a causal one-scale kernel; the MI equation of
motion; the α = 2 interpolation in closed form; a structural exclusion of the speed-dependent branch;
the two-function repair of the rest-energy defect; the general-orbit equation of motion with its
memory force; the α = 2 cancellation of the Newtonian anomaly; and classical perturbative stability
in the MOND regime.

Open:

1. **Quantisation of the Lee–Wick pole.** §9 establishes classical perturbative stability, but the
   extra pole at |p| ≈ 2.45 Ω is a Lee–Wick pole: harmless classically, a ghost in the quantum theory.
   Its quantum status, and the fate of the Y > 1 root under the resummed kernel, are open. This is now
   the sharpest remaining structural gap.
1b. **The 2.45 Ω oscillatory mode versus data.** It is a genuine prediction of the construction — an
   extra oscillatory response at ~2.45 times the local orbital frequency — and it has not been
   confronted with any observation.
2. **The SME phenomenology of (20).** The surviving structure is CPT-even of size (1−μ)/2 ≈ 10⁻²³ in
   a terrestrial laboratory, comfortably below matter-sector c^{μν} bounds, but a full confrontation
   binned by local g (the g⁻² signature of §7) has not been carried out.
3. **Quantisation.** The |s| in (4) means the action admits no local derivative expansion, so there is
   no effective-field-theory power counting and no controlled quantum completion by that route. This is
   the flip side of the feature: |a| is precisely the non-analytic object MOND requires.
4. **The coefficient.** M₁ = (2/3)c/a₀ remains an input.

---

## Reproducibility

Every quantitative claim above is generated by a committed, runnable script that exits non-zero on any
failed check and includes negative controls that must trip:

| Script | Checks | Content |
|---|---|---|
| `mi_nonquadratic_u_escape_2026.py` | 30/30 | parity theorem; the rapidity-gap identities (3)–(6) |
| `mi_rapidity_kernel_solved_2026.py` | 35/35 | closed form (8); the EOM (9); F in closed form (10); λ bound |
| `mi_two_function_restmass_fix_2026.py` | 35/35 | Theorem 2; Forms I and II; (12)–(16) |
| `mi_ephemeris_and_action_pincer_2026.py` | 38/38 | the α-family anomaly Δ; the α ≥ 1.4 bound |
| `mi_N_count_and_kappa_iff_2026.py` | 16/16 | §8: the corrected λ and N (22)–(23); the κ equivalence |
| `mi_one_line_action_2026.py` | 17/17 | the opening display: identity with (20), both limits, the fitted moment |
| `mi_ghost_rotframe_verdict_2026.py` | 14/14 | §9: the co-rotating stability analysis (24)–(25) |
| `mi_noncircular_ctp_eom_2026.py` | 27/27 | general orbits (10)–(13); the memory force (9); the α = 2 cancellation (15) |
| `mi_form3_cpt_even_and_lambda_bound_2026.py` | 28/28 | Form III (15); the antimatter kill (14); the λ bound (17)–(18) |
| `mi_ctp_variational_2026.py` | 50/50 | the in-in variational property of the retarded class |
| `mi_crossover_master_formula_2026.py` | 14/14 | the a₀/(cH_Λ) = 2/r reparametrisation |

## 11. Changes in versions 2 to 6

### Version 6

1. **§8's bound on λ was 808× too strong, and N with it.** v3–v5 imposed the long-memory residual
   anomaly as Δ ≃ g/(4Θ²), which ignores the α = 2 cancellation established in §5. That cancellation
   *does* carry over to the long-memory branch, because μ_eff = μ + (Θ/2)dμ/dΘ is the same functional
   of Θ whether Θ tracks |a| or v. With the correct residual 1/(32Θ⁴) the anomaly scales as λ⁴ and the
   bound becomes **λ ≤ 3.2 × 10⁴ yr, N ≥ 2.1 × 10⁶** in place of 39 yr and 2.6 × 10⁹. Nothing else
   breaks: the galactic regime is still short-memory (λΩ ~ 10⁻³), though §9's Lee–Wick margin falls
   from 1.8 × 10⁶ to 2.2 × 10³.
2. **The coefficient problem is now stated as an equivalence**, κ = ½ ⟺ M₁ = (4/3)t_Λ, proved both
   ways and shape-independent, together with the observation that the *form* M₁ ∝ t_Λ is forced (the
   worldline sector contains no G and no ħ, so it supplies no time) while the coefficient is not.
3. §8 now lists the three closed candidate determinations of M₁ explicitly, so a reader can see what
   has been ruled out rather than being told the number is fitted without evidence.
4. Unchanged: a₀ is not derived, there is no local derivative expansion, κ = ½ remains fitted.

### Versions 2, 3, 4 and 5

### Version 5

1. **The construction is now stated in one line as the opening display**, in the form
   $S = -mc^{2}\int[\mu\,d\tau + (1-\mu)\,dt]$. This is not a new result — it is algebraically
   identical to eq. (20), verified in `mi_one_line_action_2026.py` (17/17) — but it was buried in §6,
   which badly undersold it. In this writing the two limits are transparent: $\mu \to 1$ gives the free
   particle $-mc^{2}\int d\tau$, and $\mu \to 0$ gives $-mc^{2}\int dt$, a Lagrangian that is exactly
   velocity-independent, so the inertia vanishes identically while the rest energy is untouched.
2. A control in that script confirms the assignment is load-bearing: exchanging which factor carries
   $d\tau$ and which carries $dt$ preserves the rest energy but yields inertia $m(1-\mu)$ — the wrong
   way round.
3. No physics changes in v5. The equations, results, open problems and caveats of v4 stand verbatim,
   including that $a_{0}$ is not derived and $\kappa = 1/2$ remains fitted.

### Version 4

1. **New §9: perturbative stability, and it required correcting a calculation of my own.** A first
   attempt treated the transverse sector in isolation and reported a real runaway at p = √2 Ω,
   concluding the construction was dead. That was wrong. √2 Ω is *exactly* the epicyclic frequency of
   a flat rotation curve, and recovering the standard stable oscillation frequency out of an
   instability calculation was the signature of the error: the Coriolis terms, the potential's η²
   term, and the longitudinal–transverse mixing are all O(Ω), the same order as the effect, and all
   three had been dropped — as had the memory-force correction to the background balance.
2. **Result:** with all of them retained, the extra poles are purely imaginary at |p| ≈ 2.45 Ω and the
   residual growing mode is Re(p) = 9.8 × 10⁻⁵ Ω, e-folding in ~1600 orbits (26× the age of the
   universe). Verified not to be root-finder noise by holding fixed from 60 to 600 working digits.
   The Y > 1 real root tracks the truncation scale √(μ/B) and is spurious by the standard criterion.
3. §10 item 1 is discharged and replaced: the open problem is now the *quantum* status of the
   Lee–Wick pole, plus the untested 2.45 Ω oscillatory prediction (new item 1b).
4. Unchanged: a₀ is not derived, there is no local derivative expansion, and the coefficient remains
   fitted.

### Version 3

1. **§5 corrected — this is the substantive change.** v1 and v2 both asserted that on a circular orbit
   |a| is constant and so "the acceleration dependence contributes no additional radial force."
   **That was wrong.** â = a/|a| rotates, d²â/dt² = Ω²r̂ ≠ 0, and the memory force is outward. The
   correct balance is (12), g_bar = g_obs[μ + (Y/2)μ′]. MOND survives as a renormalisation
   a₀ → (2/3)a₀, so M₁ = (2/3)c/a₀, and any target interpolation is still exactly reachable via (13).
2. **General orbits solved** (10)–(11): θ(τ,τ−s) = (s/c)|a(τ−s/2)|, so Θ is a retarded memory-average
   of |a| with lag s/2. The in-in prescription's role is now quantified: the advanced terms enter at
   O(λΩ) ≤ 4 × 10⁻⁶ galactically, so (9) is causal at the accuracy that matters.
3. **New result** (15): the memory force cancels the leading Newtonian anomaly identically at α = 2,
   suppressing the solar-system residual by 8Y² = 3.2 × 10¹⁶ to 1.2 × 10⁻³⁵ m s⁻². Against interest:
   the α = 1 floor survives as a₀/4 (still excluded, 640×), α_min softens only to 1.322, and above
   α = 2 the residual flips sign.
4. §10 item 1 replaced: non-circular orbits are no longer open; a ghost analysis of the nonlocal
   theory is, and is now the sharpest remaining structural gap.

### Version 2

1. **§6 rewritten.** v1 presented two repairs and left the CPT-odd one owing an SME analysis. That
   framing was wrong. The correct covariant object is √((u·n)²); with it the repair is CPT-even *and*
   bounded below (Form III, eq. 20), so Form I's 0.8165 c instability was an unnecessary price and
   Form II's CPT problem was an artefact of the writing. The owed SME analysis is discharged by the
   antimatter argument (eq. 14), which excludes the odd branch outright.
2. **§8 bound corrected, against the paper's own conservatism.** v1 stated λ ≤ 1.4 days and
   N ≥ 2.6 × 10¹³, derived by demanding short memory at Mercury. That requirement was too strong: the
   solar system need only be Newtonian, not acceleration-resolved. The correct bound from the
   ephemeris anomaly is λ ≤ 39 years and N ≥ 2.6 × 10⁹ — weaker by a factor 1.0 × 10⁴.
3. Script table extended; §10 item 2 restated.
4. Unchanged: a₀ is not derived, there is no local derivative expansion, and the coefficient of a₀
   remains fitted.

## References

- M. Milgrom, *Phys. Lett. A* **253** (1999) 273 — the kernel ν = √(1+1/y), eqs 6–9; â₀ = 2cH_Λ.
- M. Milgrom, *Ann. Phys.* **229** (1994) 384 — a_λ = c²√(Λ/3).
- M. Milgrom, *Acta Phys. Polon. B* **32** (2001) 3613; and §7.3.1 of the 2008 review — coefficient mismatch.
- H. Narnhofer, I. Peter, W. Thirring, *IJMPB* **10** (1996) 1507 — the temperature √(a²+Λ/3)/2π.
- S. Deser, O. Levin, *Class. Quantum Grav.* **14** (1997) L163 — five-acceleration interpretation.
- J. L. Synge, *Relativity: The Special Theory* — Frenet–Serret for accelerated worldlines; rapidity.
- M. Ostrogradsky (1850) — the higher-derivative instability avoided by (7).
- D. Colladay, V. A. Kostelecký, *Phys. Rev. D* **55** (1997) 6760; **58** (1998) 116002 — the SME.
- V. A. Kostelecký, *Phys. Rev. D* **69** (2004) 105009 — gravitational SME.
- A. Fienga et al. (2011), INPOP10a — supplementary perihelion advances.
- C. Skordis, T. Złośnik, *Phys. Rev. Lett.* **127** (2021) 161302 — AeST, the MG comparison class.

---

*License: CC-BY-4.0. Prepared with computational assistance; all claims are script-backed and the
scripts are included in this deposit.*
