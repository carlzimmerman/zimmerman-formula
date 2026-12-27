**VERSION 7 ERRATA ({WHEN}): read before citing.** Seven notices. The text below them stands as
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

