# Flagship paper — the one-half in $a_0=\tfrac12\,c\sqrt{G\rho_\Lambda}$

`kappa_half_flagship_2026.tex` / `.pdf` — full paper on the TVP derivation of
$\kappa=1/2$, its uniqueness (K6), response-degree dictionary (K7), robustness (K8),
Lean certificates, and the remaining failure map / new-physics list (Section 7).

Companion review paper for Claude (2026-12-17): `kappa_logic_closure_2026.tex` / `.pdf`
(8 pp, 0 overfull) — K14 logic closure, integrated `TVPCompletion` theorem, Lean closure for whole
c = 1 to 6, declared derivation DAG audit, K17, K18 and K20; handoff memo in
`../REVIEW_FOR_CLAUDE_2026-12-17.md`.

Status: information only relative to the frozen v3s action.
**TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and the TVP-3 reading**; **frozen v3s: κ = 1/2 FITTED unchanged**;
gate board 9 PASS / 5 FAILS / 3 NOT DECIDED on each footing since 2026-12-26 (v1.22 printed 9 / 4 / 4 on canonical and 9 / 5 / 3 on alt, versions up to 1.21 printed 11 / 4 / 2); footings never pooled.
Measured kappa in force: 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt (CFG493). Versions up to 1.22 compared with 0.530146 +- 0.037425, a superseded value; no measurement singles out 1/2.

v1.1 correction: the derivation has two postulates, TVP-1 and TVP-T ($a_T=ck_BT_{\rm dS}/\hbar$),
plus the TVP-3 response-degree reading; matching the Unruh temperature to $T_{\rm dS}$ gives
$a=cH_\Lambda$ and $\kappa=\pi$, so the normalisation of $a_T$ is an input, not a consequence of
Unruh linearity. Also fixed: appendix $\kappa(d,p)$ grid recomputed (most p=3-6 entries were
wrong), EFE shifts now relative ppm, sigma_kappa 0.016 for 2 sigma, rational-count wording.

v1.9 (2026-12-17, K16 scaled): adds six scaled chi-3 moment/landing theorems to
`ScalarGradientKappa` (9 theorems total); totals 77 theorems / 12 libraries; 24 pp, 0 overfull.
Review paper 6 pp, 0 overfull.

v1.8 (2026-12-17, K16): adds `ScalarGradientKappa` (12th library, 3 covariance-isotropy
theorems) and the scalar-gradient realization of the TVP-1 one-point law; totals 71 theorems /
12 libraries, fourteen scripts; 24 pp, 0 overfull. Review paper updated to 6 pp with K16.

v1.7 (2026-12-17, K15): adds `LadderKappa` (11th library, 9 theorems) certifying d=4,
p=4, d=2 K11 candidates and the full 11-row rival mapping; totals 68 theorems / 11 libraries,
thirteen scripts; 23 pp, 0 overfull. Review paper updated to 6 pp with LadderKappa and full
falsifier mapping.

v1.6 (2026-12-17, K14): adds integrated `TVPCompletion` Lean theorem (10th library, 4
theorems: explicit Friedmann/TVP-T/TVP-3 hypotheses -> a0=1/2 c sqrt(G rho)); TemperatureKappa
extended to 18 theorems closing c=4,5,6; acyclic derivation-DAG + capture audit (59 theorems /
10 libraries, clean axioms, sorryAx 0) and wording audit. Paper 23 pp, 0 overfull; twelve
Python audits.

v1.9 (2026-12-18; published on Zenodo as the next version after v1.8): review fixes (hard-coded MUTATE failures removed
from K9-K16 and every mutation re-detected on its own; K9 convention: 0.5147 at c=3, 0.510630 at rms-matching c*=6.6086;
ScalarGradientKappa 9 theorems -> 77 theorems / 12 libraries) plus the one-patch lanes TSC1 (TVP predicts no a0 scatter;
field coherent over 11-51 Gpc) and TCV1 (no classical coarse-graining reaches the ensemble value; TVP-3 stated in its quantum
form a0^2 = Tr(rho_Gibbs |A|^2)); new Sec 5.7; TCV1 Lean certificate 6 theorems. 25 pp, 0 overfull.

v1.11 (2026-12-18; published on Zenodo as the next version after v1.9, DOI 10.5281/zenodo.25388366; v1.10 was the
K17 working copy and was not deposited): K17 `FullJxMomentsKappa` (13th library, 5 theorems: the exact K9 integrals Z=184/243, I1=290/243,
I2=1712/729 and the moments 145/92, 214/69) and K18 `TwoRoutesKappa` (14th library, 5 theorems: the TVP route and the
critical-sphere route give the same a0, an algebraic consistency check, not independent support); totals 87 captured
theorems / 14 libraries, sixteen scripts. Corrections from the check of the deposited v1.9: the K14 audit is described as a
check of the declared dependency table; the TVP-3 hypothesis is given in its current Lean form; the theorem totals each
script checks are stated correctly (K14 59/10, K16 77/12, K17 and K18 their own five); K9's J1 exact identity restored.
26 pp, 0 overfull.

v1.12 (2026-12-18; published on Zenodo as the next version after v1.11, DOI 10.5281/zenodo.25394691): related-work paragraph on Verlinde's
emergent gravity (arXiv:1611.02269, read in full): a0 = cH0 and Milgrom scale a_M = a0/6; kappa 0.482401 with H = H_Lambda,
0.582986 with total H0 on the canonical footing; his stated limits; Brouwer et al. 2017 and Lelli, McGaugh, Schombert 2017.
Uniqueness-section line now says a_M. No number, theorem or gate word moves. 26 pp, 0 overfull.

v1.13 (2026-12-18; published on Zenodo as the next version after v1.12, DOI 10.5281/zenodo.25397706): the AFA1 audit in the TVP-T section (closure_2026_12_18/AFA1_alpha_from_action): no action-level route
tested fixes alpha = 1. Kinematic routes (Unruh detector, horizon surface gravity, Matsubara, Deser-Levin) all give 2 pi
(kappa = pi); free-field spectral scales 1.46-3.83; vacuum inertia 11.58; TVP-1 normalisation free; nearest Verlinde 0.9648.
alpha = 1 is the hbar omega = k_B T choice; TVP-T stated as a normalisation choice. AFA1 lane added to the archive.
No other number, theorem or gate word moves. 26 pp, 0 overfull.

v1.14 (2026-12-18; published on Zenodo as the next version after v1.13, DOI 10.5281/zenodo.25399486): paragraph on NRM1 (field amplitude: Planck-suppressed or sqrt(8 pi), sqrt(16 pi), ...; only the
circumference rule gives 1/2), HOL1 (no holonomy picks the circumference; Lean: 2 pi p/q != 1, pi irrational) and TTH1
(the modular thermal-time clock gives alpha = 1, an equivalent reading of TVP-T, not a derivation; TTH1 v1.1,
DOI 10.5281/zenodo.25399440). NRM1, HOL1 and TTH1 lanes added to the archive. No gate word moves.

v1.5 (2026-12-17, K12/K13): adds exact integer-c temperature sequence c=1..6, large-c
asymptotic law kappa(c)=1/2+sqrt2(16-5pi)/(8sqrtpi)/sqrt(c)+... with a1=0.02912645 matching K9,
counterterm budget delta*_p=0.180722,0.036517,0.009756,0.002918 for p=3..6 (18.07%,4.87%,
1.63%,0.58% of |c_p|), Lean TemperatureKappa 9 theorems -> 46 theorems / 9 libraries, eleven
Python audits; 23 pp, 0 overfull.

v1.4 (2026-12-17, K10/K11; repository URL removed from Sec 1): adds tail-dominance result (finite even Taylor truncations of
$J_x$ all give $\kappa<1/2$; same-Taylor family $V_\lambda$ hits $1/2$ only at
$\lambda^*=0.937348$; tail growth linear vs quartic decisive) and corrects the falsifier
ladder: nearest fixed-$d=3$ rivals p=4 Gaussian 0.4854918 (2.902%, $f_{2\sigma}=1.451\%$)
and full Jx 0.5147325 (2.947%, 1.473%); d=4 0.4900701 (1.986%, 0.993%, excluded 3+1D);
P-ME 0.5319230 (6.385%, 3.192%); 9/11 candidates within $2\sigma$; now nine audit scripts.
Paper 21 pp, 0 overfull; Lean unchanged (37 theorems, 8 libraries).

v1.3 (2026-12-17, K9 integration): adds the exact nonlinear $J_x$ one-point law
(Section 5.5, Eq. (kJx)): normalizable branch $p(y)\propto y^2(1+y)^3 e^{-3y}$, exact
$\kappa_{\rm Jx}=8\sqrt{2461}/(435\sqrt\pi)=0.5147325$ (+2.95% above 1/2; equality forces
$\pi$ rational); temperature family $c\in[10^{-4},10^4]$ stays above 1/2 (P-ME 0.531923 to
Gaussian 0.5, no finite root); wrong-sign branch non-normalizable; Lean `FullJxKappa` 3 theorems
added (now 37 theorems / 8 libraries), script `kappa9_full_jx.py` (now seven scripts); paper
21 pages, 0 overfull. Frozen v3s unchanged.

v1.2 (2026-12-17, independent five-auditor pass):
- **Physics:** K8 anisotropy quadrature normalisation fixed (divided by $\det\Sigma$, not
  $\sqrt{\det\Sigma}$): $c_2=1/15$ (sym), $1/20$ (trace-fixed), CMB $\varepsilon\le10^{-5}$
  shift $\le6.7\times10^{-12}$; script/outputs/figures regenerated (12/12 PASS, MUTATE exit 1
  R2/R6 as declared). Coherent mean/EFE expansion is $O(\mu^4/\sigma^4)$ (the $\mu^2$ term
  cancels; leading $-\mu^4/180$ relative). TVP-3 is stated throughout as a physical reading
  (third input), not a theorem; the abstract/§7 alternative now lists the dictionary branch.
  Historical notes/charters carry dated corrections/addenda (K5/K7/K8, owner decision, frozen
  charters); lean `TVPTKappa` already certifies TVP-T vs Unruh matching.
- **Content:** $p\approx4.11$ (root 4.1125); $|z|=0.806$; $d=1$ alternative $(1,2)$ labelled
  separately; G0b boundary $P=\tau^*$ and $2.720\%$ half-width; G13a re-registration provenance
  (A4, D13-B); G2 QW8 kernel attribution; satellites $\sim1.1$--$2$ dex; four waits mapped to
  DR5/D16/D10c + landed D13-B; 14/17 explained; cold abundance 5.41 FITTED; B1 noted.
- **Presentation/references:** highlights and keywords added; title/TOC/page layout repaired;
  Figure 1 landing formula, Figure 2 centre/annotation, Figure 3 annotation/bias label, Figure 4
  G13a PASS* (11 green) and caption fixed; tables set ragged-right with no overfull; 25
  references including MOND/observational/GR-cosmology sources; Lean inventory includes
  TVPTKappa; reproduction includes all seven libraries and six scripts.

Build (needs sympy/scipy/matplotlib; e.g. miniconda python3):
```
python3 make_figures.py
tectonic -X compile kappa_half_flagship_2026.tex --outdir .
```
Figures in `figures/` are generated by `make_figures.py` from the committed K5–K8 outputs.
The PDF of version 1.24 has 44 pages; no Overfull boxes. Lean: 95 theorems in 15 libraries, all standard axioms,
`sorryAx` 0 (`build.sh` in the lane runs all scripts normal+MUTATE and all Lean builds/axioms).
Companion short note TVP1: Zenodo `10.5281/zenodo.25675633` (version 1.2, 26 December 2026; new versions of `10.5281/zenodo.25311998`). It does not say yet
that the vacuum relation is as quadratic in a_T as in a_0, it gives the uniqueness of (3, 2) for 1 to 6 only, and it
describes form B, the theory on the gate card, only loosely.

v1.15 (2026-12-19; published on Zenodo as the next version after v1.14, DOI 10.5281/zenodo.25425225): subsection 7.4 on the
relativistic realisation (CNG1, closure_2026_12_19/CNG1_conditional_nogo_scalar, DOI 10.5281/zenodo.25423011): every
single Lorentz-invariant scalar realisation F(Y), F' = mu, is superluminal somewhere (c_par^2 = 1 + x mu'/mu; 2 deep);
under the Adams et al. (2006) criterion, an explicit and contested premise, none has an analytic-S-matrix UV completion,
perturbative string theory included. Escapes named; does not exclude string theory as a whole. v3s's Blanchet-Skordis
khronon is Lorentz-violating and outside the class. VMX1 (medium reading of the data) cited as companion. One Outlook
sentence, seven references; CNG1 and VMX1 lanes added to the archive. No gate word moves. 28 pp, 0 overfull.

v1.16 (2026-12-19; published on Zenodo as the next version after v1.15, DOI 10.5281/zenodo.25426311): correction to subsection 7.4. The superluminality of single-scalar MOND is credited to Bekenstein and
Milgrom (1984), Bekenstein (2004) and Bruneton and Esposito-Farese (2007); CNG1 cited as its corrected v1.1 (DOI 10.5281/zenodo.25426271);
the Bruneton and Esposito-Farese causality argument added to the objections. No other change; no gate word moves.

v1.17 (2026-12-19; published on Zenodo as the next version after v1.16, DOI 10.5281/zenodo.25435157): new subsection 7.5 on the preferred-frame
route. CNG2 (N scalars, DOI 10.5281/zenodo.25428043) cited; CONE1 healthy subluminal khronon window; LVUV1 healthy z = 3
Horava extension at power-counting level; PFT1 preferred-frame bounds passed (alpha1 <= 6.5e-13, alpha2 <= 2e-14 at 1 AU;
G_cos/G_N - 1 = -1.5e-3; c_T = c; non-tensor radiation 7.5e-14); CHER1 Cherenkov radiation stated as the open problem.
One Outlook sentence, eleven references; CNG2, CONE1, LVUV1, PFT1, CHER1 lanes added to the archive. No gate word moves.
29 pp, 0 overfull.

v1.18 (2026-12-20; published on Zenodo as the next version after v1.17, DOI 10.5281/zenodo.25453208): subsection 7.5 gains the SPC1 paragraph: CONE1's mildly superluminal causal branch survives gravitational Cherenkov radiation (loss distance >~ 4e76 m); its z = 3 completion survives only for Lambda_HL <~ 2.6 eV; verdict BRANCH-OPEN on a high-k reading of S2 decided after the graded numbers (no word on the frozen recipe). EMS 2005 cited. 30 pp, 0 overfull.

v1.19 (2026-12-20; PUBLISHED, DOI 10.5281/zenodo.25462029, new version of 25453208): subsection 7.5 gains the DIP1 paragraph: dipole radiation and the strong-equivalence test of the khronon window, the one item PFT1 left unevaluated, pass at leading order for both candidates on both footings (neutron-star sensitivity from the P sector at most 1.6e-18 / 2.4e-18; dipole power 8e-33 to 2e-32 of the GR decay in PSR J1738+0333, bound 0.198; 5e-34 to 1.4e-33 in the double pulsar, bound 8.9e-5; |Delta| at most 2.4e-18, triple-system bound 1.3e-6; all pass with every sensitivity times 1e6). The khronon half is a literature premise (Barausse 2019); no neutron star was solved in the full theory. 31 pp, 0 overfull. Also the GDK1/GKV1 paragraph: graviton emission by the superluminal modes is Planck-suppressed (at most 3.5e-17 per oscillation on GDK1's grids, 1.2e-27 in z = 3; derived vertex at most 1.2e-16 one-graviton, 1.5e-85 two-graviton on the EFT grid); words NOT EVALUABLE (GDK1, route band) and ROUTES-DISAGREE (GKV1, frozen soft target in the Lorentz form; the routes agree to 5e-4). Kit `FLAGSHIP_publish_v1_19.py`, metadata `FLAGSHIP_v1_19.zenodo.json`; a deposit needs Carl's dated decision file. No gate word moves; frozen v3s kappa = 1/2 FITTED.

v1.20 (2026-12-20; PUBLISHED, DOI 10.5281/zenodo.25462068, new version of 25462029): limits item 6, the channel-area route does not select the half. CWJ1 (joint area and sphere solve: a >= sqrt(C/(2 pi h)), C = (3pi/2) L(2,chi_-3) = 3.681801, kappa_proxy <= 6e-31 at physical curvature) and TFX1 (torus flux: Planck-scale area a = k/(2 pi), k = 1/6 - 6c^2 <= 1/6, kappa_proxy >= sqrt(3 pi); a = 1 needs the flux tuned to 1e-120); both words NO-SELECTION, lane folders in the archive. 32 pp, 0 overfull. No gate word moves; frozen v3s kappa = 1/2 FITTED.

v1.21 (2026-12-20; PUBLISHED, DOI 10.5281/zenodo.25466771, new version of 25462068): subsection 7.5 gains the SPC2 sentences. A pre-registered re-test of the superluminal branch's causality check (exact principal symbol vs large-k limit, rule frozen first) confirms every front speed on all 168 backgrounds, the cosmic ray's field included; the two methods agree to 2e-32 and SPC1's old recipe fails as a mutation at exactly the 12 points in that field. SPC1's BRANCH-OPEN no longer rests on a post-hoc reading; its other conditions are unchanged. One Outlook clause, one reference; SPC2 lane added to the archive. No gate word moves.

v1.22 (2026-12-22; PUBLISHED, DOI 10.5281/zenodo.25525305, new version of 25466771): corrections only, no result on kappa changes. (1) The gate card reads 9 PASS / 4 FAILS / 4 NOT DECIDED on canonical and 9 / 5 / 3 on alt, with a reachable maximum of 11/17 on each (printed 11 / 4 / 2 and 14/17): the 14 counted G2, whose adopted table has no PASS outcome; Carl's decisions of 2026-12-21 changed G13a and G12 from pass to undecided and read the cluster rule as written; Carl's decision of 2026-12-22 changed G12 to FAILS on alt. Table 5, Figure 4, the abstract, highlights, Section 7, the Outlook and the appendix follow; G10c's and G16's rows carry the corrected reasons; G12's row follows decision (b) of 2026-12-21 (published DR4 measurements decide it) and the decision of 2026-12-22: on alt the mass inside 50 kpc of arXiv:2612.27403 fails it, a fragile vote whose weakness Section 7.2 explains; on canonical one of two published speeds at 20 kpc is past the 3 sigma line (arXiv:2612.31334) and the other just short of it (arXiv:2612.25297). (2) The lower edge of the z = 3 cutoff range is 12.2 meV, a sensitivity marker (CUT2), not 5 meV. (3) References: McGaugh 2016, Lelli 2017 and Elliott 2005 corrected; "Relativistic MOND theory and cosmology" (PRD 106, 044041) does not exist at that page and is replaced by Blanchet and Skordis, JCAP 11 (2024) 040. A "Corrected in version 1.22" note follows the keywords. Kit `FLAGSHIP_publish_v1_22.py`, metadata `FLAGSHIP_v1_22.zenodo.json`; a deposit needs Carl's dated decision file. 34 pp, 0 overfull.

v1.23 (2026-12-26; PUBLISHED, DOI 10.5281/zenodo.25673329, new version of 25525305): corrections only; no theorem and no number of the derivation changes. (1) The measured kappa is CFG493's, 0.417 +- 0.095 / 0.345 +- 0.078, in place of a superseded 0.530146 +- 0.037425: 1/2 lies 0.80 / 1.63 errors above it. (2) The scatter of the radial-acceleration relation does not exclude one classical draw of a0 per galaxy, because the fit of the star masses hides it (`../K19_DATA_SIDE.md`); TVP-3's quantum form rests on one-patch coherence alone. (3) Telling 1/2 from the nearest rival listed for d = 3 takes a0 to 1.45 per cent, not about 3 (1.06 for the J_x law matched by its own rms); today's error is 23. (4) The gate card reads 9 PASS / 5 FAILS / 3 NOT DECIDED on each footing, maximum 11/17: Carl's decision of 2026-12-26 counts the published density of dark matter near the Sun in G12 (FAILS, fragile, on canonical). (5) The wider theory: satellite numbers of form B itself (RB2), the medium claim of VMX1 withdrawn, the difference between action and written rules on outside pulls (RGS1, CLF4, SYN17, SYN18, SYN20, SYN22, PKW), gas-rich discs (GSH1, SMD2), bodies in motion (MBF) and the Cherenkov edge (CUT1) stated. Table 5 and Figure 4 redrawn. Four independent readings; the last found nothing false, and its five suggestions of wording were taken in after it. `FLAGSHIP_v1_23_audit.py` reads every changed number again from its source. The companion note (`kappa_logic_closure_2026`) has the same correction to the measured kappa. **For the next version, all older than this one and found after it was out** (points (a) to (i) are right, or do not arise, in the short note TVP1 since its version 1.2, 10.5281/zenodo.25675633): (a) "An Unruh--DeWitt detector responds linearly to acceleration magnitude" holds in flat space. In de Sitter space, where TVP-1 puts the field, the excess of the temperature over T_dS goes with the square at the field's own size (rms 0.17 cH), and the same rule would make the thermal scale a second moment too, kappa = 0.4607. TVP-3 takes the relation of flat space; that is a choice and has to be said. (b) The thermal scale a_T = cH/2pi is credited to Milgrom's paper of 1999, which gives a0 = 2cH and cH (kappa = 5.79 and 2.89). The relation with the 2pi is in Milgrom's papers of 2008 (arXiv:0801.3133, Section 6), 2009 (Astrophys. J. 698, 1630, eq. 34) and 2020 (arXiv:2001.09729, eqs. 2 and 3). (c) The frozen action is printed without the switch in its stiffness, [max(D_iP^i, 0)]^2, and without the coupling of P to the acceleration. (d) Incomplete, not wrong: the paper says that the degree rule was written down after the landing on 1/2 was known. So were TVP-1, and TVP-T as a postulate of its own; the first criteria file already assumed the Gaussian and stated the 1/2. (e) The criteria were committed before each program, not "before any number": they hold the numbers expected. (f) The law's weak limit is no second argument for degree 2, because a0 enters it to the first power. (g) "thirteen routes ... None gives 1" (AFA1) counts TVP-T itself, which gives 1 by definition, among the thirteen. (h) The introduction says that equality of any other assignment would force pi to be rational. For (mean, most probable value) and (mean, one component) the values are 1/sqrt(6) and 1/sqrt(12), without any pi; for (most probable value, mean) and (one component, mean) equality would ask for pi = 8/sqrt(6) and 8/sqrt(3), which are not rational. That none of the other fifteen pairs gives 1/2 is proved since 26 December (`../../../closure_2026_12_16/TVP1_kappa_half_note/TVP1_moment_pairs.lean`). (i) The list of rivals leaves out d = 3 with p = 3 (0.490140), which is nearer to 1/2 than the p = 4 it names. (j) The bibliography entry on the final closure names `STEPS.md` under a path that is not in the public copy (the same file is there as `deepseek_push/CLOSURE_PLAN_2026_12_14/STEPS.md`), and the program `check_landing_paper.py`, which is not in the public copy at all; its main page is. Adopts nothing; frozen v3s kappa = 1/2 FITTED.

v1.24 (2026-12-27; PUBLISHED, DOI 10.5281/zenodo.25688914, new version of 25673329, on Carl's decision of 27 December): corrections in both directions and one new theorem. No value and no theorem of the derivation changes, and no gate word moves. A star marks what was on record before the decision (points (a) to (j) of the list above). Everything else was found while this version was being prepared: by going back to the sources, by two independent readers of the draft, and by small calculations made for it (K20, DSB2, DFB1).

*Against the result.*
1. \* TVP-3's argument was overstated. The Unruh temperature is linear in acceleration in flat space only; in de Sitter space, where TVP-1 puts the field, the excess goes with the square. Applied evenly the rule gives 0.4607. Section 3.3, "TVP-3: which moment is which scale", now says that TVP-3 is a choice, with two objections that have no answer.
2. Second objection, new: the vacuum relation is as quadratic in a_T as it is in a_0, so the degree rule does not tell the two apart.
3. \* The weak-pull limit g^2 = a_0 g_N is no second argument for degree 2.
4. "No fitted number" is withdrawn in the abstract, highlights, introduction, uniqueness section and outlook: the factor in TVP-T is chosen, partly because a_0 is seen to lie near c H_0 / 2 pi, and it fixes the number.
5. \* The landing on 1/2 came before all three inputs were written down, and the criteria files hold the numbers expected ("before the program", not "before any number"). The programs are no blind tests.
6. Stability "at the ppm--sub-percent level" is for small deformations only. A coherent outside field moves kappa by less than 1 per cent up to 1.4 sigma, by -1.7 at 1.73 sigma and by -4.2 at 3 sigma, and the limit is 0.4607, if a_T stays the mean with that field in it; these are fields of 0.62, 0.70 and 0.83 a_0, and there is no such state beyond 0.92 a_0. If the vacuum keeps its own sigma and the total rms is read, kappa grows by 12 per cent at 0.5 a_0 and by 41 at a_0. TVP does not decide between the two. A quartic term of 0.01 moves kappa by -0.6 per cent. Anisotropy of 0.1 moves it by 0.13 per cent, more than the 0.1 printed.
7. \* The nearest rival with d = 3 is p = 3 (0.490140); telling it from 1/2 takes a_0 to 0.99 per cent, not 1.45. (4, 2) and (2, 4) are named too.
8. K12 proves kappa(c) > 1/2 for whole c = 1 to 6, not for every finite c. For the rest there are grid points and an asymptotic series.
9. The third hypothesis of the integrated theorem (K14) already holds the Gaussian's moments: the theorem certifies the closing algebra only. For c other than 3, `TemperatureKappa` starts from closed forms; their integrals are not in Lean.
10. \* "Thirteen routes, none gives 1" counted TVP-T itself. It is twelve others, and none of the twelve gives 1.
11. The table of a_0 on both footings checks arithmetic, not data: both values are defined with kappa = 1/2.
12. "The scripts pass, and fail when sabotaged" is no proof of the words around them, and the paper says so. Three checks passed on a wrong term or compared a formula with itself; five used the superseded kappa of 0.530 (listed below).
13. The bound of 1.8e-3 dex on the scatter of a_0 between galaxies (TSC1) was worked out on the canonical footing only. On alt it is 2.1e-3 (`closure_2026_12_17/TSC1_tvp_a0_scatter/tsc1_alt.py`).

*In favour of the result.*
14. New theorem (K20, `../K20_UNIQUE.md`, `UniqueKappa.lean`): for whole numbers d and p of any size only (3, 2) gives 1/2. The paper said it for 1 to 6. Among real numbers 1/2 lies on a curve, which is said too.
15. None of the other fifteen pairs of statistics gives 1/2 (Lean, in the short note TVP1). \* The reason printed before, that equality would make pi rational, is wrong for four of them.

*Against form B, the theory on the gate card.*
16. The paper did not say what form B is. Its dust is very stiff (mu_K = 1e9 per Mpc, chosen on 3 December after the data), and with such dust the action alone gives no law in galaxies. Two written rules put the law there, and the second cannot be built within that family of actions. The paper had described form B as the law with the frozen action and a cold component beside it.
17. "Gas-rich discs do not test form B" is wrong. Inside the edge of its halo rule form B gives a lone disc the same speed as the law alone, and none of the 506 discs read so far reaches that edge (`closure_2026_12_27/DFB1_do_lone_discs_test_form_b`). The same holds for the gas-rich ultra-diffuse galaxies (HBM5), which are now named: just under half of the law's pull.
18. Gas-rich discs: SMD3 takes SMD2's place. The 54 new discs alone cannot tell; joined, 13 to 15 per cent less speed for ten times the gas; about two errors are left if the miss may bend with mass, 1.5 if the new discs also get a level of their own. Over all 506: about 9 per cent, by five errors that are too strong.
19. The faintest satellites of the Milky Way FAIL form B with a full error budget once the short-range stiffness of its own action is put in: +1.18 dex [+0.39, +2.05] / +1.18 [+0.38, +2.02] (`closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness`; not blind, one program). Version 1.23 gave +0.63 / +0.59 with the scatter alone and said that this fail might not stand.
20. Two more standing failures that are not on the gate card are named: the strength of weak lensing (a chance of 0.002 / 0.001, fragile; 0.003 for a cold component without the law) and, on alt, the clumping of the gas between galaxies at matter level (6.37 against a limit of 4; 2.87 on canonical).
21. G0b is a row of theory that no data can move. G2 cannot pass whatever the pairs show, because form B is Newtonian for them. The repair tried for G11a misses by more than printed: 0.780 against 0.938 / 0.903 asked for by the data; the 0.837 / 0.787 printed belongs to one variant of the edge.
22. The preferred-frame window belongs to a modified action, not to frozen v3s, and was tested without the cold component; with it waves grow for beta > 0 (C5_health). The bounds that we halved or read off ourselves are marked. The lane CHER1's graded word said the opposite of what the paper quotes, and a later calculation withdrew it. 11,998 cells of GDK1 could not be rated. One planted fault of GDK1 and one of GKV1 did not bite.
23. The bound on kappa from the channel-area route holds for couplings of natural size.
24. Wide pairs lean to Newton, which is no evidence for form B, because an ordinary halo says the same.

*In its favour.*
25. Andromeda's bright dwarfs: with the full error budget the fail printed in version 1.23 (+0.27 / +0.23 with the scatter alone) does not stand, +0.19 [-0.24, +0.64] / +0.16 [-0.26, +0.59]. The test has no power there, either way.
26. The failure of growth belongs to a soft dust, which the action needs to give the law. Form B's stiff dust passes growth and the CMB, as any cold component does.
27. G11a is not closed by a rule. By Carl's decision of 16 December new stacked lensing of isolated galaxies would set its word. It fails on the data there are. An older closing page calls the row closed whatever the data; the two have not been reconciled.
28. With form B's stiff dust neither the bend nor the slow fall in an outside pull arises (CLF4). The paper had set the soft dust's trouble beside form B without saying so.
29. Ordinary halos of other weights fail G12 too. The step that every allowed theory misses in the Milky Way's curve is weaker than it looks: a calm simulated galaxy shows false steps of 8.1 km/s (KTG1).
30. The speed bound for several scalar fields (CNG2) holds for any direction of the fields, not only for a fixed one. The edge from CUT1 is conservative: a finer sum would put it near 4 eV.

*Credits and slips.*
31. \* c H / 2 pi is Milgrom's of 2008, 2009 and 2020; the models of 1999 give 2 c H and c H. Ho, Minic and Ng (2010) and Brouwer et al. (2021) added.
32. \* The action is printed with its switch and with the coupling of P named.
33. The monodromy argument had an extra factor pi (n = 6.58e120, spacing 3.80e-122), and "dense set" was the wrong word for a grid. S_dS / 4 is not the Bekenstein-Hawking quarter.
34. The delta-method formula of the appendix uses the sample means; the c = 10^4 value of K9 carried a quadrature error of 4.2e-10; the perturbation speed quoted from Bruneton and Esposito-Farese belongs to a time-like background; "trace-fixed" said the wrong thing for one long axis and two short ones; the lengths of Section 5.7 are those of the canonical footing.
35. The table of planted faults lists for each script the checks that fail. The counts are 95 captured theorems in fifteen libraries and seventeen scripts.
36. \* The bibliography names public paths. Titles of seven references, one Erratum and one Publisher's Note are put right.
37. Figure 1 says that TVP-3 is a choice and gives the values of the other pairs of degrees.

Faults in programs that were left as they ran, because their outputs are the record: `kappa5_thermal_derivation.py`, check V2e (a term 2/r that does not belong there); `kappa6_closure.py`, checks C4a and C4b (C4a compares the monodromy formula with itself, so it could not see the factor pi; C4b passes the number that follows from it, S_dS / 16); and the superseded kappa of 0.530 in C10 of `kappa3_checks.py`, R2 of `kappa8_robustness.py`, J6 of `kappa9_full_jx.py`, P3 and P6 of `kappa11_forecast.py`. No value of the derivation hangs on any of them.

`FLAGSHIP_v1_24_audit.py` reads the numbers of this version again from their sources, or works them out again: 118 entries and 32 further checks; with `--mutate` every entry fails, and seventeen falsified copies of paper and metadata were each caught. All seventeen scripts and all fifteen Lean files were run again on 27 December: same outputs. Notes of correction stand on top of K5, K6, K7, K8, K11 and K13 and at the end of `CNG1_RESULT.md` and `TSC1_RESULT.md`. The companion note `kappa_logic_closure_2026` has the same corrections where it says the same things. 44 pp, 0 overfull. Kit `FLAGSHIP_publish_v1_24.py`, metadata `FLAGSHIP_v1_24.zenodo.json`; the kit's upload of the archive did not arrive, so it stopped before publishing, and `FLAGSHIP_resume_v1_24.py` finished the same draft. Both public files were downloaded again and equal ours. Adopts nothing; frozen v3s kappa = 1/2 FITTED; footings never pooled.
