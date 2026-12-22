# LCK4 item 2: places where a derivation of kappa is promised or implied

2026-12-21. Read-only sweep for FROZEN_CRITERIA.md section 4.2. Information only; applies nothing, proposes no edit. kappa = 1/2 FITTED; footings never pooled.

**Files read, pinned.** Repository HEAD 3a6f409e92; none of the three files changed between the criteria commit 23f5b0d6da and HEAD, and none had uncommitted changes.

| file | lines | sha256 |
|---|---|---|
| `README.md` | 1294 | 95af08c68a9b051a5557dd8ba173e3e9fbaec8a21350d4f9a805b1ac4afa3f01 |
| `STANDING.md` | 1528 | 5d528d2d190add7d1725d82d8c53d96d350cfa1493f9062e14e4ab72c6a44318 |
| `deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex` | 1570 | 11adef1fdc818dbe881e8c7e7c0f1c3348f5dfac64d238c804cbb9bc17716edf |

**Method.** Case-insensitive search for: derive / derived / derivation, first principles, predict, parameter-free, zero-parameter, no free parameter, horizon-derived, emerges, explains, set by, fixed by / fixes, coefficient, kappa / κ, 1/2 / ½ / one-half, Z =, 5.78, sqrt(32 / 32π, open problem, future work, will, next step, remains to. Each hit was then read in context. Long README lines were read through their matched phrases. TeX is quoted with symbols written out (κ for \kappa).

**Classes.**
- PROMISE: a derivation of kappa (or of the ½, of Z, or of a0's value) is promised, or named as the open step whose solution gives the number.
- IMPLIES: the wording reads as if kappa or a0's value is derived, explained, parameter-free, "set by" or "fixed by" something, or no longer fitted.

**CURRENT / HISTORY.**
- README: CURRENT is the 18 December start-here block (L11 to L161) plus the undated standing sections ("Read this first", gems, What is novel, Working rules, the first badge). HISTORY is every dated block, the legacy body that L194 says is "kept as written", the badge wall and the DOI index. L839 states that the MI-era deposits (2026-06 to 2026-08-08) are "not as current claims".
- STANDING: CURRENT is the Revision 13 block (L72 to L198, items entered up to 21 December). HISTORY is everything else, including the §0 to §8 body of 2026-08-03, whose undated headings read as current.
- Flagship: v1.21 of 20 December 2026, the current deposit, so every place in it is CURRENT. The one exception is a bibliography entry.

Places that state "fitted" or "not derived" correctly are counted, not listed. A line that carries both a correct statement and an implying phrase is listed and is not counted as correct.

---

## 1. README.md

| line | class | CURRENT / HISTORY | quote (at most ~20 words) | reason |
|---|---|---|---|---|
| 11 | IMPLIES | CURRENT (page headline) | "One claim: the galactic acceleration scale is set by the dark-energy density." | "set by" reads as if the value follows from rho_Lambda. The coefficient that does the setting is fitted (L14-15). |
| 113-118 | IMPLIES | CURRENT (18 Dec start-here block) | "κ = ½ is derived inside one completion and stays fitted in the frozen theory." | Calls kappa derived. The completion's inputs are postulates, and the flagship says its moment dictionary was written after the landing was known (flagship L946-947). The SHO swing of 12-21 records no derivation. |
| 407 | IMPLIES | HISTORY (legacy v9 body, kept as written per L194) | "one structural promotion — the MOND scale is the dark sector's pressure" | Presents a0 as explained by pressure, but kappa enters by hand in 𝒜 = κ²G(−𝒦). THE COMPLETION v10 calls the link a target relation. |
| 411 | IMPLIES | HISTORY (same) | "the a₀ normalisation above is reproduced to the digit" | The reproduction is by construction, because kappa is put into 𝒜, yet it reads as a check. |
| 465 | IMPLIES | HISTORY (Standing 2026-09-12 rev. 19 headline) | "★ κ = ½ is no longer a fit: ... 155 real rotation curves select it." | Selection by data is a fit. The same line later says "WE DO NOT DERIVE THE INTEGER". |
| 471 | IMPLIES | HISTORY (Standing 2026-09-12 rev. 16 headline) | "the obstruction removed, the MOND scale derived ... fixes the scale, a₀ = λ³/(12πGβs₀)" | The scale is written in free couplings, so no value follows. The line ends "κ = ½, still fitted". |
| 539 | IMPLIES | CURRENT (undated gems section; item dated 2026-09-12) | "★ A parameter-free radial acceleration relation ... the data pick n = 2, i.e. κ = ½" | Says "parameter-free" and "nothing fitted" while the data choose kappa. The disclaimer comes only at the end of the item. |
| 542 | IMPLIES | CURRENT (gems; item dated 2026-09-12) | "The decoupling locus ... the obstruction removed and the MOND scale derived." | As L471. |
| 618 | IMPLIES | CURRENT (undated "What is novel" §1) | paper link `THE_COSMOLOGICAL_CONSTANT_SETS_A0.md` | The linked title says Lambda sets a0, while kappa is fitted. |
| 717 | IMPLIES | CURRENT (Working rules, rule 1) | "Test the framework on its own terms — modified gravity (since 2026-08-08), horizon-derived a₀, its own interpolation." | A standing rule calls a0 horizon-derived. |
| 731 | IMPLIES | CURRENT (first badge of Publication record) | "The One-Half in a0: a Thermal-Vector Derivation and the Failure Map (v1.11, Dec 18 2026)" | The flagship's title presented as a derivation. The badge shows v1.11; the latest is v1.21 (L843). |
| 757 | IMPLIES | HISTORY (badge, Sep 12 2026) | "A Parameter-Free Radial Acceleration Relation" | As L539. |
| 760 | IMPLIES | HISTORY (badge, Sep 12 2026) | "The Decoupling Locus — a MOND Scale Derived from a Clock" | As L471. |
| 843, 844, 845, 846, 851, 853, 855, 858, 862, 863, 865, 866, 867, 868, 869 | IMPLIES | HISTORY (15 DOI rows; L843 is the live v1.21) | "The one-half in a₀ = ½ c √(G ρ_Λ): a thermal-vector derivation, uniqueness, robustness, and the failure map" | The title presents kappa as derived. |
| 860 | IMPLIES | HISTORY (DOI row, marked SUPERSEDED) | "Thermal Time Fixes the One-Half" | Superseded by v1.1 (L859), "an equivalent reading, not a derivation". The row is kept. |
| 870, 871 | IMPLIES | HISTORY (DOI rows) | "The one-half in a0 = (1/2) c sqrt(G rho_Lambda): a derivation in a thermal-vector completion" | Title. |
| 1020 | IMPLIES (weak) | HISTORY (software record, 2026-10-05) | "the galactic acceleration scale from the dark-energy density" | Same reading as L11. |
| 1040, 1055 | IMPLIES | HISTORY (DOI rows, Sep 2026) | "The Decoupling Locus: a MOND Scale Derived from a Clock" | As L471. |
| 1052 | IMPLIES | HISTORY (DOI row, 2026-09-12) | "A Parameter-Free Radial Acceleration Relation from the Dark-Energy Scale" | As L539. |
| 1065 | IMPLIES (weak) | HISTORY (DOI row, 2026-09-11) | "A Parameter-Free, Falsifiable Late-Time Growth Law from a de Sitter-Locked MOND Scale" | Parameter-free only with the fitted kappa held fixed. |
| 1101 | IMPLIES | HISTORY (DOI row, 2026-08-20) | "a candidate two-field completion for a horizon-derived MOND scale" | "horizon-derived". |
| 1144 | IMPLIES | HISTORY (MI era, PRD submission 2026-07-31) | "The MOND acceleration scale is one half of the dark-energy gravitational rate" | States the ½ as a fact. |
| 1169 | IMPLIES | HISTORY (MI era, 2026-07-17) | "Why a Derived a0 = cH_Λ/Z and Single-Metric Weak Lensing Cannot Coexist" | Calls a0 = cH_Λ/Z derived. |
| 1195 | IMPLIES | HISTORY (MI era, 2026-06-29) | "Why the de Sitter-Unruh Temperature Forces the MOND Acceleration but Not the Interpolation" | "Forces" the scale. |
| 1208, 1209, 1210 | IMPLIES | HISTORY (MI era, 2026-06-20; L1210 labelled AI Slop) | "The MOND Acceleration Scale as a de Sitter-Unruh Manifestation of the Cosmological Constant" | Explains a0 by Lambda. |
| 1211 | IMPLIES | HISTORY (MI era, 2026-06-17) | "Dark Energy Sets the Galaxy Acceleration Scale: A Parameter-Free a0(z) Test LCDM Cannot Take" | "Sets", "parameter-free" (also in the a0(z) table). |
| 1215 | IMPLIES | HISTORY (MI era, 2026-06-14) | "The Cosmological Constant Sets the Galaxy Acceleration Scale: An Affirmative Case" | "Sets". |
| 1216, 1217 | IMPLIES | HISTORY (MI era, 2026-06-14) | "A One-Number Formula That Explains It" / "A Galaxy Mystery Explained for Kids" | "Explains". |
| 1228, 1232, 1245, 1246, 1248, 1249, 1253, 1254 | IMPLIES | HISTORY (8 rows labelled AI Slop) | "Deriving All 36 Parameters from Z = 2√(8π/3)"; "The Zimmerman Formula: Derivation and Testable Predictions" | Z is treated as a derived constant. These rows are already labelled. |

**README counts.**
- PROMISE: 0.
- IMPLIES: 7 CURRENT places (L11, L113, L539, L542, L618, L717, L731).
- IMPLIES: 48 HISTORY lines. These are 6 body or badge lines (L407, L411, L465, L471, L757, L760) and 42 DOI index rows. 18 of the 42 rows are MI-era or labelled AI Slop.
- Lines that state fitted / not derived / underivable / measured / a postulate correctly: **44**. They are L15, 62, 159, 193, 229, 245, 282, 286, 309, 323, 334, 350, 357, 361, 372, 437, 454, 455, 457, 459, 461, 463, 467, 469, 475, 477, 479, 487, 491, 512, 525, 538, 568, 617, 638, 859, 895, 908, 909, 910, 911, 940, 1005 and 1212.
- How the 44 were found: a script flagged 51 lines that pair a "fitted"-type word with kappa or a0 within one line. Removed were the 5 listed lines (L113, L411, L465, L471, L539) and 2 off-topic hits (L586, L616). The count is a floor; split sentences may be missed.
- L459, L467 and L491 are counted here as correct on kappa and are also listed in the a0(z) table.
- No README line promises a future derivation. L272-273 and L437 state what a derivation would need, and say it does not exist.

---

## 2. STANDING.md

| line | class | CURRENT / HISTORY | quote (at most ~20 words) | reason |
|---|---|---|---|---|
| 425 | IMPLIES | HISTORY (Revision 7 block, 2026-09-04) | "its distinctive content is that the zero-point is fixed by ρ_Λ and therefore flat in cosmic time" | The zero point needs kappa, which the same line calls fitted. Also in the a0(z) table. |
| 465-470 | IMPLIES | HISTORY (§0 "The claim", body of 2026-08-03; the undated heading reads as current) | "One claim: the acceleration scale ... is set by the dark-energy density." with a₀ = cH_Λ/Z, Z = √(32π/3) = 5.78881 | Same as README L11. Writing a0 = cH_Λ/Z presents Z as a structural number, but L297 of this file says Z is κ restated. |
| 474 | IMPLIES | HISTORY (§0, 2026-07-30 kernel note) | "the new kernel satisfies every premise the a₀ derivation uses" | Speaks of an a0 derivation. §2 L610 says the value is not derived. |
| 1148 | IMPLIES | HISTORY (§5 body) | "It does not touch the a₀ derivation, which uses z>0 only" | As L474. |
| 1248-1253 | IMPLIES | HISTORY (§5 body, 2026-07-30) | "a₀'s derivation does not depend on α=1 at all. Every premise that derivation uses" | As L474. The derivation meant is the MI moment construction; that arm was closed on 2026-08-08. |
| 1510 | IMPLIES | HISTORY (§8 "Rules for anyone working on this"; the undated heading reads as current) | "It is modified inertia with a horizon-derived a₀ and its own interpolation." | The rule calls a0 horizon-derived and names the closed MI arm. Same wording as README L717. |

**STANDING counts.**
- PROMISE: 0.
- IMPLIES: 0 CURRENT and 6 HISTORY. The Revision 13 block has no kappa-derivation wording; its one flagged place is in the a0(z) table.
- Lines that state fitted / not derived correctly: **20**. They are L81, 112, 196, 223, 269, 318, 335, 400 (do-not-cite "κ = ½ derived"), 415, 441, 573, 574, 587, 610, 613, 1012, 1122, 1192, 1522 and 1526.
- How the 20 were found: the script flagged 23 lines. Removed were L425 (listed) and 3 off-topic hits (L124, L531, L1281). L400 was added by hand.
- L294 ("its pressure sets a₀ ... — a postulate —") is labelled a postulate in the line itself. It is neither listed nor counted.

---

## 3. Flagship (`kappa_half_flagship_2026.tex`, v1.21)

| line | class | CURRENT / HISTORY | quote (at most ~20 words) | reason |
|---|---|---|---|---|
| 20-22 | IMPLIES | CURRENT (title) | "The one-half in a₀=½ c√(Gρ_Λ): a thermal-vector derivation, uniqueness, robustness, and the failure map of the a₀ framework" | The title presents kappa as derived. |
| 31-35 | IMPLIES | CURRENT (abstract, opening) | "has carried κ=1/2 as a fitted number in every earlier record. This paper gives the complete derivation" | Leads with a derivation of the fitted number. |
| 46-48 | IMPLIES | CURRENT (abstract) | "The ratio is √(3π/8), turning Milgrom's a_T ... into exactly ½ c√(Gρ_Λ)" | Exactness is presented as a result. |
| 78-82 | IMPLIES | CURRENT (abstract) | "The full derivation chain is packaged as one theorem with explicit hypotheses ... The derivation holds inside TVP." | L82-83 add that kappa remains fitted in the frozen action. |
| 100-101 | IMPLIES | CURRENT (Highlights i) | "κ=1/2 is derived given TVP-1 and TVP-T, with a response-degree moment reading (TVP-3) and no fitted number." | Says "no fitted number", yet TVP-T is a chosen normalisation (L363-366, L381-382). |
| 158-162 | IMPLIES | CURRENT (Introduction, "What this paper does" item 1) | "The landing κ=(M₂/M₁)κ_T=√(3π/8)κ_T=1/2 is derived given these inputs and has no fitted number." | As L100. |
| 186 | IMPLIES (weak) | CURRENT (Fig. 1 caption) | "The derivation chain." | Caption. |
| 199-200 | IMPLIES | CURRENT (Introduction, related work) | "The shared idea is the one this paper uses: the scale belongs to the cosmological horizon and is not a fitted constant." | States the opposite of the record's position as the paper's premise. |
| 216 | IMPLIES | CURRENT (Status statement) | "Inside TVP, κ=1/2 is DERIVED given its stated inputs TVP-1, TVP-T and the TVP-3 reading." | L217-219 give FITTED for v3s. |
| 222 | IMPLIES (weak) | CURRENT (§2 title) | "The number to be explained" | Frames ½ as a number to explain, not one to measure. |
| 232-238 | IMPLIES | CURRENT (§2.1 and Table 1 caption) | "the TVP relation reproduces each footing's a₀ ... No number is fitted; the relative error is roundoff." | An identity by construction (both sides are κ=½), read as a match. |
| 278-279 | IMPLIES | CURRENT (§2.3) | "The TVP derivation is the unique route ... that lands on 1/2 with no fitted number" | As L100. |
| 290 | IMPLIES | CURRENT (§3.1) | "No number is postulated in TVP-1." | The normalisation sits in TVP-T, a postulate. |
| 382-383 | PROMISE | CURRENT (§3.4, AFA1) | "a derivation would have to explain why the a₀ bath scale carries no 2π" | Names the open step whose solution would give ½. |
| 420-422 | IMPLIES | CURRENT (§3.5 Landing) | "The algebra has no adjustable factor" | The inputs TVP-1, TVP-T and TVP-3 are where the choice sits. |
| 448-450 | IMPLIES (weak) | CURRENT (§4.1) | "the exact hit is the integer point (3,2), not a fine-tuned continuous coincidence. In the physical theory d=3 is fixed" | Uniqueness is offered as support, but the grid was read with ½ known (L489-490, L946-947). |
| 698 | IMPLIES | CURRENT (§5, K13) | "the free quadratic TVP-1 sector is the parameter-free route" | "parameter-free". |
| 835-838 | IMPLIES | CURRENT (§6, K14) | "a declared derivation DAG ... and the landing (derived)" | "derived". |
| 922 | IMPLIES | CURRENT (§7 opening) | "if κ=1/2 is now derived in TVP" | "now derived". |
| 938-940 | PROMISE | CURRENT (§7.1 item 2) | "Deriving why the vacuum sector reads ck_BT/ħ rather than 2πck_BT/ħ is open, and is as load-bearing as TVP-1." | Names the open problem whose solution gives ½. |
| 953-956 | PROMISE | CURRENT (§7.1 item 4) | "Deriving TVP-1 and TVP-T from a covariant action or UV completion is the sharpest open theoretical problem left by this paper" | As L938. |
| 1267-1268 | IMPLIES | CURRENT (Outlook / conclusion) | "The number 1/2 ... is no longer a free fitted parameter in the thermal-vector completion" | "no longer ... fitted". L1273 adds that it remains fitted in v3s. |
| 1275-1276 | PROMISE | CURRENT (Outlook) | "the shortest honest statement of what remains is: derive TVP-1 and TVP-T, or justify the TVP-3 dictionary" | Future derivation as the remaining step. |
| 1432-1433 | IMPLIES | HISTORY (bibliography entry for the v1.0 note) | "a derivation in a thermal-vector completion" | Cited title. |

**Macros (L13-18).** \kT = κ_PT, \kTVP = κ_TVP (defined, never used), \aT, \aZ, \dd and \Lean. None carries derivation wording.

**Flagship counts.**
- PROMISE: 4, all CURRENT.
- IMPLIES: 19 CURRENT and 1 HISTORY.
- Lines that state fitted / not derived correctly: **12**. They are L83, 104, 131, 218, 366, 399, 934, 935, 1119, 1245, 1273 and 1453. They confine FITTED to the frozen v3s action and call TVP-T a postulate.
- How the 12 were found: the script flagged 16 lines. Removed were the 6 lines listed in the table (L32, L101, L162, L238, L279, L1267). L218 and L1273 were added by hand.
- The flagship has no a0(z) wording.

---

## 4. a0(z) wording: a0(z) said to be derived or predicted by the theory

AZT1 (closure_2026_12_03) holds that in the adopted action a0 and Lambda are constant coefficients, and that an evolving a0 belongs to the law with rho_DE(z) put in by hand. Places that predict a flat a0 agree with AZT1 for w = −1. They are listed for completeness and marked "flat".

| file:line | class | CURRENT / HISTORY | quote (at most ~20 words) | reason |
|---|---|---|---|---|
| STANDING:112-113 | IMPLIES | CURRENT (Revision 13 item 4) | "What survives there is the a₀-line phenomenology, its SPARC fit and the a₀(z) prediction." | The current block keeps THE COMPLETION's a0(z) prediction, which the adopted action does not give. |
| README:511 | IMPLIES | CURRENT (undated "Read this first" box) | "the pressure promotion 𝒜(𝒬) and its derived a₀(z) law" | Claimed as the programme's own contribution, a "derived" a0(z). |
| README:539 | IMPLIES | CURRENT (gems; item dated 2026-09-12) | "ties a₀ to the dark energy's equation of state" | An evolving a0 as a prediction of the integer family. |
| README:686-687 | IMPLIES | CURRENT (undated §5) | "The derived a₀(z) law predicts <2×10⁻⁴ dex of BTFR zero-point evolution ... the observed 1 < z < 5 null is a prediction" | The derivation was v9's. In the adopted action, flatness is an input (constant a0), not a derived law. |
| README:549 | IMPLIES (flat) | CURRENT (gems, "Predictions and tests") | "Flat a₀(z) — deep-MOND Tully–Fisher zero-point at z ≈ 2.5: 0.00 dex (this framework)" | Flat, so AZT1-consistent. |
| README:692 | IMPLIES (flat) | CURRENT (§5) | "framework 0.00 dex, ΛCDM-native +0.33 dex" | Flat, so AZT1-consistent. |
| README:194 | IMPLIES | HISTORY (29 Nov block) | "What survives there is the a₀-line phenomenology, its SPARC fit and the a₀(z) prediction." | Same wording as STANDING:112. |
| README:306 | IMPLIES (flat) | HISTORY (8 Nov block, frozen kill tests) | "a₀(z) flat with ρ_DE" | Flat holds only for w = −1; "with ρ_DE" reads as tracking from the theory. |
| README:411 | IMPLIES | HISTORY (legacy v9 body) | "w = −1 stays exact, and the redshift law is derived, not imposed" | Derived from v9's promotion; v9 is withdrawn as a field theory (v10). |
| README:416 | IMPLIES | HISTORY (legacy v9 body) | "off at recombination as an output ... the CMB's dust-like clustering is a prediction, not an accommodation" | As L411. |
| README:459 | IMPLIES | HISTORY (Standing 2026-09-18 rev. 23) | "The framework's derived law is a₀² = κ²G(−p_Q) ... so its prediction is flat" | "derived law". The same line maps DESI through it (+0.01 to +0.06 dex at z = 2.5). |
| README:465 | IMPLIES | HISTORY (rev. 19) | "a₀ inheriting the dark energy's equation of state — flat for w = −1, 1.31× at z = 5 for w = −0.9" | An evolving a0 as a prediction. Under AZT1 this is the law with rho_DE(z) put in. |
| README:467 | IMPLIES | HISTORY (rev. 18) | "against the 1% the derived flat law allows" | "derived flat law". |
| README:471 | IMPLIES | HISTORY (rev. 16) | "a₀ = λ³/(12πGβs₀), mass-independent and falling with the clock rate" | An evolving a0 from a clock construction. |
| README:491 | IMPLIES | HISTORY (rev. 6) | "What survives: a₀ = (c/2)√(Gρ_DE(z)) with κ fitted, the a₀(z) switch-off law" | The v9 switch-off law is kept as surviving. |
| README:576 | IMPLIES | HISTORY (October section, kept as written) | "the framework's own BAO ruler now puts a₀(z)/a₀(0) at 0.91–0.94 out to z 2.33" | An evolving a0 attributed to the framework. It is the law with a BAO rho_DE(z) put in. |
| README:637 | IMPLIES | HISTORY (§2, v9 kept as the record of its date) | "The full action, the pressure promotion, the derived a₀(z), and the no-ghost/c_T = 1 health results" | "derived a₀(z)". |
| README:1116 | IMPLIES | HISTORY (DOI row, 2026-08-12) | "a derived a0(z) that switches MOND off at recombination" | Title. |
| README:1197, 1198 | IMPLIES | HISTORY (MI era) | "A Growing Neutrino Mass from an Evolving MOND Scale" | An evolving a0 as the theory's reading. |
| README:1211 | IMPLIES | HISTORY (MI era) | "A Parameter-Free a0(z) Test LCDM Cannot Take" | Also listed in §1. |
| README:1252 | IMPLIES | HISTORY (labelled AI Slop) | "Redshift Evolution of the MOND Acceleration Scale: A Testable Prediction" | Title. |
| STANDING:425 | IMPLIES (flat) | HISTORY (Revision 7) | "the zero-point is fixed by ρ_Λ and therefore flat in cosmic time" | Flat, so AZT1-consistent. Listed in §2 for "fixed by". |
| STANDING:455 | IMPLIES | HISTORY (Revision 6) | "What survives. a₀(z)/a₀(0)=√(ρ_DE(z)/ρ_DE(0)) exactly ... 0.87 at z = 2, 0.78 at z = 3" | An evolving a0 kept as surviving content. Per AZT1 it is the law with rho_DE(z) put in. |
| STANDING:1173 | IMPLIES | HISTORY (§3 Live fronts, MI-era body) | "a₀(z) evolution: correct law is ... bump-then-decline, not a rise" | An evolving a0 as a live prediction. |

**a0(z) counts.**
- README: 5 CURRENT (2 of them flat) and 16 HISTORY lines (1 flat), counting L1197 and L1198 separately.
- STANDING: 1 CURRENT and 3 HISTORY (1 flat).
- Flagship: 0.

---

## 5. Most prominent CURRENT places (headline level)

1. Flagship L20-22, the title: "a thermal-vector derivation".
2. Flagship L31-35, the abstract: "This paper gives the complete derivation ... of κ=1/2". With it, L100-101, Highlights (i): "derived ... and no fitted number".
3. README L113, the current start-here block: "κ = ½ is derived inside one completion and stays fitted in the frozen theory."
4. README L11, the page headline: "the galactic acceleration scale is set by the dark-energy density".
5. README L717, Working rule 1: "horizon-derived a₀". STANDING L1510 carries the same wording as HISTORY.

Next in prominence:
- README L731, the top badge title.
- Flagship L216, the status statement "DERIVED".
- Flagship L1267, the Outlook: "no longer a free fitted parameter".
- For a0(z): STANDING L112-113 (Revision 13) and README L511 ("its derived a₀(z) law").
