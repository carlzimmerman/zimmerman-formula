# THE COMPLETION, version 11: errata item 5 (credit to Blanchet & Skordis)

Note of 2026-12-20. AI-assisted, not peer reviewed. This note is the evidence file for errata item 5 of
THE COMPLETION (Zenodo concept DOI 10.5281/zenodo.21863521; version 10 is 10.5281/zenodo.24521154).

**In one line.** The August 2026 papers say that a bounded (DBI) function "reverses" or "dissolves" a "published 455x
no-go" of Blanchet & Skordis. The same paper of theirs already introduces a DBI-type function and shows that it
reconciles MOND with cosmology. The reconciliation is their result. The August text did not credit it.

## 1. What the published text says

| where | wording |
|---|---|
| `THE_COMPLETION_PAPER.tex`, abstract | boundedness "is necessary"; "reverses the sign of the published 455x tension"; "226x margin" |
| same, subsection "Boundedness is necessary: a no-go for power laws" | "every polynomial fails"; "The no-go is not evaded but dissolved" |
| `THE_COMPLETION.md`, Sec. 2, table rows 7 and 8 | "The published no-go is dissolved"; "Only boundedness gives w -> 0" |
| the record's Zenodo description | "the dissolution of Blanchet & Skordis 2024's published 455x no-go, with a theorem showing only BOUNDEDNESS reaches w = 0" |
| `mi_dbi_khronon_2026.py`, `mi_virialisation_verdict_2026.py` (printed output) | "the 455x conflict that Blanchet & Skordis published"; "REVERSED" |

## 2. What the source says

L. Blanchet and C. Skordis, JCAP 11 (2024) 040, arXiv:2404.06584. Read on 2026-12-19 from the arXiv HTML of version 2,
Sections 4.3.1 to 4.3.3, twice and independently, by AI agents; the two readings agree. The journal's equation numbers
were not checked.

- **Sec. 4.3.1.** For the quadratic function, adopted for definiteness, cosmology requires mu^-1 below about 0.22 kpc and
  MOND requires mu^-1 above about 100 kpc (called a very optimistic bound). The heading calls this a tension, and the text
  calls the two requirements in conflict. No ratio between the bounds is given. The word "no-go" does not appear. The
  section ends by announcing that other choices of the function are examined next.
- **Sec. 4.3.2.** Functions with higher powers. Adding a cubic term with coefficient of order 1e5, or a quartic term with
  coefficient of order 1e6, makes mu^-1 of about 223 kpc compatible with the CMB; the authors call such coefficients
  unnaturally large. With no quadratic term there is no conflict.
- **Sec. 4.3.3.** A DBI-inspired function, K = (2 mu^2/lambda_D)[1 - sqrt(1 - lambda_D (Q-1)^2)]. Its fluid behaves
  approximately as dust in the early universe as well as today (early-time w proportional to a^3). With mu^-1 about
  22.3 Mpc and lambda_D about 1 it "fulfills well the purpose of matching both MOND and the correct cosmology" (their
  words); mu^-1 about 223 kpc with lambda_D about 30 is also shown as compatible. Caveats they state: the
  generalized-dark-matter constraints do not apply directly, and a proper comparison with data is left for future work.
  They do not say that the cosmological requirement becomes a lower bound on mu^-1.

## 3. How the two functions relate

August papers: K = -M^4 + mu^2 Lambda_D^2 [1 - sqrt(1 - u^2/Lambda_D^2)], u = Q - Q_0.

Writing Q = Q_0 q gives u^2/Lambda_D^2 = (Q_0/Lambda_D)^2 (q-1)^2. This is the function of their Sec. 4.3.3 plus the
constant -M^4, with lambda_D = (Q_0/Lambda_D)^2 and mu^2 normalised differently (their 2 mu^2 is the August
mu^2 Q_0^2). The August "natural" choice Lambda_D = Q_0 is lambda_D = 1, one of their two examples.

## 4. The corrections

1. **Credit.** The DBI-type function and its reconciliation of MOND with cosmology are Blanchet & Skordis's (their
   Sec. 4.3.3). "Reverses", "dissolved" and "no-go" are withdrawn. The authors chose the quadratic for definiteness, called
   the result a tension, and resolved it themselves in the next two subsections.
2. **"Published 455x".** The factor is this programme's arithmetic, 100 kpc / 0.22 kpc. The paper gives the two bounds and
   no factor.
3. **"Boundedness is necessary" and "every polynomial fails".** Withdrawn as stated: their Sec. 4.3.2 gives polynomial
   functions that reconcile the two requirements, at a naturalness cost. What stands is the algebra: for a single power
   K ~ u^n the early-time equation of state tends to 1/(n-1), which is never zero.
4. **"226x margin".** Withdrawn. It was computed at Lambda_D = Q_0 against a bound at one epoch (a ~ 10^-4.5). At that
   setting this programme's own Boltzmann run gives a 325% deviation in TT, with w peaking at 0.207 near recombination
   (correction banner of 2026-08-09 in `mi_dbi_khronon_2026.py`; `mi_dbi_cmb_class_run_2026.py`). The paper's own
   cosmology section quotes its CMB pass at Lambda_D <= 1e-2 and a stability bound Lambda_D <= 8.4e-7, in units of
   Q_0. The margin should not have stayed in the abstract.
5. **"Cosmology becomes a lower bound on mu^-1".** This is the August papers' own reading of the early-time scaling. The
   source does not state it. It is not claimed as a new result.

**What remains this programme's own in that sector:** the constant offset -M^4 = -rho_Lambda, which gives w = -1 at the
minimum. Items 1 and 3 of the v10 errata already apply to it (the single-field dark sector is excluded; the a_0 link is a
target relation).

## 5. What version 11 changes in the record

Errata only. Four files change: `THE_COMPLETION.md` and `THE_COMPLETION_PAPER.tex` gain errata item 5 (a marked block in
each; the markdown also gains the v11 date in its version line) and their two PDFs are rebuilt. This note is added. The
other 72 files are byte for byte those of version 10; no script was changed or re-run. The body text is left as
published, as in version 10.

## 6. Other records that carry the wording

| record | DOI |
|---|---|
| The Completion, For Everyone (v1) | 10.5281/zenodo.21865866, concept 10.5281/zenodo.21865865 |
| A local, generally covariant field theory of modified inertia (v7) | 10.5281/zenodo.21863384, concept 10.5281/zenodo.21854914 |

The corrections of Section 4 apply to them as well. Neither has been re-issued as of this note.

## 7. Not checked

- The journal version's text and equation numbers (the arXiv version 2 was read).
- Whether this programme's later exclusions of its own DBI sector apply at Blanchet & Skordis's parameter values. Nothing
  in this erratum says their result is wrong.
- Other documents in the repository that may repeat the wording beyond those listed in Section 1 and Section 6.
