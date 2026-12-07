# EIM3 departure 1 (PRE-RESULT; committed alone, before the inputs and before any graded number)

Found on reading the first look-up report (the three carriers): several sources state the enclosed mass at ONE radius
only (Das et al. 2010 at 25 kpc; Babyk et al. 2018 at 5 r_e). The frozen coverage rule interpolates between stated
radii and does not extrapolate, so a single stated radius can never be placed on a grading radius. Those sources would
read NOT COVERED everywhere by construction, not because of the data.

## Change

- A stated value is compared WHERE IT IS STATED. For a text or table value M_T at radius r_T (source's distance):
  Delta_T = log10[ (D_rec / D_S) M_T / M_H06(r_T D_rec / D_S) ].
- It is assigned to the nearest grading radius in log r: 2 Re for sqrt(2) Re to 2 sqrt(2) Re, 4 Re for 2 sqrt(2) to
  4 sqrt(2) Re, 8 Re for 4 sqrt(2) to 8 sqrt(2) Re (radii at the record's distance); outside sqrt(2) Re to
  8 sqrt(2) Re it is not assigned. Delta(m) for a source is the mean of its Delta_T assigned to m.
- Stated values are no longer interpolated to the grading radius (this replaces the frozen interpolation for tier T).
- A source can supply a stated value (tier T) at one grading radius and model parameters (tier P) at another; the tier
  used in the primary order is the tier of what it supplies at 8 Re.
- Tiers P and F are unchanged: evaluated at the grading radius, inside the stated data range.
- Unchanged: the 0.10 dex line, the per-galaxy and lane words, the primary order, the controls.

## Disclosure

- The bin edges are the geometric midpoints between the grading radii; they were not chosen from the data.
- Before writing this the coordinator had worked two NGC 720 numbers by hand from the report: Babyk et al.'s value at
  32 kpc is within a few per cent of H06's model there, and a rebuild of Humphrey et al. 2011's model at 24.8 kpc
  gives about -0.07 if its virial mass is dark matter only and about -0.13 if it is the total. No NGC 4472 or NGC 1407
  comparison had been worked. The lane is NOT BLIND, as frozen.
- Sources that give only mass-to-light ratios (Nagino and Matsushita 2009; Buote et al. 2002; Fukazawa et al. 2006)
  cannot be turned into a mass without their own enclosed luminosities; they are listed and not graded.
