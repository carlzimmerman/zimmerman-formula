# H12: G12, a new published Gaia DR4 Milky Way measurement. What to feed and how

**Data it waits for.** A published Gaia DR4 circular-speed curve of the Milky Way with the correlation between its
points (a covariance, posterior samples reduced to a covariance, or independent bins) and its common errors stated;
or a new published DR4 value of the dark-matter density near the Sun. STANDING item 15 names what could decide the gate:
3 % or less per bin out to 27 kpc and a common speed error near 1 %.

**Step 1, arrival (commit alone).** Write the measurement as a JSON file in MWB1's format, exactly as `g12_rule.py`
reads it:

    {"id": "...", "ref": "arXiv:...", "published": "YYYY-MM-DD", "gaia_release": "DR4", "R0_kpc": 8.122,
     "curve": {"R": [...kpc], "V": [...km/s], "sigma_stat": [...km/s], "norm_frac": common fractional error, "R_stretch_frac": 0.0},
     "g12": {"ours": false, "correlation": "covariance", "common errors": true, "cov": [[...]] (km/s)^2 without the common error}}

A part the paper puts a number on but leaves out of its errors goes into `norm_frac` (decision (b), rule 2). A density
goes in its own file: `{"id", "ref", "published", "gaia_release": "DR4", "ours": false, "density": {"value", "sigma_stat",
"sigma_sys"}}` in Msun/pc^3.

**Step 2, one run.**

    nice -n 17 python3 -B closure_2026_12_31/BHZ1_blind_harnesses/bhz1_g12.py NEW.json [NEW2.json ...]

It checks the pinned sha256 of `g12_rule.py`, `mgr1_core.py` and `g12_density.py`, reproduces today's words (FAILS on
each footing: the density on canonical, Brooks et al. at 50 kpc on alt), re-runs its mocks and sabotages, refuses files
that fail arrival, and prints per footing the G12 word with the new files added to today's published list, the rows that
go against form B, and the word of the new files alone. Output: `bhz1_g12_new.out` / `.json`.

**What the rule allows (read before hoping).** While a published vote against form B stands on a row, no new curve can
make G12 pass on that footing: today that is the density (canonical) and the mass inside 50 kpc (alt). A new density
that form B meets turns canonical back to NOT DECIDED, never to PASSES; a new 50 kpc value that form B meets does the same
on alt. A curve of ours votes nowhere.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Information only; the card moves only by Carl's decision.
