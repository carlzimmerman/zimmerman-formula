# RESULTS — QW7B_GLM_REGIME (swung 2026-12-12, GLM watcher lane)

Lane for 04_PATH_FORWARD_WAVE7B.md's moves A/B/C. Script: regime_map.py (stdlib only,
bit-reproducible); machine output: regime_map.json. Source data: the record's own SPARC
set (real_research/data/sparc_data, 175 rotmods — same set as QW7_RAR_EVIDENCE's 3391
rows). Action B excitation rule as quoted in a8726de9f1: quasiparticles excited where
v_vir > v_c, ONE UNIVERSAL v_c in [250, 380] km/s. Vflat rule (frozen in the script):
mean Vobs over R > 0.85 Rmax if >= 3 measured points, else mean of the outermost 5;
measured points only. v_vir proxy for a disc: Vflat (the standard virial-scale proxy;
if the two-fluid lane's own v_vir definition differs, the map re-runs on that definition
— recorded, not hidden). Adopts nothing; changes no gate word. Termination line:
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED.

## Move A (regime slice — the full 17-row matrix stays BLOCKED on the in-flight law)

- **163/175 (93%) of SPARC has Vflat < 250 km/s** — unexcited for ANY admissible v_c.
  The RAR knee (Delta-chi2 = 346.9, QW7_RAR_EVIDENCE) lives in this bin and is
  therefore SAFE under Action B's strict rule: dwarfs stay in the Form B regime.
- **12/175 sit in the decision band [250, 380]** — their regime (and their currently
  PASSING RAR rows) is decided by where v_c lands inside the window. Named, by Vflat:
  NGC2955 (251), NGC6195 (251), UGC06787 (252), NGC5005 (264), UGC02953 (266),
  UGC11455 (271), NGC2841 (288), NGC5985 (291), UGC11914 (292), UGC02885 (298),
  ESO563-G021 (317), UGC02487 (332). NOTE: UGC06787 and UGC02953 are the record's own
  AG3b-flagged marginal galaxies (record memory) — the two lanes point at the same
  objects independently.
- **Bin C (Vflat > 380) is EMPTY**: no SPARC disc tests the window's upper edge; that
  side belongs to clusters (v_vir ~ 800-1200 km/s, excited under any v_c — the intended
  fix region).
- The MW check: v_flat ~ 233 km/s < 250 -> Form B regime, the record's MW passes (DESI
  DW1, Gaia LFL) are regime-safe under the strict rule.
- VERDICT: the strict v_vir > v_c rule is SPARC-compatible EXCEPT for the 12
  decision-band rows; those 12 are the minimum re-grade set for matrix A once the
  two-fluid law lands. If any of the 12 loses its pass, the pre-registered kill in
  04_PATH_FORWARD fires.

## Move B (wide-binary discriminator — exact arithmetic, SI constants in-script)

- v_vir of a wide binary: sqrt(G M / a) over M in [1.2, 2.0] Msun and projected
  separation a in [0.5, 30] kAU gives **v_vir in [0.188, 1.88] km/s** — a factor
  7.5e-4 to 7.5e-3 of the window's LOWER edge (100-1000x below).
- Under Action B's own excitation rule the wide-binary prediction is therefore the
  **NULL at every sampled separation** — the sharpest existing discriminator between
  Action B and fixed-a0 MOND (which predicts an excess in the 0.05-50 a0 window).
  The record's row is UNDECIDED at 0.38 sigma; the published samples conflict and are
  graded separately, never pooled (recipe in 04_PATH_FORWARD §2-B).
- Pre-registered, two-sided: confirmed excess at the MOND level kills Action B (it
  cannot excite at v_vir << v_c without abandoning the one-universal-v_c claim); a
  null moves the row toward a graded pass for Action B while fixed-a0 MOND fails it.

## Move C (v_c ledger row — window stays FITTED; no identity found)

- Probe over record-constant expressions (computed, not fitted): sqrt(a0 * c/H0) =
  125,929 km/s; sqrt(a0 * r_ta,MW=300kpc) = 1,054 km/s; sqrt(a0 * 8 kpc) = 172 km/s;
  a0/H0 = 52,897 km/s — all outside [250, 380].
- One hit: sqrt(a0 * 25 kpc) = 304 km/s — IN-WINDOW, but 25 kpc is a galaxy-specific
  length, so it cannot ground a UNIVERSAL v_c; recorded as a coincidence candidate
  rejected by the universality requirement, not as an anchor.
- VERDICT: v_c enters the ledger as FITTED with a [250, 380] prior and two obligations:
  (i) the anti-key test — the SAME v_c must hold in dwarfs (unexcited), the 12
  decision-band discs (boundary), and clusters (excited), or Action B becomes the
  26th keyed mechanism; (ii) the decision-band's 12 rows fix v_c from above if any of
  them passes RAR unexcited (v_c must then sit above their Vflat).

## Caveats (stated, not hidden)

1. The Vflat -> v_vir proxy is the standard virial-scale identification; the two-fluid
   lane's own definition may differ, and the map re-runs on it unchanged.
2. Two decision-band members sit at 251 km/s — 1 km/s from the edge; their bin
   membership is Vflat-rule-sensitive (the frozen rule is in the script).
3. The full 17-row re-grade matrix remains blocked on the in-flight two-fluid law
   (QW7_TWOFLUID_BOGOLIUBOV); this lane delivers the regime slice, the exact
   wide-binary prediction, and the v_c ledger row — the parts computable before the
   law lands.
