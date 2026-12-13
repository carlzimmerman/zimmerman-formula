# QW4_GRID_RATIONALS — FROZEN CRITERIA (committed alone, first)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. This file is committed ALONE, before any script, number,
Lean file or build output exists in this folder, per the wave brief
(qwen_4_push/AGENTS_2026_12_11/BRIEF.md).

## 1. The frozen question

astra_63_push/CHAIN.md step 4 and qwen_4_push/instructions_from_astra/01_TASKS.md section 2,
second bullet: reproduce astra_63_push/unheld.py at log10 M_b = 10.75, redshift z = 0.3;
replace its floating inputs with RATIONAL ENCLOSURES for the grid values, the NFW log and
the SI conversion ("A file hash alone only identifies the source"); certify mode 1 beyond
xset and the derivative sign throughout [0.96R, R]; output all six cases separately; and
show that a planted low muR and a planted high outer mass jump each fail the appropriate
premise. THE 99% ACCELERATION CERTIFICATE SCOPE (kept in every verdict): the 99% floor
applies only for muR >= 200 and the stated force assumptions of astra_63_push/THEORY.md
(local Newtonian spherical extension of DJN1, fixed point baryon mass M, spatially uniform
mu > 0, gamma = 0, no other force or stress, no expansion term, signed constitutive law,
smooth interior fields with one-sided limits at the edges, fitted enclosed cold profile read
as the actual source on the annulus). It is neither an infall speed nor an early-coldness
claim at z = 0.3; mu = 198/Mpc is MKV1's CONDITIONAL constant-stiffness benchmark, not a
measurement at z = 0.3, and a time-varying branch can evade the numerical bound.

## 2. Frozen node and sources (read-only; pins recorded in SOURCES.md)

Grid: closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz (sha256 prefix
6865f23dafcf5387, pin 2b49fa87e9), evaluated by rgk1_layout_eval.py in the same folder.
Node: LMG index 75 with LMG[75] == 10.75 exactly; ZG index 6 with |ZG[6] - 0.3| <= 1e-12
(unheld.py's own selector rules, reproduced verbatim). Cases: footing in {canonical, alt}
x variant in {c, m, p} = six rows, each output SEPARATELY, never pooled. Prior export:
astra_63_push/compensated_results.json rows[key]['static']['T'] (pin 74fbabafbb), used only
as a verification-only cross-check at unheld.py's own tolerance (rtol 0, atol 1e-10).
Certificate chain: Astra63.Unheld.snapshot / inward / retention / comparison
(astra_63_push/Unheld.lean, pin fbb4b0d5be); baseline replay python3 -B
astra_63_push/unheld.py (pin fbb4b0d5be) must exit 0 and land in THEORY.md's quoted range
0.990827 to 0.991111.

## 3. Frozen input inventory (every input the certificate uses gets a rational enclosure)

- Grid node parameters (grid values): X, xs, xta, xf, rM, mt, xset, Cin, CRs, t, mode.
  Enclosed two ways: (i) EXACT bit-pattern rational Fraction(float64) — zero width, the
  recorded bits are the source of truth consumed by unheld.py; (ii) ROBUSTNESS interval:
  outward rounding to 12 significant decimal digits, containment of the float64 asserted
  in-script. Proved inequalities run at level (i); level (ii) is a second pass and must
  also pass with positive slack.
- SI conversion: MPC = 3.0857e22 m frozen as the EXACT decimal rational 30857 * 10^18 m
  (the convention declared in unheld.py / rgk1_ko2B.py). The float64 literal deviates from
  it by at most 2^22 m (< 1 ulp at this scale); the script bounds that deviation and shows
  b = 198 R moves by < 1e-12 relative, immaterial against every threshold slack.
- Benchmark stiffness: mu = 198 / Mpc (MKV1 conditional constant-stiffness benchmark);
  b = 198 R with R = xta * rM / MPC in Mpc. Exact rational product/quotient.
- NFW logs (transcendental, the real enclosure work): m_nfw(y) = ln(1+y) - y/(1+y) at the
  three evaluation radii y = x/xs for x in {(4/5) xta, (24/25) xta, xta} (mode 1 outside
  xset, min(x,xta) = x on the annulus). Consistency anchor (verification-only): the fresh
  enclosure of m_nfw(xta/xs) must agree with the stored grid mt to < 1e-12 relative,
  because rgk1_layout.py builds mt = m_nfw(xta/xs).
- cosh(b/25) in the retention term h = (T - B) + q / ((24/25) cosh(b/25)).
- Thresholds (frozen, from Unheld.lean/unheld.py/THEORY.md, never re-picked): x >= 112,
  b >= 200, T(R) >= 119, q = B - 1 <= 120, 0 <= T(R) - T(0.96R) <= 104/100, conclusion
  f >= 99/100.

## 4. Frozen method (stated in every output)

Exact rational arithmetic throughout (Python fractions.Fraction); NO floating point may
enter a proved inequality. Transcendentals are enclosed by exact rational series with
PROVEN truncation bounds, driven below 2^-80 absolute at the scales involved:
- ln via dyadic argument reduction and the artanh series: ln 2 = 2 artanh(1/3);
  ln(1+y) = n ln 2 + ln(t), t = (1+y)/2^n in [1,2); ln t = 2 artanh((t-1)/(t+1));
  artanh(w) = sum_{k<N} w^(2k+1)/(2k+1) with 0 <= tail <= w^(2N+1)/((2N+1)(1-w^2)).
- exp/cosh via the power series with geometric tail bound: after N >= z terms,
  0 <= R_N <= (z^N/N!) * N/(N-z); cosh(z) = (e^z + e^-z)/2 with e^-z enclosed by
  reciprocal monotonicity (1/hi <= e^-z <= 1/lo when lo <= e^z <= hi).
Derived quantities (products, quotients, sums, the mode-1 M3 branch, h and f) propagate
through certified interval endpoints; every factor's positivity is certified before
corner-wise evaluation, and the monotonicity direction of each composite in each argument
is stated (f is minimized at h max, T min on the certified domain h >= 0, h < x^2).
Verification-only cross-checks (quarantined from proofs): math.log/math.cosh agreement of
the enclosures; recomputed T(.8R), T(R) vs compensated_results.json within atol 1e-10;
six printed f values vs unheld.py's stdout within 1e-6 after rounding; stored mt vs fresh
log enclosure within 1e-12 relative.

## 5. Frozen per-case checks (each prints measured value and threshold SEPARATELY, then PASS/FAIL)

- K1 mode == 1 (exact rational equality with the stored mode).
- K2 mode 1 beyond xset on the annulus: hi(xset) < lo((24/25) xta) — the whole interval
  [0.96R, R] lies outside xset, so the junction branch M3 = Cin + t (X m_nfw(x/xs)/mt - CRs)
  governs it and min(x, xta) = x throughout.
- K3 positivity of the derivative-sign ingredients: lo(X), lo(xs), lo(mt), lo(t) all > 0.
- K4 derivative sign throughout [0.96R, R]: on the annulus dM3/dx = (t X / (xs mt)) g(y),
  g(y) = y/(1+y)^2, y = x/xs in [y_lo, y_hi] = [(24/25) xta/xs, xta/xs]; g is decreasing
  for y >= 1 (g' = (1-y)/(1+y)^3), y_lo >= 1 certified exactly, so the certified pointwise
  lower bound is L = lo(t) lo(X) / (hi(xs) hi(mt)) * g(hi(y_hi)) and K4 PASS requires
  L > 0 as an exact rational. The discrete shadow the certificate consumes
  (hmin: q <= Q on the annulus) is 0 <= T(R) - T(0.96R), checked in K9.
- K5 x = xta >= 112.  K6 b = 198 R >= 200.  K7 T(R) >= 119.
- K8 q = B - 1 <= 120.  K9 0 <= T(R) - B <= 104/100 (lower side = discrete derivative
  sign; upper side = the gap budget the retention comparison consumes).
- K10 admissibility proxy for |p| < 1: 0 <= h and h < x^2 on the enclosure box.
- K11 conclusion: f_enc = 1 - h/(T (1 - h/x^2)) >= 99/100, with the f interval and its
  margin printed.
- K12 verification-only block (never part of a proof): prior-export match, math-library
  agreement, mt consistency, unheld.py stdout agreement.

## 6. Frozen verdict words (per case, exactly)

- ENCLOSED: all of K1-K11 pass on exact rational enclosures with positive slack, bounds
  printed. NOT ENCLOSED (named input): some enclosure or comparison fails — the failing
  input and the measured-vs-threshold numbers are named. PREMISE FAILS (planted or real,
  with the number): a frozen premise of the certificate is violated — the violating
  premise id and the exact number are printed. A negative result is a deliverable.

## 7. Frozen controls and twins (twins MUST fail on content; controls MUST pass)

- C0 control: python3 -B astra_63_push/unheld.py exits 0, prints the six-row table, and
  every f lies in [0.990827, 0.991111] as THEORY.md quotes. Capture kept verbatim.
- C1 control: the rational certificate script (no mutation flag) exits 0 with all six
  cases ENCLOSED and every check PASS at positive slack.
- C2 control: the enclosure selftest against math.log / math.cosh at sampled rational
  arguments agrees within 1e-13 absolute (verification-only).
- T1 twin (planted low muR): rM scaled by the exact rational 97/100 in MUTATE mode, so
  b' = (97/100) b ~= 197.1 < 200 on both footings. The muR >= 200 premise (K6, the hb
  hypothesis of Unheld.snapshot) MUST FAIL, exit nonzero, and print the planted b' value
  as the number that caught it.
- T2 twin (planted high outer mass jump): a thin shell of mass delta M = 1/20 (exact
  rational, in units of M) deposited just inside R in MUTATE mode, raising the outer
  endpoint only: T'(R) = T(R) + 1/20, B unchanged, so T'(R) - B ~= 1.067 > 104/100.
  The annulus-increment premise (K9 upper side — the discrete form of the derivative-sign
  premise that the certificate consumes as hmin/gap) MUST FAIL, exit nonzero, and print
  the planted T'(R) - B value as the number that caught it. NOTE FOR DEPARTURES.md: a
  measure-zero outer jump leaves the POINTWISE derivative bound K4 positive; what catches
  it is the discrete increment-and-budget check the certificate actually consumes, and
  both numbers are printed. A twin that PASSES means the criteria were wrong — say so in
  DEPARTURES.md, never silently relax it.
- Each twin's unmutated control run (same script, no flag) exits 0.

## 8. Frozen failure rules

If any frozen check fails on an honest rerun, that case is reported with its exact
measured-vs-threshold slack and the failing premise named; no patching, no pooling across
footings, no re-picking of q or of any threshold after seeing a number. Every number
printed carries its source file and hypothesis set; nothing enters the record without a
rerunnable script. Scratch stays in _scratch/ inside this folder and is NOT committed.
Pathspec-only commits; git diff --cached --name-status inspected before every commit;
foreign staged entries unstaged (worktree untouched); index.lock polled in a bounded loop,
never deleted while live. No absolute repo paths inside committed outputs.

## 9. Deliverables

This file (first, alone); REPORT.md; qw4_rational_enclose.py + qw4_grid_certify.py;
captured .out/.txt outputs (control replay, six-case certification, both mutants,
selftest); QW4_GRID_RATIONALS_results.json; MUTATE records (inside the results json and
the mutate captures); DEPARTURES.md (D1..Dn); SOURCES.md (every record file read, with
commit pin). Every deliverable file ends with the termination line, verbatim.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
